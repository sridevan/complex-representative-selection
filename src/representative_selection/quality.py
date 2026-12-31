"""Experimental-quality retrieval, parsing and normalisation.

Quality values describe the whole deposited entry, including any bound macromolecules.
"""
import gzip
import json
import re
import time
import zlib
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import requests

HEADERS = {"User-Agent": "representative-selection-benchmark/0.1", "Content-Type": "application/x-www-form-urlencoded"}
PERCENTILES = {
    "clashscore": "clashscore",
    "percent-rama-outliers": "rama_outliers",
    "percent-rota-outliers": "rota_outliers",
    "DCC_Rfree": "rfree",
    "percent-RSRZ-outliers": "rsrz_outliers",
}
XML_FIELDS = {"Q_score": "em_q_score", "atom_inclusion_all_atoms": "em_atom_inclusion", "XMLcreationDate": "xml_created"}

MAP_FIT_FIELDS = {
    "absolute-percentile-qrelative": "em_q_pct_abs",
    "relative-percentile-qrelative": "em_q_pct_rel",
    "numEMDBids-absolute-percentile-qrelative": "em_q_abs_n",
    "numEMDBids-relative-percentile-qrelative": "em_q_rel_n",
    "contour_level_primary_map": "em_contour_level",
}
XRAY, EM = "x-ray diffraction", "electron microscopy"


def request(method: str, url: str, data: str | None = None, attempts: int = 4) -> bytes | None:
    """Return the response body, None for 404. Retries network and server errors with increasing waits."""
    error = None
    for attempt in range(attempts):
        try:
            r = requests.request(method, url, data=data, headers=HEADERS, timeout=60)
            if r.status_code == 404:
                return None
            r.raise_for_status()
            return r.content
        except requests.RequestException as exc:
            status = getattr(exc.response, "status_code", None)
            if status is not None and status < 500 and status != 429:
                raise
            error = exc
            time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"{url} failed after {attempts} attempts") from error


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def request_batch(url: str, batch: list[str]) -> tuple[dict, list[str]]:
    """Records of a batch and the entries the server failed on. A failing batch is halved until the faulty entries are isolated."""
    try:
        body = request("POST", url, ",".join(batch), attempts=2)
        return (json.loads(body) if body else {}), []
    except RuntimeError:
        if len(batch) == 1:
            return {}, batch
        half = len(batch) // 2
        a, b = request_batch(url, batch[:half]), request_batch(url, batch[half:])
        return a[0] | b[0], a[1] + b[1]


def fetch_api(entries: list[str], name: str, url: str, cache: Path, batch_size: int) -> dict:
    """Fetch one PDBe endpoint by batch POST. Each record keeps its source URL, date and raw content."""
    path = cache / f"{name}.json.gz"
    store = json.loads(gzip.decompress(path.read_bytes())) if path.exists() else {}
    todo = sorted(set(entries) - set(store))
    for i in range(0, len(todo), batch_size):
        batch = todo[i:i + batch_size]
        found, failed = request_batch(url, batch)
        for e in batch:
            store[e] = {"source": url + e, "retrieved": _now(), "raw": found.get(e)} | ({"error": True} if e in failed else {})
        path.write_bytes(gzip.compress(json.dumps(store).encode()))
    return store


def fetch_xml(entries: list[str], template: str, cache: Path, workers: int = 4) -> None:
    """Download wwPDB validation XML files. A 404 is stored as an empty file so that it is not retried."""
    folder = cache / "validation_xml"
    folder.mkdir(parents=True, exist_ok=True)

    def one(e):
        target = folder / f"{e}.xml.gz"
        if not target.exists():
            target.write_bytes(request("GET", template.format(mid=e[-3:-1], entry=e)) or b"")

    with ThreadPoolExecutor(workers) as pool:
        list(pool.map(one, sorted(entries)))


def parse_xml(path: Path) -> dict:
    """Selected attributes of the <Entry> element of a wwPDB validation XML file."""
    if not path.exists() or path.stat().st_size == 0:
        return {}
    tag = re.search(r"<Entry\s[^>]*>", gzip.decompress(path.read_bytes()).decode("utf-8", "replace"))
    found = dict(re.findall(r'([\w-]+)="([^"]*)"', tag.group(0))) if tag else {}
    out = {new: found.get(old) for old, new in XML_FIELDS.items()}
    for k in ("em_q_score", "em_atom_inclusion"):
        out[k] = pd.to_numeric(out[k], errors="coerce") if out[k] is not None else np.nan
    return out


def parse_entry(quality: dict | None, percentiles: dict | None, experiment: list | None) -> dict:
    """Flatten the three API records of one entry. Anything not supplied stays missing."""
    quality, percentiles, experiment = quality or {}, percentiles or {}, experiment or []
    methods = sorted({str(x.get("experimental_method", "")).lower() for x in experiment} - {""})
    resolutions = [x["resolution"] for x in experiment if x.get("resolution") is not None]
    row = {
        "method": methods[0] if len(methods) == 1 else ("hybrid" if methods else None),
        "resolution": min(resolutions) if resolutions else np.nan,
    }
    for k in ("overall_quality", "geometry_quality", "data_quality"):
        v = quality.get(k)
        row[k] = np.nan if v is None or v < 0 else float(v)
    for k, new in PERCENTILES.items():
        v = percentiles.get(k) or {}
        row[new] = np.nan if v.get("rawvalue") is None else float(v["rawvalue"])
        row[f"{new}_pct"] = np.nan if v.get("absolute") is None else float(v["absolute"])
    return row


def resolution_percentile(resolution, reference: pd.DataFrame) -> np.ndarray:
    """Percentage of reference entries whose resolution is the same or worse. Missing stays missing."""
    x = np.asarray(resolution, dtype=float)
    values, counts = reference.resolution.to_numpy(), reference.n_entries.to_numpy()
    at_least = np.append(counts[::-1].cumsum()[::-1], 0)
    out = 100.0 * at_least[np.searchsorted(values, np.round(x, 2), side="left")] / counts.sum()
    return np.where(np.isnan(x), np.nan, out)


def quality_overall(table: pd.DataFrame) -> pd.Series:
    """Q1: PDBe overall_quality on a 0-1 scale."""
    return table.overall_quality / 100.0


def quality_with_resolution(table: pd.DataFrame, reference: pd.DataFrame) -> pd.Series:
    """Q2: PDBe's harmonic mean of absolute percentiles with a resolution percentile as one more term.

    Missing if the entry has no resolution or no validation percentile. RNA suiteness is not among the percentiles.
    """
    columns = [f"{v}_pct" for v in PERCENTILES.values()]
    p = table[columns].to_numpy(dtype=float)
    r = resolution_percentile(table.resolution, reference)
    n = (~np.isnan(p)).sum(axis=1)
    with np.errstate(divide="ignore"):
        total = np.nansum(1.0 / p, axis=1) + 1.0 / r
    q = (n + 1) / total / 100.0
    return pd.Series(np.where((n == 0) | np.isnan(r), np.nan, q), index=table.index)


def parse_map_fit(path: Path) -> dict:
    """Q-score percentiles and map information from the <Entry> element of a wwPDB validation XML file."""
    if not path.exists() or path.stat().st_size == 0:
        return {}
    tag = re.search(r"<Entry\s[^>]*>", gzip.decompress(path.read_bytes()).decode("utf-8", "replace"))
    found = dict(re.findall(r'([\w-]+)="([^"]*)"', tag.group(0))) if tag else {}
    return {new: pd.to_numeric(found.get(old), errors="coerce") if found.get(old) is not None else np.nan
            for old, new in MAP_FIT_FIELDS.items()}


def strict_harmonic(*parts) -> np.ndarray:
    """Harmonic mean of parts on a 0-1 scale. Any missing part makes the result missing; any zero makes it zero."""
    x = np.stack([np.asarray(p, dtype=float) for p in parts])
    if ((x < 0) | (x > 1)).any():
        raise ValueError("parts must lie in [0, 1]")
    with np.errstate(divide="ignore"):
        return len(x) / (1.0 / x).sum(axis=0)


def grouped_quality(table: pd.DataFrame, xray_reference: pd.DataFrame) -> pd.DataFrame:
    """Grouped quality H(G, E) and its parts, all on a 0-1 scale.

    g            PDBe geometry_quality / 100
    e            X-ray: H(data_quality / 100, resolution percentile / 100)
                 cryo-EM: absolute Q-score percentile / 100
                 other methods: missing
    q_grouped    H(g, e)
    q_upper      q_grouped with every missing part set to 1, the highest value the entry could have
    missing      parts that are absent, so that the entry has no score
    incomplete   percentiles absent from a part that PDBe calculated from the remaining ones
    """
    xray, em = (table.method == XRAY).to_numpy(), (table.method == EM).to_numpy()
    g = table.geometry_quality.to_numpy(dtype=float) / 100
    d = table.data_quality.to_numpy(dtype=float) / 100
    r = resolution_percentile(table.resolution, xray_reference) / 100
    m = table.em_q_pct_abs.to_numpy(dtype=float) / 100
    e = np.where(xray, strict_harmonic(d, r), np.where(em, m, np.nan))
    top = lambda v: np.where(np.isnan(v), 1.0, v)
    e_top = np.where(xray, strict_harmonic(top(d), top(r)), np.where(em, top(m), np.nan))

    def names(row, fields):
        return ";".join(label for label, absent in zip(fields, row) if absent)

    absent = np.stack([np.isnan(g), xray & np.isnan(d), xray & np.isnan(r), em & np.isnan(m), ~(xray | em)], axis=1)
    pct = table[[f"{c}_pct" for c in ("clashscore", "rama_outliers", "rota_outliers", "rfree", "rsrz_outliers")]].isna().to_numpy()
    pct[:, :3] &= ~np.isnan(g)[:, None]
    pct[:, 3:] &= (xray & ~np.isnan(d))[:, None]
    return pd.DataFrame({
        "g": g, "e": e, "resolution_pct_xray": np.where(xray, 100 * r, np.nan),
        "q_grouped": strict_harmonic(g, e), "q_upper": strict_harmonic(top(g), e_top),
        "missing": [names(row, ("geometry", "data_quality", "resolution", "q_score", "method_not_supported")) for row in absent],
        "incomplete": [names(row, ("clashscore", "ramachandran", "rotamers", "rfree", "rsrz")) for row in pct],
    }, index=table.index)


def entry_tag(content: bytes) -> str:
    """The <Entry> element at the start of a complete or truncated gzip-compressed validation file; empty if absent."""
    text = zlib.decompressobj(31).decompress(content).decode("utf-8", "replace") if content else ""
    tag = re.search(r"<Entry\s[^>]*>", text)
    return tag.group(0) if tag else ""


def fetch_headers(entries: list[str], template: str, cache: Path, size: int, workers: int) -> dict[str, dict]:
    """Entry elements of wwPDB validation files, reading only the first bytes of each file.

    Records are appended to a line-based cache with source and time. A missing file is recorded with an empty element.
    """
    path = cache / "entry_headers.jsonl"
    store = {r["entry_id"]: r for r in map(json.loads, path.read_text().splitlines())} if path.exists() else {}
    session = requests.Session()
    session.mount("https://", requests.adapters.HTTPAdapter(pool_maxsize=workers))

    def one(e):
        full = cache / "validation_xml" / f"{e}.xml.gz"
        url, status = template.format(mid=e[-3:-1], entry=e), "cached file"
        if full.exists():
            content = full.read_bytes()
        else:
            for n in (size, 8 * size):
                for attempt in range(4):
                    try:
                        r = session.get(url, headers={"User-Agent": HEADERS["User-Agent"], "Range": f"bytes=0-{n - 1}", "Accept-Encoding": "identity"}, timeout=60)
                        if r.status_code not in (200, 206, 404):
                            r.raise_for_status()
                        break
                    except requests.RequestException:
                        if attempt == 3:
                            raise
                        time.sleep(2 * (attempt + 1))
                status, content = str(r.status_code), b"" if r.status_code == 404 else r.content
                if not content or entry_tag(content):
                    break
        return {"entry_id": e, "source": url, "status": status, "retrieved": _now(), "tag": entry_tag(content)}

    todo = [e for e in dict.fromkeys(entries) if e not in store]
    with path.open("a") as handle, ThreadPoolExecutor(workers) as pool:
        for i in range(0, len(todo), 500):
            for r in pool.map(one, todo[i:i + 500]):
                store[r["entry_id"]] = r
                handle.write(json.dumps(r) + "\n")
            handle.flush()
            print(f"headers {min(i + 500, len(todo))}/{len(todo)}", flush=True)
    return {e: store[e] for e in entries}


def fetch_emdb_qscores(maps: dict[str, str], url: str, cache: Path, workers: int = 4) -> dict[str, dict]:
    """Average Q-score of an entry from the EMDB validation analysis of its map. Only the value is kept, with its source and time."""
    path = cache / "emdb_qscores.json"
    store = json.loads(path.read_text()) if path.exists() else {}

    def one(item):
        entry, emdb = item
        body = request("GET", url + emdb)
        value = None
        for analysis in (json.loads(body) if body else {}).values():
            q = (analysis or {}).get("qscore") or {}
            models = [m for m in q.values() if isinstance(m, dict) and str(m.get("name", "")).lower().startswith(entry)]
            if len(models) == 1:
                value = models[0].get("data", {}).get("averageqscore")
                if value is None and sum(isinstance(m, dict) for m in q.values()) == 1:
                    value = q.get("allmodels_average_qscore")
        return entry, {"source": url + emdb, "retrieved": _now(), "q_score": value}

    todo = [i for i in sorted(maps.items()) if i[0] not in store]
    with ThreadPoolExecutor(workers) as pool:
        store.update(pool.map(one, todo))
    path.write_text(json.dumps(store, indent=0))
    return {e: store[e] for e in maps}
