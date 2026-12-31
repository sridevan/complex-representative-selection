"""Compare regenerated tables in results/ with the committed ones. Text must be equal; numbers may differ by floating-point rounding.

The Phase 1 case lists are left out: among candidates with equal coverage, the extra examples they show depend on the platform's sort order.
"""
import io
import subprocess
import sys

import pandas as pd

from representative_selection.data import ROOT

SKIPPED = {"results/case_studies_blinded.csv", "results/case_studies_key.csv"}


def git(*args: str) -> bytes:
    return subprocess.run(["git", *args], cwd=ROOT, check=True, capture_output=True).stdout


def difference(old: bytes, new: bytes, suffix: str) -> str:
    """Empty if the tables agree."""
    read = pd.read_parquet if suffix == "parquet" else pd.read_csv
    try:
        pd.testing.assert_frame_equal(read(io.BytesIO(old)), read(io.BytesIO(new)), check_exact=False, rtol=1e-9, atol=1e-9)
    except AssertionError as error:
        return " ".join(str(error).split())[:300]
    return ""


def main() -> int:
    names = [n for n in git("ls-files", "results").decode().split() if n.endswith((".csv", ".parquet")) and n not in SKIPPED]
    found = {n: difference(git("show", f"HEAD:{n}"), (ROOT / n).read_bytes(), n.rsplit(".", 1)[1]) for n in names}
    bad = {n: d for n, d in found.items() if d}
    for name, text in bad.items():
        print(f"{name}: {text}")
    print(f"{len(names) - len(bad)} of {len(names)} tables agree; not compared: {', '.join(sorted(SKIPPED))}")
    return int(bool(bad))


if __name__ == "__main__":
    sys.exit(main())
