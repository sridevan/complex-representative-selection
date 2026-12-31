import pandas as pd
import pytest

from representative_selection import data


def build(assemblies, chain_edit=None):
    """assemblies: {assembly: (complex, string, current, [(accessions, coverage, role, chimeric), ...])}"""
    ad, cov, chains, maps = [], [], [], []
    for name, (cpx, string, current, members) in assemblies.items():
        e, n = name.split("_")
        ad.append({"PDB_COMPLEX_ID": cpx, "ASSEMBLIES": name, "ASSEMBLY_STRING": string, "ASSEMBLY_NAME": "x", "IS_REPRESENTATIVE": str(int(current))})
        cov.append({"entry_id": e, "assembly_id": n, "min_core_protein_coverage": ""})
        for i, (acc, c, role, chim) in enumerate(members):
            key = {"entry_id": e, "assembly_id": n, "assembly_struct_asym_id": "ABCDEFG"[i]}
            chains.append({**key, "entity_id": "1", "assembly_auth_asym_id": "A", "component_type": "mapped_protein" if role == "core" else "antibody",
                           "component_role": role, "is_chimeric": chim, "coverage": c})
            maps += [{**key, "accession": a} for a in acc]
    methods = pd.DataFrame({"entry_id": ["1aaa"], "method": ["x-ray diffraction"], "resolution": [2.0]})
    return data.build_population({"complexes": pd.DataFrame(ad), "coverage": pd.DataFrame(cov), "chains": pd.DataFrame(chains),
                                  "mappings": pd.DataFrame(maps), "methods": methods})


A, B = "P00720", "P02185"
GOOD = {"1aaa_1": ("X", f"{A}_1", True, [([A], "0.9", "core", "0")]), "2bbb_1": ("X", f"{A}_1", False, [([A], "0.5", "core", "0")])}


def reasons(p):
    return dict(zip(p["excluded"].assembly, p["excluded"].reason))


def test_eligible_complex_is_kept():
    p = build(GOOD)
    assert set(p["candidates"].assembly) == {"1aaa_1", "2bbb_1"} and p["excluded"].empty


@pytest.mark.parametrize("member", [([A, B], "0.4", "core", "0"), ([A], "0.4", "core", "1")])
def test_one_chimeric_candidate_excludes_the_whole_complex(member):
    p = build({**GOOD, "3ccc_1": ("X", f"{A}_1", False, [member])})
    assert p["candidates"].empty and set(reasons(p).values()) == {"chimeric_core_complex"}


def test_chimeric_bound_chain_does_not_exclude():
    p = build({**GOOD, "3ccc_1": ("X", f"{A}_1", False, [([A], "0.4", "core", "0"), ([A, B], "", "bound", "1")])})
    assert "3ccc_1" in set(p["candidates"].assembly)
    assert p["candidates"].set_index("assembly").has_bound.to_dict() == {"1aaa_1": False, "2bbb_1": False, "3ccc_1": True}


def test_unclear_mapping_and_mismatch_are_reported_separately():
    p = build({**GOOD, "3ccc_1": ("X", f"{A}_1", False, [([], "", "core", "0")]),
               "4ddd_1": ("X", f"{A}_1", False, [([A], "0.4", "core", "0")] * 2)})
    assert reasons(p) == {"3ccc_1": "ambiguous_core_mapping", "4ddd_1": "composition_mismatch"}


def test_missing_current_representative_is_reported():
    p = build({k: (v[0], v[1], False, v[3]) for k, v in GOOD.items()})
    assert set(reasons(p).values()) == {"current_representative_not_eligible"}


def test_sampling_is_reproducible_and_never_repeats_a_complex():
    pools = {"a": list("abcdef"), "b": list("defghijk")}
    one, two = (data.sample_benchmark(pools, {"a": 4, "b": 3}, 7) for _ in range(2))
    assert one.equals(two) and one.complex_id.is_unique
    with pytest.raises(ValueError):
        data.sample_benchmark(pools, {"a": 7}, 7)


def test_composition_sums_repeated_labels():
    assert data.composition(f"{A}_1,{A}_1,{B}_2") == {(A, 2), (B, 2)}
    assert not data.is_uniprot_string(f"{A}_1,DNA_1abc_2_1")
