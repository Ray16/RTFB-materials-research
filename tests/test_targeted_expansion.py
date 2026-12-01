"""Unit tests for systematic gap-driven targeted candidate expansion."""
import json
from pathlib import Path

from rdkit import Chem

from redox.screening import targeted_expansion as te
from redox.structures.contracts import validate_group


def test_analyze_pool_gaps_identifies_catholyte_and_family_gaps():
    report = te.analyze_pool_gaps()
    assert report["pool_counts"]["anolyte"] == 83
    assert report["pool_counts"]["catholyte"] == 7
    gap_ids = {g["gap_id"] for g in report["identified_gaps"]}
    assert {"catholyte_sparsity", "phenothiazine_ring_series", "phenoxazine_heteroatom_swap",
            "dmpz_ring_ewg_and_additivity"} <= gap_ids
    assert len(report["anolyte_front"]) == 7
    assert len(report["catholyte_front"]) == 3


def test_targeted_catholyte_designs_are_valid_exact_graphs_with_high_capacity():
    designs = te.targeted_catholyte_designs()
    assert len(designs) == 6
    seen = set()
    for g in designs:
        mol = validate_group(te.SCAFFOLD, g)
        ik = Chem.MolToInchiKey(mol)
        assert ik not in seen
        seen.add(ik)
        mw_ru, cap = te.repeat_unit_capacity_mAh_g(mol, 2)
        assert cap >= 145.0, f"{g['id']} capacity unexpectedly low: {cap}"
        assert mw_ru > 250.0


def test_prepare_and_register_append_only_roundtrip(tmp_path):
    out = tmp_path / "batch"
    summary = te.prepare(out, min_cap_mAh_g=145.0)
    assert summary["quantum_jobs_submitted"] == 0
    assert (out / "gap_analysis.json").is_file()
    assert (out / "proposals.json").is_file()
    assert (out / "designs.csv").is_file()
    assert (out / "preparation.json").is_file()

    # Register into an isolated temporary config copy
    cfg = tmp_path / "custom_test.py"
    cfg.write_text("SCAFFOLD = 'Cc1ccc(C[*:1])cc1'\nGROUPS = []\n")
    receipt = te.register(out, config=cfg)
    assert set(receipt["registered"]) == set(summary["ids"])
    assert receipt["already_present"] == []

    # Second registration is idempotent (append-only, no duplicates)
    receipt2 = te.register(out, config=cfg)
    assert receipt2["registered"] == []
    assert set(receipt2["already_present"]) == set(summary["ids"])
