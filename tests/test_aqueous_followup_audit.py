"""Checks against false validation and mismatched aqueous comparisons."""
import importlib.util
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "aqueous_audit", ROOT / "scripts/validation/audit_aqueous_followup.py"
)
audit_module = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(audit_module)
INPUTS = ROOT / "data/curated/aqueous_followup"


def test_different_ph_or_mechanism_cannot_dominate():
    rows = [
        dict(pH=7, mechanism="PCET", E_V=0.0, capacity_mAh_g=100),
        dict(pH=14, mechanism="PCET", E_V=-0.7, capacity_mAh_g=150),
        dict(pH=7, mechanism="pure_ET", E_V=-0.8, capacity_mAh_g=200),
        dict(pH=14, mechanism="PCET", E_V=-0.6, capacity_mAh_g=140),
    ]
    assert [r["pareto_within_conditions"] for r in audit_module.pareto_within_conditions(rows)] == [True, True, True, False]


def test_replay_preserves_reference_and_step_limits():
    report = audit_module.audit(INPUTS)
    assert len(report["grafting"]) == 16
    assert all(not r["record_issues"] for r in report["grafting"] + report["candidates"])
    refs = [r for r in report["grafting"] if r["id"] in ("graft_aq_lawsone", "graft_aq_mv")]
    assert all(r["ddG_kJ_mol"] == 0 for r in refs)
    assert all(not r["material_validated"] for r in report["candidates"])
    viologen = next(r for r in report["candidates"] if r["id"] == "graft_aq_mv")
    assert len(viologen["E_steps_V"]) == 2
    assert not viologen["all_reported_steps_within_water_window"]
    assert viologen["literature"]["evidence_extent"] == "aqueous_first_step_flow_cell_control"


def test_corrupt_energy_and_nonconverged_record_are_reported():
    record = json.loads((INPUTS / "grafting_snapshot.json").read_text())["water"]["reagents"]["site"]
    record["G_eV"] += 1.0
    record["opt_converged"] = False
    issues = audit_module.check_record(record)
    assert "free_energy_components_inconsistent" in issues
    assert "opt_converged" in issues


def test_full_reaction_balance_is_checked(tmp_path):
    for p in INPUTS.iterdir():
        if p.is_file():
            (tmp_path / p.name).write_bytes(p.read_bytes())
    p = tmp_path / "grafting_snapshot.json"
    data = json.loads(p.read_text())
    data["water"]["candidates"]["graft_aq_lawsone"]["product"]["smiles"] = "C"
    p.write_text(json.dumps(data))
    report = audit_module.audit(tmp_path)
    row = next(r for r in report["grafting"] if r["id"] == "graft_aq_lawsone" and r["solvent"] == "water")
    assert "unbalanced_reaction" in row["record_issues"]
