"""Aqueous published-system inputs and fixed-solvent evaluation checks."""
import importlib.util
import json
from pathlib import Path

from rdkit import Chem

ROOT = Path(__file__).resolve().parents[1]


def test_published_charge_ladders_and_electron_counts():
    systems = json.loads((ROOT / "config/published_water.json").read_text())["systems"]
    assert len({s["id"] for s in systems}) == len(systems)
    for system in systems:
        mol = Chem.AddHs(Chem.MolFromSmiles(system["seed_smiles"]))
        assert Chem.GetFormalCharge(mol) == system["charges"][0]
        nuclear_charge = sum(a.GetAtomicNum() for a in mol.GetAtoms())
        assert len(system["charges"]) == len(system["multiplicities"])
        assert all(a-b == 1 for a,b in zip(system["charges"], system["charges"][1:]))
        for charge, mult in zip(system["charges"], system["multiplicities"]):
            assert (nuclear_charge-charge) % 2 == (mult-1) % 2
        targets = system["E_steps_exp_V_vs_SHE"]
        if targets:
            assert abs(sum(targets)/len(targets)-system["E_exp_V_vs_SHE"]) < 1e-10


def test_water_config_keeps_static_and_optical_response_distinct():
    solvent = json.loads((ROOT / "config/electrolyte_water.json").read_text())["solvent"]
    assert solvent["name"] == "water"
    assert 78 < solvent["eps_r"] < 79
    assert abs(solvent["eps_optical"]-solvent["refractive_index"]**2) < 1e-10


def test_cache_does_not_accept_wrong_solvent_or_spin(tmp_path):
    spec = importlib.util.spec_from_file_location("published_aqueous", ROOT / "scripts/next_steps/run_published_aqueous.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module.CALCS = tmp_path
    slot = tmp_path / "example"
    slot.mkdir()
    record = dict(ok=True, solvent="acetonitrile", charge=4, mult=1, n_imag=0)
    (slot / "result.json").write_text(json.dumps(record))
    import pytest
    with pytest.raises(ValueError):
        module.read_record("example", 4, 1)
    record["solvent"] = "water"
    record["mult"] = 3
    (slot / "result.json").write_text(json.dumps(record))
    with pytest.raises(ValueError):
        module.read_record("example", 4, 1)


def test_empty_cache_reports_pending_without_launching_qm(tmp_path):
    spec = importlib.util.spec_from_file_location("published_empty", ROOT / "scripts/next_steps/run_published_aqueous.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module.CALCS = tmp_path
    report = module.analyze()
    assert report["completed_systems"] == 0
    assert len(report["missing"]) == report["target_systems"]
    assert report["overall_statistics"]["MAE_V"] is None
