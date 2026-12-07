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


def test_reported_extended_viologen_steps():
    systems = {
        row["id"]: row for row in json.loads((ROOT / "config/published_water.json").read_text())["systems"]
    }
    assert systems["pub_npr2ttz"]["E_steps_exp_V_vs_SHE"] == [-0.38, -0.50]
    assert systems["pub_npr2pv"]["E_steps_exp_V_vs_SHE"] is None


def test_graft_connectivity_check_rejects_positional_isomer():
    spec = importlib.util.spec_from_file_location(
        "merrifield_replay", ROOT / "scripts/validation/replay_merrifield_aqueous.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    oxidized = {"smiles": "O=C1c2ccc(O)cc2C(=O)c2cc(OCc3ccc(C)cc3)ccc12"}
    wrong_isomer = {"smiles": "Oc1ccc2c(O)c3cc(OCc4ccc(C)cc4)ccc3c(O)c2c1"}
    matching_reduced = {"smiles": "Cc1ccc(COc2ccc3c(O)c4ccc(O)cc4c(O)c3c2)cc1"}
    assert not module.same_heavy_graph(oxidized, wrong_isomer)
    assert module.same_heavy_graph(oxidized, matching_reduced)


def test_water_config_keeps_static_and_optical_response_distinct():
    solvent = json.loads((ROOT / "config/electrolyte_water.json").read_text())["solvent"]
    assert solvent["name"] == "water"
    assert 78 < solvent["eps_r"] < 79
    assert abs(solvent["eps_optical"]-solvent["refractive_index"]**2) < 1e-10


def test_cache_does_not_accept_wrong_solvent_or_spin(tmp_path):
    spec = importlib.util.spec_from_file_location("published_aqueous", ROOT / "scripts/validation/evaluate_published_aqueous.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    slot = tmp_path / "example"
    slot.mkdir()
    record = dict(ok=True, solvent="acetonitrile", charge=4, mult=1, n_imag=0)
    (slot / "result.json").write_text(json.dumps(record))
    import pytest
    with pytest.raises(ValueError):
        module.read_record(tmp_path, "example", 4, 1)
    record["solvent"] = "water"
    record["mult"] = 3
    (slot / "result.json").write_text(json.dumps(record))
    with pytest.raises(ValueError):
        module.read_record(tmp_path, "example", 4, 1)


def test_published_cache_binds_seed_and_preserves_flagged_thermal_receipt(tmp_path):
    import pytest
    spec = importlib.util.spec_from_file_location(
        "published_cache", ROOT / "scripts/validation/evaluate_published_aqueous.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    slot = tmp_path / "state"
    slot.mkdir()
    record = dict(ok=True, solvent="water", charge=1, mult=2, n_imag=1, G_eV=-30.0, smiles="C[NH3+]")
    (slot / "result.json").write_text(json.dumps(record))
    with pytest.raises(ValueError, match="seed identity"):
        module.read_record(tmp_path, "state", 1, 2, seed_smiles="CC[NH3+]", require_minimum=False)
    with pytest.raises(ValueError, match="mode check"):
        module.read_record(tmp_path, "state", 1, 2, seed_smiles=record["smiles"])
    assert module.read_record(tmp_path, "state", 1, 2, seed_smiles=record["smiles"], require_minimum=False) == record


def test_empty_cache_reports_pending_without_launching_qm(tmp_path):
    spec = importlib.util.spec_from_file_location("published_empty", ROOT / "scripts/validation/evaluate_published_aqueous.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    report = module.analyze(tmp_path)
    assert report["completed_systems"] == 0
    assert len(report["missing"]) == report["target_systems"]
    assert report["overall_statistics"]["MAE_V"] is None


def test_relative_diagnostic_cancels_offset_without_changing_baseline():
    import copy
    import pytest
    spec = importlib.util.spec_from_file_location("published_diagnostic", ROOT / "scripts/validation/evaluate_published_aqueous.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    def record(g, thermal=0):
        return dict(G_eV=g, e_elec_eV=g-thermal, g_thermal_eV=thermal)
    def row(cid, quantity, predicted, measured):
        return dict(id=cid,name=cid,mechanism="pure_ET",quantity=quantity,
                    E_calc_V=predicted,E_exp_V=measured,error_V=predicted-measured,thermal_qc_pass=True)
    report = dict(comparisons=[row("aq_mv","E1",-.65,-.446),
                               row("pub_a","two_electron_mean",-.8,-.5),
                               row("pub_b","two_electron_mean",-1.,-.7)],
                  systems={"aq_mv":dict(records=[record(0),record(-3.63,.05)]),
                           "pub_a":dict(records=[record(0),record(-3.5),record(-6.96,.04)]),
                           "pub_b":dict(records=[record(0),record(-3.3),record(-6.56,.04)])})
    original = copy.deepcopy(report)
    result = module.reference_diagnostics(report)
    assert report == original
    assert result["fitted_parameters"] == 0
    assert result["summary"]["baseline_absolute_MAE_V"] == pytest.approx(.3)
    assert result["summary"]["alternative_4_44_absolute_MAE_V"] == pytest.approx(.46)
    assert result["summary"]["pairwise_MAE_V"] == pytest.approx(0)
    assert result["summary"]["methyl_viologen_relative_MAE_V"] == pytest.approx(.096)
    a = next(r for r in result["rows"] if r["id"]=="pub_a")
    assert a["electronic_only_potential_V"] == pytest.approx(-.78)
    assert a["thermal_contribution_V"] == pytest.approx(-.02)


def test_reference_diagnostic_reports_missing_reference():
    spec = importlib.util.spec_from_file_location("published_no_reference", ROOT / "scripts/validation/evaluate_published_aqueous.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    assert module.reference_diagnostics(dict(comparisons=[]))["status"].startswith("missing")
