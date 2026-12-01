"""Tests for Tier-1 surrogate promotion safeguards and Tier-2 fast-DFT options."""
import csv
from pathlib import Path
from ase import Atoms
from ase.io import write as ase_write

from redox.backends import dft
from redox.screening import surrogate
from redox.screening.pareto import raw_pareto_front
from redox.workflows import motifs


def test_select_for_dft_retains_family_anchors_even_under_bias():
    # Novel family ("poz") is predicted 0.50 V worse than "ptz" in UMA (beyond margin_V=0.30),
    # yet min_per_family=2 guarantees its top 2 candidates still reach DFT calibration.
    cands = [
        {"id": "ptz_top", "family": "ptz", "E": 0.90, "cap": 165.0},
        {"id": "ptz_mid", "family": "ptz", "E": 0.80, "cap": 160.0},
        {"id": "poz_best", "family": "poz", "E": 0.40, "cap": 160.0},
        {"id": "poz_second", "family": "poz", "E": 0.35, "cap": 155.0},
        {"id": "poz_worst", "family": "poz", "E": 0.10, "cap": 140.0},
    ]
    res = surrogate.select_for_dft(cands, pool="catholyte", margin_V=0.30, min_per_family=2)
    assert "ptz_top" in res["pareto_front"]
    assert "poz_best" in res["promoted"] and "family_anchor" in res["reasons"]["poz_best"]
    assert "poz_second" in res["promoted"] and "family_anchor" in res["reasons"]["poz_second"]
    assert "poz_worst" in res["pruned"]


def test_uma_loo_surrogate_retains_100pct_of_true_fronts_when_uma_present():
    if not (surrogate.UMA / "exp_dmpz_mb_ethyl" / "neu" / "result.json").is_file():
        return
    model = surrogate.fit_uma_surrogate()
    assert model["couples_used"] >= 150
    rows = list(csv.DictReader(surrogate.DEFAULT_SCORED_CSV.open()))
    rows2e = [r for r in rows if not r["id"].endswith("_control") and int(float(r["n"])) >= 2]
    loo = model["loo_mean_by_gid"]

    for pool in ("anolyte", "catholyte"):
        true_rows = [dict(id=r["id"], E=float(r["E_mean"]), cap=float(r["cap_active_mAh_g"]), family=r["family"])
                     for r in rows2e if r["pool"] == pool and r["id"] in loo]
        true_front_ids = {r["id"] for r in raw_pareto_front(true_rows, pool=pool)}
        pred_rows = [dict(id=r["id"], E=loo[r["id"]], cap=r["cap"], family=r["family"]) for r in true_rows]
        sel = surrogate.select_for_dft(pred_rows, pool=pool, margin_V=0.30, min_per_family=0)
        assert true_front_ids <= set(sel["promoted"])


def test_motifs_skip_cross_points_omits_reorg_nodes(tmp_path):
    cfg = Path("config/custom_candidates.py").resolve()
    group = {"id": "exp_dmpz_mb_ethyl", "states": [("neu", 0, 1, 0), ("ox1", 1, 2, 1), ("ox2", 2, 1, 2)],
             "frag": "[*:1]N1c2ccccc2N(CC)c2ccccc21"}
    nodes_default = motifs.build_graph(cfg, [group], tmp_path, "gpu", 2, 1, "legacy", skip_cross_points=False)
    nodes_fast = motifs.build_graph(cfg, [group], tmp_path, "gpu", 2, 1, "legacy", skip_cross_points=True)
    assert any(n.label == "cross_points" for n in nodes_default)
    assert not any(n.label == "cross_points" for n in nodes_fast)
    assert any(n.label == "sp" for n in nodes_fast)
    assert any(n.label == "coverage" for n in nodes_fast)


def test_dft_retry_seeds_stops_on_first_success_and_recovers_on_failure(monkeypatch, tmp_path):
    s0 = tmp_path / "seed0.xyz"
    s1 = tmp_path / "seed1.xyz"
    s2 = tmp_path / "seed2.xyz"
    for p in (s0, s1, s2):
        ase_write(str(p), Atoms("H2", positions=[[0, 0, 0], [0, 0, 0.74]]))

    monkeypatch.setattr(dft, "DFT", tmp_path / "dft")
    monkeypatch.setattr(dft, "conformer_seeds", lambda gid, st, n: [s0, s1, s2][:n])
    monkeypatch.setattr(dft, "_uma_mult", lambda gid, st, fb: fb)
    monkeypatch.setattr(dft, "_winner_gas", lambda path, q, m, r, a, b: (0.1, {"e_gas_eV": -30.0, "converged_gas": True}))

    # Case 1: seed 0 fails, seed 1 succeeds -> should stop after seed 1 (never run seed 2)
    calls = []
    def fake_dft_smd(path, q, mult, **kw):
        calls.append(Path(path).name)
        if len(calls) == 1:
            raise RuntimeError("seed 0 SCF failed")
        atoms = Atoms("H2", positions=[[0, 0, 0], [0, 0, 0.74]])
        if kw.get("opt_out"):
            ase_write(str(kw["opt_out"]), atoms)
        return dict(e_smd_eV=-31.0, e_smd_Ha=-1.14, converged_smd=True, optimized=True,
                    charge=q, mult=mult, sp_xc="wb97m-v", sp_basis="def2-tzvpd",
                    opt_xc="r2scan", opt_basis="def2-svp", opt_disp="d4", solvent="acetonitrile",
                    _atoms=atoms)

    monkeypatch.setattr(dft, "dft_smd", fake_dft_smd)
    rows = [dict(id="mol1", state="neu", charge="0", mult_hint="1", n_e="0")]
    fails = dft.run_batch(rows, force=True, do_opt=True, do_freq=False, backend="cpu",
                          nconf=1, preopt="none", retry_seeds=True)
    assert fails == 0
    assert len(calls) == 2  # seed 0 failed, seed 1 succeeded -> stopped before seed 2
