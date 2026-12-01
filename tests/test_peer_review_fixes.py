"""Regression tests for scientific/correctness fixes from the computational electrochemistry audit."""
from __future__ import annotations

import csv
import inspect
import json
from pathlib import Path

import pytest

from redox.backends import dft
from redox.properties import lambda_outer, reorg
from redox.quality import spins
from redox.screening import surrogate


def test_reorg_cross_spin_gate_uses_spin_contamination_not_raw_s2(monkeypatch, tmp_path):
    """A clean triplet (<S^2>=2.0, spin_contam=0.0) must pass; a contaminated doublet (0.92) must flag."""
    monkeypatch.setattr(reorg, "DFT", tmp_path)
    monkeypatch.setattr(reorg, "_state_conformers", lambda gid, state: ([dict(
        key="min", geom=tmp_path / state,
        e_smd_eV=-10.0 if state == "O" else -12.0,
        e_gas_eV=-9.0 if state == "O" else -11.0)], False))
    monkeypatch.setattr(reorg, "_res", lambda *a: {})
    monkeypatch.setattr(reorg, "_heavy_rmsd", lambda *a: None)
    monkeypatch.setattr(reorg, "_sym_heavy_rmsd", lambda *a, **kw: None)

    # Case 1: clean triplet (m=3, <S^2>=2.01, spin_contam=0.01) + clean doublet (m=2, <S^2>=0.76)
    monkeypatch.setattr(reorg, "_read_cross", lambda gid, state, *a: dict(
        e_smd_eV=-9.8 if state == "O" else -11.7,
        e_gas_eV=-8.9 if state == "O" else -10.8,
        smd_s_squared=2.01 if state == "O" else 0.76,
        smd_spin_contam=0.01 if state == "O" else 0.01,
        anion_unbound=False,
    ))
    clean = reorg.lambda_for_couple("mol", ("O", 2, 3), ("R", 1, 2))
    assert "cross_spin_contaminated" not in clean["flag"]

    # Case 2: contaminated doublet (m=2, <S^2>=0.92, spin_contam=0.17 > 0.10)
    monkeypatch.setattr(reorg, "_read_cross", lambda gid, state, *a: dict(
        e_smd_eV=-9.8 if state == "O" else -11.7,
        e_gas_eV=-8.9 if state == "O" else -10.8,
        smd_s_squared=0.0 if state == "O" else 0.92,
        smd_spin_contam=0.0 if state == "O" else 0.17,
        anion_unbound=False,
    ))
    bad = reorg.lambda_for_couple("mol", ("O", 0, 1), ("R", -1, 2))
    assert "cross_spin_contaminated" in bad["flag"]


def test_sasa_radius_uses_configured_mecn_probe_radius():
    sc = lambda_outer.solvent_constants()
    assert sc["probe_radius_A"] == pytest.approx(2.2)
    r_default = lambda_outer.sasa_radius_A("c1ccccc1")
    r_explicit_22 = lambda_outer.sasa_radius_A("c1ccccc1", probe_radius_A=2.2)
    r_explicit_13 = lambda_outer.sasa_radius_A("c1ccccc1", probe_radius_A=1.3)
    assert r_default == pytest.approx(r_explicit_22, rel=1e-6)
    assert r_default > r_explicit_13


def test_conformer_seeds_includes_uma_relaxed_seed_first_when_n_gt_1(monkeypatch, tmp_path):
    uma_dir = tmp_path / "uma" / "mol1" / "neu"
    lib_dir = tmp_path / "lib" / "mol1" / "conformers"
    uma_dir.mkdir(parents=True)
    lib_dir.mkdir(parents=True)
    uma_xyz = uma_dir / "relaxed.xyz"
    uma_xyz.write_text("1\n\nH 0 0 0\n")
    for i in range(4):
        (lib_dir / f"conf_{i:02d}.xyz").write_text("1\n\nH 0 0 0\n")

    monkeypatch.setattr(dft, "UMA", tmp_path / "uma")
    monkeypatch.setattr(dft, "LIBRARY", tmp_path / "lib")

    seeds3 = dft.conformer_seeds("mol1", "neu", 3)
    assert len(seeds3) == 3
    assert seeds3[0] == uma_xyz
    assert seeds3[1].name == "conf_00.xyz"
    assert seeds3[2].name == "conf_01.xyz"


def test_spins_promotion_uses_existing_reorg_cross_energy():
    src = inspect.getsource(spins.check)
    assert "_cross_energy_gas" not in src
    assert "_cross_energy" in src


def test_surrogate_reports_within_pool_models_and_prospective_metrics(tmp_path):
    # Build synthetic UMA + scored CSV with two clusters (viologen anolyte vs catholyte)
    uma_root = tmp_path / "uma"
    rows = []
    # 4 viologens (anolyte, charges 2/1/0) around -0.8 V
    for i in range(4):
        gid = f"vio_{i}"
        e0, e1, e2 = -10.0, -5.0 + 0.1 * i, 1.0 + 0.2 * i
        for st, q, e in (("ox2", 2, e2), ("ox1", 1, e1), ("neu", 0, e0)):
            d = uma_root / gid / st
            d.mkdir(parents=True)
            (d / "result.json").write_text(json.dumps({"charge": q, "energy_eV": e}))
        rows.append(dict(id=gid, pool="anolyte", family="viologen", n="2",
                         E_mean=f"{-0.8 + 0.05 * i:.3f}",
                         E_couples=f"{-0.6 + 0.05 * i:.3f};{-1.0 + 0.05 * i:.3f}",
                         cap_active_mAh_g="160.0"))
    # 4 catholytes (charges 0/1/2) around +0.6 V
    for i in range(4):
        gid = f"cat_{i}"
        e0, e1, e2 = -10.0, -3.5 + 0.1 * i, 4.0 + 0.2 * i
        for st, q, e in (("neu", 0, e0), ("ox1", 1, e1), ("ox2", 2, e2)):
            d = uma_root / gid / st
            d.mkdir(parents=True)
            (d / "result.json").write_text(json.dumps({"charge": q, "energy_eV": e}))
        rows.append(dict(id=gid, pool="catholyte", family="phenazine", n="2",
                         E_mean=f"{0.4 + 0.1 * i:.3f}",
                         E_couples=f"{0.0 + 0.1 * i:.3f};{0.8 + 0.1 * i:.3f}",
                         cap_active_mAh_g="155.0"))

    csv_path = tmp_path / "scored.csv"
    with csv_path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    model = surrogate.fit_uma_surrogate(csv_path, uma_root=uma_root)
    assert "within_pool_models" in model
    assert "catholyte:1/0" in model["within_pool_models"]
    assert "anolyte:1/0" in model["within_pool_models"]
    assert model["within_pool_models"]["catholyte:1/0"]["n"] == 4
    assert model["within_pool_models"]["anolyte:1/0"]["n"] == 4

    # Prospective evaluation on a synthetic Tier-2 CSV
    t2_csv = tmp_path / "tier2.csv"
    with t2_csv.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["id", "pool", "family", "E1_V", "E2_V"])
        w.writeheader()
        w.writerow(dict(id="cat_0", pool="catholyte", family="phenazine", E1_V="0.05", E2_V="0.85"))
        w.writerow(dict(id="cat_1", pool="catholyte", family="phenazine", E1_V="0.15", E2_V="0.95"))
    prosp = surrogate.evaluate_prospective_accuracy(t2_csv, model, uma_root=uma_root)
    assert prosp["n"] == 2
    assert "phenazine" in prosp["by_family"]
    assert prosp["mae_V"] is not None
