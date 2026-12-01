"""Unit tests for methodological improvements:
1. Opt-in exact analytical spin-degeneracy helpers for the xTB thermal tier.
2. Pareto-front targeting for solution-phase SMD 4-point lambda_i cross points.
"""
from __future__ import annotations

import csv
import math
from pathlib import Path

import pytest

from redox.properties import reorg
from redox.screening.pareto import raw_pareto_front
from redox.thermochemistry.xtb_diagnostic import (
    spin_degeneracy_eV,
    wave_spacing_spin_shift_eV,
    xtb_thermal_with_spin_eV,
)

ROOT = Path(__file__).resolve().parents[1]
SCORED_CSV = ROOT / "data" / "manuscript" / "full_pool_scored_legacyG_MeCN_TBAPF6.csv"


KB_EV_K = 8.617333262145e-5


# --------------------------------------------------------- xTB spin-degeneracy helpers
def test_spin_degeneracy_values_at_298_15K():
    assert spin_degeneracy_eV(1) == 0.0
    doublet_meV = spin_degeneracy_eV(2) * 1000.0
    triplet_meV = spin_degeneracy_eV(3) * 1000.0
    assert doublet_meV == pytest.approx(-KB_EV_K * 298.15 * math.log(2) * 1000.0, abs=1e-9)
    assert triplet_meV == pytest.approx(-KB_EV_K * 298.15 * math.log(3) * 1000.0, abs=1e-9)
    assert doublet_meV == pytest.approx(-17.8, abs=0.05)
    assert triplet_meV == pytest.approx(-28.2, abs=0.05)


def test_xtb_thermal_with_spin_adds_exact_term_without_mutating():
    legacy = {"g_thermal_eV": 2.345, "mult": 2}
    corrected = xtb_thermal_with_spin_eV(legacy["g_thermal_eV"], legacy["mult"])
    assert legacy == {"g_thermal_eV": 2.345, "mult": 2}
    assert corrected == pytest.approx(2.345 + spin_degeneracy_eV(2), abs=1e-12)
    assert xtb_thermal_with_spin_eV(2.345, 1) == pytest.approx(2.345, abs=1e-12)
    assert xtb_thermal_with_spin_eV(2.345, 3) == pytest.approx(
        2.345 - KB_EV_K * 298.15 * math.log(3), abs=1e-12
    )


def test_wave_spacing_spin_shift_exact_singlet_doublet_singlet():
    # Singlet -> doublet -> singlet at 298.15 K: +2 k_B T ln(2) = +35.62 mV (~36 mV)
    shift_eV = wave_spacing_spin_shift_eV(1, 2, 1)
    assert shift_eV == pytest.approx(2.0 * 8.617333262145e-5 * 298.15 * math.log(2), abs=1e-12)
    assert round(shift_eV * 1000.0) == 36
    assert wave_spacing_spin_shift_eV(1, 1, 1) == 0.0
    assert wave_spacing_spin_shift_eV(2, 2, 2) == 0.0
    # Singlet -> doublet -> triplet: -2*G_spin(2) + G_spin(3)
    assert wave_spacing_spin_shift_eV(1, 2, 3) == pytest.approx(
        spin_degeneracy_eV(1) - 2.0 * spin_degeneracy_eV(2) + spin_degeneracy_eV(3),
        abs=1e-12,
    )


@pytest.mark.parametrize("bad_mult", [0, -1, -3, 1.5, "2", True, False, None])
def test_spin_helpers_reject_invalid_multiplicity(bad_mult):
    with pytest.raises(ValueError):
        spin_degeneracy_eV(bad_mult)
    with pytest.raises(ValueError):
        xtb_thermal_with_spin_eV(1.0, bad_mult)
    with pytest.raises(ValueError):
        wave_spacing_spin_shift_eV(1, bad_mult, 1)


@pytest.mark.parametrize("bad_temp", [0.0, -298.15, float("nan"), float("inf"), float("-inf"), True])
def test_spin_helpers_reject_invalid_temperature(bad_temp):
    with pytest.raises(ValueError):
        spin_degeneracy_eV(2, temperature_K=bad_temp)
    with pytest.raises(ValueError):
        xtb_thermal_with_spin_eV(1.0, 2, temperature_K=bad_temp)
    with pytest.raises(ValueError):
        wave_spacing_spin_shift_eV(1, 2, 1, temperature_K=bad_temp)


@pytest.mark.parametrize("bad_g", [float("nan"), float("inf"), float("-inf"), True, False, "1.0", None])
def test_xtb_thermal_with_spin_rejects_invalid_energy(bad_g):
    with pytest.raises(ValueError):
        xtb_thermal_with_spin_eV(bad_g, 2)


# --------------------------------------------------------- Pareto-front targeting for lambda_i
def test_pareto_candidate_ids_on_manuscript_scored_csv():
    fronts = reorg.pareto_candidate_ids(SCORED_CSV)
    assert set(fronts.keys()) == {"anolyte", "catholyte"}

    # Exact non-dominated leads per pool (controls excluded by default, no weighted sum).
    expected_anolyte = [
        "d3_05stji",
        "d3_80txmo",
        "exp_aq_1oxy",
        "exp_aq_2oxy_6methoxy",
        "exp_bq_oxy_methoxy",
        "exp_bq_oxy_trimethyl",
        "search_pmdi_87840c94153a",
    ]
    expected_catholyte = [
        "exp_ptz_37dimethoxy",
        "hyp_dmpz_mb_methoxyethyl",
        "exp_dmpz_mb_methyl",
    ]
    assert fronts["anolyte"] == expected_anolyte
    assert fronts["catholyte"] == expected_catholyte
    assert set(fronts["anolyte"]).isdisjoint(set(fronts["catholyte"]))

    # Mono-imide 1e controls are excluded by default.
    assert "exp_phthalimide_control" not in fronts["anolyte"]
    assert "exp_naphthalimide_control" not in fronts["anolyte"]

    # Matches direct delegation to raw_pareto_front per pool.
    with SCORED_CSV.open(newline="") as f:
        rows = [
            r for r in csv.DictReader(f)
            if not (r["id"].endswith("_control") or r["n"].strip() == "1")
        ]
    for pool in ("anolyte", "catholyte"):
        direct = [
            r["id"]
            for r in raw_pareto_front(
                [r for r in rows if r["pool"] == pool],
                pool=pool,
                e_key="E_mean",
                cap_key="cap_active_mAh_g",
            )
        ]
        assert fronts[pool] == direct


def test_pareto_candidate_ids_include_controls_opt_in():
    fronts = reorg.pareto_candidate_ids(SCORED_CSV, exclude_controls=False)
    assert "exp_phthalimide_control" in fronts["anolyte"]


def test_reorg_cli_parser_supports_pareto_from_and_existing_flags():
    parser = reorg.build_parser()
    args = parser.parse_args(
        ["--pareto-from", str(SCORED_CSV), "--backend", "cpu", "--shard", "2:1"]
    )
    assert args.pareto_from == str(SCORED_CSV)
    assert args.backend == "cpu"
    assert args.shard == "2:1"
    assert args.only is None
    assert args.all_cross is False
    assert args.audit is False
    assert args.aggregate is False

    # Existing flags remain intact.
    legacy = parser.parse_args(["--only", "pmdi", "--backend", "gpu"])
    assert legacy.only == "pmdi"
    assert legacy.pareto_from is None


def test_reorg_main_pareto_from_targets_only_front_ids(monkeypatch):
    computed = []
    monkeypatch.setattr(reorg, "stale_cross_points", lambda gid: [(Path("dummy"), "missing")])
    monkeypatch.setattr(reorg, "compute_group", lambda gid, backend="gpu": computed.append((gid, backend)))

    reorg.main(["--pareto-from", str(SCORED_CSV), "--backend", "cpu"])
    fronts = reorg.pareto_candidate_ids(SCORED_CSV)
    expected = fronts["anolyte"] + fronts["catholyte"]
    assert computed == [(gid, "cpu") for gid in expected]
    assert len(computed) == 10


def test_reorg_main_audit_with_pareto_from_scopes_audit(monkeypatch, capsys):
    audited = []

    def fake_stale(gid):
        audited.append(gid)
        return []

    monkeypatch.setattr(reorg, "stale_cross_points", fake_stale)
    reorg.main(["--audit", "--pareto-from", str(SCORED_CSV)])
    fronts = reorg.pareto_candidate_ids(SCORED_CSV)
    assert audited == fronts["anolyte"] + fronts["catholyte"]
    assert "TOTAL stale cross points: 0" in capsys.readouterr().out
