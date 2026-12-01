"""Unit tests for the unified multi-tier funnel ledger and orchestration."""
import csv
import json
from pathlib import Path

from redox.workflows import funnel


def test_funnel_init_reconciles_tiers_and_fronts(tmp_path):
    # Create a tiny synthetic scored CSV + prepared batch
    scored = tmp_path / "scored.csv"
    with scored.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["id", "name", "family", "pool", "n", "E_mean", "E_couples", "cap_active_mAh_g"])
        w.writeheader()
        w.writerow(dict(id="an1", name="An1", family="imide (n-type)", pool="anolyte", n="2",
                        E_mean="-1.50", E_couples="-1.30;-1.70", cap_active_mAh_g="160.0"))
        w.writerow(dict(id="cat1", name="Cat1", family="phenazine (p-type)", pool="catholyte", n="2",
                        E_mean="0.50", E_couples="0.10;0.90", cap_active_mAh_g="165.0"))

    pdir = tmp_path / "batch1"
    pdir.mkdir()
    with (pdir / "designs.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["id", "name", "family", "design_axis", "cap_active_mAh_g", "mw_repeat_unit", "states"])
        w.writeheader()
        w.writerow(dict(id="new_poz", name="New POZ", family="phenoxazine (p-type)", design_axis="poz",
                        cap_active_mAh_g="175.0", mw_repeat_unit="306.0",
                        states=json.dumps([["neu", 0, 1, 0], ["ox1", 1, 2, 1], ["ox2", 2, 1, 2]])))

    lib = tmp_path / "library"
    for st in ("neu", "ox1", "ox2"):
        (lib / "new_poz").mkdir(parents=True, exist_ok=True)
        (lib / "new_poz" / f"{st}.xyz").write_text("1\n\nH 0 0 0\n")

    camp = tmp_path / "campaign"
    ledger = funnel.init_ledger(camp, scored_csv=scored, proposal_dirs=[pdir],
                                lib_root=lib, uma_root=tmp_path / "uma", dft_root=tmp_path / "dft")
    summary = funnel.summarize_ledger(ledger)
    assert summary["total"] == 3
    assert summary["by_tier"]["tier2_dft_done"] == 2
    assert summary["by_tier"]["tier0_built"] == 1
    assert summary["dft_pareto_anolyte"] == ["an1"]
    assert summary["dft_pareto_catholyte"] == ["cat1"]

    # Dry-run tier1 plan generates a gpu_reserve command for new_poz without executing
    plan = funnel.run_tier1_uma(camp, [0, 1], execute=False)
    assert plan["executed"] is False
    assert plan["pending"] == 1
    assert "gpu_reserve run 0" in plan["commands"][0]
    assert "new_poz" in plan["commands"][0]
