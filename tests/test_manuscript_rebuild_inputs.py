"""Regression tests for committed manuscript rebuild inputs, Figure 8, SI S13, and aqueous guide."""
from __future__ import annotations

import csv
import importlib.util
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _load_module(name: str, rel_path: str):
    spec = importlib.util.spec_from_file_location(name, ROOT / rel_path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_campaign_ledger_is_portable_and_complete():
    ledger_path = ROOT / "data/manuscript/campaign_20261126_ledger.json"
    raw = ledger_path.read_text()
    assert "/nfs/" not in raw
    assert "/homes/" not in raw
    ledger = json.loads(raw)
    scored_csv = Path(ledger["scored_csv"])
    assert not scored_csv.is_absolute()
    assert (ROOT / scored_csv).is_file()
    assert len(ledger["candidates"]) == 223


def test_uma_surrogate_couples_reproduce_loo_fits_without_raw_calcs():
    couples_csv = ROOT / "data/manuscript/uma_surrogate_training_couples.csv"
    with couples_csv.open(newline="") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 178
    mod = _load_module("plot_campaign_expansion", "scripts/plotting/manuscript/plot_campaign_expansion.py")
    couples = mod._load_training_couples(
        ROOT / "data/manuscript/full_pool_scored_legacyG_MeCN_TBAPF6.csv",
        couples_csv,
    )
    model = mod._fit_from_couples(couples)
    assert set(model["pair_models"]) == {"2/1", "1/0", "0/-1", "-1/-2"}
    assert model["within_pool_models"]["catholyte:1/0"]["n"] == 6
    assert model["within_pool_models"]["catholyte:2/1"]["n"] == 6


def test_si_s13_aqueous_followup_excludes_mismatched_dhaq():
    build_si = _load_module("build_si", "scripts/manuscript/build_si.py")
    section = build_si.s_aqueous_followup()
    assert "## S13." in section
    assert "10 of 10" in section
    assert "Excluded (heavy-atom connectivity mismatch across saved states)" in section
    assert "0.166 V" in section


def test_standalone_aqueous_html_guide_embeds_all_eight_pngs():
    html_path = ROOT / "docs/aqueous_validation_figures.html"
    text = html_path.read_text()
    assert text.count("data:image/png;base64,") == 8
    png_dir = ROOT / "docs/figures/merrifield_aqueous"
    assert len(list(png_dir.glob("*.png"))) == 8
