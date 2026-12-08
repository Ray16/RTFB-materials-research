#!/usr/bin/env python
"""Manuscript Figure 8 - multi-tier acquisition surrogate parity and expanded catholyte space.

Generates the two committed manuscript panels directly from committed inputs:
  - manuscript/figures/fig8a_surrogate_parity.png
  - manuscript/figures/fig8b_expanded_catholyte_space.png

Inputs (committed in data/manuscript/):
  - data/manuscript/campaign_20261126_ledger.json
  - data/manuscript/full_pool_scored_legacyG_MeCN_TBAPF6.csv
  - data/manuscript/expanded_tier2_scored_2026-11-27.csv

CPU / matplotlib only. No GPU, no DFT, no raw QM records needed.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts" / "plotting" / "manuscript"))
sys.path.insert(0, str(ROOT / "scripts" / "plotting"))
sys.path.insert(0, str(ROOT / "src"))

from plot_campaign_expansion import plot_expanded_pool, plot_surrogate_parity  # noqa: E402

LEDGER = ROOT / "data/manuscript/campaign_20261126_ledger.json"
COUPLES_CSV = ROOT / "data/manuscript/uma_surrogate_training_couples.csv"
OUT_DIR = ROOT / "manuscript/figures"


def main() -> int:
    ledger = json.loads(LEDGER.read_text())
    scored_csv = Path(ledger["scored_csv"])
    if not scored_csv.is_absolute():
        scored_csv = ROOT / scored_csv
    fig8a = OUT_DIR / "fig8a_surrogate_parity.png"
    fig8b = OUT_DIR / "fig8b_expanded_catholyte_space.png"
    plot_surrogate_parity(scored_csv, fig8a, couples_csv=COUPLES_CSV)
    plot_expanded_pool(ledger, "catholyte", fig8b)
    print(f"wrote {fig8a} and {fig8b}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
