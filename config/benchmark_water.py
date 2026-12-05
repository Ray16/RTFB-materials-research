"""Curated Tier-A aqueous multi-electron organic redox flow battery benchmark.

Loads verified experimental aqueous potentials (V vs. SHE) and literature DOIs from
data/raw/validation/aqueous_multielectron/aqueous_multielectron.csv.
"""
from __future__ import annotations

import csv
from pathlib import Path

from redox.core.common import ROOT

CSV_PATH = ROOT / "data/raw/validation/aqueous_multielectron/aqueous_multielectron.csv"


def _parse_float(val: str) -> float | None:
    s = (val or "").strip()
    return float(s) if s else None


def _parse_pka(val: str) -> tuple[float, ...]:
    s = (val or "").strip()
    if not s:
        return ()
    return tuple(float(x) for x in s.split(";") if x.strip())


def load_aqueous_benchmark() -> list[dict]:
    rows = []
    with CSV_PATH.open(newline="") as f:
        for r in csv.DictReader(f):
            rows.append(dict(
                id=r["id"].strip(),
                name=r["name"].strip(),
                family=r["family"].strip(),
                mechanism=r["mechanism"].strip(),
                n_e=int(r["n_e"]),
                n_h=int(r["n_h"]),
                pH=float(r["pH"]),
                E_exp_V_vs_SHE=float(r["E_exp_V_vs_SHE"]),
                E1_exp_V_vs_SHE=_parse_float(r["E1_exp_V_vs_SHE"]),
                E2_exp_V_vs_SHE=_parse_float(r["E2_exp_V_vs_SHE"]),
                ox_smiles=r["ox_smiles"].strip(),
                ox_charge=int(r["ox_charge"]),
                ox_mult=int(r["ox_mult"]),
                mid_smiles=(r["mid_smiles"] or "").strip() or None,
                mid_charge=int(r["mid_charge"]) if (r["mid_charge"] or "").strip() else None,
                mid_mult=int(r["mid_mult"]) if (r["mid_mult"] or "").strip() else None,
                red_smiles=r["red_smiles"].strip(),
                red_charge=int(r["red_charge"]),
                red_mult=int(r["red_mult"]),
                pKa_red=_parse_pka(r["pKa_red"]),
                citation=r["citation"].strip(),
                doi=r["doi"].strip(),
            ))
    return rows


BENCHMARK_WATER = load_aqueous_benchmark()
