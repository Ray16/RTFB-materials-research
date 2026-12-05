#!/usr/bin/env python3
"""Replay existing aqueous/grafting evidence without launching QM calculations.

The pinned inputs are historical records, not newly qualified calculations.
Report chemical analogues separately from exact experimental validation and
compare Pareto points only within the same pH and mechanism.
"""
from __future__ import annotations

import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path

from rdkit import Chem

ROOT = Path(__file__).resolve().parents[2]
EV_KJ = 96.48533212


def inventory(record):
    mol = Chem.MolFromSmiles(record["smiles"])
    if mol is None:
        raise ValueError(f"Invalid molecular identity: {record['smiles']}")
    return Counter(a.GetSymbol() for a in Chem.AddHs(mol).GetAtoms())


def check_record(record):
    """Audit recorded status, without asserting a fresh geometry certificate."""
    issues = []
    if record.get("ok") is not True:
        issues.append("record_not_ok")
    for flag in ("opt_converged", "scf_converged", "converged"):
        if flag in record and record[flag] is not True:
            issues.append(flag)
    if not any(k in record for k in ("opt_converged", "converged")):
        issues.append("convergence_evidence_missing")
    if record.get("n_imag") != 0:
        issues.append("imaginary_modes_or_missing_mode_count")
    if not math.isfinite(record["G_eV"]):
        issues.append("nonfinite_free_energy")
    if not math.isclose(record["G_eV"], record["e_elec_eV"] + record["g_thermal_eV"], abs_tol=1e-8):
        issues.append("free_energy_components_inconsistent")
    return issues


def pareto_within_conditions(rows):
    for row in rows:
        peers = [o for o in rows if (o["pH"], o["mechanism"]) == (row["pH"], row["mechanism"])]
        row["pareto_within_conditions"] = not any(
            o["E_V"] <= row["E_V"] and o["capacity_mAh_g"] >= row["capacity_mAh_g"]
            and (o["E_V"] < row["E_V"] or o["capacity_mAh_g"] > row["capacity_mAh_g"])
            for o in peers
        )
    return rows


def audit(input_dir):
    aqueous = json.loads((input_dir / "aqueous_snapshot.json").read_text())
    grafting = json.loads((input_dir / "grafting_snapshot.json").read_text())
    evidence = json.loads((input_dir / "literature_evidence.json").read_text())
    graft_rows = []
    for solvent, data in grafting.items():
        reagents = data["reagents"]
        for cid, item in data["candidates"].items():
            summary = item["summary"]
            prec, prod = item["precursor"], item["product"]
            lhs = [prec, reagents["site"]]
            rhs = [prod, reagents["chloride"]]
            if summary["reaction_class"] == "NH_OH_substitution":
                lhs.append(reagents["dbu"])
                rhs.append(reagents["dbuh"])
            elif summary["reaction_class"] != "N_quaternization":
                raise ValueError("Unknown grafting reaction class")
            atoms_lhs = sum((inventory(r) for r in lhs), Counter())
            atoms_rhs = sum((inventory(r) for r in rhs), Counter())
            issues = []
            if atoms_lhs != atoms_rhs or sum(r["charge"] for r in lhs) != sum(r["charge"] for r in rhs):
                issues.append("unbalanced_reaction")
            for r in lhs + rhs:
                issues.extend(f"{r['key']}:{v}" for v in check_record(r))
                if r["solvent"] != solvent:
                    issues.append("solvent_mismatch")
            dg = (math.fsum(r["G_eV"] for r in rhs) - math.fsum(r["G_eV"] for r in lhs)) * EV_KJ
            ref = next(r for r in data["candidates"].values()
                       if r["summary"]["is_class_reference"]
                       and r["summary"]["reaction_class"] == summary["reaction_class"])
            ddg = math.fsum([prod["G_eV"], -prec["G_eV"],
                            -ref["product"]["G_eV"], ref["precursor"]["G_eV"]]) * EV_KJ
            if not math.isclose(dg, summary["dG_graft_kJ_mol"], abs_tol=0.011):
                issues.append("reported_dG_mismatch")
            if not math.isclose(ddg, summary["ddG_graft_kJ_mol"], abs_tol=0.011):
                issues.append("reported_ddG_mismatch")
            graft_rows.append(dict(id=cid, solvent=solvent, reaction_class=summary["reaction_class"],
                                   reference=summary["reference_motif"], dG_kJ_mol=round(dg, 3),
                                   ddG_kJ_mol=round(ddg, 3), record_issues=issues))

    candidates = []
    for cid, data in aqueous["candidates"].items():
        s = data["summary"]
        pH = s["target_pH"]
        her = -0.0591593497 * pH
        potentials = ([s["E1_V_vs_SHE"], s["E2_V_vs_SHE"]]
                      if s["mechanism"] == "pure_ET" else [s["E_target_pH_V_vs_SHE"]])
        issues = [f"{state}:{issue}" for state in ("ox", "mid", "red") if data.get(state)
                  for issue in check_record(data[state])]
        candidates.append(dict(
            id=cid, name=s["name"], pH=pH, mechanism=s["mechanism"],
            E_V=s["E_target_pH_V_vs_SHE"], E_steps_V=potentials,
            capacity_mAh_g=s["C_RU_mAh_g"], capacity_basis="historical model molecular mass; not full polymer/salt mass",
            thermodynamic_HER_V=her,
            all_reported_steps_within_water_window=all(her <= e <= her + 1.229 for e in potentials),
            resolved_individual_steps=s["mechanism"] == "pure_ET",
            literature=evidence["candidates"][cid],
            record_issues=issues,
            material_validated=False,
            limitations=(["Parent-family pKa assumptions; both oxidized and reduced speciation require verification",
                          "Overall PCET potential does not resolve intermediate or both individual electron transfers"]
                         if s["mechanism"] == "PCET" else
                         ["No matched internal aqueous calibration", "Reduced-state solubility and cycling unverified"])
                         + ["Grafting changes substitution; soluble literature analogue does not validate grafted material"],
        ))
    counterion = list(csv.DictReader((input_dir / "counterion_snapshot.csv").open()))
    return dict(
        provenance={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(input_dir.iterdir()) if p.is_file()},
        source_status="Historical 2026-12-01 aggregate records; no new DFT/Hessian or geometry requalification",
        grafting=graft_rows, candidates=pareto_within_conditions(candidates),
        counterion=[dict(id=r["id"], counterion=r["counterion"], solvent=r["solvent"],
                        concentration_M=float(r["conc_M"]), dE1_mV=1000 * float(r["dE1_shift_V"]),
                        dE2_mV=1000 * float(r["dE2_shift_V"])) for r in counterion],
        counterion_limitations=[
            "Tetramethylammonium is a proxy for tetrabutylammonium, not a matched electrolyte calculation",
            "Single seed contact-pair models omit site/conformer populations and solvent-separated pairs",
            "1 M chloride treated as concentration; ion activities and hydration are not resolved",
            "Small model shifts do not identify the cause of the remaining potential error",
            "Do not transfer MeCN results to water or infer effects on reorganization energy",
        ],
        literature_scope="Targeted primary-literature follow-up, not an exhaustive systematic review",
        literature_controls=evidence["controls"],
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=ROOT / "data/curated/aqueous_followup")
    parser.add_argument("--output", type=Path, default=ROOT / "results/aqueous_followup_audit.json")
    args = parser.parse_args()
    report = audit(args.input_dir)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2) + "\n")
    failures = sum(bool(r["record_issues"]) for r in report["grafting"] + report["candidates"])
    print(f"Replayed {len(report['grafting'])} grafting cycles and {len(report['candidates'])} aqueous candidates; {failures} record checks failed. Output: {args.output}")
    return int(failures > 0)


if __name__ == "__main__":
    raise SystemExit(main())
