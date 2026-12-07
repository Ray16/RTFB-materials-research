#!/usr/bin/env python3
"""Evaluate published aqueous systems with the existing fixed DFT protocol.

Default is cached analysis only. --compute fills missing published-species slots;
workers partition whole molecules, so no two workers write the same cache entry.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT), str(ROOT / "src"), str(Path(__file__).parent)]
from config.benchmark_water import BENCHMARK_WATER
from redox.properties.aqueous_pcet import pcet_potential_vs_she, pure_et_potential_vs_she

OUT = ROOT / "results/next_steps_2026-12-01/aqueous"
CALCS = OUT / "calcs"
CONFIG = ROOT / "config/published_water.json"


def read_record(key, charge=None, mult=None, require_minimum=True):
    p = CALCS / key / "result.json"
    if not p.exists():
        return None
    r = json.loads(p.read_text())
    if not r.get("ok") or r.get("solvent") not in ("water", "gas"):
        raise ValueError(f"Unqualified record: {p}")
    if charge is not None and (r["charge"], r["mult"], r["solvent"]) != (charge, mult, "water"):
        raise ValueError(f"Cache identity mismatch: {p}")
    if (require_minimum and r.get("n_imag") != 0) or any(r.get(k) is False for k in ("opt_converged", "scf_converged", "converged")):
        raise ValueError(f"Convergence/mode check failed: {p}")
    return r


def finish_optimized(key, smiles, charge, mult):
    """Finish a failed SP from a geometry with explicit convergence evidence."""
    from _dft_helper import dft_smd, _thermal_correction, atomic_write_json
    from ase.io import read
    slot = CALCS / key
    proof = slot / "optimization_evidence.json"
    if not proof.exists():
        return False
    evidence = json.loads(proof.read_text())
    if evidence.get("optimization_converged") is not True:
        raise ValueError("Recovery geometry lacks convergence evidence")
    xyz = slot / "opt.xyz"
    if (evidence["charge"], evidence["mult"], evidence["solvent"]) != (charge, mult, "water"):
        raise ValueError("Recovery geometry identity mismatch")
    if hashlib.sha256(xyz.read_bytes()).hexdigest() != evidence["opt_xyz_sha256"]:
        raise ValueError("Recovery geometry changed since convergence check")
    started = time.monotonic()
    result = dft_smd(xyz, charge, mult, solvent="water", do_opt=False,
                     do_gas=False, do_smd=True, do_freq=False, backend="gpu")
    thermal = _thermal_correction(read(xyz), charge, mult, solvent="water")
    electronic = float(result["e_smd_eV"])
    correction = float(thermal["g_thermal_eV"])
    record = dict(key=key, smiles=smiles, charge=charge, mult=mult, solvent="water",
                  opt_converged=True, scf_converged=bool(result["converged_smd"]),
                  e_elec_eV=electronic, g_thermal_eV=correction, G_eV=electronic+correction,
                  n_imag=thermal["n_imag"], thermal_method=thermal["thermal_method"],
                  geometry_recovery=evidence, elapsed_s=time.monotonic()-started,
                  ok=bool(result["converged_smd"]))
    atomic_write_json(slot / "result.json", record)
    print(f"RECOVERED {key} G={record['G_eV']} n_imag={record['n_imag']}", flush=True)
    return True


def compute(worker, workers, only=None):
    from _dft_helper import compute_species
    systems = json.loads(CONFIG.read_text())["systems"]
    if only:
        selected = set(only.split(","))
        if not selected <= {s["id"] for s in systems}:
            raise ValueError("Unknown requested system")
        systems = [s for s in systems if s["id"] in selected]
    for index, system in enumerate(systems):
        if index % workers != worker:
            continue
        for i, (charge, mult) in enumerate(zip(system["charges"], system["multiplicities"])):
            key = f"{system['id']}_state{i}"
            if read_record(key, charge, mult) is None:
                print(f"START {key} water q={charge} mult={mult}", flush=True)
                if not finish_optimized(key, system["seed_smiles"], charge, mult):
                    compute_species(CALCS, key, system["seed_smiles"], charge, mult, solvent="water")
                read_record(key, charge, mult)


def analyze():
    rows, details, missing = [], {}, []
    h2 = read_record("h2_gas")
    # Historical N-methyl TTz is a structural analogue, not the published
    # ammonium-terminated tetracation. Keep its old record but exclude the pairing.
    for item in BENCHMARK_WATER:
        if item["id"] == "aq_ttz_viologen":
            continue
        states = ["ox", "red"] if item["mechanism"] == "PCET" else ["ox", "mid", "red"]
        records = [read_record(f"bm_{item['id']}_{s}", item[f"{s}_charge"], item[f"{s}_mult"], require_minimum=False) for s in states]
        if any(r is None for r in records) or (item["mechanism"] == "PCET" and h2 is None):
            missing.append(item["id"])
            continue
        if item["mechanism"] == "PCET":
            prediction = pcet_potential_vs_she(records[0]["G_eV"], records[1]["G_eV"], h2["G_eV"],
                n_e=item["n_e"], n_h=item["n_h"], pH=item["pH"], pKa_red=item["pKa_red"])
            values = [prediction["E_vs_SHE_V"]]
            targets = [item["E_exp_V_vs_SHE"]]
            labels = ["overall_PCET"]
        else:
            values = [pure_et_potential_vs_she(records[i]["G_eV"], records[i+1]["G_eV"])["E_vs_SHE_V"] for i in range(2)]
            values += [sum(values) / 2]
            targets = [item["E1_exp_V_vs_SHE"], item["E2_exp_V_vs_SHE"], item["E_exp_V_vs_SHE"]]
            labels = ["E1", "E2", "two_electron_mean"]
        for label, value, target in zip(labels, values, targets):
            rows.append(dict(id=item["id"], name=item["name"], family=item["family"], mechanism=item["mechanism"],
                pH=item["pH"], quantity=label, E_calc_V=value, E_exp_V=target,
                error_V=value-target, doi=item["doi"], thermal_qc_pass=all(r.get("n_imag")==0 for r in records),
                qualification="assumed reduced-state pKa; oxidized speciation unresolved" if item["pKa_red"] else
                              "first-step control; E2 is not a reversible-cycling validation target" if item["id"] == "aq_mv" else "reference potential comparison"))
        details[item["id"]] = dict(records=records, pKa_red_assumed=item["pKa_red"], source="historical aqueous cache")
    for item in json.loads(CONFIG.read_text())["systems"]:
        records = [read_record(f"{item['id']}_state{i}", q, m, require_minimum=False) for i, (q, m) in enumerate(zip(item["charges"], item["multiplicities"]))]
        if any(r is None for r in records):
            missing.append(item["id"])
            continue
        values = [pure_et_potential_vs_she(records[i]["G_eV"], records[i+1]["G_eV"])["E_vs_SHE_V"] for i in range(len(records)-1)]
        details[item["id"]] = dict(records=records, individual_potentials_V=values,
            signed_E1_minus_E2_V=values[0]-values[1] if len(values)==2 else None,
            predicted_wave_separation_V=abs(values[0]-values[1]) if len(values)==2 else None,
            two_electron_mean_V=sum(values)/len(values), published=item)
        labels, predictions, targets = ["one_electron" if len(values)==1 else "two_electron_mean"], [sum(values)/len(values)], [item["E_exp_V_vs_SHE"]]
        if item["E_steps_exp_V_vs_SHE"]:
            labels += ["E1", "E2"]
            predictions += values
            targets += item["E_steps_exp_V_vs_SHE"]
        for label, value, target in zip(labels, predictions, targets):
            rows.append(dict(id=item["id"], name=item["name"], family="viologen" if len(values)==2 else "nitroxide",
                mechanism=item["mechanism"], pH=item["pH"], quantity=label, E_calc_V=value, E_exp_V=target,
                error_V=value-target, doi=item["doi"], thermal_qc_pass=all(r.get("n_imag")==0 for r in records), qualification=item["role"]))
    stats = {}
    # One overall point per molecule; step errors are also reported separately.
    for group in ("overall_PCET", "two_electron_mean", "one_electron", "E1", "E2"):
        errors = [r["error_V"] for r in rows if r["thermal_qc_pass"] and r["quantity"]==group and not (r["id"]=="aq_mv" and group in ("two_electron_mean", "E2"))]
        if errors:
            stats[group] = dict(n=len(errors), MAE_V=sum(abs(e) for e in errors)/len(errors),
                RMSE_V=math.sqrt(sum(e*e for e in errors)/len(errors)), bias_V=sum(errors)/len(errors))
    overall = [r for r in rows if r["quantity"] in ("overall_PCET", "two_electron_mean", "one_electron")
               and r["thermal_qc_pass"] and r["id"] != "aq_mv"]
    overall += [r for r in rows if r["thermal_qc_pass"] and r["id"] == "aq_mv" and r["quantity"] == "E1"]
    family_stats = {}
    for family in sorted({r["family"] for r in overall}):
        errors = [r["error_V"] for r in overall if r["family"] == family]
        family_stats[family] = dict(n=len(errors), MAE_V=sum(abs(e) for e in errors)/len(errors),
            RMSE_V=math.sqrt(sum(e*e for e in errors)/len(errors)), bias_V=sum(errors)/len(errors))
    errors = [r["error_V"] for r in overall]
    overall_stats = dict(n=len(errors), MAE_V=sum(abs(e) for e in errors)/len(errors) if errors else None,
        RMSE_V=math.sqrt(sum(e*e for e in errors)/len(errors)) if errors else None,
        bias_V=sum(errors)/len(errors) if errors else None,
        basis="one point per molecule; methyl viologen uses E1 only; failed thermal QC excluded")
    cells = []
    if {"pub_npr2pv", "pub_nmetempo"} <= details.keys():
        anode = details["pub_npr2pv"]["two_electron_mean_V"]
        cathode = details["pub_nmetempo"]["two_electron_mean_V"]
        cells.append(dict(anolyte="pub_npr2pv", catholyte="pub_nmetempo",
                          E_anolyte_V_vs_SHE=anode, E_catholyte_V_vs_SHE=cathode,
                          E_cell_calc_V=cathode-anode, E_cell_exp_V=1.71,
                          error_V=cathode-anode-1.71, doi="10.1021/acsami.1c09019",
                          thermal_qc_pass=all(r.get("n_imag")==0 for cid in ("pub_npr2pv", "pub_nmetempo") for r in details[cid]["records"]),
                          note="Same-paper half-cell difference; common absolute-SHE offset cancels. OCV, not loaded cell voltage."))
    report = dict(solvent="water", fitted_offset_V=0.0, dielectric_static=78.355,
        water_SMD_note="Named water SMD and water ALPB; electronic-structure protocol unchanged",
        config_sha256=hashlib.sha256(CONFIG.read_bytes()).hexdigest(),
        completed_systems=len(details), target_systems=len(BENCHMARK_WATER)-1+len(json.loads(CONFIG.read_text())["systems"]), missing=missing, statistics=stats,
        thermal_qc_failed_systems=[cid for cid, d in details.items() if any(r.get("n_imag")!=0 for r in d["records"])],
        overall_statistics=overall_stats, family_statistics=family_stats,
        excluded_historical_pairings=["aq_ttz_viologen: N-methyl dication is not published ammonium-terminated tetracation"],
        limitations=["PCET acid/base constants retained from existing pilot; no new pKa fitting",
                     "Methyl viologen second reduction is not treated as reversible performance evidence",
                     "Imaginary xTB modes at DFT geometries flag the mixed-level thermal correction; they do not establish molecular instability",
                     "Potential agreement alone does not establish solubility or cycling stability",
                     "Single-seed implicit-solvent calculations; no new explicit-ion or conformer campaign"],
        comparisons=rows, systems=details, same_paper_cell_comparisons=cells)
    return report


def plot_report(report):
    sys.path.insert(0, str(ROOT / "scripts/plotting"))
    from plot_style import apply_style, DPI
    import matplotlib.pyplot as plt
    apply_style()
    fig, ax = plt.subplots(figsize=(9.4, 8.4))
    groups = {
        "Overall PCET": ("#0072B2", "o", []),
        "Resolved electron-transfer steps": ("#CC79A7", "s", []),
        "Overlapping two-electron waves": ("#009E73", "D", []),
        "One-electron catholyte controls": ("#D55E00", "^", []),
    }
    for r in report["comparisons"]:
        if not r["thermal_qc_pass"]:
            continue
        q = r["quantity"]
        if r["id"] == "aq_mv" and q != "E1":
            continue
        if q == "two_electron_mean" and report["systems"][r["id"]]["published"]["E_steps_exp_V_vs_SHE"]:
            continue
        group = ("Overall PCET" if q == "overall_PCET" else
                 "Resolved electron-transfer steps" if q in ("E1", "E2") else
                 "One-electron catholyte controls" if q == "one_electron" else
                 "Overlapping two-electron waves")
        groups[group][2].append(r)
    plotted = [r for _, _, rows in groups.values() for r in rows]
    if not plotted:
        plt.close(fig)
        return
    lo = min(min(r["E_exp_V"], r["E_calc_V"]) for r in plotted)-.12
    hi = max(max(r["E_exp_V"], r["E_calc_V"]) for r in plotted)+.12
    ax.fill_between([lo,hi], [lo-.2,hi-.2], [lo+.2,hi+.2], color="#eeeeee", label="±0.20 V visual guide")
    ax.plot([lo,hi],[lo,hi],color="#444444",lw=1.5)
    for label, (color, marker, rows) in groups.items():
        if rows:
            ax.scatter([r["E_exp_V"] for r in rows], [r["E_calc_V"] for r in rows],
                       c=color, marker=marker, s=95, edgecolors="#333333", linewidths=.6, label=label)
    qualified = report['completed_systems']-len(report['thermal_qc_failed_systems'])
    ax.set(xlabel="Experimental potential (V vs SHE)", ylabel="Computed potential (V vs SHE)",
           xlim=(lo,hi), ylim=(lo,hi), title=f"Water: {qualified} QC-passing systems; no fitted offset")
    ax.set_aspect("equal")
    ax.legend(loc="upper left", bbox_to_anchor=(0,-.17), frameon=False, fontsize=18)
    fig.subplots_adjust(bottom=.34, top=.9, left=.16, right=.97)
    figdir = OUT.parent / "figures"
    figdir.mkdir(exist_ok=True)
    fig.savefig(figdir / "published_aqueous_parity.png", dpi=DPI)
    plt.close(fig)


def reference_diagnostics(report):
    """Decompose existing results; never fit or replace absolute predictions.

    Differences between two calculated potentials cancel a common SHE constant.
    Methyl-viologen-relative differences use its first reduction only. Pairwise
    comparisons between the five two-electron viologens are not independent
    observations and are labeled accordingly.
    """
    from redox.properties.aqueous_pcet import SHE_ABS_TRUHLAR_V, SHE_ABS_IUPAC_V
    comparisons = report["comparisons"]
    reference = next((r for r in comparisons if r["id"] == "aq_mv" and r["quantity"] == "E1"
                      and r["thermal_qc_pass"]), None)
    if reference is None:
        return dict(status="missing qualified methyl viologen first-step reference")
    rows = []
    for row in comparisons:
        if row["mechanism"] != "pure_ET":
            continue
        records = report["systems"][row["id"]]["records"]
        if row["quantity"] in ("E1", "one_electron"):
            ox, red, n_e = records[0], records[1], 1
        elif row["quantity"] == "E2":
            ox, red, n_e = records[1], records[2], 1
        else:
            ox, red, n_e = records[0], records[-1], len(records)-1
        electronic = -(red["e_elec_eV"]-ox["e_elec_eV"])/n_e-SHE_ABS_TRUHLAR_V
        thermal = -(red["g_thermal_eV"]-ox["g_thermal_eV"])/n_e
        if not math.isclose(electronic+thermal, row["E_calc_V"], abs_tol=1e-8):
            raise ValueError("Electronic and thermal decomposition differs from baseline")
        alternate = row["E_calc_V"]-(SHE_ABS_IUPAC_V-SHE_ABS_TRUHLAR_V)
        rows.append(dict(id=row["id"], name=row["name"], quantity=row["quantity"],
            thermal_qc_pass=row["thermal_qc_pass"], E_baseline_V=row["E_calc_V"],
            E_exp_V=row["E_exp_V"], baseline_error_V=row["error_V"],
            electronic_only_potential_V=electronic, thermal_contribution_V=thermal,
            E_using_4_44_V=alternate, error_using_4_44_V=alternate-row["E_exp_V"],
            delta_E_calc_vs_MV_first_V=row["E_calc_V"]-reference["E_calc_V"],
            delta_E_exp_vs_MV_first_V=row["E_exp_V"]-reference["E_exp_V"],
            relative_error_vs_MV_first_V=row["error_V"]-reference["error_V"]))
    means = [r for r in rows if r["quantity"] == "two_electron_mean"
             and r["id"].startswith("pub_") and r["thermal_qc_pass"]]
    pairs = []
    for a,b in itertools.combinations(means, 2):
        calculated = a["E_baseline_V"]-b["E_baseline_V"]
        experimental = a["E_exp_V"]-b["E_exp_V"]
        pairs.append(dict(id_a=a["id"], id_b=b["id"], delta_E_calc_V=calculated,
            delta_E_exp_V=experimental, error_V=calculated-experimental,
            order_agrees=(calculated*experimental > 0) if experimental != 0 else None))
    steps = []
    for cid in sorted({r["id"] for r in comparisons}):
        r1 = next((r for r in comparisons if r["id"]==cid and r["quantity"]=="E1"), None)
        r2 = next((r for r in comparisons if r["id"]==cid and r["quantity"]=="E2"), None)
        if cid == "aq_mv" or r1 is None or r2 is None or not (r1["thermal_qc_pass"] and r2["thermal_qc_pass"]):
            continue
        calc_gap = r1["E_calc_V"]-r2["E_calc_V"]
        exp_gap = r1["E_exp_V"]-r2["E_exp_V"]
        steps.append(dict(id=cid, name=r1["name"], signed_step_gap_calc_V=calc_gap,
            signed_step_gap_exp_V=exp_gap, error_V=calc_gap-exp_gap))
    def mae(values):
        return sum(abs(v) for v in values)/len(values) if values else None
    summary = dict(n_two_electron_molecules=len(means),
        baseline_absolute_MAE_V=mae([r["baseline_error_V"] for r in means]),
        alternative_4_44_absolute_MAE_V=mae([r["error_using_4_44_V"] for r in means]),
        methyl_viologen_relative_MAE_V=mae([r["relative_error_vs_MV_first_V"] for r in means]),
        pairwise_MAE_V=mae([r["error_V"] for r in pairs]),
        n_pairs=len(pairs), n_ordered_pairs_agree=sum(r["order_agrees"] is True for r in pairs),
        step_gap_MAE_V=mae([r["error_V"] for r in steps]),
        experimental_order=[r["id"] for r in sorted(means,key=lambda r:r["E_exp_V"])],
        calculated_order=[r["id"] for r in sorted(means,key=lambda r:r["E_baseline_V"])])
    return dict(status="complete", baseline_unchanged=True, fitted_parameters=0,
        reference_id="aq_mv", reference_quantity="E1", summary=summary,
        rows=rows, pairs=pairs, step_gaps=steps, geometry_observations=viologen_geometry_diagnostics(report),
        interpretation=[
            "Relative differences cancel a common absolute-reference constant; they do not validate absolute potentials",
            "Pairs share five molecules and are not ten independent validation systems",
            "Changing 4.28 to 4.44 subtracts 0.16 V from calculated potentials; it cannot cure a negative bias",
            "Remaining step-gap errors cannot be removed by any constant reference shift",
            "Thermal decomposition is diagnostic; no correction was removed from the baseline",
        ],
        reference_context_source="https://pubs.rsc.org/en/content/articlehtml/2021/cp/d1cp00499a")


def viologen_geometry_diagnostics(report):
    """Read the conventional viologen geometries without assuming SMILES atom order."""
    selected = [s for s in json.loads(CONFIG.read_text())["systems"]
                if s["id"] in ("pub_npr2v", "pub_menprv", "pub_nprsprv")
                and s["id"] in report["systems"]]
    if not selected:
        return []
    import numpy as np
    from ase.io import read
    from rdkit import Chem
    from redox.structures.geometry import smiles_to_xyz_map
    from redox.quality.protonation import hydrogen_topology_status
    observations = []
    for system in selected:
        molecule = Chem.MolFromSmiles(system["seed_smiles"])
        rings = [list(r) for r in Chem.GetSymmSSSR(molecule) if len(r)==6]
        oxygen = [a.GetIdx() for a in molecule.GetAtoms() if a.GetAtomicNum()==8]
        ammonium = [a.GetIdx() for a in molecule.GetAtoms() if a.GetAtomicNum()==7
                    and not a.GetIsAromatic() and a.GetFormalCharge()==1]
        for index, charge in enumerate(system["charges"]):
            path = CALCS / f"{system['id']}_state{index}" / "opt.xyz"
            if not path.exists():
                continue
            topology = hydrogen_topology_status(system["seed_smiles"], path)
            mapping = smiles_to_xyz_map(system["seed_smiles"], path)
            row = dict(id=system["id"], name=system["name"], charge=charge,
                       xyz=str(path), xyz_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                       hydrogen_topology_status=topology)
            if mapping is None:
                row["geometry_status"] = "mapping_failed"
            else:
                xyz = read(path).positions[list(mapping)]
                normals = [np.linalg.svd(xyz[r]-xyz[r].mean(axis=0))[2][-1] for r in rings]
                row["pyridyl_plane_angle_degrees"] = float(np.degrees(np.arccos(np.clip(abs(normals[0]@normals[1]),0,1))))
                row["min_sulfonate_O_ammonium_N_A"] = min(float(np.linalg.norm(xyz[o]-xyz[n])) for o in oxygen for n in ammonium) if oxygen and ammonium else None
                row["geometry_status"] = "mapped"
                row["interpretation_limit"] = "Single optimized conformer; contacts and torsion do not identify the cause of a potential error"
            observations.append(row)
    return observations


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--compute", action="store_true")
    p.add_argument("--worker", type=int, default=0)
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--only", help="Comma-separated published-system IDs for a disjoint added batch")
    p.add_argument("--plot", action="store_true")
    p.add_argument("--diagnose", action="store_true", help="Report reference-independent differences and thermal decomposition; no new QM")
    args=p.parse_args()
    if not 0 <= args.worker < args.workers:
        p.error("Require 0 <= worker < workers")
    OUT.mkdir(parents=True, exist_ok=True)
    if args.compute:
        compute(args.worker, args.workers, args.only)
        # Avoid concurrent workers writing aggregate files. Run analysis after them.
        return
    report=analyze()
    (OUT / "published_evaluation.json").write_text(json.dumps(report, indent=2)+"\n")
    with (OUT / "published_evaluation.csv").open("w",newline="") as f:
        fields = list(report["comparisons"][0]) if report["comparisons"] else ["id", "name", "family", "mechanism", "pH", "quantity", "E_calc_V", "E_exp_V", "error_V", "doi", "thermal_qc_pass", "qualification"]
        w=csv.DictWriter(f,fieldnames=fields)
        w.writeheader(); w.writerows(report["comparisons"])
    if args.plot:
        plot_report(report)
    if args.diagnose:
        diagnostic = reference_diagnostics(report)
        (OUT / "published_reference_diagnostics.json").write_text(json.dumps(diagnostic,indent=2)+"\n")
        if diagnostic["status"] == "complete":
            with (OUT / "published_reference_diagnostics.csv").open("w",newline="") as f:
                w=csv.DictWriter(f,fieldnames=list(diagnostic["rows"][0]))
                w.writeheader(); w.writerows(diagnostic["rows"])
            print(json.dumps(diagnostic["summary"],indent=2))
    print(json.dumps({k:report[k] for k in ("completed_systems","target_systems","missing","statistics")},indent=2))


if __name__ == "__main__":
    main()
