#!/usr/bin/env python3
"""Replay the aqueous ranking, grafting cycles and ion-pair pilot from saved receipts."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT), str(ROOT / "src")]

from rdkit import Chem
from rdkit.Chem import rdFMCS

from scripts.validation.evaluate_published_aqueous import DEFAULT_CAMPAIGN
from redox.core.common import EV_KJ
from redox.core.io import atomic_write_json
from redox.properties.aqueous_pcet import (
    pcet_potential_vs_she,
    pure_et_potential_vs_she,
    water_stability_bounds_vs_she,
)
from redox.workflows.ionic_stationary_cycles import validate_cycle_balance

RT_KJ_MOL = 0.00831446261815324 * 298.15


def energy(record, solvent):
    """Require the receipt's reported geometry/SCF and mixed-level thermal checks."""
    if (
        record["solvent"] != solvent
        or not record["ok"]
        or not record.get("opt_converged", record.get("converged"))
        or not record.get("scf_converged", record.get("converged"))
        or record["n_imag"] != 0
        or not math.isfinite(record["G_eV"])
    ):
        raise ValueError(f"Unqualified or mismatched species receipt: {record['key']}")
    return record["G_eV"]


def grafting_cycles(data):
    rows = {}
    for solvent, panel in data.items():
        absolute = {}
        references = {}
        for candidate_id, record in panel["candidates"].items():
            summary = record["summary"]
            reaction = summary["reaction_class"]
            coefficients = dict(product=1, precursor=-1, site=-1, chloride=1)
            if reaction == "NH_OH_substitution":
                coefficients.update(dbu=-1, dbuh=1)
            elif reaction != "N_quaternization":
                raise ValueError(f"Unknown grafting reaction: {reaction}")
            components = {**panel["reagents"], "product": record["product"], "precursor": record["precursor"]}
            validate_cycle_balance({"coefficients": coefficients}, components)
            if sum(coefficients.values()) != 0:
                raise ValueError("These cycles require equal total solute counts")
            absolute[candidate_id] = EV_KJ * math.fsum(
                coefficient * energy(components[key], solvent) for key, coefficient in coefficients.items()
            )
            if summary["is_class_reference"]:
                if reaction in references:
                    raise ValueError(f"Multiple references for {reaction}")
                references[reaction] = candidate_id
        rows[solvent] = {}
        for candidate_id, delta_g in absolute.items():
            reaction = panel["candidates"][candidate_id]["summary"]["reaction_class"]
            reference = references[reaction]
            rows[solvent][candidate_id] = {
                "reference": reference,
                "delta_G_kJ_mol": round(delta_g, 2),
                "relative_delta_G_kJ_mol": round(delta_g - absolute[reference], 2),
            }
    return rows


def same_heavy_graph(oxidized, other):
    """Compare atoms and connectivity, allowing changes in bond order and charge."""
    mols = [Chem.MolFromSmiles(state["smiles"]) for state in (oxidized, other)]
    common = rdFMCS.FindMCS(mols, bondCompare=rdFMCS.BondCompare.CompareAny, timeout=5)
    return not common.canceled and all(
        (mol.GetNumAtoms(), mol.GetNumBonds()) == (common.numAtoms, common.numBonds) for mol in mols
    )


def pareto(rows, potential):
    return [
        key for key, row in rows.items()
        if not any(
            other[potential] <= row[potential]
            and other["capacity_mAh_g"] >= row["capacity_mAh_g"]
            and (other[potential], other["capacity_mAh_g"]) != (row[potential], row["capacity_mAh_g"])
            for other in rows.values()
        )
    ]


def aqueous_screen(data):
    h2 = energy(data["h2_gas"], "gas")
    rows = {}
    for key, record in data["candidates"].items():
        summary = record["summary"]
        ox, mid, red = (record[state] for state in ("ox", "mid", "red"))
        row = rows[key] = {"target_pH": summary["target_pH"], "mechanism": summary["mechanism"]}
        if any(not same_heavy_graph(ox, other) for other in (mid, red) if other is not None):
            row["status"] = "different_heavy_atom_connectivity_across_saved_redox_states"
            continue
        row["status"] = "pilot"
        g_ox, g_red = energy(ox, "water"), energy(red, "water")
        her, oer = water_stability_bounds_vs_she(summary["target_pH"])
        row["hydrogen_evolution_V"] = her
        row["capacity_mAh_g"] = summary["C_RU_mAh_g"]
        if mid is None:
            for pH in sorted({7.0, summary["target_pH"]}):
                row[f"pcet_pH_{pH:g}_V"] = pcet_potential_vs_she(
                    g_ox, g_red, h2, pH=pH, pKa_red=tuple(record["analysis"]["target_pH"]["pKa_red"])
                )["E_vs_SHE_V"]
        else:
            g_mid = energy(mid, "water")
            first = pure_et_potential_vs_she(g_ox, g_mid)["E_vs_SHE_V"]
            second = pure_et_potential_vs_she(g_mid, g_red)["E_vs_SHE_V"]
            row.update(E1_V=first, E2_V=second, separation_V=first - second,
                       E2_minus_HER_V=second - her, one_electron_capacity_mAh_g=row["capacity_mAh_g"] / 2,
                       both_steps_within_water_window=her <= first <= oer and her <= second <= oer)

    fronts = {}
    for pH in (7, 14):
        field = f"pcet_pH_{pH}_V"
        her, oer = water_stability_bounds_vs_she(pH)
        eligible = {key: row for key, row in rows.items() if field in row and her <= row[field] <= oer}
        fronts[pH] = pareto(eligible, field)
    return {
        "candidates": rows,
        "pcet_front_within_water_window_by_pH": fronts,
        "water_window_V_by_pH": {pH: water_stability_bounds_vs_she(pH) for pH in fronts},
    }


def counterion_pilot(data, calculations):
    ion_keys = {"bq_mecn": "ci_me4n_mecn", "mv_water": "ci_cl_water",
                "dmeoept_mecn": "ci_pf6_mecn", "bmepz_mecn": "ci_pf6_mecn"}
    rows = {}
    for key, system in data["systems"].items():
        solvent = system["summary"]["solvent"]
        activity = system["summary"]["conc_M"]  # ideal free-ion activity relative to 1 M
        free = {state: energy(record, solvent) for state, record in system["free_states"].items()}
        ion_record = json.loads((calculations / ion_keys[key] / "result.json").read_text())
        ion = energy(ion_record, solvent)
        association = {state: {} for state in free}
        polynomials = dict.fromkeys(free, 1.0)
        for label, pair in system["paired_states"].items():
            state, count = label.split("_ci")
            count = int(count)
            correction = -count * RT_KJ_MOL * math.log(0.08205736608096 * 298.15)
            delta_g = EV_KJ * math.fsum([energy(pair["species"], solvent), -free[state], -count * ion]) + correction
            association[state][count] = delta_g
            polynomials[state] += math.exp(-delta_g / RT_KJ_MOL) * activity**count
        adjusted = {state: value - RT_KJ_MOL / EV_KJ * math.log(polynomials[state]) for state, value in free.items()}
        # The MeCN phenothiazine and dihydrophenazine sequences are indexed in oxidation order.
        sign = -1 if key in {"bq_mecn", "mv_water"} else 1
        shifts = [
            sign * ((adjusted[second] - adjusted[first]) - (free[second] - free[first]))
            for first, second in (("s0", "s1"), ("s1", "s2"))
        ]
        rows[key] = {
            "solvent": solvent,
            "counterion": system["summary"]["counterion"],
            "concentration_M": activity,
            "association_delta_G_kJ_mol": association,
            "E1_shift_mV": shifts[0] * 1000,
            "E2_shift_mV": shifts[1] * 1000,
            "disproportionation_shift_kJ_mol": sign * (shifts[1] - shifts[0]) * EV_KJ,
        }
    return rows


def replay(campaign):
    grafting = json.loads((campaign / "grafting/aqueous_grafting_dg.json").read_text())
    aqueous = json.loads((campaign / "aqueous/aqueous_benchmark_and_candidates.json").read_text())
    counterion_dir = campaign / "counterion"
    counterions = json.loads((counterion_dir / "counterion_validation.json").read_text())
    return {
        "grafting": grafting_cycles(grafting),
        "aqueous": aqueous_screen(aqueous),
        "counterion": counterion_pilot(counterions, counterion_dir / "calcs"),
    }


def figure_data(campaign, analysis):
    """Export derived results and source hashes without copying calculation caches."""
    paths = (
        "aqueous/aqueous_benchmark_and_candidates.json",
        "grafting/aqueous_grafting_dg.json",
        "counterion/counterion_validation.json",
        "counterion/calcs/ci_cl_water/result.json",
        "counterion/calcs/ci_me4n_mecn/result.json",
        "counterion/calcs/ci_pf6_mecn/result.json",
        "aqueous/published_evaluation.json",
    )
    published = json.loads((campaign / paths[-1]).read_text())
    config = ROOT / "config/published_water.json"
    if (
        published["missing"]
        or published["completed_systems"] != published["target_systems"]
        or published["config_sha256"] != hashlib.sha256(config.read_bytes()).hexdigest()
    ):
        raise ValueError("Rebuild the complete published benchmark with the current config before exporting")
    return {
        "schema_version": 1,
        "source_sha256": {path: hashlib.sha256((campaign / path).read_bytes()).hexdigest() for path in paths},
        "published_comparisons": published["comparisons"],
        **analysis,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--campaign", type=Path, default=DEFAULT_CAMPAIGN)
    parser.add_argument("--figure-data", action="store_true", help="Include published comparisons and source hashes")
    parser.add_argument("--output", type=Path, help="Write JSON atomically instead of printing it")
    args = parser.parse_args()
    analysis = replay(args.campaign)
    output = figure_data(args.campaign, analysis) if args.figure_data else analysis
    if args.output is None:
        print(json.dumps(output, indent=2, allow_nan=False))
    else:
        atomic_write_json(args.output, output)


if __name__ == "__main__":
    main()
