#!/usr/bin/env python3
"""Render the aqueous Merrifield validation figures from the curated result tables."""
import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from plot_style import DPI, FAM_COLOR, OKABE_ITO, apply_style, grid_x, grid_xy, plt

ROOT = Path(__file__).resolve().parents[3]
DEFAULT_DATA = ROOT / "data/curated/merrifield_aqueous/figure_data.json"
DEFAULT_OUTPUT = ROOT / "docs/figures/merrifield_aqueous"

GRAFT_LABELS = {
    "graft_aq_lawsone": ("Lawsone", "quinone"),
    "graft_aq_2_6_dhaq": ("2,6-Dihydroxyanthraquinone", "quinone"),
    "graft_aq_2_haq": ("2-Hydroxyanthraquinone", "quinone"),
    "graft_aq_2_hpz": ("2-Hydroxyphenazine", "phenazine"),
    "graft_aq_alloxazine": ("Alloxazine", "alloxazine"),
    "graft_aq_mv": ("Benzyl–methyl viologen", "viologen"),
    "graft_aq_ttz_viologen": ("Thiazolothiazole viologen", "viologen"),
    "graft_aq_ph_viologen": ("Phenylene bispyridinium", "viologen"),
}
COLORS = {**FAM_COLOR, "alloxazine": OKABE_ITO["green"]}
FIRST = OKABE_ITO["blue"]
SECOND = OKABE_ITO["vermillion"]
NEUTRAL = "#555555"
PUBLISHED_VIOLOGENS = {
    "pub_npr2v": "Bis(3-trimethylammoniopropyl)viologen",
    "pub_menprv": "Methyl-(3-trimethylammoniopropyl)viologen",
    "pub_nprsprv": "Trimethylammoniopropyl-sulfopropyl viologen",
    "pub_npr2ttz": "Thiazolothiazole-extended viologen",
    "pub_npr2pv": "Phenylene-bridged bispyridinium",
}
PARITY_LABELS = {
    "aq_1_4_bq": "1,4-Benzoquinone",
    "aq_1_4_nq": "1,4-Naphthoquinone",
    "aq_lawsone": "Lawsone",
    "aq_aqs": "AQS",
    "aq_aqds": "AQDS",
    "aq_2_6_dhaq": "2,6-DHAQ",
    "aq_dhps": "DHPS",
    "aq_aca": "ACA",
    "aq_mv": "Methyl viologen",
    "pub_npr2v": "BTMAP-Vi",
    "pub_menprv": "Me(NPr)V",
    "pub_nprsprv": "(NPr)(SPr)V",
    "pub_npr2ttz": "TTz viologen",
    "pub_npr2pv": "Phenylene bispyridinium",
}
# Label endpoints in data coordinates keep the close viologen waves distinct.
PARITY_LABEL_POSITIONS = {
    ("aq_1_4_bq", "overall_PCET"): (0.64, 0.75, "right"),
    ("aq_1_4_nq", "overall_PCET"): (0.39, 0.46, "right"),
    ("aq_lawsone", "overall_PCET"): (0.42, 0.23, "left"),
    ("aq_aqs", "overall_PCET"): (0.14, -0.025, "right"),
    ("aq_aqds", "overall_PCET"): (0.28, 0.11, "left"),
    ("aq_2_6_dhaq", "overall_PCET"): (-0.77, -0.755, "right"),
    ("aq_dhps", "overall_PCET"): (-0.93, -0.46, "right"),
    ("aq_aca", "overall_PCET"): (-0.69, -0.565, "right"),
    ("aq_mv", "E1"): (-0.40, -0.675, "left"),
    ("pub_npr2v", "E1"): (-0.22, -0.52, "left"),
    ("pub_menprv", "E1"): (-0.47, -0.42, "right"),
    ("pub_nprsprv", "E1"): (-0.27, -0.75, "left"),
    ("pub_npr2ttz", "E1"): (-0.22, -0.61, "left"),
    ("pub_npr2v", "E2"): (-0.62, -1.05, "left"),
    ("pub_menprv", "E2"): (-0.85, -1.15, "right"),
    ("pub_nprsprv", "E2"): (-0.96, -0.935, "right"),
    ("pub_npr2ttz", "E2"): (-0.39, -0.865, "left"),
    ("pub_npr2pv", "two_electron_mean"): (-0.67, -1.19, "left"),
}


def save(fig, directory, name):
    directory.mkdir(parents=True, exist_ok=True)
    fig.savefig(directory / f"{name}.png", dpi=DPI, facecolor="white")
    plt.close(fig)


def plot_published_parity(comparisons, directory):
    """Plot experimental observables once per couple or once per resolved step."""
    resolved = {row["id"] for row in comparisons if row["quantity"] == "E1"}
    groups = (
        ("overall_PCET", "Overall PCET", FIRST, "o"),
        ("E1", "First reduction", COLORS["viologen"], "^"),
        ("E2", "Second reduction", SECOND, "s"),
        ("two_electron_mean", "Overlapping waves", OKABE_ITO["green"], "D"),
        ("one_electron", "One-electron catholyte", COLORS["nitroxide"], "v"),
    )
    rows = [
        row for row in comparisons if row["thermal_qc_pass"]
        and (row["id"] != "aq_mv" or row["quantity"] == "E1")
        and (row["quantity"] != "two_electron_mean" or row["id"] not in resolved)
    ]
    if not rows:
        return
    apply_style()
    fig, ax = plt.subplots(figsize=(16, 15), layout="constrained")
    lo = min(min(r["E_exp_V"], r["E_calc_V"]) for r in rows) - 0.10
    hi = max(max(r["E_exp_V"], r["E_calc_V"]) for r in rows) + 0.10
    ax.fill_between([lo, hi], [lo - .20, hi - .20], [lo + .20, hi + .20], color="#ededed")
    ax.plot([lo, hi], [lo, hi], color=NEUTRAL, linewidth=1.3)
    for quantity, label, color, marker in groups:
        points = [r for r in rows if r["quantity"] == quantity]
        if points:
            ax.scatter([r["E_exp_V"] for r in points], [r["E_calc_V"] for r in points],
                       color=color, marker=marker, s=16 if quantity == "E1" else 50,
                       edgecolor="#333333", linewidth=.55, label=label, zorder=4)
    for row in rows:
        key = (row["id"], row["quantity"])
        point = (row["E_exp_V"], row["E_calc_V"])
        x, y, alignment = PARITY_LABEL_POSITIONS.get(key, (point[0] + 0.06, point[1], "left"))
        ax.annotate(PARITY_LABELS.get(row["id"], row["name"]), point, xytext=(x, y), ha=alignment,
                    va="center", arrowprops={"arrowstyle": "-", "color": "#666666", "lw": 0.9,
                                             "shrinkA": 4, "shrinkB": 3}, zorder=3)
    ax.set(xlim=(lo, hi), ylim=(lo, hi), xlabel="Measured potential vs SHE (V)",
           ylabel="Calculated potential vs SHE (V)", title="Published aqueous redox potentials")
    ax.set_aspect("equal")
    grid_xy(ax)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), ncols=2, frameon=False)
    save(fig, directory, "published_aqueous_parity")


def plot_published_means(comparisons, directory):
    rows = sorted(
        (row for row in comparisons if row["id"] in PUBLISHED_VIOLOGENS and row["thermal_qc_pass"]
         and row["quantity"] == "two_electron_mean"),
        key=lambda row: row["E_exp_V"],
    )
    fig, ax = plt.subplots(figsize=(14, 6.3), layout="constrained")
    for index, row in enumerate(rows):
        ax.hlines(index, row["E_calc_V"], row["E_exp_V"], color="#a0a0a0", linewidth=1.6)
    for field, label, color, marker in (("E_exp_V", "Measured", NEUTRAL, "o"),
                                        ("E_calc_V", "Calculated", FIRST, "s")):
        ax.scatter([row[field] for row in rows], range(len(rows)),
                   color=color, marker=marker, s=115, zorder=3, label=label)
    ax.set(yticks=range(len(rows)), yticklabels=[PUBLISHED_VIOLOGENS[row["id"]] for row in rows],
           ylim=(len(rows) - 0.5, -0.5), xlabel="Two-electron mean potential vs SHE (V)",
           title="Two-electron means for published viologens")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncols=2, frameon=False)
    grid_x(ax)
    save(fig, directory, "published_viologen_means")



def plot_published_wave_gaps(comparisons, directory):
    by_step = {
        (row["id"], row["quantity"]): row for row in comparisons
        if row["thermal_qc_pass"] and row["id"] in PUBLISHED_VIOLOGENS and row["quantity"] in ("E1", "E2")
    }
    rows = []
    for key, label in PUBLISHED_VIOLOGENS.items():
        if (key, "E1") in by_step and (key, "E2") in by_step:
            first, second = by_step[key, "E1"], by_step[key, "E2"]
            rows.append((label, first["E_exp_V"] - second["E_exp_V"], first["E_calc_V"] - second["E_calc_V"]))
    if not rows:
        return
    rows.sort(key=lambda row: row[1])
    labels, measured, calculated = zip(*rows)

    fig, ax = plt.subplots(figsize=(14, 6.5), layout="constrained")
    y = range(len(rows))
    ax.hlines(y, measured, calculated, color="#a0a0a0", linewidth=1.6)
    for values, name, color, marker in ((measured, "Measured", NEUTRAL, "o"),
                                        (calculated, "Calculated", FIRST, "s")):
        ax.scatter(values, y, color=color, marker=marker, s=115, zorder=3, label=name)
    ax.set(yticks=y, yticklabels=labels, ylim=(len(rows) - 0.5, -0.5),
           xlabel="First minus second reduction potential (V)", title="Wave separation in published viologens")
    ax.set_xlim(min(measured + calculated) - 0.06, max(measured + calculated) + 0.06)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncols=2, frameon=False)
    grid_x(ax)
    save(fig, directory, "published_viologen_wave_gaps")


def plot_pcet(aqueous, pH, directory):
    fig, ax = plt.subplots(figsize=(11.5, 7.0), layout="constrained")
    field = f"pcet_pH_{pH}_V"
    points = {key: row for key, row in aqueous["candidates"].items() if field in row}
    front = sorted((points[key] for key in aqueous["pcet_front_within_water_window_by_pH"][str(pH)]),
                   key=lambda row: row[field])
    ax.plot([r[field] for r in front], [r["capacity_mAh_g"] for r in front],
            color="#999999", linewidth=1.2)
    her, _ = aqueous["water_window_V_by_pH"][str(pH)]
    ax.axvline(her, color=NEUTRAL, linestyle="--", linewidth=1.3, label="Ideal hydrogen-evolution line")
    for key, row in points.items():
        label, family = GRAFT_LABELS[key]
        potential, capacity = row[field], row["capacity_mAh_g"]
        ax.scatter(potential, capacity, s=125, color=COLORS[family], edgecolor="#333333", zorder=3)
        offset = (-12, 10) if key == "graft_aq_lawsone" else (12, -9)
        ax.annotate(label, (potential, capacity), xytext=offset, textcoords="offset points",
                    ha="right" if offset[0] < 0 else "left", va="bottom" if offset[1] > 0 else "top")
    ax.set(xlim=(-0.49, 0.105) if pH == 7 else (-0.89, -0.26),
           ylim=(150, 193) if pH == 7 else (156, 177), title=f"Grafted PCET motifs at pH {pH}",
           xlabel="Overall reduction potential vs SHE (V)", ylabel="Two-electron capacity (mAh/g)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.50, -0.15), frameon=False)
    grid_xy(ax)
    save(fig, directory, f"grafted_pcet_ph{pH}")


def plot_viologen_ladder(aqueous, directory):
    candidates = [(key, row) for key, row in aqueous["candidates"].items() if "E1_V" in row]
    fig, ax = plt.subplots(figsize=(12, 5.7), layout="constrained")
    her = aqueous["water_window_V_by_pH"]["7"][0]
    ax.axvline(her, color=NEUTRAL, linestyle="--", linewidth=1.3, label="Ideal hydrogen-evolution line")
    for index, (_, row) in enumerate(candidates):
        ax.hlines(index, row["E2_V"], row["E1_V"], color="#a0a0a0", linewidth=2)
    for field, label, color, marker in (("E1_V", "First reduction", FIRST, "o"),
                                        ("E2_V", "Second reduction", SECOND, "s")):
        ax.scatter([row[field] for _, row in candidates], range(len(candidates)),
                   color=color, marker=marker, s=120, zorder=3, label=label)
    ax.set(yticks=range(len(candidates)), yticklabels=[GRAFT_LABELS[key][0] for key, _ in candidates],
           ylim=(len(candidates) - 0.45, -0.55), xlim=(-1.45, -0.32),
           xlabel="Reduction potential vs SHE (V)", title="Two-step reduction of viologen grafts at pH 7")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.19), ncols=2, frameon=False)
    grid_x(ax)
    save(fig, directory, "grafted_viologen_steps")


def plot_counterions(counterion, directory):
    conditions = {
        "mv_water": ("Methyl viologen", "chloride in water"),
        "bq_mecn": ("1,4-Benzoquinone", "tetramethylammonium in MeCN"),
        "dmeoept_mecn": ("Dimethoxyphenothiazine", "hexafluorophosphate in MeCN"),
        "bmepz_mecn": ("Bis(2-methoxyethyl)dihydrophenazine", "hexafluorophosphate in MeCN"),
    }
    labels = {key: f"{name}\n{counterion[key]['concentration_M']:g} M {salt}"
              for key, (name, salt) in conditions.items()}
    fig, ax = plt.subplots(figsize=(13, 7.3), layout="constrained")
    ax.axvline(0, color="#999999", linewidth=1.3)
    for step, color, marker, offset in ((1, FIRST, "o", -0.17), (2, SECOND, "s", 0.17)):
        y = [index + offset for index in range(len(labels))]
        values = [counterion[key][f"E{step}_shift_mV"] for key in labels]
        ax.scatter(values, y, color=color, marker=marker, s=100, label=f"Step {step}", zorder=3)
        for value, position in zip(values, y):
            label = "≈0" if abs(value) < 0.01 else f"{value:+.2f}".replace("-", "−")
            ax.annotate(label, (value, position), xytext=(11, 0), textcoords="offset points",
                        va="center")
    ax.set(yticks=range(len(labels)), yticklabels=list(labels.values()),
           ylim=(len(labels) - 0.5, -0.5), xlim=(-2.0, 9.2),
           xlabel="Potential shift from contact pairing (mV)", title="Explicit counterion sensitivity")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), ncols=2, frameon=False)
    grid_x(ax)
    save(fig, directory, "counterion_potential_shifts")


def plot_grafting(grafting, directory):
    fig, ax = plt.subplots(figsize=(13, 8.2), layout="constrained")
    order = list(GRAFT_LABELS)
    ax.axvline(0, color=NEUTRAL, linewidth=1.3)
    for solvent, color, marker, offset in (
        ("water", FIRST, "o", -0.13), ("acetonitrile", SECOND, "s", 0.13),
    ):
        values = [grafting[solvent][key]["relative_delta_G_kJ_mol"] for key in order]
        ax.scatter(values, [index + offset for index in range(len(order))],
                   color=color, marker=marker, s=100,
                   label="Water" if solvent == "water" else "Acetonitrile", zorder=3)
    ax.axhline(4.5, color="#999999", linestyle="--", linewidth=1.0)
    ax.set(yticks=range(len(order)), yticklabels=[
        "Lawsone (reference)" if key == "graft_aq_lawsone"
        else "1-Methyl-4,4′-bipyridinium (reference)" if key == "graft_aq_mv"
        else GRAFT_LABELS[key][0] for key in order
    ], ylim=(len(order) - 0.5, -0.5), xlim=(-55, 12),
           xlabel="Grafting ΔΔG vs route reference (kJ/mol)", title="Local Merrifield grafting free energies")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), ncols=2, frameon=False)
    grid_x(ax)
    save(fig, directory, "grafting_free_energies")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DEFAULT_DATA)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    data = json.loads(args.data.read_text())
    if data["schema_version"] != 1:
        parser.error("Unsupported figure-data version")
    apply_style()
    plot_published_parity(data["published_comparisons"], args.output_dir)
    plot_published_means(data["published_comparisons"], args.output_dir)
    plot_published_wave_gaps(data["published_comparisons"], args.output_dir)
    for pH in (7, 14):
        plot_pcet(data["aqueous"], pH, args.output_dir)
    plot_viologen_ladder(data["aqueous"], args.output_dir)
    plot_counterions(data["counterion"], args.output_dir)
    plot_grafting(data["grafting"], args.output_dir)


if __name__ == "__main__":
    main()
