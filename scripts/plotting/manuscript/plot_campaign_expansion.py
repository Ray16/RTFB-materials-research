#!/usr/bin/env python
"""Publication-grade 18pt Arial analysis figures for the multi-tier expanded campaign.

Generates one-panel-per-file 300 dpi PNG figures adhering to STYLE_CONTRACT.md:
  1. tier1_surrogate_parity.png   — LOO UMA surrogate parity vs DFT across charge couples
  2. expanded_catholyte_space.png — Catholyte Pareto space (DFT pool + Tier-1/2 expansion)
  3. expanded_anolyte_space.png   — Anolyte Pareto space (DFT pool + Tier-1/2 expansion)

Usage:
  PYTHONPATH=src python scripts/plotting/manuscript/plot_campaign_expansion.py \
      --campaign results/campaign_20261126 --out results/figures/campaign_20261126
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "scripts/plotting"))
sys.path.insert(0, str(ROOT / "src"))

from plot_style import BASE, C, FAM_COLOR, apply_style, grid_xy
from redox.screening import surrogate
from redox.screening.pareto import raw_pareto_front

FS = BASE  # 18 pt hard floor


def _fam_key(family: str) -> str:
    low = (family or "").lower()
    for key in FAM_COLOR:
        if key in low:
            return key
    if "pyridine" in low:
        return "viologen"
    return "fluorenone"


def _load_training_couples(scored_csv: Path, couples_csv: Path | None = None) -> list[dict]:
    import csv as _csv
    if couples_csv is not None and couples_csv.is_file():
        return [
            dict(
                id=r["id"],
                pool=r["pool"],
                family=r["family"],
                pair=r["pair"],
                dE_uma=float(r["dE_uma"]),
                E_dft=float(r["E_dft"]),
                cap=float(r["cap"]),
            )
            for r in _csv.DictReader(couples_csv.open(newline=""))
        ]
    return surrogate._extract_training_couples(scored_csv)


def _fit_from_couples(couples: list[dict]) -> dict:
    by_pair: dict[str, list[dict]] = {}
    by_pool_pair: dict[str, list[dict]] = {}
    for c in couples:
        by_pair.setdefault(c["pair"], []).append(c)
        by_pool_pair.setdefault(f"{c['pool']}:{c['pair']}", []).append(c)
    pair_models = {}
    for k, items in sorted(by_pair.items()):
        fit = surrogate._fit_loo_linear(items)
        if fit is not None:
            fit.pop("_loo_pairs", None)
            pair_models[k] = fit
    within_pool_models = {}
    for k, items in sorted(by_pool_pair.items()):
        fit = surrogate._fit_loo_linear(items)
        if fit is not None:
            fit.pop("_loo_pairs", None)
            within_pool_models[k] = fit
    return dict(pair_models=pair_models, within_pool_models=within_pool_models)


def plot_surrogate_parity(
    scored_csv: Path,
    out_png: Path,
    *,
    couples_csv: Path | None = None,
) -> None:
    apply_style()
    default_couples = ROOT / "data/manuscript/uma_surrogate_training_couples.csv"
    couples = _load_training_couples(
        scored_csv,
        couples_csv if couples_csv is not None else (default_couples if default_couples.is_file() else None),
    )
    model = _fit_from_couples(couples)
    by_pair = {}
    for c in couples:
        by_pair.setdefault(c["pair"], []).append(c)

    fig, ax = plt.subplots(figsize=(11.0, 10.5))
    pair_style = {
        "2/1": ("+2/+1", "#762A83", "^"),
        "1/0": ("+1/0", "#E69F00", "o"),
        "0/-1": ("0/−1", "#0072B2", "s"),
        "-1/-2": ("−1/−2", "#009E73", "D"),
    }
    all_x, all_y = [], []
    for pair_key, (lbl, col, mk) in pair_style.items():
        items = by_pair.get(pair_key, [])
        if len(items) < 2:
            continue
        xs = np.array([it["dE_uma"] for it in items], float)
        ys = np.array([it["E_dft"] for it in items], float)
        yhats = []
        for i in range(len(items)):
            mask = np.arange(len(items)) != i
            s_i, b_i = np.polyfit(xs[mask], ys[mask], 1)
            yhats.append(float(s_i * xs[i] + b_i))
        yhats = np.array(yhats)
        all_x.extend(ys.tolist())
        all_y.extend(yhats.tolist())
        pm = model["pair_models"][pair_key]
        ax.scatter(
            ys, yhats, s=75, color=col, marker=mk, alpha=0.82,
            edgecolors="white", linewidths=0.7, zorder=4,
            label=f"{lbl} (n={pm['n']}, r={pm['loo_r']:.2f}, MAE={pm['loo_mae_V']:.2f} V)",
        )

    lo = min(all_x + all_y) - 0.25
    hi = max(all_x + all_y) + 0.25
    ax.fill_between([lo, hi], [lo - 0.30, hi - 0.30], [lo + 0.30, hi + 0.30],
                    color="#B8C0C8", alpha=0.25, lw=0, zorder=1, label="±0.30 V promotion margin")
    ax.plot([lo, hi], [lo, hi], color="#222222", lw=1.8, zorder=2)

    # Annotate within-pool catholyte LOO explicitly to avoid two-cluster correlation ambiguity
    wp = model.get("within_pool_models") or {}
    c10 = wp.get("catholyte:1/0")
    c21 = wp.get("catholyte:2/1")
    if c10 and c21:
        note = (
            "Within-catholyte LOO (n=6):\n"
            f"  +1/0: r={c10['loo_r']:.3f}, MAE={c10['loo_mae_V']:.2f} V\n"
            f"  +2/+1: r={c21['loo_r']:.2f}, MAE={c21['loo_mae_V']:.2f} V"
        )
        ax.text(
            0.03, 0.96, note, transform=ax.transAxes, va="top", ha="left",
            fontsize=FS - 2,
            bbox=dict(boxstyle="round,pad=0.4", facecolor="white", edgecolor="#BBBBBB", alpha=0.95),
            zorder=6,
        )

    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_aspect("equal")
    grid_xy(ax, alpha=0.35)
    ax.set_xlabel(r"DFT+SMD potential, $E$ vs Fc/Fc$^+$ (V)", fontsize=FS)
    ax.set_ylabel(r"LOO UMA surrogate potential, $E_{\mathrm{pred}}$ vs Fc/Fc$^+$ (V)", fontsize=FS)
    ax.set_title("Tier-1 UMA-S-1.2.1 surrogate accuracy (leave-one-out)", fontsize=FS + 2, pad=14)
    ax.legend(loc="lower right", fontsize=FS - 1, framealpha=0.95)
    fig.tight_layout()
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=300)
    plt.close(fig)


def plot_expanded_pool(ledger: dict, pool: str, out_png: Path) -> None:
    import csv as _csv
    apply_style()
    fig, ax = plt.subplots(figsize=(14.5, 10.5))

    # Load harmonized DFT+SMD potentials (matched xTB-tier Fc = 4.3553 V)
    dft_pts, dft_borderline, uma_prom, uma_pruned = [], [], [], []
    scored_ids = set()
    base_csv = ROOT / "data/manuscript/full_pool_scored_legacyG_MeCN_TBAPF6.csv"
    t2_csv = ROOT / "data/manuscript/expanded_tier2_scored_2026-11-27.csv"
    for r in _csv.DictReader(base_csv.open(newline="")):
        gid = r["id"].strip()
        if r.get("pool") != pool or gid.endswith("_control") or int(float(r.get("n", 0))) < 2:
            continue
        scored_ids.add(gid)
        dft_pts.append(dict(id=gid, E=float(r["E_mean"]), cap=float(r["cap_active_mAh_g"]), family=r.get("family", "")))
    if t2_csv.exists():
        for r in _csv.DictReader(t2_csv.open(newline="")):
            gid = r["id"].strip()
            if r.get("pool") != pool or r.get("qc_status", "").startswith("HELD"):
                continue
            scored_ids.add(gid)
            n_use = int(r["n_usable"])
            e1, e2 = float(r["E1_V"]), float(r["E2_V"])
            cap_use = float(r["cap_usable_mAh_g"])
            if n_use == 2:
                dft_pts.append(dict(id=gid, E=float(r["E_mean_usable_V"]), cap=cap_use, family=r.get("family", "")))
            elif "borderline" in r.get("qc_status", ""):
                # Plot borderline-E2 catholytes at their 2e mean & 2e capacity as hollow diamonds
                dft_borderline.append(dict(id=gid, E=0.5 * (e1 + e2), cap=cap_use * 2.0, family=r.get("family", "")))

    for gid, rec in ledger["candidates"].items():
        if rec.get("pool") != pool or gid.endswith("_control") or gid in scored_ids:
            continue
        cap = rec.get("cap_active_mAh_g")
        if cap is None or rec.get("uma_E_pred") is None:
            continue
        pt = dict(id=gid, E=float(rec["uma_E_pred"]), cap=float(cap), family=rec.get("family", ""))
        if rec.get("tier") == "tier1_promoted":
            uma_prom.append(pt)
        else:
            uma_pruned.append(pt)

    seen_fams = set()
    for pt in uma_pruned:
        ax.scatter(pt["E"], pt["cap"], s=65, color="#BDBDBD", marker="x", alpha=0.60, linewidths=1.5, zorder=2)
    for pt in uma_prom:
        fk = _fam_key(pt["family"])
        seen_fams.add((fk, pt["family"]))
        ax.scatter(pt["E"], pt["cap"], s=105, facecolors="none", edgecolors=FAM_COLOR[fk],
                   marker="o", linewidths=2.0, zorder=4)
    for pt in dft_borderline:
        fk = _fam_key(pt["family"])
        seen_fams.add((fk, pt["family"]))
        ax.scatter(pt["E"], pt["cap"], s=115, facecolors="none", edgecolors=FAM_COLOR[fk],
                   marker="D", linewidths=2.2, zorder=5)
    for pt in dft_pts:
        fk = _fam_key(pt["family"])
        seen_fams.add((fk, pt["family"]))
        ax.scatter(pt["E"], pt["cap"], s=115, color=FAM_COLOR[fk], edgecolors="white",
                   linewidths=0.8, marker="o", alpha=0.92, zorder=6)

    if dft_pts:
        front = raw_pareto_front(dft_pts, pool=pool)
        front_sorted = sorted(front, key=lambda r: r["E"])
        ax.plot([r["E"] for r in front_sorted], [r["cap"] for r in front_sorted],
                color="#222222", lw=2.2, ls="--", zorder=7)

    # Callout annotations for key catholyte leads
    if pool == "catholyte":
        callouts = {
            "hyp_poz_mb_unsub": ("POZ (unsub.)", (-0.22, 6)),
            "enum_poz_3cn": ("3-CN-POZ", (-0.22, 7)),
            "hyp_ptz_37difluoro": ("3,7-diF-PTZ\n(blocked)", (-0.22, -12)),
            "enum_dmpz_27cn_me": ("2,7-diCN-DMPZ", (-0.06, -15)),
            "exp_ptz_37dimethoxy": ("3,7-diOMe-PTZ\n(baseline)", (-0.30, -9)),
        }
        pt_map = {p["id"]: p for p in dft_pts}
        for cid, (txt, (dx, dy)) in callouts.items():
            if cid in pt_map:
                p = pt_map[cid]
                ax.annotate(
                    txt, xy=(p["E"], p["cap"]), xytext=(p["E"] + dx, p["cap"] + dy),
                    fontsize=FS - 3, fontweight="bold", color="#222222",
                    arrowprops=dict(arrowstyle="-", color="#666666", lw=1.1),
                    zorder=8,
                )

    grid_xy(ax, alpha=0.35)
    ax.set_xlabel(r"Redox potential, $E$ vs Fc/Fc$^+$ (V, matched xTB tier)", fontsize=FS)
    ax.set_ylabel(r"Usable 2e$^-$ capacity (mAh g$^{-1}$, active mass)", fontsize=FS)
    role_title = "Catholyte (p-type, oxidation)" if pool == "catholyte" else "Anolyte (n-type, reduction)"
    ax.set_title(f"Expanded {role_title} design space", fontsize=FS + 2, pad=14)

    handles = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=FAM_COLOR[fk], markersize=11, label=fam)
        for fk, fam in sorted(seen_fams, key=lambda x: x[1])
    ]
    handles += [
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#444444", markersize=11, label=r"DFT+SMD 2e ($E_2 \leq 2.0$ V)"),
        Line2D([0], [0], marker="D", color="w", markerfacecolor="none", markeredgecolor="#444444",
               markeredgewidth=2.2, markersize=10, label=r"DFT+SMD borderline ($2.0 < E_2 \leq 2.4$ V)"),
        Line2D([0], [0], marker="x", color="#999999", lw=0, markersize=10, label="Tier-1 UMA pruned"),
        Line2D([0], [0], color="#222222", lw=2.2, ls="--", label="Strict 2e DFT Pareto front"),
    ]
    ax.legend(handles=handles, loc="upper left", fontsize=FS - 2, framealpha=0.94, ncol=2 if len(handles) > 8 else 1)
    fig.tight_layout()
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=300)
    plt.close(fig)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--campaign", type=Path, default=ROOT / "results/campaign_20261126")
    ap.add_argument("--out", type=Path, default=ROOT / "results/figures/campaign_20261126")
    args = ap.parse_args(argv)
    ledger = json.loads((args.campaign / "ledger.json").read_text())
    scored_csv = Path(ledger["scored_csv"])
    if not scored_csv.is_absolute():
        scored_csv = ROOT / scored_csv
    plot_surrogate_parity(scored_csv, args.out / "tier1_surrogate_parity.png")
    plot_expanded_pool(ledger, "catholyte", args.out / "expanded_catholyte_space.png")
    plot_expanded_pool(ledger, "anolyte", args.out / "expanded_anolyte_space.png")
    print("wrote campaign figures to", args.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
