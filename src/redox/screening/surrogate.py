"""Tier-1 UMA surrogate calibration and Pareto-margin + family-anchor promotion.

Fits per-charge-pair linear models mapping gas-phase UMA energy differences
(E_O - E_R) to solvated DFT redox potentials (E vs Fc), reports leave-one-out
(LOO) validation metrics honestly per couple, and promotes candidates to Tier-2
DFT using two safeguards against false negatives:
  1. Wide Pareto margin (±margin_V, default 0.30 V) on separate anolyte and
     catholyte fronts (never a weighted-sum score).
  2. Per-family diversity anchor (min_per_family, default 2) so no novel
     scaffold family can be silently pruned by a systematic solvation offset.

No candidate is ever admitted to a reported Pareto front on UMA alone: Tier-1
only selects which enumerated candidates advance to full solvated DFT + QC.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import numpy as np

from redox.core.common import ROOT, UMA
from redox.screening.pareto import raw_pareto_front

DEFAULT_SCORED_CSV = ROOT / "data/manuscript/full_pool_scored_legacyG_MeCN_TBAPF6.csv"


def _load_uma_charge_energies(gid: str, uma_root: Path = UMA) -> dict[int, float]:
    udir = Path(uma_root) / gid
    if not udir.is_dir():
        return {}
    out: dict[int, float] = {}
    for sj in udir.glob("*/result.json"):
        try:
            d = json.loads(sj.read_text())
        except (OSError, ValueError):
            continue
        if d.get("energy_eV") is not None and d.get("charge") is not None:
            out[int(d["charge"])] = float(d["energy_eV"])
    return out


def _extract_training_couples(scored_csv: Path, uma_root: Path = UMA) -> list[dict]:
    rows = list(csv.DictReader(Path(scored_csv).open(newline="")))
    couples = []
    for r in rows:
        gid = (r.get("id") or "").strip()
        if not gid or gid.endswith("_control"):
            continue
        try:
            n_e = int(float(r.get("n", 0)))
        except (TypeError, ValueError):
            continue
        if n_e < 2:
            continue
        ustates = _load_uma_charge_energies(gid, uma_root=uma_root)
        parts = [p.strip() for p in (r.get("E_couples") or "").split(";") if p.strip()]
        qs = sorted(ustates.keys(), reverse=True)
        if len(qs) < 3 or len(parts) != 2:
            continue
        try:
            vals = [float(p) for p in parts]
        except ValueError:
            continue
        pool = (r.get("pool") or "").strip().lower()
        if pool == "catholyte":
            vals_sorted = sorted(vals)  # E1 (+1/0) < E2 (+2/+1)
            pairs = [((1, 0), vals_sorted[0]), ((2, 1), vals_sorted[1])]
        else:
            vals_sorted = sorted(vals, reverse=True)  # E1 > E2
            pairs = [((qs[0], qs[1]), vals_sorted[0]), ((qs[1], qs[2]), vals_sorted[1])]
        for (qO, qR), e_val in pairs:
            if qO in ustates and qR in ustates:
                couples.append(dict(
                    id=gid,
                    pool=pool,
                    family=r.get("family", ""),
                    pair=f"{qO}/{qR}",
                    dE_uma=ustates[qO] - ustates[qR],
                    E_dft=e_val,
                    cap=float(r["cap_active_mAh_g"]),
                ))
    return couples


def _fit_loo_linear(items: list[dict]) -> dict | None:
    """Fit a linear model and compute leave-one-out (LOO) metrics on a list of couple dicts."""
    if len(items) < 2:
        return None
    xs = np.array([it["dE_uma"] for it in items], dtype=float)
    ys = np.array([it["E_dft"] for it in items], dtype=float)
    slope, intercept = np.polyfit(xs, ys, 1)
    loo_errs = []
    loo_preds = []
    loo_pairs = []
    for i, it in enumerate(items):
        mask = np.arange(len(items)) != i
        if mask.sum() < 2:
            continue
        s_i, b_i = np.polyfit(xs[mask], ys[mask], 1)
        yhat = float(s_i * xs[i] + b_i)
        loo_preds.append(yhat)
        loo_errs.append(yhat - ys[i])
        loo_pairs.append((it["id"], yhat))
    errs = np.array(loo_errs, dtype=float)
    r_val = float(np.corrcoef(ys[:len(loo_preds)], loo_preds)[0, 1]) if len(loo_preds) >= 2 else float("nan")
    return dict(
        n=len(items),
        slope=float(slope),
        intercept=float(intercept),
        loo_mae_V=float(np.mean(np.abs(errs))) if len(errs) else None,
        loo_rmse_V=float(np.sqrt(np.mean(errs ** 2))) if len(errs) else None,
        loo_r=r_val,
        _loo_pairs=loo_pairs,
    )


def fit_uma_surrogate(scored_csv: Path = DEFAULT_SCORED_CSV, uma_root: Path = UMA) -> dict:
    """Fit per-charge-pair linear models and compute both pooled and within-pool LOO metrics.

    Reporting within-pool LOO metrics alongside pooled charge-pair fits is essential because
    +1/0 and +2/+1 couples pool viologen anolytes (~-0.8 V) with catholytes (~+0.5 V),
    which can inflate pooled Pearson r via two-cluster separation.
    """
    couples = _extract_training_couples(scored_csv, uma_root=uma_root)
    by_pair: dict[str, list[dict]] = {}
    by_pool_pair: dict[str, list[dict]] = {}
    for c in couples:
        by_pair.setdefault(c["pair"], []).append(c)
        by_pool_pair.setdefault(f"{c['pool']}:{c['pair']}", []).append(c)

    models: dict[str, dict] = {}
    loo_by_gid: dict[str, list[float]] = {}
    for pair_key, items in sorted(by_pair.items()):
        fit = _fit_loo_linear(items)
        if fit is None:
            continue
        for gid, yhat in fit.pop("_loo_pairs"):
            loo_by_gid.setdefault(gid, []).append(yhat)
        models[pair_key] = fit

    within_pool_models: dict[str, dict] = {}
    for pp_key, items in sorted(by_pool_pair.items()):
        fit = _fit_loo_linear(items)
        if fit is None:
            continue
        fit.pop("_loo_pairs", None)
        within_pool_models[pp_key] = fit

    return dict(
        scored_csv=str(scored_csv),
        couples_used=len(couples),
        pair_models=models,
        within_pool_models=within_pool_models,
        loo_mean_by_gid={gid: float(np.mean(vs)) for gid, vs in loo_by_gid.items() if len(vs) == 2},
    )


def evaluate_prospective_accuracy(
    tier2_csv: Path,
    surrogate: dict,
    *,
    uma_root: Path = UMA,
) -> dict:
    """Evaluate prospective accuracy of the Tier-1 UMA surrogate on newly scored DFT candidates."""
    rows = list(csv.DictReader(Path(tier2_csv).open(newline="")))
    per_cand = []
    by_family: dict[str, list[float]] = {}
    for r in rows:
        gid = (r.get("id") or "").strip()
        pool = (r.get("pool") or "").strip().lower()
        fam = (r.get("family") or "").strip()
        if not gid or pool not in ("anolyte", "catholyte"):
            continue
        pred = predict_candidate_potential(gid, pool, surrogate, uma_root=uma_root)
        if pred is None:
            continue
        try:
            e1_dft = float(r["E1_V"])
            e2_dft = float(r["E2_V"])
        except (KeyError, TypeError, ValueError):
            continue
        e_mean_dft = 0.5 * (e1_dft + e2_dft)
        err = pred["E_pred"] - e_mean_dft
        per_cand.append(dict(
            id=gid, pool=pool, family=fam,
            E_pred_V=round(pred["E_pred"], 4),
            E_dft_2e_mean_V=round(e_mean_dft, 4),
            error_V=round(err, 4),
        ))
        by_family.setdefault(fam, []).append(err)

    errs = np.array([x["error_V"] for x in per_cand], dtype=float)
    fam_summary = {
        fam: dict(
            n=len(vs),
            mae_V=round(float(np.mean(np.abs(vs))), 4),
            bias_V=round(float(np.mean(vs)), 4),
        )
        for fam, vs in sorted(by_family.items())
    }
    return dict(
        n=len(per_cand),
        mae_V=round(float(np.mean(np.abs(errs))), 4) if len(errs) else None,
        rmse_V=round(float(np.sqrt(np.mean(errs ** 2))), 4) if len(errs) else None,
        bias_V=round(float(np.mean(errs)), 4) if len(errs) else None,
        r=round(float(np.corrcoef([x["E_dft_2e_mean_V"] for x in per_cand],
                                  [x["E_pred_V"] for x in per_cand])[0, 1]), 4) if len(per_cand) >= 2 else None,
        by_family=fam_summary,
        candidates=per_cand,
    )


def predict_candidate_potential(
    gid: str,
    pool: str,
    surrogate: dict,
    *,
    uma_root: Path = UMA,
) -> dict | None:
    """Predict E_mean (V vs Fc) from stored UMA energies using the fitted pair models."""
    ustates = _load_uma_charge_energies(gid, uma_root=uma_root)
    qs = sorted(ustates.keys(), reverse=True)
    if len(qs) < 3:
        return None
    pairs = [(1, 0), (2, 1)] if pool == "catholyte" else [(qs[0], qs[1]), (qs[1], qs[2])]
    pair_models = surrogate["pair_models"]
    preds = []
    for qO, qR in pairs:
        key = f"{qO}/{qR}"
        if key not in pair_models or qO not in ustates or qR not in ustates:
            return None
        m = pair_models[key]
        dE = ustates[qO] - ustates[qR]
        preds.append(float(m["slope"] * dE + m["intercept"]))
    return dict(id=gid, pool=pool, E_pred=float(np.mean(preds)), E_couples_pred=preds)


def select_for_dft(
    candidates: list[dict],
    *,
    pool: str,
    margin_V: float = 0.30,
    min_per_family: int = 2,
) -> dict:
    """Promote candidates within ±margin_V of the predicted Pareto front + family anchors.

    Each candidate dict requires: id, E (predicted E_mean), cap (mAh/g), and optionally family.
    Anolyte and catholyte pools are always evaluated separately; no weighted-sum score.
    """
    if pool not in ("anolyte", "catholyte"):
        raise ValueError(f"pool must be 'anolyte' or 'catholyte', got {pool!r}")
    if margin_V < 0:
        raise ValueError("margin_V must be non-negative")
    if min_per_family < 0:
        raise ValueError("min_per_family must be non-negative")

    front = raw_pareto_front(candidates, pool=pool, e_key="E", cap_key="cap")
    front_ids = {c["id"] for c in front}
    reasons: dict[str, list[str]] = {}

    for c in candidates:
        cid = c["id"]
        if cid in front_ids:
            reasons.setdefault(cid, []).append("pareto_front")
            continue
        beaten = False
        for f in front:
            cap_ok = float(f["cap"]) >= float(c["cap"])
            v_better = (
                float(f["E"]) <= float(c["E"]) - margin_V
                if pool == "anolyte"
                else float(f["E"]) >= float(c["E"]) + margin_V
            )
            if cap_ok and v_better:
                beaten = True
                break
        if not beaten:
            reasons.setdefault(cid, []).append(f"within_margin_{margin_V:.2f}V")

    # Per-family diversity anchor: guarantee at least min_per_family best-voltage
    # candidates per family survive so a novel scaffold's solvation offset never
    # causes the entire family to be pruned before DFT calibration.
    if min_per_family > 0:
        by_fam: dict[str, list[dict]] = {}
        for c in candidates:
            fam = (c.get("family") or "").strip()
            if fam:
                by_fam.setdefault(fam, []).append(c)
        for fam, members in by_fam.items():
            # Rank within family by favorable voltage first, then capacity
            ordered = sorted(
                members,
                key=lambda x: (float(x["E"]) if pool == "anolyte" else -float(x["E"]), -float(x["cap"])),
            )
            for m in ordered[:min_per_family]:
                reasons.setdefault(m["id"], []).append("family_anchor")

    promoted = [c["id"] for c in candidates if c["id"] in reasons]
    pruned = [c["id"] for c in candidates if c["id"] not in reasons]
    return dict(
        pool=pool,
        margin_V=margin_V,
        min_per_family=min_per_family,
        total=len(candidates),
        pareto_front=[c["id"] for c in front],
        promoted=promoted,
        pruned=pruned,
        reasons=reasons,
    )


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--scored-csv", type=Path, default=DEFAULT_SCORED_CSV)
    ap.add_argument("--uma-root", type=Path, default=UMA)
    ap.add_argument("--margin", type=float, default=0.30)
    ap.add_argument("--min-per-family", type=int, default=2)
    args = ap.parse_args(argv)
    model = fit_uma_surrogate(args.scored_csv, uma_root=args.uma_root)
    print(json.dumps(dict(couples_used=model["couples_used"], pair_models=model["pair_models"]), indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
