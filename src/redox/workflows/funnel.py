"""Coherent multi-tier screening pipeline (Tier 0 -> Tier 1 UMA -> Tier 2 Fast DFT -> Tier 3 Confirmation).

Replaces scattered per-batch scripts with one canonical campaign ledger
(`<campaign>/ledger.json`) that reconciles every candidate's live status across
`library/`, `calcs/uma/`, `calcs/dft/`, and the scored pool, and dispatches
each tier through the maintained `gpu_reserve` + `motifs` + `surrogate` stack.

Anolyte and catholyte pools remain strictly separate (no weighted-sum score).
All execution commands default to a read-only plan unless `--execute` is passed.
"""
from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys
import time

from redox.core.common import DFT, LIBRARY, ROOT, UMA
from redox.core.io import atomic_write_json
from redox.execution.resources import GATE
from redox.screening import surrogate, targeted_expansion as te
from redox.screening.pareto import raw_pareto_front


DEFAULT_SCORED_CSV = te.DEFAULT_SCORED_CSV


def _pool_from_family_or_states(family: str, states: list | None = None, e_mean: float | None = None) -> str:
    if e_mean is not None:
        return "anolyte" if e_mean < 0 else "catholyte"
    fam = (family or "").lower()
    if "p-type" in fam or any(k in fam for k in ("phenazine", "phenothiazine", "phenoxazine", "carbazole", "acridan", "dialkoxy")):
        return "catholyte"
    if states:
        charges = [int(s[1]) for s in states]
        if max(charges) > 0 and min(charges) == 0:
            # Viologens reduce (+2 -> +1 -> 0, n_e negative); catholytes oxidize (0 -> +1 -> +2, n_e positive)
            n_es = [int(s[3]) for s in states]
            if any(n > 0 for n in n_es):
                return "catholyte"
    return "anolyte"


def _candidate_disk_status(gid: str, expected_states: list[str], *,
                           lib_root: Path = LIBRARY, uma_root: Path = UMA, dft_root: Path = DFT) -> dict:
    conf_dir = lib_root / gid / "conformers"
    built = (
        (conf_dir.is_dir() and any(conf_dir.glob("*.xyz")))
        or (bool(expected_states) and all((lib_root / gid / f"{st}.xyz").is_file() for st in expected_states))
    )
    uma_done = bool(expected_states) and all((uma_root / gid / st / "result.json").is_file() for st in expected_states)
    dft_done = bool(expected_states) and all(
        (dft_root / gid / st / "result.json").is_file() and (dft_root / gid / st / "opt.xyz").is_file()
        for st in expected_states
    )
    native_done = bool(expected_states) and all(
        (dft_root / gid / st / "native_thermal").is_dir()
        and any((dft_root / gid / st / "native_thermal").glob("*.json"))
        for st in expected_states
    )
    return dict(built=built, uma_done=uma_done, dft_done=dft_done, native_done=native_done)


def init_ledger(
    campaign_dir: Path,
    *,
    scored_csv: Path = DEFAULT_SCORED_CSV,
    proposal_dirs: list[Path] | None = None,
    lib_root: Path = LIBRARY,
    uma_root: Path = UMA,
    dft_root: Path = DFT,
) -> dict:
    """Build or refresh the single canonical campaign ledger from scored pool + prepared batches."""
    campaign_dir = Path(campaign_dir).resolve()
    campaign_dir.mkdir(parents=True, exist_ok=True)
    ledger_path = campaign_dir / "ledger.json"
    existing = json.loads(ledger_path.read_text()) if ledger_path.is_file() else {}
    entries: dict[str, dict] = dict(existing.get("candidates") or {})

    # 1. Ingest scored pool
    if Path(scored_csv).is_file():
        with Path(scored_csv).open(newline="") as stream:
            for r in csv.DictReader(stream):
                gid = (r.get("id") or "").strip()
                if not gid:
                    continue
                e_mean = float(r["E_mean"])
                cap = float(r["cap_active_mAh_g"])
                pool = (r.get("pool") or _pool_from_family_or_states(r.get("family", ""), e_mean=e_mean)).lower()
                rec = entries.get(gid, {})
                rec.update(
                    id=gid,
                    name=r.get("name", gid),
                    family=r.get("family", ""),
                    pool=pool,
                    n_electrons=int(float(r.get("n", 2))),
                    cap_active_mAh_g=cap,
                    dft_E_mean=e_mean,
                    dft_E_couples=r.get("E_couples", ""),
                    source="scored_pool",
                    tier="tier2_dft_done",
                )
                entries[gid] = rec

    # 2. Ingest prepared expansion packets
    for pdir in (proposal_dirs or []):
        pdir = Path(pdir)
        designs_csv = pdir / "designs.csv"
        proposals_json = pdir / "proposals.json"
        prop_by_id = {}
        if proposals_json.is_file():
            for g in json.loads(proposals_json.read_text()):
                prop_by_id[g["id"]] = g
        if designs_csv.is_file():
            with designs_csv.open(newline="") as stream:
                for r in csv.DictReader(stream):
                    gid = (r.get("id") or "").strip()
                    if not gid:
                        continue
                    g = prop_by_id.get(gid, {})
                    states_raw = g.get("states") or json.loads(r.get("states", "[]"))
                    state_names = [s[0] for s in states_raw]
                    pool = _pool_from_family_or_states(r.get("family", ""), states=states_raw)
                    rec = entries.get(gid, {})
                    rec.setdefault("source", pdir.name)
                    rec.update(
                        id=gid,
                        name=r.get("name") or g.get("name", gid),
                        family=r.get("family") or g.get("family", ""),
                        pool=pool,
                        design_axis=r.get("design_axis") or g.get("design_axis", ""),
                        cap_active_mAh_g=float(r["cap_active_mAh_g"]),
                        mw_repeat_unit=float(r["mw_repeat_unit"]),
                        states=state_names,
                    )
                    entries[gid] = rec

    # 3. Reconcile live on-disk status for every entry with known states
    for gid, rec in entries.items():
        st_names = rec.get("states") or (["neu", "ox1", "ox2"] if rec.get("pool") == "catholyte" else ["neu", "red1", "red2"])
        disk = _candidate_disk_status(gid, st_names, lib_root=lib_root, uma_root=uma_root, dft_root=dft_root)
        rec["disk"] = disk
        if rec.get("dft_E_mean") is not None or disk["dft_done"]:
            rec["tier"] = "tier3_confirmed" if disk["native_done"] else "tier2_dft_done"
        elif rec.get("tier") in ("tier1_promoted", "tier1_pruned"):
            pass  # keep surrogate decision until DFT finishes
        elif disk["uma_done"]:
            rec["tier"] = "tier1_uma_done"
        elif disk["built"]:
            rec["tier"] = "tier0_built"
        else:
            rec["tier"] = "tier0_registered"

    # 4. Compute current separate DFT Pareto fronts (excluding mono-imide controls)
    for pool in ("anolyte", "catholyte"):
        pool_scored = [
            dict(id=gid, E=rec["dft_E_mean"], cap=rec["cap_active_mAh_g"])
            for gid, rec in entries.items()
            if rec.get("pool") == pool and rec.get("dft_E_mean") is not None
            and not gid.endswith("_control") and int(rec.get("n_electrons", 2)) >= 2
        ]
        front_ids = {r["id"] for r in raw_pareto_front(pool_scored, pool=pool)} if pool_scored else set()
        for gid, rec in entries.items():
            if rec.get("pool") == pool:
                rec["on_dft_pareto_front"] = gid in front_ids

    ledger = dict(
        schema=1,
        updated_at=time.strftime("%Y-%m-%dT%H:%M:%S"),
        scored_csv=str(scored_csv),
        candidates=entries,
    )
    atomic_write_json(ledger_path, ledger)
    return ledger


def summarize_ledger(ledger: dict) -> dict:
    cands = list(ledger["candidates"].values())
    return dict(
        total=len(cands),
        by_tier=dict(sorted(Counter(c["tier"] for c in cands).items())),
        by_pool=dict(sorted(Counter(c["pool"] for c in cands).items())),
        by_family=dict(sorted(Counter(c["family"] for c in cands).items())),
        dft_pareto_anolyte=sorted(c["id"] for c in cands if c.get("pool") == "anolyte" and c.get("on_dft_pareto_front")),
        dft_pareto_catholyte=sorted(c["id"] for c in cands if c.get("pool") == "catholyte" and c.get("on_dft_pareto_front")),
    )


def score_tier1_surrogate(
    campaign_dir: Path,
    *,
    margin_V: float = 0.30,
    min_per_family: int = 2,
    uma_root: Path = UMA,
) -> dict:
    """Fit UMA surrogate on scored DFT pool and promote/prune all UMA-completed Tier-1 candidates."""
    campaign_dir = Path(campaign_dir).resolve()
    ledger_path = campaign_dir / "ledger.json"
    ledger = json.loads(ledger_path.read_text())
    model = surrogate.fit_uma_surrogate(Path(ledger["scored_csv"]), uma_root=uma_root)

    decisions = {}
    for pool in ("anolyte", "catholyte"):
        pool_items = []
        for gid, rec in ledger["candidates"].items():
            if rec.get("pool") != pool:
                continue
            if rec.get("tier") in ("tier2_dft_done", "tier3_confirmed"):
                # Include scored DFT candidates as reference front anchors so new candidates
                # are judged against the real frontier too!
                if rec.get("dft_E_mean") is not None and not gid.endswith("_control") and int(rec.get("n_electrons", 2)) >= 2:
                    pool_items.append(dict(id=gid, E=rec["dft_E_mean"], cap=rec["cap_active_mAh_g"],
                                           family=rec.get("family", ""), already_dft=True))
                continue
            pred = surrogate.predict_candidate_potential(gid, pool, model, uma_root=uma_root)
            if pred is None:
                continue
            rec["uma_E_pred"] = round(pred["E_pred"], 4)
            rec["uma_E_couples_pred"] = [round(v, 4) for v in pred["E_couples_pred"]]
            pool_items.append(dict(id=gid, E=pred["E_pred"], cap=rec["cap_active_mAh_g"],
                                   family=rec.get("family", ""), already_dft=False))
        if not pool_items:
            continue
        sel = surrogate.select_for_dft(pool_items, pool=pool, margin_V=margin_V, min_per_family=min_per_family)
        promoted_set = set(sel["promoted"])
        new_promoted, new_pruned = [], []
        for item in pool_items:
            if item["already_dft"]:
                continue
            gid = item["id"]
            rec = ledger["candidates"][gid]
            if gid in promoted_set:
                rec["tier"] = "tier1_promoted"
                rec["promotion_reasons"] = sel["reasons"].get(gid, [])
                new_promoted.append(gid)
            else:
                rec["tier"] = "tier1_pruned"
                rec["promotion_reasons"] = []
                new_pruned.append(gid)
        decisions[pool] = dict(
            evaluated_new=len(new_promoted) + len(new_pruned),
            promoted_new=new_promoted,
            pruned_new=new_pruned,
        )

    ledger["updated_at"] = time.strftime("%Y-%m-%dT%H:%M:%S")
    ledger["surrogate_model"] = dict(couples_used=model["couples_used"], pair_models=model["pair_models"])
    atomic_write_json(ledger_path, ledger)
    return dict(surrogate=ledger["surrogate_model"], decisions=decisions)


def run_tier1_uma(
    campaign_dir: Path,
    gpus: list[int],
    *,
    execute: bool = False,
    threads: int = 2,
    host: str | None = None,
    python_bin: str | None = None,
    gate_bin: str | None = None,
) -> dict:
    """Plan or execute sharded UMA-S-1.2.1 screening for all `tier0_built` candidates."""
    campaign_dir = Path(campaign_dir).resolve()
    ledger = json.loads((campaign_dir / "ledger.json").read_text())
    pending = sorted(
        gid for gid, rec in ledger["candidates"].items()
        if rec.get("tier") == "tier0_built" and not (rec.get("disk") or {}).get("uma_done")
    )
    if not pending:
        return dict(pending=0, commands=[], executed=False)
    n_workers = max(1, len(gpus))
    shards = [pending[i::n_workers] for i in range(n_workers)]
    log_dir = campaign_dir / "tier1_uma_logs"
    py_exe = python_bin or sys.executable
    gate_exe = gate_bin or str(GATE)
    cmds = []
    for idx, shard_ids in enumerate(shards):
        if not shard_ids:
            continue
        gpu = gpus[idx] if idx < len(gpus) else "<gpu>"
        uma_cmd = [
            py_exe, "-m", "redox.backends.uma_current",
            "--stage", "uma", "--only", ",".join(shard_ids), "--device", "cuda",
        ]
        wrapped = [gate_exe, "run", str(gpu), "--", *uma_cmd]
        if host:
            env_prefix = (
                f"cd {shlex.quote(str(ROOT))} && "
                f"OMP_NUM_THREADS={threads} MKL_NUM_THREADS={threads} OPENBLAS_NUM_THREADS={threads} "
                f"PYTHONPATH={shlex.quote(str(ROOT / 'src'))} "
            )
            wrapped = ["ssh", "-o", "BatchMode=yes", host, env_prefix + shlex.join(wrapped)]
        cmds.append((idx, gpu, shard_ids, wrapped))

    if not execute:
        return dict(pending=len(pending), shards=len(cmds), commands=[shlex.join(c[3]) for c in cmds], executed=False)

    log_dir.mkdir(parents=True, exist_ok=True)
    env = dict(
        os.environ,
        PYTHONPATH=str(ROOT / "src"),
        OMP_NUM_THREADS=str(threads),
        MKL_NUM_THREADS=str(threads),
        OPENBLAS_NUM_THREADS=str(threads),
    )

    def _run_shard(item):
        idx, gpu, shard_ids, cmd = item
        log_path = log_dir / f"shard_{idx}_gpu{gpu}.log"
        with log_path.open("w") as stream:
            proc = subprocess.run(cmd, cwd=ROOT, env=env, stdout=stream, stderr=subprocess.STDOUT)
        return dict(shard=idx, gpu=gpu, count=len(shard_ids), returncode=proc.returncode, log=str(log_path))

    with ThreadPoolExecutor(max_workers=len(cmds)) as pool:
        results = list(pool.map(_run_shard, cmds))
    return dict(pending=len(pending), results=results, executed=True)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)

    p_init = sub.add_parser("init", help="Initialize or reconcile the unified campaign ledger")
    p_init.add_argument("--out", type=Path, required=True)
    p_init.add_argument("--scored-csv", type=Path, default=DEFAULT_SCORED_CSV)
    p_init.add_argument("--proposals", type=Path, action="append", default=[])

    p_stat = sub.add_parser("status", help="Summarize candidate counts per tier and Pareto fronts")
    p_stat.add_argument("--out", type=Path, required=True)

    p_t1 = sub.add_parser("tier1", help="Plan or execute Tier-1 UMA screening on tier0_built candidates")
    p_t1.add_argument("--out", type=Path, required=True)
    p_t1.add_argument("--gpu", default="0", help="Comma-separated GPU indices")
    p_t1.add_argument("--host", default=None, help="Optional remote Lambda host (via ssh + gpu_reserve)")
    p_t1.add_argument("--python", dest="python_bin", default=None, help="Optional Python executable path on remote host")
    p_t1.add_argument("--gate", dest="gate_bin", default=None, help="Optional gpu_reserve path on remote host")
    p_t1.add_argument("--threads", type=int, default=2)
    p_t1.add_argument("--execute", action="store_true")

    p_score = sub.add_parser("score-tier1", help="Fit UMA surrogate and promote/prune Tier-1 candidates")
    p_score.add_argument("--out", type=Path, required=True)
    p_score.add_argument("--margin", type=float, default=0.30)
    p_score.add_argument("--min-per-family", type=int, default=2)

    args = ap.parse_args(argv)
    if args.cmd == "init":
        ledger = init_ledger(args.out, scored_csv=args.scored_csv, proposal_dirs=args.proposals)
        print(json.dumps(summarize_ledger(ledger), indent=2))
    elif args.cmd == "status":
        ledger = json.loads((args.out / "ledger.json").read_text())
        print(json.dumps(summarize_ledger(ledger), indent=2))
    elif args.cmd == "tier1":
        gpus = [int(x) for x in args.gpu.split(",") if x.strip()]
        res = run_tier1_uma(args.out, gpus, execute=args.execute, threads=args.threads,
                            host=args.host, python_bin=args.python_bin, gate_bin=args.gate_bin)
        print(json.dumps(res, indent=2))
    elif args.cmd == "score-tier1":
        res = score_tier1_surrogate(args.out, margin_V=args.margin, min_per_family=args.min_per_family)
        print(json.dumps(res, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
