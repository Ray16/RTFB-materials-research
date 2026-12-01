"""Unit tests for LPT DAG scheduling, motif priority hints, and DFT preopt/seed-index modes.

Pure CPU-only tests: no GPU, DFT, UMA, or xTB processes are launched.
"""
from dataclasses import dataclass
import json
from pathlib import Path
import time

from ase import Atoms
from ase.io import read as ase_read, write as ase_write
import pytest

from redox.backends import dft
from redox.core.common import HARTREE_EV
from redox.workflows import motifs
from redox.workflows.stages import execute_graph


@dataclass(frozen=True)
class WeightedStage:
    name: str
    cost: float
    dependencies: tuple = ()


# ---------------------------------------------------------------------------
# 1. execute_graph LPT priority scheduling & legacy compatibility
# ---------------------------------------------------------------------------

def test_execute_graph_default_priority_none_preserves_legacy_list_order():
    stages = [
        WeightedStage("s0", cost=1.0),
        WeightedStage("s1", cost=10.0),
        WeightedStage("s2", cost=5.0),
        WeightedStage("s3", cost=20.0),
    ]
    started_order = []
    result = execute_graph(
        stages,
        lambda s, slot: 0,
        workers=1,
        started=lambda s: started_order.append(s.name),
    )
    assert result["failed"] == []
    assert started_order == ["s0", "s1", "s2", "s3"]


def test_execute_graph_priority_dispatches_descending_and_breaks_ties_by_index():
    stages = [
        WeightedStage("low_first", cost=1.0),
        WeightedStage("high_a", cost=10.0),
        WeightedStage("mid", cost=5.0),
        WeightedStage("high_b", cost=10.0),
        WeightedStage("low_second", cost=1.0),
    ]
    started_order = []
    result = execute_graph(
        stages,
        lambda s, slot: 0,
        workers=1,
        started=lambda s: started_order.append(s.name),
        priority=lambda s: s.cost,
    )
    assert result["failed"] == []
    assert started_order == ["high_a", "high_b", "mid", "low_first", "low_second"]


def test_execute_graph_lpt_reduces_makespan_on_heterogeneous_workload():
    # Two short jobs followed by one long job on 2 workers:
    # - List order: W0=[short1(0.02), long(0.10)] -> 0.12s, W1=[short2(0.02), short3(0.02)] -> 0.04s => makespan ~0.12s
    # - LPT order:  W0=[long(0.10)] -> 0.10s, W1=[short1(0.02), short2(0.02), short3(0.02)] -> 0.06s => makespan ~0.10s
    # Use a wider gap (0.015s vs 0.12s with 4 short jobs) so wall-clock jitter cannot mask it.
    stages = [
        WeightedStage("short1", cost=0.015),
        WeightedStage("short2", cost=0.015),
        WeightedStage("short3", cost=0.015),
        WeightedStage("short4", cost=0.015),
        WeightedStage("long_tail", cost=0.12),
    ]

    def run_sleep(stage, slot):
        time.sleep(stage.cost)
        return 0

    t0 = time.perf_counter()
    list_order = []
    execute_graph(stages, run_sleep, workers=2, started=lambda s: list_order.append(s.name))
    makespan_legacy = time.perf_counter() - t0

    t1 = time.perf_counter()
    lpt_order = []
    execute_graph(
        stages,
        run_sleep,
        workers=2,
        started=lambda s: lpt_order.append(s.name),
        priority=lambda s: s.cost,
    )
    makespan_lpt = time.perf_counter() - t1

    assert list_order[0] == "short1"
    assert lpt_order[0] == "long_tail"
    assert makespan_lpt < makespan_legacy


def test_execute_graph_priority_still_respects_dependencies():
    stages = [
        WeightedStage("prereq_low", cost=1.0),
        WeightedStage("dep_very_high", cost=100.0, dependencies=("prereq_low",)),
        WeightedStage("indep_mid", cost=5.0),
    ]
    started_order = []
    completed = set()

    def run(stage, slot):
        for dep in stage.dependencies:
            assert dep in completed
        return 0

    result = execute_graph(
        stages,
        run,
        workers=1,
        started=lambda s: started_order.append(s.name),
        finished=lambda s, code: completed.add(s.name),
        priority=lambda s: s.cost,
    )
    assert result["failed"] == []
    # Ready at t=0: prereq_low (1) and indep_mid (5) -> indep_mid runs first,
    # then prereq_low, then dep_very_high once unlocked.
    assert started_order == ["indep_mid", "prereq_low", "dep_very_high"]


# ---------------------------------------------------------------------------
# 2. motifs.build_graph priority ordering & CPU-only stage GPU hygiene
# ---------------------------------------------------------------------------

def test_motifs_priority_hint_orders_open_shell_anions_and_larger_candidates():
    groups = [
        {
            "id": "small_m",
            "frag": "[*:1]c1ccccc1",
            "states": [("neu", 0, 1, 0), ("ox1", 1, 2, -1), ("red1", -1, 2, 1), ("red2", -2, 1, 2)],
        },
        {
            "id": "small_cat",
            "frag": "[*:1]c1ccccc1",
            "states": [("neu", 0, 1, 0), ("ox1", 1, 2, -1)],
        },
        {
            "id": "large_m",
            "frag": "[*:1]OCCCCCN1C(=O)c2ccc3c4c(ccc(c24)C1=O)C(=O)N(CCCCCC)C3=O",
            "states": [("neu", 0, 1, 0), ("ox1", 1, 2, -1)],
        },
    ]
    nodes = motifs.build_graph(
        Path("config/custom_candidates.py"),
        groups,
        Path("results/run"),
        "gpu",
        2,
        3,
        "native",
        ferrocene_states=("neu", "ox"),
    )
    by_name = {n.name: n for n in nodes}

    # Global ferrocene prerequisite has highest priority.
    assert motifs.priority_hint(by_name["native_thermal:ferrocene"]) > motifs.priority_hint(by_name["build:large_m"])

    # Within the same motif: open-shell > closed-shell; anion > neutral/cation at same mult.
    assert motifs.priority_hint(by_name["dft:small_m:red1"]) > motifs.priority_hint(by_name["dft:small_m:ox1"])
    assert motifs.priority_hint(by_name["dft:small_m:ox1"]) > motifs.priority_hint(by_name["dft:small_m:red2"])
    assert motifs.priority_hint(by_name["dft:small_m:red2"]) > motifs.priority_hint(by_name["dft:small_m:neu"])

    # Across motifs at the same state spin/charge: larger candidate > smaller candidate.
    assert motifs.priority_hint(by_name["dft:large_m:ox1"]) > motifs.priority_hint(by_name["dft:small_cat:ox1"])
    assert motifs.priority_hint(by_name["dft:large_m:neu"]) > motifs.priority_hint(by_name["dft:small_cat:neu"])
    assert motifs.priority_hint(by_name["native_thermal:large_m"]) > motifs.priority_hint(by_name["native_thermal:small_cat"])

    # CPU-only orchestration stages must never request GPU reservations (compute=False).
    for label in ("build", "coverage", "fc_reference_sync"):
        matching = [n for n in nodes if n.label == label]
        assert matching and all(not n.compute for n in matching)


def test_motifs_graph_executes_open_shell_before_closed_shell_with_dependencies():
    groups = [
        {
            "id": "m1",
            "frag": "[*:1]c1ccccc1",
            "states": [("neu", 0, 1, 0), ("ox1", 1, 2, -1), ("ox2", 2, 1, -2)],
        }
    ]
    nodes = motifs.build_graph(
        Path("config/custom_candidates.py"),
        groups,
        Path("results/run"),
        "gpu",
        2,
        3,
        "native",
        ferrocene_states=("neu", "ox"),
    )
    started = []
    completed = set()

    def run(node, slot):
        for dep in node.dependencies:
            assert dep in completed
        return 0

    result = execute_graph(
        nodes,
        run,
        workers=1,
        started=lambda n: started.append(n.name),
        finished=lambda n, code: completed.add(n.name),
        priority=motifs.priority_hint,
    )
    assert result["failed"] == []
    assert started[0] == "native_thermal:ferrocene"
    dft_order = [name for name in started if name.startswith("dft:m1:")]
    assert dft_order == ["dft:m1:ox1", "dft:m1:neu", "dft:m1:ox2"]
    assert started[-1] == "fc_sync" or "fc_sync" in started


# ---------------------------------------------------------------------------
# 3. dft.py --preopt-only, preopt cache reuse, and --seed-index
# ---------------------------------------------------------------------------

@pytest.fixture
def dft_harness(tmp_path, monkeypatch):
    seeds = []
    for i in range(3):
        p = tmp_path / f"conf_{i:02d}.xyz"
        ase_write(str(p), Atoms("H2", positions=[[0, 0, 0], [0, 0, 0.74 + 0.01 * i]]))
        seeds.append(p)
    monkeypatch.setattr(dft, "DFT", tmp_path / "dft")
    monkeypatch.setattr(dft, "conformer_seeds", lambda gid, st, n: seeds[:n])
    monkeypatch.setattr(dft, "_uma_mult", lambda gid, st, fallback: fallback)

    preopt_calls = []

    def fake_xtb_alpb_opt(atoms, q, mult, solvent="acetonitrile", accuracy=1.0):
        preopt_calls.append((q, mult, float(atoms.positions[1, 2])))
        out = atoms.copy()
        out.positions[1, 2] += 0.005
        return out, True

    monkeypatch.setattr(dft, "_xtb_alpb_opt", fake_xtb_alpb_opt)

    dft_calls = []

    def fake_dft_smd(xyz_path, q, mult, do_opt=True, do_gas=True, do_smd=True, do_freq=True,
                     opt_out=None, backend="cpu", atoms_override=None, return_atoms=False, **kw):
        dft_calls.append((str(xyz_path), do_smd, do_gas))
        if do_smd:
            si = int(Path(xyz_path).name.split("_seed_")[1][:2])
            atoms = ase_read(str(xyz_path))
            if opt_out is not None:
                ase_write(str(opt_out), atoms)
            e = -1.0 - 0.1 * si
            out = dict(
                e_smd_eV=e, e_smd_Ha=e / HARTREE_EV, converged_smd=True,
                sp_xc="wb97m-v", sp_basis="def2-tzvpd", sp_disp=None, sp_nlc="vv10",
                solvent="acetonitrile", scf_guesses=["minao"],
                timing_s=dict(opt=1.0, sp_smd=2.0),
            )
            if return_atoms:
                out["_atoms"] = atoms
            return out
        return dict(
            e_gas_Ha=-0.02, e_gas_eV=-0.02 * HARTREE_EV, converged_gas=True,
            scf_guess_energies_gas=[dict(guess="minao")], gas_occupation_guesses=[],
            gas_homo_eV=-5.0, gas_s_squared=0.0, timing_s=dict(sp_gas=1.0),
        )

    monkeypatch.setattr(dft, "dft_smd", fake_dft_smd)
    row = dict(id="h2", state="neu", charge=0, n_e=0, mult_hint=1)
    return tmp_path, seeds, row, preopt_calls, dft_calls


def test_preopt_only_writes_cache_without_dft_and_subsequent_run_reuses_it(dft_harness):
    tmp_path, seeds, row, preopt_calls, dft_calls = dft_harness
    outdir = tmp_path / "dft" / "h2" / "neu"

    # Step 1: CPU-only preopt-only run
    failures = dft.run_batch([row], force=False, do_opt=True, do_freq=False,
                             nconf=3, preopt="alpb", preopt_only=True)
    assert failures == 0
    assert len(preopt_calls) == 3
    assert dft_calls == []
    assert not (outdir / "result.json").exists()
    for i in range(3):
        assert (outdir / f"_seed_{i:02d}.xyz").is_file()
        meta = json.loads((outdir / f"_seed_{i:02d}.preopt.json").read_text())
        assert meta["seed_index"] == i and meta["preopt"] == "alpb" and meta["ok"] is True

    # Step 2: Subsequent DFT run reuses preopt cache without re-invoking _xtb_alpb_opt
    preopt_calls.clear()
    failures = dft.run_batch([row], force=False, do_opt=True, do_freq=False,
                             nconf=3, preopt="alpb", preopt_only=False)
    assert failures == 0
    assert preopt_calls == []
    assert (outdir / "result.json").is_file()
    rec = json.loads((outdir / "result.json").read_text())
    assert all(s.get("preopt_cached") is True for s in rec["timing_s"]["seeds"])
    # Scratch preopt files are cleaned up after publishing result.json
    assert list(outdir.glob("_seed_*.xyz")) == []
    assert list(outdir.glob("_seed_*.preopt.json")) == []


def test_seed_index_dispatches_single_seed_without_publishing_result_json(dft_harness):
    tmp_path, seeds, row, preopt_calls, dft_calls = dft_harness
    outdir = tmp_path / "dft" / "h2" / "neu"

    failures = dft.run_batch([row], force=False, do_opt=True, do_freq=False,
                             nconf=3, preopt="alpb", seed_index=1)
    assert failures == 0
    assert len(preopt_calls) == 1
    assert len(dft_calls) == 1
    assert not (outdir / "result.json").exists()
    assert (outdir / "_opt_01.xyz").is_file()
    seed_res = json.loads((outdir / "_seed_01.result.json").read_text())
    assert seed_res["seed_index"] == 1 and seed_res["n_seeds"] == 3 and "_atoms" not in seed_res

    # Out-of-range seed_index reports a failure cleanly; negative raises ValueError.
    assert dft.run_batch([row], force=False, do_opt=True, do_freq=False,
                         nconf=3, preopt="none", seed_index=5) == 1
    with pytest.raises(ValueError, match="seed_index"):
        dft.run_batch([row], force=False, do_opt=True, do_freq=False,
                      nconf=3, preopt="none", seed_index=-1)


def test_dft_cli_forwards_preopt_only_and_seed_index(monkeypatch):
    captured = {}
    monkeypatch.setattr(dft, "read_manifest", lambda: [dict(id="h2", state="neu", charge=0, n_e=0, mult_hint=1)])

    def fake_run_batch(rows, force, **kwargs):
        captured["rows"] = rows
        captured["kwargs"] = kwargs
        return 0

    monkeypatch.setattr(dft, "run_batch", fake_run_batch)
    monkeypatch.setattr("sys.argv", [
        "dft", "--only", "h2:neu", "--nconf", "3", "--preopt-only", "--seed-index", "2"
    ])
    dft.main()
    assert len(captured["rows"]) == 1
    assert captured["kwargs"]["preopt_only"] is True
    assert captured["kwargs"]["seed_index"] == 2
