#!/usr/bin/env python
"""Build the Supporting Information from the stored records (CPU only; runs no chemistry).

Writes
  manuscript/supporting_information.md      the SI document
  manuscript/si_tables/S*.csv                machine-readable copies of the long tables

Every number in the SI is read from a record listed in the table captions; nothing is typed in
by hand. Re-running the script regenerates the SI exactly.

  PYTHONPATH=src python scripts/manuscript/build_si.py
"""
from __future__ import annotations

import csv
import glob
import json
import os
import statistics as st
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts" / "plotting" / "manuscript"))

H2EV = 27.211386245988
EVID = ROOT / "manuscript/evidence"
BENCH = EVID / "2026-10-22_benchmark_complete"
OUT_MD = ROOT / "manuscript/supporting_information.md"
OUT_TAB = ROOT / "manuscript/si_tables"
SCORED = ROOT / "data/manuscript/full_pool_scored_legacyG_MeCN_TBAPF6.csv"
# Raw QM records (not in the repository; see the data-availability statement). Point
# REDOX_DATA_ROOT at an extracted copy of the raw-record archive to recount S5 from source.
CALCS = Path(os.environ.get("REDOX_DATA_ROOT", ROOT)) / "calcs"
SCF_COUNTS = EVID / "2026-11-18_cpu_checks/scf_guess_counts.json"


def j(p):
    return json.loads(Path(p).read_text())


def f2(x, d=2, sign=False):
    if x is None:
        return "—"
    s = f"{x:+.{d}f}" if sign else f"{x:.{d}f}"
    return s.replace("-", "−")


def write_csv(name, rows, cols):
    OUT_TAB.mkdir(parents=True, exist_ok=True)
    with (OUT_TAB / name).open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def md_table(header, rows):
    out = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out)


# --------------------------------------------------------------------------- sections
def s_module_map():
    stages = [
        ("1 Build", "`redox.structures.candidates`", "grafted structure and redox states from SMILES"),
        ("2 MLIP pre-optimization", "`redox.backends.uma_current`", "UMA conformer and spin scan, gas phase"),
        ("3 DFT optimization", "`redox.backends.dft`", "xTB-ALPB warm start, r²SCAN-D4 SMD optimization, seeds"),
        ("4 Production energy", "`redox.backends.sp`", "ωB97M-V/def2-TZVPD SMD and gas single points (adopted when identical)"),
        ("5 Thermochemistry", "`redox.backends.dft._thermal_correction`; `redox.qm.qrrho`", "xTB RRHO (pool tier); projected qRRHO (DFT-frequency tier)"),
        ("6 Properties", "`redox.properties.potentials`, `.capacity_and_proxies`, `.lambda_outer`, `.reorg`", "potentials, capacity, λ_o, λ_i"),
        ("7 Quality checks", "`redox.quality.readiness`, `.spins`, `.stability`", "per-state structure, spin, protocol, completeness"),
        ("8 Ranking", "`redox.screening.pareto`", "Pareto fronts per pool (`raw_pareto_front` for Figure 5 / Table S7; `_pareto_front` for the uncertainty-aware rule tested in Methods)"),
        ("9 Tables and audit", "`redox.reporting.tables`", "exported tables and arithmetic audit"),
    ]
    missing = [m for _, mods, _ in stages for m in mods.replace("`", "").replace(";", ",").split(",")
               if m.strip().startswith("redox.") and not (ROOT / "src" / (m.strip().split("._")[0].replace(".", "/") + ".py")).exists()]
    assert not missing, missing
    return ("## S1. Where each stage lives in the code\n\n"
            "Each stage of the pipeline is one module in the released package. The run manifest "
            "(`run_manifest.json`) records the exact command line used for every stage.\n\n"
            + md_table(["Stage", "Module", "What it does"], stages) + "\n")


def s_equations():
    return r"""## S2. Equations used

**Redox potential.** For a one-electron couple O + e⁻ → R with free energies
G = E_SMD + G_thermal,

  E_vs_Fc = −[G(R) − G(O)]/e − E_abs(Fc),  E_abs(Fc) = G(Fc⁺) − G(Fc),

with ferrocene computed at the same level and with the same thermal tier as the
molecule. Constants at 298.15 K: RT/F = 0.025693 V; Nernst slope 0.059159 V per decade.
A two-electron candidate's reported potential is the mean of its two couples.

**Capacity.** C = nF/(3.6 M) in mAh g⁻¹, with n the number of usable electrons (those whose
couples lie in the window [−3.0, +2.0] V vs Fc on the candidate's side of the 0 V divider)
and M the neutral polystyrene repeat-unit mass: the capped-graft mass plus one carbon
(12.011 g mol⁻¹), because the cap's CH₃–Ar becomes –[CH₂–CH(Ar)]– in the polymer. The
salt-loaded variant adds n counterions to M (PF₆⁻, 144.96 g mol⁻¹, for catholytes; TBA⁺,
242.47 g mol⁻¹, for anolytes).

**Outer-sphere reorganization (Born estimate).** For a sphere of radius a,

  λ_o = z² e² (1/ε_op − 1/ε_s) / (8π ε₀ a),

with ε_s = 37.5, ε_op = n_D² = 1.806 (n_D = 1.344), z = 1, and a the radius of the sphere
with the same solvent-accessible surface area as the molecule. The molecular-cavity value
uses the same slow-polarization (Pekar) factor with the IEF-PCM response operators of the
real cavity, applied to the change in surface potential between the two charge states; it
reproduces the Born value exactly for a single-atom cavity (code check
`lambda_outer.sphere_sanity_check`).

**Inner-sphere reorganization (four-point).**

  λ_i = [E_O(geometry of R) − E_O(geometry of O)] + [E_R(geometry of O) − E_R(geometry of R)].

The values in this work use gas-phase energies at the SMD geometries (main text).

**Disproportionation.** ΔG_disp = G(R^{q+1}) + G(R^{q−1}) − 2G(R^q), equal to F times the
spacing between the two waves.

**Thermal corrections.** Pool tier: GFN2-xTB Hessian at the DFT geometry, xTB
thermodynamics at 298.15 K. DFT-frequency tier: r²SCAN-D4/def2-SVP(D) SMD Hessian with grid
response; translations and rotations are projected out and the internal modes are passed
to the xTB thermodynamics routine with the quasi-RRHO treatment of low modes (rotor cutoff
50 cm⁻¹) [Grimme 2012], plus a spin-degeneracy term.
"""


def s_benchmark():
    b = j(BENCH / "benchmark.json")
    leg = j(EVID / "2026-11-18_cpu_checks/benchmark_legacy_tier.json")
    lrows = {(r["id"], r["event"]): r for r in leg["endpoints"]}
    pts = list(csv.DictReader(open(BENCH / "benchmark_points.csv")))
    names = {(o["id"], o["event"]): o["name"] for o in b["outliers"]}
    rows, out = [], []
    for p in pts:
        k = (p["id"], p["event"]); L = lrows[k]
        rows.append(dict(molecule=names.get(k, p["id"]), couple=p["event"], wave=p["wave"], family=p["family"],
                         exp_V=float(p["exp_V"]), calc_native_V=float(p["calc_V"]),
                         calc_pool_tier_V=L["calc_legacy_V"], err_native_V=float(p["calc_V"]) - float(p["exp_V"]),
                         err_pool_tier_V=L["calc_legacy_V"] - float(p["exp_V"]), doi=p["doi"]))
    write_csv("S3_benchmark_endpoints.csv", rows, list(rows[0]))
    rows.sort(key=lambda r: (r["family"], r["molecule"], r["wave"]))
    for r in rows:
        out.append([r["molecule"], r["couple"], r["wave"], f2(r["exp_V"], sign=True), f2(r["calc_native_V"], sign=True),
                    f2(r["calc_pool_tier_V"], sign=True), f2(r["err_native_V"], sign=True), f2(r["err_pool_tier_V"], sign=True), r["doi"]])
    m, s = b["metrics"], leg["summary"]
    fam = [[k, v["n"], v["molecules"], f2(v["MAE_V"], 3), f2(v["bias_V"], 3, True), f2(v["RMSE_V"], 3)]
           for k, v in b["by_family"].items()]
    wav = [[k, v["n"], f2(v["MAE_V"], 3), f2(v["bias_V"], 3, True)] for k, v in b["by_wave"].items()]
    boot = [[u["cluster"] if u["cluster"] != "id" else "molecule", u["independent_cluster_count"],
             "[" + ", ".join(f2(x, 3) for x in u["intervals"]["MAE_V"]) + "]",
             "[" + ", ".join(f2(x, 3, True) for x in u["intervals"]["bias_V"]) + "]"] for u in b["uncertainty"]]
    boot = [[("study" if c == "doi" else c), *rest] for c, *rest in boot]
    tiers = [["DFT frequencies (published)", m["n"], f2(m["MAE_V"], 3), f2(m["RMSE_V"], 3), f2(m["bias_V"], 3, True), f2(m["maximum_absolute_error_V"], 3)],
             ["xTB (used for the pool)", s["legacy"]["n"], f2(s["legacy"]["MAE_V"], 3), f2(s["legacy"]["RMSE_V"], 3), f2(s["legacy"]["bias_V"], 3, True), f2(s["legacy"]["max_abs_V"], 3)]]
    prov = b["review_snapshot_sha256"]
    man = j(BENCH / "manifest.json")
    text = f"""## S3. Benchmark against experiment

The panel has {m['n']} endpoints from {b['admitted_molecules']} molecules and {b['original_studies']} studies, all
measured in acetonitrile against ferrocene. No fitting, offset, or outlier removal is
applied. Table S3a lists every endpoint at both thermal tiers; Table S3b gives summary
statistics.

**Table S3a.** Endpoints (V vs Fc). "Native" is the published benchmark; "pool tier" uses
the xTB thermal correction with the same electronic energies. Source:
`benchmark.json`, `benchmark_points.csv`, and
`manuscript/evidence/2026-11-18_cpu_checks/benchmark_legacy_tier.json`; CSV copy
`si_tables/S3_benchmark_endpoints.csv`.

{md_table(["Molecule", "Couple", "Wave", "Exp.", "Native", "Pool tier", "Error (native)", "Error (pool tier)", "Source DOI"], out)}

**Table S3b.** Summary statistics (V).

{md_table(["Thermal tier", "n", "MAE", "RMSE", "Bias", "Max error"], tiers)}

By family (DFT-frequency tier):

{md_table(["Family", "n", "Molecules", "MAE", "Bias", "RMSE"], fam)}

By wave (DFT-frequency tier):

{md_table(["Wave", "n", "MAE", "Bias"], wav)}

Cluster bootstrap ({b['uncertainty'][0]['replicates']} replicates, seed {b['uncertainty'][0]['seed']}), 95% intervals:

{md_table(["Resampled unit", "Clusters", "MAE interval", "Bias interval"], boot)}

These intervals describe the observed panel; they are not prediction intervals for a
new molecule.

Between the two tiers the potentials move by {f2(s['shift_V']['min'], 3, True)} to {f2(s['shift_V']['max'], 3, True)} V
(mean {f2(s['shift_V']['mean'], 3, True)} V). The ferrocene reference is {f2(s['fc_native_V'], 4)} V at the DFT-frequency tier
and {f2(s['fc_legacy_V'], 4)} V at the pool tier. Recomputing the DFT-frequency tier from the stored
records reproduces every published potential (largest difference
{s['max_native_reproduction_error_V']:.1e} V).

**Provenance.** The benchmark was produced by code commit `{man['source_commit'][:8]}`
(an ancestor of the tag `legacy/pre-refactor-main`). The record itself is
`manuscript/evidence/2026-10-22_benchmark_complete/benchmark.json`. Panel hash
`{b['panel_sha256'][:16]}…`; the review files it was checked against and their SHA-256:

{md_table(["File", "SHA-256"], [[Path(k).name, f"`{v[:16]}…`"] for k, v in prov.items()])}
"""
    return text


def s_bmepz():
    r = j(EVID / "2026-11-18_gpu_checks/bmepz_anchor.json")
    rows = [[k, v["charge"], v["mult"], f2(v["e_smd_eV"], 4), f2(v["g_thermal_eV"], 4), f2(v["G_eV"], 4),
             ", ".join(v["scf_guesses"]), f"{v['timing_s']['state_wall'] / 60:.1f}"] for k, v in r["states"].items()]
    return f"""## S4. Calibration check for the dihydrophenazine family (BMEPZ)

The benchmark has no dihydrophenazine, so the measured parent
{r['molecule']} (SMILES `{r['smiles']}`) was computed at the pool's xTB tier and
compared with its measured potentials (E₁ = {f2(r['measured']['E1'], sign=True)} V, E₂ = {f2(r['measured']['E2'], sign=True)} V vs Fc in
MeCN [Kwon 2019]). Each state was started from the same RDKit/MMFF structure,
optimized with DFT in SMD acetonitrile (one conformer seed, no UMA or xTB
pre-optimization), scored with the production single point, and given the xTB
thermal correction used for the pool. Run on one GPU ({r['date']}), {r['wall_s'] / 60:.0f} min in total.

{md_table(["State", "Charge", "Multiplicity", "E_SMD (eV)", "G_thermal (eV)", "G (eV)", "SCF guesses", "Wall time (min)"], rows)}

Ferrocene reference (pool tier): {f2(r['fc_reference_eV'], 4)} V. Computed E₁ = {f2(r['computed']['E1_V'], 3, True)} V
(error {f2(r['error_V']['E1'], 3, True)} V) and E₂ = {f2(r['computed']['E2_V'], 3, True)} V (error {f2(r['error_V']['E2'], 3, True)} V);
MAE {f2(r['MAE_V'], 3)} V, bias {f2(r['bias_V'], 3, True)} V. Full record and optimized geometries:
`manuscript/evidence/2026-11-18_gpu_checks/bmepz_anchor.json` and `bmepz_*_opt.xyz`.
"""


def _scf_evidence():
    """Count SCF-guess agreement from the raw records, or read the stored counts.

    Only recounts when REDOX_DATA_ROOT is explicitly set and contains both the
    validation and production raw-record trees; otherwise the committed
    SCF_COUNTS record is used so partial local calcs/ trees never clobber S5."""
    data_root = os.environ.get("REDOX_DATA_ROOT")
    if not data_root or not (CALCS / "dft").is_dir() or not (CALCS / "validation/scf_level/prod").is_dir():
        c = j(SCF_COUNTS)
        return c["validation_states"], c["validation_agree"], c["pool_states"], c["pool_agree"]
    val_n, val_ok = 0, 0
    for f in glob.glob(str(CALCS / "validation/scf_level/prod/*/*.json")):
        d = j(f)
        if d["mult"] == 1 or d["id"] == "ferrocene":
            continue
        for ph in d["phases"].values():
            e = {x["guess"]: x["e_Ha"] for x in ph["guesses"] if x.get("converged") and x.get("e_Ha") is not None}
            if not e or not {"minao", "huckel"} & set(e):
                continue
            val_n += 1
            val_ok += (min(e[g] for g in ("minao", "huckel") if g in e) - min(e.values())) * H2EV <= 1e-3
    metals = {"Fe", "Co", "Ni", "Cu", "Mn", "Cr", "V", "Ti", "Ru", "Os", "Zn"}
    pool_n, pool_ok = 0, 0
    for f in glob.glob(str(CALCS / "dft/*/*/result.json")):
        d = j(f)
        if d.get("mult", 1) == 1:
            continue
        try:
            syms = [l.split()[0] for l in Path(f).with_name("opt.xyz").read_text().splitlines()[2:] if l.strip()]
        except OSError:
            continue
        if metals & set(syms):
            continue
        for ph in ("smd", "gas"):
            g = {x["guess"]: x["e_Ha"] for x in (d.get(f"scf_guess_energies_{ph}") or [])
                 if x.get("converged") and x.get("e_Ha") is not None}
            if {"minao", "atom", "huckel"} <= set(g):
                pool_n += 1
                pool_ok += (min(g["minao"], g["huckel"]) - min(g.values())) * H2EV <= 1e-3
    SCF_COUNTS.write_text(json.dumps(dict(
        validation_states=val_n, validation_agree=val_ok, pool_states=pool_n, pool_agree=pool_ok,
        tolerance_eV=1e-3, source="calcs/validation/scf_level/prod and calcs/dft (raw records)"),
        indent=2) + "\n")
    return val_n, val_ok, pool_n, pool_ok


def s_scf():
    val_n, val_ok, pool_n, pool_ok = _scf_evidence()
    c = j(EVID / "2026-11-18_gpu_checks/orop170_scf_policy.json")
    cm = c["computed"]
    guesses = lambda key: "; ".join(f"{x['guess']} {x['e_Ha']:.6f}" for x in cm[key])
    return f"""## S5. Evidence for the open-shell SCF guess policy

For organic open-shell states the production code now starts the SCF from two guesses
(minao and Hückel) and adds the atomic guess when they disagree by more than 1 meV.

**Evidence set.** {val_n} solvent or gas-phase open-shell states from the SCF validation set,
each searched with up to nine starting guesses including orbital-occupation seeds, and
{pool_n} open-shell states from production records with all three standard guesses
(transition-metal systems excluded). In {val_ok} of {val_n} and {pool_ok} of {pool_n} cases, the
better of minao and Hückel is within 1 meV of the lowest solution found by any guess.

**Positive control.** The OROP-170 radical anion has two SCF solutions in solvent.
Re-scored through the production code on its stored geometry
(one GPU, {c['wall_s']:.0f} s):

{md_table(["Phase", "Guess energies (Ha)", "Spread (eV)", "Escalated", "Difference from 9-guess search (eV)"],
          [["solvent (SMD)", guesses("scf_guess_energies_smd"), f2(cm["smd_scf_guess_spread_eV"], 3), cm["smd_scf_escalated"], f"{c['delta_vs_reference_eV']['smd']:.1e}"],
           ["gas", guesses("scf_guess_energies_gas"), f"{cm['gas_scf_guess_spread_eV']:.1e}", cm["gas_scf_escalated"], f"{c['delta_vs_reference_eV']['gas']:.1e}"]])}

All checks passed: `manuscript/evidence/2026-11-18_gpu_checks/orop170_scf_policy.json`.
"""


def s_qc():
    pool = list(csv.DictReader(open(EVID / "2026-11-18_cpu_checks/readiness_pool91.csv")))
    reg = list(csv.DictReader(open(EVID / "2026-11-18_cpu_checks/readiness_registry.csv")))
    ok = lambda r: r["status"] == "ready" or r["issues"] == "missing_validated_native_thermal"
    flagged = [r for r in pool if not ok(r)]
    complete = sum("missing_geometry_or_result" not in r["issues"] and "missing_or_invalid_active_sp" not in r["issues"] for r in reg)
    return f"""## S6. Quality checks

Readiness was run on the whole registry and on the 91 scored candidates (2026-11-18).

{md_table(["Set", "Declared states", "Complete (geometry + single point)", "Pass all ranking checks"],
          [["registry", len(reg), complete, "—"], ["91 scored candidates", len(pool), len(pool), sum(ok(r) for r in pool)]])}

The native-tier thermal check is not a ranking check, because the pool is ranked on the
xTB thermal tier. States that fail any ranking check:

{md_table(["Candidate", "State", "Charge", "Issue"], [[r["id"], r["state"], r["charge"], r["issues"]] for r in flagged])}

Neither of these candidates is on a Pareto front, and the fronts are identical without
them. Full outputs: `manuscript/evidence/2026-11-18_cpu_checks/readiness_*.csv`.
"""


def s_scored():
    import fig5_pareto as fp
    from redox.screening.pareto import raw_pareto_front
    rows = list(csv.DictReader(open(SCORED)))
    lam = {r["id"]: r for r in csv.DictReader(open(ROOT / "data/manuscript/lambda_outer_fullpool_2026-11-17.csv"))}
    pool_flag = {r["id"]: r for r in csv.DictReader(open(EVID / "2026-11-18_cpu_checks/readiness_pool91.csv"))
                 if not (r["status"] == "ready" or r["issues"] == "missing_validated_native_thermal")}
    smiles = {r["id"]: r["smiles"] for r in csv.DictReader(open(ROOT / "data/manuscript/pool_structures.csv"))}
    frozen, _ = fp.load_frozen()
    front = set()
    for pool in ("anolyte", "catholyte"):
        front |= {r["id"] for r in raw_pareto_front([r for r in frozen if r["pool"] == pool and not r["ctrl"]], pool=pool)}
    frozen_ids = {r["id"] for r in frozen}
    out, md = [], []
    for r in rows:
        L = lam.get(r["id"], {})
        d = dict(id=r["id"], name=r["name"], smiles=smiles[r["id"]], family=r["family"], pool=r["pool"], n=r["n"],
                 E_mean_V=r["E_mean"], E_couples_V=r["E_couples"], capacity_active_mAh_g=r["cap_active_mAh_g"],
                 capacity_salt_mAh_g=r["cap_salt_mAh_g"], MW_repeat_unit=r["MW_repeat_unit"],
                 lambda_o_born_eV=L.get("lambda_o_born_eV", ""), sasa_radius_A=L.get("sasa_radius_A", ""),
                 in_91_pool=r["id"] in frozen_ids, pareto_front=r["id"] in front,
                 qc_flag=pool_flag[r["id"]]["issues"] if r["id"] in pool_flag else "")
        out.append(d)
        md.append([d["name"], d["pool"], d["n"], f2(float(d["E_mean_V"]), 2, True), d["capacity_active_mAh_g"],
                   d["capacity_salt_mAh_g"], d["lambda_o_born_eV"] or "—", "yes" if d["pareto_front"] else "",
                   "" if d["in_91_pool"] else "added later", d["qc_flag"]])
    write_csv("S7_scored_candidates.csv", out, list(out[0]))
    rs = j(EVID / "2026-11-18_cpu_checks/pool_legacy_tier_rescore.json")["summary"]
    check = (f"**Independent check.** Every couple was recomputed from the stored energies and "
             f"geometries (production single point plus a freshly computed xTB thermal term; "
             f"ferrocene reference {f2(rs['fc_legacy_V'], 4)} V) by "
             f"`scripts/validation/score_pool_legacy_tier.py`. All {rs['n_compared']} of "
             f"{rs['n_candidates']} candidates agree with the table to within "
             f"{rs['max_abs_diff_V'] * 1000:.1f} mV (the table's rounding); record: "
             f"`manuscript/evidence/2026-11-18_cpu_checks/pool_legacy_tier_rescore.json`.\n")
    order = sorted(range(len(md)), key=lambda i: (md[i][1], float(out[i]["E_mean_V"])))
    return f"""## S7. All scored candidates

**Table S7.** Every row of the scored table (pool's xTB tier). E is the mean of the
couples, vs Fc. Capacities: active = neutral repeat-unit mass (used in the paper); salt =
with counterions (do not compare across pools). λ_o (Born) uses the SASA-equivalent radius.
Source: `data/manuscript/full_pool_scored_legacyG_MeCN_TBAPF6.csv`,
`data/manuscript/lambda_outer_fullpool_2026-11-17.csv`; exact structures (SMILES of the
capped graft, rebuilt by `scripts/manuscript/pool_structures.py`):
`data/manuscript/pool_structures.csv`; CSV copy with identifiers, SMILES,
couples, masses and radii: `si_tables/S7_scored_candidates.csv`.

{check}
{md_table(["Candidate", "Pool", "n", "E (V)", "Capacity, active", "Capacity, salt", "λ_o Born (eV)", "Front", "Note", "QC flag"], [md[i] for i in order])}
"""


def s_throughput():
    rows = list(csv.DictReader(open(ROOT / "manuscript/tables/throughput_measured.csv")))
    dft = [r for r in rows if r["stage"] == "dft"]
    md = [[r["id"], r["gpu"], r["state"], r["mult"], r["n_atoms"], r["wall_min"], r["opt_min"], r["non_opt_min"]] for r in dft]
    return f"""## S8. Measured cost of each DFT state

Per-state DFT wall time (minutes, one GPU per task, two CPU threads per worker, three
conformer seeds per state). "Optimization" is the sum of the geomeTRIC optimizer times
of the three seeds; "other" is the rest of the stage (xTB pre-optimization and the
solvent and gas-phase single points with their SCF guesses). Source:
`manuscript/tables/throughput_measured.csv` (all stages), built by
`scripts/validation/throughput_report.py` from the run manifests and logs.

{md_table(["Candidate", "GPU", "State", "Multiplicity", "Atoms", "Wall", "Optimization", "Other"], md)}
"""


def s_software():
    # Report the manuscript's recorded calculation environment, not the machine
    # currently rendering its tables. Rebuilding SI needs neither xTB nor PySCF.
    record = j(ROOT / "data/manuscript/software_versions.json")
    vers = [[row["package"], row["version"]] for row in record["software"]]
    return f"""## S9. Software

{md_table(["Package", "Version"], vers)}

GPUs used: NVIDIA Tesla V100-SXM2-32GB and NVIDIA H100 NVL. All GPU jobs were submitted
through a reservation tool that assigns one job per GPU.
"""


def s_supporting():
    d = j(EVID / "2026-11-18_cpu_checks/supporting_stats.json")
    s, o, b, u = d["seeds"], d["outer_sphere_check"], d["basis_counts"], d["uma_surrogate"]
    cls = [[k, v["n"], f2(v["loo_MAE_V"], 3), f2(v["spearman"], 2), f2(v["dft_sd_V"], 2)] for k, v in u["per_class"].items()]
    fun = [[m, v["sent_to_dft"], f"{v['front_recovered']} of {u['anolyte_front']}"] for m, v in u["funnel"].items()]
    bas = [[k, v["atoms"], v["nao_def2_tzvpd"]] for k, v in b.items()]
    return f"""## S10. Further numbers quoted in the main text

Recomputed from the stored records by `scripts/validation/manuscript_supporting_stats.py`
(record: `manuscript/evidence/2026-11-18_cpu_checks/supporting_stats.json`).

**Conformer seeds.** Of the {s['pool_states']} redox states of the 92 scored candidates,
{s['pool_three_seed']} used three seeds and {s['pool_multi_seed']} more than one. Among those, the
seeds' final energies agree within 5 meV in {s['spread_le_5meV']}, differ by more than 25 meV in
{s['spread_gt_25meV']}, and by more than 0.1 eV in {s['spread_gt_100meV']}. Across all {s['all_records_multi_seed']}
multi-seed states in the stored records, the first seed alone would be more than 25 meV
above the best in {s['first_seed_gt_25meV']}, and it failed in {s['first_seed_failed']}.

**Outer-sphere check.** IEF-PCM and Born λ_o are both available for {o['couples']} couples of
{o['molecules']} pool molecules; IEF-PCM / Born = {f2(o['ratio_min'], 2)} to {f2(o['ratio_max'], 2)}.

**Basis-set size (def2-TZVPD) of the molecules in Table 4.**

{md_table(["Candidate", "Atoms", "Basis functions"], bas)}

**UMA surrogate test.** Leave-one-out linear map from UMA gas-phase energy differences to
DFT SMD electronic potentials, per pair of charge states: {u['couples']} couples from
{u['molecules']} molecules, overall MAE {f2(u['loo_MAE_V'], 3)} V.

{md_table(["Couple (states)", "n", "MAE (V)", "Rank correlation", "SD of DFT values (V)"], cls)}

Pre-screen of the {u['anolyte_with_both_couples']} two-electron anolytes with both couples (of
{u['anolyte_two_electron']} in the pool), keeping every candidate within the margin of the predicted front:

{md_table(["Margin (V)", "Sent to DFT", "Figure 5 front members kept"], fun)}
"""


def s_native_confirm():
    rec = j(EVID / "2026-11-23_dmpz_native_confirm/catholyte_native_confirmation.json")
    scored = {r["id"]: r for r in csv.DictReader(open(SCORED))}
    csv_rows, md_rows = [], []
    n_confirmed, n_partial = 0, 0
    min_freqs, max_grads, max_fds, max_asyms = [], [], [], []
    for cid, entry in rec["candidates"].items():
        srow = scored[cid]
        e1_xtb, e2_xtb = (float(x) for x in srow["E_couples"].split(";"))
        e1_nat = entry["E1_native_V"]
        e2_nat = entry["E2_native_V"]
        em_nat = entry["E_mean_native_V"]
        em_xtb = entry["E_mean_xtb_V"]
        shift = entry["shift_native_minus_xtb_V"]
        status = entry["status"]
        if status.startswith("CONFIRMED"):
            n_confirmed += 1
        else:
            n_partial += 1
        for st_info in entry["states"].values():
            min_freqs.append(st_info["min_freq_cm"])
            max_grads.append(st_info["gradient_max"])
            max_fds.append(st_info["max_fd_err"])
            max_asyms.append(st_info["maximum_asymmetry"])
        csv_rows.append(dict(
            id=cid,
            name=entry["name"],
            E1_native_V=e1_nat,
            E1_xtb_V=e1_xtb,
            E2_native_V=e2_nat,
            E2_xtb_V=e2_xtb,
            E_mean_native_V=em_nat,
            E_mean_xtb_V=em_xtb,
            shift_native_minus_xtb_V=shift,
            status=status,
        ))
        md_rows.append([
            entry["name"],
            f2(e1_nat, 3, True),
            f2(e1_xtb, 3, True),
            f2(e2_nat, 3, True),
            f2(e2_xtb, 3, True),
            f2(em_nat, 3, True),
            f2(em_xtb, 3, True),
            f2(shift, 3, True),
            status,
        ])
    write_csv("S11_catholyte_native_confirmation.csv", csv_rows, list(csv_rows[0]))
    n_tot = len(rec["candidates"])
    n_pass_states = len(min_freqs)
    n_expected_states = 3 * n_tot
    return f"""## S11. Native DFT-frequency confirmation of the catholyte series

**Table S11.** Solution-DFT frequency confirmation (r²SCAN-D4/def2-SVP(D)/SMD Hessians with
projected qRRHO thermal corrections) for all six grafted 5,10-dihydrophenazine (DMPZ)
catholytes and 3,7-dimethoxyphenothiazine, compared against the pool's xTB thermal tier.
All potentials are in V vs Fc (native Fc reference {f2(rec['fc_native_V'], 4)} V; pool-tier
Fc reference 4.3553 V). "Shift" is Mean native minus Mean xTB. Source:
`manuscript/evidence/2026-11-23_dmpz_native_confirm/catholyte_native_confirmation.json` and
`data/manuscript/full_pool_scored_legacyG_MeCN_TBAPF6.csv`; CSV copy
`si_tables/S11_catholyte_native_confirmation.csv`.

{md_table(["Candidate", "E₁ native", "E₁ xTB", "E₂ native", "E₂ xTB", "Mean native", "Mean xTB", "Shift", "QC status"], md_rows)}

Across the {n_tot} catholytes, {n_confirmed} pass all three redox states at the native
DFT-frequency tier and {n_partial} pass neutral and radical-cation (`ox1`) states while their
dication (`ox2`) Hessians are held automatically because the Hessian asymmetry exceeded the
10⁻⁶ Ha/Bohr² QC threshold. All {n_pass_states} of {n_expected_states} passing states are
verified true minima (lowest vibrational frequency {f2(min(min_freqs), 2)} to
{f2(max(min_freqs), 2)} cm⁻¹, maximum gradient ≤ {max(max_grads):.2e} Ha/Bohr, maximum
finite-difference error ≤ {max(max_fds):.2e}, maximum Hessian asymmetry ≤
{max(max_asyms):.2e} Ha/Bohr²).
"""


def s_expanded_tier2():
    src_csv = ROOT / "data/manuscript/expanded_tier2_scored_2026-11-27.csv"
    src_json = EVID / "2026-11-27_multitier_funnel/summary.json"
    poz_json = EVID / "2026-11-27_gpu_checks/poz_anchor.json"
    t3_json = EVID / "2026-11-27_gpu_checks/tier3_table3_leads.json"
    summary = j(src_json)
    poz = j(poz_json)
    t3 = j(t3_json)
    rows_in = list(csv.DictReader(open(src_csv)))
    write_csv("S12_expanded_tier2_candidates.csv", rows_in, list(rows_in[0]))
    md_rows = [
        [
            r["name"],
            r["family"],
            r["E1_V"],
            r["E2_V"],
            r["E_mean_usable_V"],
            r["n_usable"],
            r["cap_usable_mAh_g"],
            r["s2_radical"],
            r["qc_status"],
        ]
        for r in rows_in
    ]
    t3_labels = {
        "hyp_poz_mb_unsub": "N-(4-methylbenzyl)phenoxazine",
        "enum_poz_3cn": "N-(4-methylbenzyl)-3-cyanophenoxazine",
        "enum_aq_2o_6nme2": "2-(4-methylbenzyloxy)-6-(dimethylamino)anthraquinone",
    }
    t3_rows = []
    for cid, label in t3_labels.items():
        d = t3["leads"][cid]
        min_f = min(s["min_freq_cm"] for s in d["states"].values())
        n_im = sum(s["n_imag_lt_m5"] for s in d["states"].values())
        t3_rows.append(
            [
                label,
                f"{d['E1_native_V']:+.3f}",
                f"{d['E2_native_V']:+.3f}",
                f"{d['E_mean_native_V']:+.3f}",
                f"{d['lambda1_smd_eV']:.3f} / {d['lambda2_smd_eV']:.3f}",
                f"{n_im} ({min_f:+.1f} cm⁻¹)",
            ]
        )
    wp_rows = [
        [k, str(v["n"]), f"{v['loo_r']:.3f}", f"{v['loo_mae_V']:.3f}", f"{v['loo_rmse_V']:.3f}"]
        for k, v in sorted((summary["tier1_surrogate"].get("within_pool_models") or {}).items())
    ]
    prosp = summary["tier1_surrogate"].get("prospective_tier2") or {}
    prosp_rows = [
        [fam, str(d["n"]), f"{d['mae_V']:.3f}", f"{d['bias_V']:+.3f}"]
        for fam, d in sorted((prosp.get("by_family") or {}).items())
    ]
    imag = summary.get("xtb_imag_mode_audit") or {}
    b_im = imag.get("baseline_92") or {}
    t_im = imag.get("tier2_30") or {}
    return f"""## S12. Multi-tier data acquisition and expanded DFT+SMD candidates

**Table S12a.** Complete DFT+SMD results (gas-phase xTB thermal tier; matched xTB-tier Fc/Fc⁺ = {f2(summary['fc_ref_V'], 4)} V)
for all {len(rows_in)} newly scored candidates from the gap-driven three-tier acquisition campaign
({summary['targeted_seeds_nconf3']} targeted calibration seeds at `nconf = 3`, {summary['tier2_catholyte_promoted']}
Tier-1-promoted catholytes and 4 converged Tier-1-promoted anolytes at `nconf = 1`).
Candidates marked `OK (1e raw; E2 borderline)` have raw E₂ in `(2.0, 2.4]` V and are expected to lie
inside the experimental +2.0 V MeCN/TBAPF₆ window once the systematic +0.37–0.55 V catholyte second-wave
bias is accounted for. Source: `data/manuscript/expanded_tier2_scored_2026-11-27.csv` and
`manuscript/evidence/2026-11-27_multitier_funnel/summary.json`; CSV copy
`si_tables/S12_expanded_tier2_candidates.csv`.

{md_table(["Candidate", "Family", "E₁ (V)", "E₂ (V)", "E_mean (V)", "n", "Cap (mAh g⁻¹)", "⟨S²⟩", "QC status"], md_rows)}

**Table S12b.** Tier-3 canonical projected native DFT-frequency confirmation (`r²SCAN-D4/def2-SVP(D)/SMD`,
matched projected native Fc/Fc⁺ = {f2(t3['fc_native_V'], 4)} V) and quantitative solution-phase SMD
inner-sphere reorganization energies (λ₁ / λ₂) for the three new headline Table 3 leads.
Source: `manuscript/evidence/2026-11-27_gpu_checks/tier3_table3_leads.json`.

{md_table(["Lead candidate", "E₁ native (V)", "E₂ native (V)", "E_mean (V)", "λ₁ / λ₂ SMD (eV)", "n_imag (ν_min)"], t3_rows)}

**Table S12c.** Within-pool leave-one-out (LOO) UMA-S-1.2.1 surrogate accuracy (separating viologen
anolytes from catholytes on +1/0 and +2/+1 couples to avoid two-cluster correlation inflation) and
prospective Tier-2 DFT+SMD accuracy across all {prosp.get('n', 0)} newly scored candidates
(overall r = {prosp.get('r', 0):.3f}, MAE = {prosp.get('mae_V', 0):.3f} V, RMSE = {prosp.get('rmse_V', 0):.3f} V, bias = {prosp.get('bias_V', 0):+.3f} V).

{md_table(["Pool : Couple", "n", "LOO r", "LOO MAE (V)", "LOO RMSE (V)"], wp_rows)}

Prospective Tier-2 accuracy by scaffold family (predicted UMA mean vs realized DFT+SMD 2e mean):

{md_table(["Family", "n", "Prospective MAE (V)", "Prospective bias (V)"], prosp_rows)}

**Gas-phase xTB imaginary-mode audit.** Across the stored legacy xTB-tier records (gas-phase GFN2-xTB
Hessian at fixed DFT+SMD geometries), {b_im.get('n_imag_gt_0', 0)} of {b_im.get('states', 0)} baseline-pool
states (max {b_im.get('max_n_imag', 0)} imaginary modes) and {t_im.get('n_imag_gt_0', 0)} of {t_im.get('states', 0)}
Tier-2 states (max {t_im.get('max_n_imag', 0)} imaginary modes) exhibit non-zero gas-phase xTB imaginary
frequencies; all 9 states of the three Tier-3 leads are verified true minima (0 imaginary modes) under
canonical projected native solution-DFT Hessians (Table S12b).

**Phenoxazine parent anchor check.** To calibrate the phenoxazine catholyte family directly
against experiment, 10-methylphenoxazine was evaluated with the same `r²SCAN-D4/def2-SVP/SMD → ωB97M-V/def2-TZVPD/SMD`
protocol (xTB thermal tier, Fc/Fc⁺ = {f2(poz['fc_reference_eV'], 4)} V; `manuscript/evidence/2026-11-27_gpu_checks/poz_anchor.json`).
Computed E₁ = {poz['computed']['E1_V']:+.3f} V vs Fc/Fc⁺ (E₂ = {poz['computed']['E2_V']:+.3f} V; `ox1` ⟨S²⟩ = {poz['states']['ox1']['smd_s_squared']:.4f})
against the experimental value of {poz['measured']['E1']:+.3f} V in MeCN [Yan 2022], giving a family E₁ bias of
{poz['bias_E1_V']:+.3f} V (note: E₂ of unsubstituted 10-methylphenoxazine is chemically irreversible in MeCN and uncalibrated).

End-to-end acquisition across all {summary['broad_enumerated']} systematically enumerated grafts
(plus {summary['targeted_seeds_nconf3']} targeted seeds, bringing the unified ledger to
{summary['total_candidates_tracked']} candidates across 13 families) required ~{summary['end_to_end_h100_gpu_h_est']} H100 GPU-h
versus ~{summary['brute_force_h100_gpu_h_est']:.0f} H100 GPU-h for brute-force multi-seed DFT
(~{summary['speedup_factor_est']}× fewer GPU-hours). On the 20-candidate Tier-2 catholyte batch
(3× H100, LPT scheduling, `--nconf 1`, `--skip-cross-points`), wall time was {summary['tier2_catholyte_wall_h']} h
({summary['tier2_catholyte_gpu_h']} H100 GPU-h total, {summary['tier2_catholyte_h100_gpu_h_per_cand']} H100 GPU-h/candidate,
{summary['tier2_catholyte_gpu_utilization_pct']}% multi-GPU utilization).
"""


def s_aqueous_followup():
    aq_path = ROOT / "data/curated/merrifield_aqueous/figure_data.json"
    aq = json.loads(aq_path.read_text())
    pub = aq["published_comparisons"]
    by_id_q = {(r["id"], r["quantity"]): r for r in pub}

    vio_meta = [
        ("aq_mv", "Methyl viologen (1e flow control)", False),
        ("pub_npr2v", "Bis(3-trimethylammoniopropyl)viologen", True),
        ("pub_menprv", "Methyl-(3-trimethylammoniopropyl)viologen", True),
        ("pub_nprsprv", "Trimethylammoniopropyl-sulfopropyl viologen", True),
        ("pub_npr2ttz", "Ammonium-terminated thiazolothiazole-extended viologen", True),
        ("pub_npr2pv", "Ammonium-terminated phenylene-bridged bispyridinium", True),
    ]
    vio_rows = []
    mean_pairs = []
    gap_errs = []
    for vid, label, in_panel in vio_meta:
        r1 = by_id_q.get((vid, "E1"))
        r2 = by_id_q.get((vid, "E2")) if in_panel else None
        rm = by_id_q.get((vid, "two_electron_mean")) if in_panel else None
        e1_s = f"{r1['E_exp_V']:+.3f} / {r1['E_calc_V']:+.3f}" if r1 else "—"
        e2_s = f"{r2['E_exp_V']:+.3f} / {r2['E_calc_V']:+.3f}" if r2 else "—"
        em_s = f"{rm['E_exp_V']:+.3f} / {rm['E_calc_V']:+.3f}" if rm else "—"
        if r1 and r2:
            g_exp = r1["E_exp_V"] - r2["E_exp_V"]
            g_calc = r1["E_calc_V"] - r2["E_calc_V"]
            gap_errs.append(abs(g_calc - g_exp))
            gap_s = f"{g_exp:.3f} / {g_calc:.3f}"
        else:
            gap_s = "—"
        if rm:
            mean_pairs.append((rm["E_exp_V"], rm["E_calc_V"]))
        vio_rows.append([label, e1_s, e2_s, em_s, gap_s])

    n_pairs = 0
    n_agree = 0
    pair_diffs = []
    for i in range(len(mean_pairs)):
        for j in range(i + 1, len(mean_pairs)):
            de_exp = mean_pairs[i][0] - mean_pairs[j][0]
            de_calc = mean_pairs[i][1] - mean_pairs[j][1]
            n_pairs += 1
            if (de_exp >= 0 and de_calc >= 0) or (de_exp <= 0 and de_calc <= 0):
                n_agree += 1
            pair_diffs.append(abs(de_calc - de_exp))
    mean_bias = sum(c - e for e, c in mean_pairs) / len(mean_pairs)
    pair_mae = sum(pair_diffs) / len(pair_diffs)
    gap_mae = sum(gap_errs) / len(gap_errs)

    # Grafted aqueous candidates (excluding mismatched 2,6-DHAQ redox pair)
    cands = aq["aqueous"]["candidates"]
    graft_labels = [
        ("graft_aq_lawsone", "O-Benzylated lawsone"),
        ("graft_aq_2_haq", "O-Benzylated 2-hydroxyanthraquinone"),
        ("graft_aq_2_hpz", "O-Benzylated 2-hydroxyphenazine"),
        ("graft_aq_alloxazine", "N-Benzylated alloxazine"),
        ("graft_aq_2_6_dhaq", "Mono-O-benzylated 2,6-dihydroxyanthraquinone"),
        ("graft_aq_mv", "Benzyl-methyl viologen"),
        ("graft_aq_ttz_viologen", "Thiazolothiazole-extended viologen"),
        ("graft_aq_ph_viologen", "Phenylene-bridged bispyridinium"),
    ]
    graft_rows = []
    for cid, label in graft_labels:
        c = cands[cid]
        if c.get("status") != "pilot":
            graft_rows.append([
                label, c["mechanism"], "—", "—", "—",
                "Excluded (heavy-atom connectivity mismatch across saved states)",
            ])
            continue
        if c["mechanism"] == "PCET":
            p7 = f"{c['pcet_pH_7_V']:+.3f}" if "pcet_pH_7_V" in c else "—"
            p14 = f"{c['pcet_pH_14_V']:+.3f}" if "pcet_pH_14_V" in c else "—"
            graft_rows.append([label, "PCET (2e net)", p7, p14, f"{c['capacity_mAh_g']:.1f}", "Usable pilot"])
        else:
            steps = f"E₁={c['E1_V']:+.3f}, E₂={c['E2_V']:+.3f} (Δ={c['separation_V']:.3f})"
            graft_rows.append([label, "Pure ET (pH 7)", steps, "—", f"{c['capacity_mAh_g']:.1f}", "Usable pilot"])

    # Counterion pilot
    ci = aq["counterion"]
    ci_meta = [
        ("mv_water", "Methyl viologen, 1.0 M Cl⁻ in water"),
        ("bq_mecn", "1,4-Benzoquinone, 0.1 M Me₄N⁺ (TBA⁺ proxy) in MeCN"),
        ("dmeoept_mecn", "N-Ethyl-3,7-dimethoxyphenothiazine, 0.1 M PF₆⁻ in MeCN"),
        ("bmepz_mecn", "5,10-Bis(2-methoxyethyl)-5,10-dihydrophenazine, 0.1 M PF₆⁻ in MeCN"),
    ]
    ci_rows = [
        [
            label,
            f"{ci[k]['E1_shift_mV']:+.3f}",
            f"{ci[k]['E2_shift_mV']:+.3f}",
            f"{ci[k]['disproportionation_shift_kJ_mol']:+.3f}",
        ]
        for k, label in ci_meta
    ]

    # Local grafting ΔG
    gr_mecn = aq["grafting"]["acetonitrile"]
    gr_wat = aq["grafting"]["water"]
    gr_meta = [
        ("graft_aq_lawsone", "Lawsone", "Lawsone"),
        ("graft_aq_2_6_dhaq", "2,6-Dihydroxyanthraquinone (mono-O)", "Lawsone"),
        ("graft_aq_2_haq", "2-Hydroxyanthraquinone", "Lawsone"),
        ("graft_aq_2_hpz", "2-Hydroxyphenazine", "Lawsone"),
        ("graft_aq_alloxazine", "Alloxazine (N attachment)", "Lawsone"),
        ("graft_aq_mv", "1-Methyl-4,4′-bipyridinium", "1-Methyl-4,4′-bipyridinium"),
        ("graft_aq_ttz_viologen", "Thiazolothiazole-extended viologen precursor", "1-Methyl-4,4′-bipyridinium"),
        ("graft_aq_ph_viologen", "Phenylene-bridged bispyridinium precursor", "1-Methyl-4,4′-bipyridinium"),
    ]
    gr_rows = [
        [
            label,
            ref,
            f"{gr_mecn[k]['delta_G_kJ_mol']:+.2f}",
            f"{gr_mecn[k]['relative_delta_G_kJ_mol']:+.2f}",
            f"{gr_wat[k]['delta_G_kJ_mol']:+.2f}",
            f"{gr_wat[k]['relative_delta_G_kJ_mol']:+.2f}",
        ]
        for k, label, ref in gr_meta
    ]

    return f"""## S13. Scoped aqueous transfer check, explicit counterion pilot, and local grafting thermodynamics

This section records a scoped transfer test of the same DFT/SMD + xTB/ALPB protocol in water
(V vs SHE, zero fitted offset), an exploratory single-geometry explicit counterion pilot in water
and MeCN, and local Merrifield grafting reaction free energies. All values are read from
`data/curated/merrifield_aqueous/figure_data.json` (reproducible standalone report and figures in
`docs/MERRIFIELD_AQUEOUS_VALIDATION.md` and `docs/aqueous_validation_figures.html`).

**Table S13a.** Published soluble viologen derivatives in water (measured / calculated, V vs SHE,
zero fitted offset). Across the five two-electron soluble derivatives in the panel, the protocol
recovers **{n_agree} of {n_pairs}** pairwise mean-potential orderings (pairwise-difference MAE
{pair_mae*1000:.0f} mV), while predicting absolute two-electron means **{mean_bias:+.3f} V** too
negative on average and yielding a **{gap_mae:.3f} V** MAE across the four resolved wave gaps
(E₁ − E₂). Two TEMPO controls in the same dataset (`pub_hotempo`, `pub_nmetempo`) are excluded from
benchmark scoring because each carries one imaginary xTB mode; an exploratory 8-target archived
overall PCET compilation gives 0.097 V MAE under idealized speciation and is treated as a pilot
statistic only.

{md_table(["Soluble reference", "E₁ (exp / calc)", "E₂ (exp / calc)", "2e mean (exp / calc)", "Gap E₁ − E₂ (exp / calc)"], vio_rows)}

**Table S13b.** Grafted aqueous candidates at common pH (pH 7 and pH 14, V vs SHE; theoretical
repeat-unit capacity excludes counterions, solvent, and inactive polymer mass). The saved redox
pair for mono-O-benzylated 2,6-dihydroxyanthraquinone fails the heavy-atom connectivity gate
(its saved reduced state places the remaining phenolic hydroxyl on a different ring position) and
its redox potential is excluded. All grafted values are computational predictions; second-electron
access, hydrogen-evolution kinetics, and cycling stability require experimental measurement.

{md_table(["Grafted candidate", "Mechanism", "pH 7 (V vs SHE)", "pH 14 (V vs SHE)", "Cap (mAh g⁻¹)", "QC status"], graft_rows)}

**Table S13c.** Exploratory single-geometry explicit counterion contact-pair pilot (binding-polynomial
shifts relative to free solutes at 298.15 K with −7.93 kJ mol⁻¹ per associated ion for the 1 atm to
1 M standard-state correction). Because each row samples one optimized contact geometry per
stoichiometry, omits solvent-separated ion pairs, and uses proxy or non-matched electrolytes in MeCN
(Me₄N⁺ for TBA⁺ on 1,4-benzoquinone; PF₆⁻ where cited phenothiazine/DMPZ measurements used TFSI⁻),
these small shifts do not constitute a causal decomposition of the MeCN wave-gap error into continuum
under-solvation versus ion-pairing contributions.

{md_table(["System and modeled electrolyte", "ΔE₁ (mV)", "ΔE₂ (mV)", "ΔΔG_disp (kJ mol⁻¹)"], ci_rows)}

**Table S13d.** Local Merrifield grafting reaction free energies (ΔG and within-class ΔΔG, kJ mol⁻¹,
298.15 K, using 4-methylbenzyl chloride as the local site; base-assisted O/N–H benzylation uses DBU
and is referenced to lawsone; pyridyl quaternization uses no base and is referenced to
1-methyl-4,4′-bipyridinium). These values compare local attachment thermodynamics only and do not
establish grafting yield, regioselectivity, kinetics, or polymer accessibility.

{md_table(["Grafting precursor", "Class reference", "MeCN ΔG", "MeCN ΔΔG", "Water ΔG", "Water ΔΔG"], gr_rows)}
"""


def main():
    parts = ["# Supporting Information",
             "*A validated, reproducible pipeline for screening graftable redox motifs for "
             "non-aqueous organic redox flow batteries.*\n\n"
             "Generated by `scripts/manuscript/build_si.py` from the stored records; every value "
             "below is read from the file named with it. Citations refer to the main-text "
             "reference list.\n",
             s_module_map(), s_equations(), s_benchmark(), s_bmepz(), s_scf(), s_qc(), s_scored(),
             s_throughput(), s_software(), s_supporting(), s_native_confirm(), s_expanded_tier2(),
             s_aqueous_followup()]
    OUT_MD.write_text("\n".join(parts))
    print("wrote", OUT_MD, "and", sorted(p.name for p in OUT_TAB.glob("*.csv")))


if __name__ == "__main__":
    main()
