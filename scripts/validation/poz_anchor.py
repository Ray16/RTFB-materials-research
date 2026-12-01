#!/usr/bin/env python
"""Family-specific catholyte anchor for phenoxazine (POZ): compute the exact
10-methylphenoxazine parent at the same DFT+SMD / legacy-xTB-RRHO level as the pool,
and compare its first oxidation potential to the measured +0.25 V vs Fc/Fc+ in MeCN
(Yan, Walser-Kuntz & Sanford, ACS Materials Lett. 2022, 4, 733-739;
DOI: 10.1021/acsmaterialslett.2c00050).

Follows the identical reproducible evidence format as scripts/validation/bmepz_anchor.py.
Run on a GPU via gpu_reserve.
"""
import hashlib
import json
import os
import shutil
import socket
import time
from pathlib import Path

os.environ.setdefault("XTB_BIN", "/nfs/lambda_stor_01/homes/rzhu/miniforge3/envs/redox/bin/xtb")

from ase.io import read as aseread
from rdkit import Chem
from rdkit.Chem import AllChem

from redox.backends.dft import dft_smd, _thermal_correction
from redox.core.common import DFT, ROOT, read_result
from redox.core.io import atomic_write_json
from redox.core.protocol import software_versions

EVIDENCE = ROOT / "manuscript" / "evidence" / f"{time.strftime('%Y-%m-%d')}_gpu_checks"
SCRATCH = Path(os.environ.get("TMPDIR", "/tmp")) / "poz_anchor"
SCRATCH.mkdir(parents=True, exist_ok=True)

POZ_ME = "CN1c2ccccc2Oc2ccccc21"  # 10-methylphenoxazine
STATES = [("neu", 0, 1), ("ox1", 1, 2), ("ox2", 2, 1)]
MEAS = {"E1": 0.25}  # V vs Fc/Fc+, MeCN (Yan, Walser-Kuntz & Sanford 2022)


def start_xyz():
    m = Chem.AddHs(Chem.MolFromSmiles(POZ_ME))
    AllChem.EmbedMolecule(m, randomSeed=0xC0FFEE)
    AllChem.MMFFOptimizeMolecule(m)
    p = SCRATCH / "poz_me_start.xyz"
    conf = m.GetConformer()
    syms = [a.GetSymbol() for a in m.GetAtoms()]
    with open(p, "w") as f:
        f.write(f"{m.GetNumAtoms()}\n\n")
        for s, i in zip(syms, range(m.GetNumAtoms())):
            pos = conf.GetAtomPosition(i)
            f.write(f"{s} {pos.x} {pos.y} {pos.z}\n")
    return p


def _sha256(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def fc_ref(prov=None):
    fg = {}
    for s in ("neu", "ox"):
        r = read_result("ferrocene", s)
        at = aseread(str(DFT / "ferrocene" / s / "opt.xyz"))
        th = _thermal_correction(at, int(r["charge"]), int(r["mult"]))["g_thermal_eV"]
        fg[s] = r["e_smd_eV"] + th
        if prov is not None:
            prov[s] = dict(
                e_smd_eV=r["e_smd_eV"],
                g_thermal_eV=th,
                G_eV=fg[s],
                geometry_sha256=_sha256(DFT / "ferrocene" / s / "opt.xyz"),
                result_sha256=_sha256(DFT / "ferrocene" / s / "result.json"),
            )
    return fg["ox"] - fg["neu"]


def main():
    t_start = time.perf_counter()
    start = start_xyz()
    fc_prov = {}
    fcref = fc_ref(fc_prov)
    print(f"ferrocene legacy fcref = {fcref:.4f} eV", flush=True)
    G = {}
    states = {}
    EVIDENCE.mkdir(parents=True, exist_ok=True)
    for name, q, mult in STATES:
        opt_out = SCRATCH / f"{name}_opt.xyz"
        t0 = time.perf_counter()
        res = dft_smd(start, q, mult, backend="gpu", do_opt=True, do_freq=False, opt_out=opt_out)
        e_smd = res["e_smd_eV"]
        at = aseread(str(opt_out))
        th = _thermal_correction(at, q, mult)["g_thermal_eV"]
        G[name] = e_smd + th
        kept = EVIDENCE / f"poz_me_{name}_opt.xyz"
        shutil.copy(opt_out, kept)
        states[name] = dict(
            charge=q,
            mult=mult,
            e_smd_eV=e_smd,
            e_gas_eV=res.get("e_gas_eV"),
            g_thermal_eV=th,
            G_eV=G[name],
            thermal_method="gfn2-xtb RRHO (legacy tier)",
            converged=dict(
                geometry=res.get("geometry_optimization_converged"),
                smd=res.get("converged_smd"),
                gas=res.get("converged_gas"),
            ),
            scf_guesses=res.get("scf_guesses"),
            smd_scf_guess_spread_eV=res.get("smd_scf_guess_spread_eV"),
            smd_scf_escalated=res.get("smd_scf_escalated"),
            smd_s_squared=res.get("smd_s_squared"),
            opt_level=f"{res.get('opt_xc')}-{res.get('opt_disp')}/{res.get('opt_basis')} SMD",
            energy_protocol=res.get("energy_protocol"),
            n_atoms=res.get("n_atoms"),
            n_ao_sp=res.get("n_ao_sp"),
            timing_s=dict(res.get("timing_s") or {}, state_wall=round(time.perf_counter() - t0, 1)),
            geometry=str(kept.relative_to(ROOT)),
            geometry_sha256=_sha256(kept),
        )
        print(f"[{name}] q={q} mult={mult}  e_smd={e_smd:.3f}  g_thermal={th:.3f}  G={G[name]:.3f} eV", flush=True)

    E1 = (G["ox1"] - G["neu"]) - fcref
    E2 = (G["ox2"] - G["ox1"]) - fcref
    err1 = E1 - MEAS["E1"]
    print("\n=== 10-methylphenoxazine parent, computed vs measured (V vs Fc) ===")
    print(f"  E1: calc {E1:+.3f}  meas {MEAS['E1']:+.3f}  err {err1:+.3f}")
    print(f"  E2: calc {E2:+.3f}  (2nd wave not scored against E1-only anchor)")

    record = dict(
        purpose="family-specific calibration check for the phenoxazine (POZ) catholytes",
        molecule="10-methylphenoxazine",
        smiles=POZ_ME,
        route=(
            "RDKit ETKDG(seed 0xC0FFEE)+MMFF start for every state -> DFT+SMD opt -> "
            "active-protocol SP -> GFN2-xTB RRHO (legacy ranking tier); single seed, "
            "no UMA/xTB-ALPB pre-optimization"
        ),
        measured=dict(
            MEAS,
            units="V vs Fc/Fc+, MeCN",
            citation="Yan, Walser-Kuntz & Sanford, ACS Materials Lett. 2022, 4, 733-739",
            doi="10.1021/acsmaterialslett.2c00050",
        ),
        fc_reference_eV=fcref,
        fc_reference_records=fc_prov,
        states=states,
        computed=dict(E1_V=E1, E2_V=E2, E_mean_V=0.5 * (E1 + E2)),
        error_V=dict(E1=err1),
        bias_E1_V=err1,
        host=socket.gethostname(),
        wall_s=round(time.perf_counter() - t_start, 1),
        software=software_versions(),
        date=time.strftime("%Y-%m-%d"),
    )
    out = EVIDENCE / "poz_anchor.json"
    atomic_write_json(out, record)
    print(f"wrote {out}", flush=True)


if __name__ == "__main__":
    main()
