"""Shared GPU DFT+SMD + ALPB-xTB thermal helper for next-steps calculations.

Protocol (identical to the manuscript active single-point tier):
  1. 3D seed via RDKit ETKDGv3 + MMFF94 (or geometry-aligned ion-pair placement)
  2. GFN2-xTB + ALPB(solvent) pre-optimization
  3. DFT + SMD(solvent) geometry optimization at r2SCAN-D4/def2-SVP (def2-SVPD for anions)
  4. DFT + SMD(solvent) single-point energy at wB97M-V/def2-TZVPD
  5. GFN2-xTB + ALPB(solvent) RRHO thermal correction at 298.15 K (1 atm convention)

Every species is cached in <workdir>/<key>/result.json + opt.xyz for resumability.
"""
from __future__ import annotations

import json
import math
import os
import time
from pathlib import Path

import numpy as np
from ase import Atoms
from ase.data import atomic_masses, atomic_numbers
from ase.io import read as ase_read
from rdkit import Chem
from rdkit.Chem import AllChem

from redox.backends.dft import (
    OPT_BASIS,
    OPT_BASIS_ANION,
    OPT_DISP,
    OPT_XC,
    SP_BASIS,
    SP_DISP,
    SP_NLC,
    SP_XC,
    _thermal_correction,
    _xtb_alpb_opt,
    dft_smd,
)
from redox.core.common import EV_KJ, HARTREE_EV, write_xyz
from redox.core.io import atomic_write_json

# Ensure TMPDIR points to a writable workspace directory (node /tmp may be full).
_DEFAULT_TMP = Path("/nfs/lambda_stor_01/homes/rzhu/0_redox_refactor/logs/tmp")
_DEFAULT_TMP.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("TMPDIR", str(_DEFAULT_TMP))
os.environ.setdefault("XTB_BIN", "/homes/rzhu/miniforge3/envs/redox/bin/xtb")
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("XTB_THREADS", "2")


def smiles_to_atoms(smiles: str, seed: int = 0xC0FFEE) -> Atoms:
    """Build a 3D ASE Atoms object from a SMILES string using RDKit ETKDGv3 + MMFF94."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES: {smiles!r}")
    mol = Chem.AddHs(mol)
    if mol.GetNumAtoms() == 1:
        sym = mol.GetAtomWithIdx(0).GetSymbol()
        return Atoms(symbols=[sym], positions=[[0.0, 0.0, 0.0]])
    if mol.GetNumAtoms() == 2 and all(a.GetSymbol() == "H" for a in mol.GetAtoms()):
        return Atoms(symbols=["H", "H"], positions=[[0.0, 0.0, 0.0], [0.0, 0.0, 0.74]])
    params = AllChem.ETKDGv3()
    params.randomSeed = int(seed)
    rc = AllChem.EmbedMolecule(mol, params)
    if rc != 0:
        params.useRandomCoords = True
        rc = AllChem.EmbedMolecule(mol, params)
        if rc != 0:
            raise RuntimeError(f"RDKit 3D embed failed for {smiles!r}")
    try:
        AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
    except Exception:
        try:
            AllChem.UFFOptimizeMolecule(mol, maxIters=500)
        except Exception:
            pass
    conf = mol.GetConformer()
    syms = [a.GetSymbol() for a in mol.GetAtoms()]
    pos = np.array([list(conf.GetAtomPosition(i)) for i in range(mol.GetNumAtoms())], float)
    pos -= pos.mean(axis=0)
    return Atoms(symbols=syms, positions=pos)


def build_ion_pair_atoms(host_atoms: Atoms, ci_smiles: str, n_ci: int = 1,
                         offset_A: float = 3.8, seed: int = 0xC0FFEE) -> Atoms:
    """Place 1 or 2 counterions along the host's principal normal axis without clashes."""
    host = host_atoms.copy()
    hpos = host.get_positions()
    hpos = hpos - hpos.mean(axis=0)
    host.set_positions(hpos)

    # Principal axes of host coordinates via SVD: last singular vector is plane normal
    _, _, vt = np.linalg.svd(hpos, full_matrices=False)
    normal = vt[-1]
    normal /= np.linalg.norm(normal)

    combined = host.copy()
    signs = [1.0] if n_ci == 1 else [1.0, -1.0]
    for idx, sgn in enumerate(signs):
        ci = smiles_to_atoms(ci_smiles, seed=seed + idx + 1)
        cpos = ci.get_positions() - ci.get_positions().mean(axis=0)
        # Estimate host half-thickness along normal + counterion radius
        h_proj = float(np.max(np.abs(hpos @ normal))) if len(hpos) else 0.0
        c_rad = float(np.max(np.linalg.norm(cpos, axis=1))) if len(cpos) > 1 else 0.0
        dist = max(offset_A, h_proj + c_rad + 2.2)
        ci.set_positions(cpos + sgn * dist * normal)
        combined += ci
    return combined


def monatomic_gibbs_thermal_eV(symbol: str, T_K: float = 298.15, mult: int = 1) -> float:
    """Exact Sackur-Tetrode ideal-gas translational + electronic Gibbs thermal energy (1 atm, eV)."""
    k_B = 1.380649e-23
    h = 6.62607015e-34
    e_charge = 1.602176634e-19
    amu = 1.66053906660e-27
    p_atm = 101325.0
    m = atomic_masses[atomic_numbers[symbol]] * amu
    q_trans = ((2.0 * math.pi * m * k_B * T_K) / (h * h)) ** 1.5 * (k_B * T_K / p_atm)
    S_trans = k_B * (math.log(q_trans) + 2.5)
    S_elec = k_B * math.log(float(mult))
    H_trans = 2.5 * k_B * T_K
    G_J = H_trans - T_K * (S_trans + S_elec)
    return G_J / e_charge


def compute_species(
    workdir: Path,
    key: str,
    smiles: str | None,
    charge: int,
    mult: int,
    solvent: str = "water",
    *,
    atoms_init: Atoms | None = None,
    backend: str = "gpu",
    gas_only: bool = False,
    force: bool = False,
) -> dict:
    """Compute (or load cached) DFT+SMD + ALPB-xTB thermal free energy for one species."""
    sdir = workdir / key
    sdir.mkdir(parents=True, exist_ok=True)
    rj = sdir / "result.json"
    if rj.exists() and not force:
        rec = json.loads(rj.read_text())
        if rec.get("ok") and rec.get("G_eV") is not None:
            print(f"[cache] {key} (q={charge}, m={mult}, solv={'gas' if gas_only else solvent}): "
                  f"G={rec['G_eV']:.6f} eV", flush=True)
            return rec

    t0 = time.perf_counter()
    atoms = atoms_init.copy() if atoms_init is not None else smiles_to_atoms(smiles)
    init_xyz = sdir / "init.xyz"
    write_xyz(atoms, init_xyz, comment=f"{key} init")

    # Monatomic ion (e.g., Cl-): no geometry optimization needed, exact Sackur-Tetrode thermal
    if len(atoms) == 1:
        opt_xyz = sdir / "opt.xyz"
        write_xyz(atoms, opt_xyz, comment=f"{key} single atom")
        res = dft_smd(
            opt_xyz, charge, mult,
            solvent=solvent, do_opt=False, do_gas=gas_only, do_smd=not gas_only,
            do_freq=False, backend=backend,
        )
        e_eV = res["e_gas_eV"] if gas_only else res["e_smd_eV"]
        g_th = monatomic_gibbs_thermal_eV(atoms.get_chemical_symbols()[0], mult=mult)
        out = dict(
            key=key, smiles=smiles, charge=int(charge), mult=int(mult),
            solvent="gas" if gas_only else solvent,
            e_elec_eV=float(e_eV), g_thermal_eV=float(g_th),
            G_eV=float(e_eV + g_th), n_imag=0,
            thermal_method="sackur-tetrode (298.15K, 1atm)",
            converged=bool(res.get("converged_gas" if gas_only else "converged_smd")),
            elapsed_s=round(time.perf_counter() - t0, 2),
            ok=True,
        )
        atomic_write_json(rj, out)
        print(f"[done ] {key} (monatomic): G={out['G_eV']:.6f} eV ({out['elapsed_s']}s)", flush=True)
        return out

    # Gas-phase molecule (e.g. H2)
    if gas_only:
        from pyscf import gto
        from pyscf.geomopt.geometric_solver import kernel as geomopt_fn
        from redox.backends.dft import _dft_module, _mol_to_atoms
        dft_mod = _dft_module(backend)
        mol = gto.M(
            atom="\n".join(f"{s} {p[0]} {p[1]} {p[2]}" for s, p in zip(atoms.get_chemical_symbols(), atoms.positions)),
            basis=OPT_BASIS, charge=int(charge), spin=int(mult) - 1, verbose=0,
        )
        mf_opt = (dft_mod.RKS if int(mult) == 1 else dft_mod.UKS)(mol).density_fit()
        mf_opt.xc = OPT_XC
        if OPT_DISP:
            mf_opt.disp = OPT_DISP
        conv, mol_opt = geomopt_fn(mf_opt.nuc_grad_method().as_scanner(), maxsteps=50)
        opt_atoms = _mol_to_atoms(mol_opt)
        opt_xyz = sdir / "opt.xyz"
        write_xyz(opt_atoms, opt_xyz, comment=f"{key} gas opt")
        res = dft_smd(
            opt_xyz, charge, mult, do_opt=False, do_gas=True, do_smd=False,
            do_freq=False, backend=backend,
        )
        th = _thermal_correction(opt_atoms, charge, mult, solvent=None)
        e_eV = float(res["e_gas_eV"])
        g_th = float(th["g_thermal_eV"])
        out = dict(
            key=key, smiles=smiles, charge=int(charge), mult=int(mult),
            solvent="gas",
            e_elec_eV=e_eV, g_thermal_eV=g_th, G_eV=e_eV + g_th,
            n_imag=th.get("n_imag"), thermal_method=th.get("thermal_method"),
            converged=bool(conv and res.get("converged_gas")),
            elapsed_s=round(time.perf_counter() - t0, 2),
            ok=True,
        )
        atomic_write_json(rj, out)
        print(f"[done ] {key} (gas): G={out['G_eV']:.6f} eV ({out['elapsed_s']}s)", flush=True)
        return out

    # Polyatomic solvated species: xTB-ALPB pre-opt -> DFT+SMD opt + SP -> xTB-ALPB thermal
    atoms_pre, pre_ok = _xtb_alpb_opt(atoms, int(charge), int(mult), solvent=solvent)
    pre_xyz = sdir / "preopt.xyz"
    write_xyz(atoms_pre, pre_xyz, comment=f"{key} xtb-alpb({solvent}) preopt ok={pre_ok}")
    opt_xyz = sdir / "opt.xyz"
    res = dft_smd(
        pre_xyz, int(charge), int(mult),
        solvent=solvent, do_opt=True, do_gas=False, do_smd=True, do_freq=False,
        opt_out=opt_xyz, max_opt_steps=100, assert_convergence=False,
        backend=backend, return_atoms=True,
    )
    opt_atoms = res.pop("_atoms")
    th = _thermal_correction(opt_atoms, int(charge), int(mult), solvent=solvent)
    e_eV = float(res["e_smd_eV"])
    g_th = float(th["g_thermal_eV"])
    out = dict(
        key=key, smiles=smiles, charge=int(charge), mult=int(mult),
        solvent=solvent,
        preopt_ok=bool(pre_ok),
        opt_converged=bool(res.get("geometry_optimization_converged")),
        scf_converged=bool(res.get("converged_smd")),
        e_elec_eV=e_eV,
        g_thermal_eV=g_th,
        G_eV=e_eV + g_th,
        n_imag=th.get("n_imag"),
        thermal_method=th.get("thermal_method"),
        smd_spin_contam=res.get("smd_spin_contam"),
        smd_s_squared=res.get("smd_s_squared"),
        elapsed_s=round(time.perf_counter() - t0, 2),
        ok=bool(res.get("converged_smd")),
    )
    atomic_write_json(rj, out)
    print(f"[done ] {key} ({solvent}, q={charge}, m={mult}): G={out['G_eV']:.6f} eV, "
          f"opt={out['opt_converged']}, scf={out['scf_converged']}, n_imag={out['n_imag']} "
          f"({out['elapsed_s']}s)", flush=True)
    return out
