"""Produce species receipts for the fixed aqueous electronic-structure protocol.

The calculation uses a deterministic RDKit seed, GFN2-xTB/ALPB(water)
preoptimization, DFT/SMD optimization and single-point energy, and the
xTB/ALPB thermal correction at the final geometry.
"""
from __future__ import annotations

import time
from pathlib import Path

import numpy as np
from ase import Atoms
from rdkit import Chem
from rdkit.Chem import AllChem

from redox.backends.dft import _thermal_correction, _xtb_alpb_opt, dft_smd
from redox.core.common import write_xyz
from redox.core.io import atomic_write_json


def smiles_to_atoms(smiles: str, seed: int = 0xC0FFEE) -> Atoms:
    """Build a 3D ASE Atoms object from a SMILES string using RDKit ETKDGv3 + MMFF94."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES: {smiles!r}")
    mol = Chem.AddHs(mol)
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


def compute_species(workdir: Path, key: str, smiles: str, charge: int, mult: int) -> dict:
    """Write one published aqueous state. The caller selects a vacant cache slot."""
    solvent = "water"
    sdir = workdir / key
    sdir.mkdir(parents=True, exist_ok=True)
    rj = sdir / "result.json"
    t0 = time.perf_counter()
    atoms = smiles_to_atoms(smiles)
    write_xyz(atoms, sdir / "init.xyz", comment=f"{key} init")

    # Polyatomic solvated species: xTB-ALPB pre-opt -> DFT+SMD opt + SP -> xTB-ALPB thermal
    atoms_pre, pre_ok = _xtb_alpb_opt(atoms, int(charge), int(mult), solvent=solvent)
    pre_xyz = sdir / "preopt.xyz"
    write_xyz(atoms_pre, pre_xyz, comment=f"{key} xtb-alpb({solvent}) preopt ok={pre_ok}")
    opt_xyz = sdir / "opt.xyz"
    res = dft_smd(
        pre_xyz, int(charge), int(mult),
        solvent=solvent, do_opt=True, do_gas=False, do_smd=True, do_freq=False,
        opt_out=opt_xyz, max_opt_steps=100, assert_convergence=False,
        backend="gpu", return_atoms=True,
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
