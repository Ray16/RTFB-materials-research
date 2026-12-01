"""The 'free' scorecard axes — computed with no new DFT, to complete the candidate picture.

  - NOMINAL CAPACITY: n declared adjacent-charge 1e- events and molecular weight.
      C_spec = n * F / (3.6 * MW) [mAh/g] (F = N_A*e; 1 mAh = 3.6 C).
    Exact arithmetic; potential-window, integrity, kinetics and device utilization
    are assessed separately. Counterions are excluded from this active-species mass.
  - SYNTHETIC ACCESSIBILITY: RDKit SA_Score (1 = easy ... 10 = hard). A cheap heuristic PROXY
    for synthesizability/cost, not a cost model. The deterministic input checks ensure
    the heuristic is applied to the intended graph: `_sa_prep` sanitizes, rejects dummy-atom fragments, and neutralizes where
    chemically valid; inherently-charged aziniums (no neutral form) are scored as-is and flagged
    in the `sa_species` column.
  - SOLVATION DESCRIPTOR: legacy dG_solv field = E_SMD - E_gas of a charge-zero
    state, with both electronic energies at the solution geometry. It has no phase
    thermal, lattice, counterion, concentration or polymer contribution. A charge-zero
    cycled viologen is not its resting dication salt. Gas-boundness, spin selection and
    geometry evidence require field-specific QC; no actual solubility is validated.

Each axis is labelled by trust level so the Pareto scorecard treats it correctly
(capacity = trusted objective; SA + solubility = proxy filters).

  PYTHONPATH=src python -m redox.properties.capacity_and_proxies
"""
from __future__ import annotations
import csv
import json

from redox.core.common import DFT, RESULTS, ROOT, group_ids, read_manifest

from scipy.constants import N_A as _NA, e as _E
F_C_PER_MOL = _NA * _E          # Faraday constant, exact in the 2019 SI (96485.33212 C/mol)
C_PER_MAH = 3.6
C_MASS = 12.011   # g/mol; CH3 (proxy) -> -CH2-CH< (polystyrene backbone) adds one carbon


def _tolyl_proxy():
    from rdkit import Chem
    # 4-methylbenzyl graft proxy: the ring CH3 para to the CH2 linker stands in for the chain
    return Chem.MolFromSmarts("[CH3]c1ccc([CH2])cc1")


_TOLYL_PROXY = _tolyl_proxy()

# helper / non-candidate species to skip (ion-pair, cluster, dimer, free-ion references)
SKIP = {"pf6", "mv_ip1", "mv_ip2", "mv_solv", "mv_dimer", "mv_dimer_cfg"}


def _sascorer():
    import sys
    from rdkit.Chem import RDConfig
    sys.path.append(f"{RDConfig.RDContribDir}/SA_Score")
    import sascorer
    return sascorer


def _sa_prep(smiles):
    """Prepare the EXACT molecule handed to the SA scorer, enforcing input-prep correctness.

    The scorer (Ertl fragment score) is deterministic — errors only come from the input. So:
      1. reject multi-fragment/salt strings (score the molecule, not a lattice);
      2. reject dummy/attachment atoms ([*:1]) — a fragment with an open valence would corrupt
         the fragment-contribution score (the classic bug);
      3. NEUTRALIZE where chemically valid (rdMolStandardize.Uncharger) — Ertl's score is
         calibrated on neutral molecules. N-alkyl aziniums (pyridinium, viologen) have NO
         neutral form of the same connectivity, so they stay charged and are FLAGGED, making
         the choice explicit rather than hidden.
    Returns (mol_to_score, charge, note) or (None, None, reason_to_skip).
    """
    from rdkit import Chem
    from rdkit.Chem.MolStandardize import rdMolStandardize
    if not smiles or "." in smiles:
        return None, None, "salt/multi-fragment"
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None, None, "parse-fail"
    if any(a.GetAtomicNum() == 0 for a in mol.GetAtoms()):
        return None, None, "dummy/attachment atom present"
    try:
        neutral = rdMolStandardize.Uncharger().uncharge(mol)
        Chem.SanitizeMol(neutral)
        mol = neutral
    except Exception:
        pass  # keep the sanitized original if neutralization/sanitize fails
    q = Chem.GetFormalCharge(mol)
    return mol, q, ("neutral" if q == 0 else "inherently-charged (azinium; no neutral form)")


def _manifest_smiles():
    out = {}
    mf = ROOT / "library" / "manifest.csv"
    if mf.exists():
        with mf.open() as f:
            for r in csv.DictReader(f):
                if r.get("smiles"):
                    out.setdefault(r["id"], r["smiles"])
    return out


def _states(gid):
    from redox.core.common import read_result, state_names
    st = [(s, int(r["charge"]), r) for s in state_names(gid)
          for r in [read_result(gid, s)]]
    return sorted(st, key=lambda x: -x[1])


def _n_events(states):
    """Number of declared adjacent-charge couples; accessibility is assessed separately."""
    qs = sorted({q for _, q, _ in states})
    return sum(1 for a, b in zip(qs, qs[1:]) if b - a == 1)


def _dG_solv_neutral(states):
    """Solvation of an actual charge-zero state; absent when no neutral was calculated."""
    cand = [r for s, q, r in states if q == 0]
    for r in cand:
        v = r.get("dG_solv_eV")
        if isinstance(v, (int, float)):
            return float(v)
    return None


def main():
    from rdkit import Chem
    from rdkit.Chem import Descriptors
    sascorer = _sascorer()
    smi = _manifest_smiles()

    declared = {}
    for row in read_manifest():
        declared.setdefault(row["id"], []).append((row["state"], int(row["charge"]), {}))
    gids = sorted(smi)
    rows = []
    for gid in gids:
        if gid in SKIP:
            continue
        states = _states(gid)
        s = smi.get(gid)
        mol = Chem.MolFromSmiles(s) if s else None
        if mol is None or "." in (s or ""):
            continue   # need a single well-defined molecule (salts/refs handled elsewhere)
        mw = Descriptors.MolWt(mol)         # MW of the actual monomer (charge doesn't change it)
        # Polystyrene repeat unit: each 4-methylbenzyl proxy's CH3 stands in for the chain;
        # CH3-Ar -> -[CH2-CH(Ar)]- adds exactly one C per graft site. Exact bookkeeping.
        n_graft = len(mol.GetSubstructMatches(_TOLYL_PROXY))
        mw_rep = mw + n_graft * C_MASS if n_graft else None
        n = _n_events(declared.get(gid, []))
        cspec = n * F_C_PER_MOL / (mw * C_PER_MAH) if mw else None   # mAh/g (capped monomer)
        cspec_rep = n * F_C_PER_MOL / (mw_rep * C_PER_MAH) if mw_rep else None   # mAh/g (polymer repeat unit)
        sa_mol, sa_q, sa_note = _sa_prep(s)  # hardened input prep (neutralize/guard/flag)
        if sa_mol is None:
            print(f"[skip SA] {gid}: {sa_note}", flush=True)
            continue
        sa = sascorer.calculateScore(sa_mol)
        dgs = _dG_solv_neutral(states)
        rows.append(dict(
            id=gid, n_electrons=n, MW=round(mw, 4),
            n_graft_sites=n_graft,
            MW_repeat_unit=(round(mw_rep, 4) if mw_rep else None),
            specific_capacity_mAh_g=(round(cspec, 1) if cspec else None),
            specific_capacity_repeat_unit_mAh_g=(round(cspec_rep, 1) if cspec_rep else None),
            SA_score=round(sa, 2), sa_species=sa_note,
            dGsolv_neutral_eV=(round(dgs, 3) if dgs is not None else None),
        ))

    if not rows:
        print("no candidate molecules found")
        return
    hdr = (f"{'id':22s} {'n':>2s} {'MW':>7s} {'Cspec(mAh/g)':>12s} {'SA':>5s} "
           f"{'dGsolv_neu(eV)':>14s}")
    print(hdr)
    print("-" * len(hdr))
    for r in sorted(rows, key=lambda x: -(x["specific_capacity_mAh_g"] or 0)):
        cs = f"{r['specific_capacity_mAh_g']:.1f}" if r["specific_capacity_mAh_g"] else "n/a"
        dg = f"{r['dGsolv_neutral_eV']:.3f}" if r["dGsolv_neutral_eV"] is not None else "n/a"
        print(f"{r['id']:22s} {r['n_electrons']:2d} {r['MW']:7.1f} {cs:>12s} "
              f"{r['SA_score']:5.2f} {dg:>14s}")
    print("\nTrust: capacity = nominal arithmetic; accessibility assessed separately. "
          "SA = heuristic. dGsolv = fixed-geometry electronic solvation descriptor; "
          "actual concentration and polymer solubility are unvalidated.")
    RESULTS.mkdir(exist_ok=True)
    out = RESULTS / "capacity_and_proxies.csv"
    cols = ["id", "n_electrons", "MW", "n_graft_sites", "MW_repeat_unit",
            "specific_capacity_mAh_g", "specific_capacity_repeat_unit_mAh_g",
            "SA_score", "sa_species", "dGsolv_neutral_eV"]
    with out.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=cols)
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
