"""Aqueous multi-electron redox potential calculations (pure ET and PCET vs. SHE).

Supports two distinct aqueous mechanisms without mixing them:
1. Pure outer-sphere electron transfer (e.g. viologens, extended viologens):
       O(aq) + n_e e- -> R(aq)
   Referenced against the Standard Hydrogen Electrode (SHE) using the SMD-consistent
   absolute SHE potential (4.28 V, Truhlar convention; IUPAC 4.44 V also reported for
   transparency) or an explicit level-matched internal aqueous reference.

2. Proton-coupled electron transfer (PCET, e.g. quinones, phenazines, alloxazines):
       Q(aq) + n_e e- + n_h H+(aq) -> QH_{n_h}(aq)  (n_e == n_h)
   Referenced directly against the H+(aq)/H2(g) half-cell at the exact same DFT level:
       E_PCET(pH=0 vs SHE) = -[G(QH_{n_h}, aq) - G(Q, aq) - (n_h / 2) * G(H2, g)] / (n_e * F)
   This cancels both E_abs(SHE) and G(H+, aq) identically, as well as the 1 atm -> 1 M
   solute standard-state conversion (delta_n_solutes = 0).

Half-reactions are always kept separate; no composite or weighted-sum score is formed.
"""
from __future__ import annotations

import math

from redox.core.common import EV_KJ

R_KJ_MOL_K = 0.00831446261815324
F_KJ_MOL_V = 96.48533212
SHE_ABS_TRUHLAR_V = 4.28
SHE_ABS_IUPAC_V = 4.44


def nernst_slope_V(T_K: float = 298.15) -> float:
    """Return RT ln(10) / F in Volts (0.059159 V at 298.15 K)."""
    return R_KJ_MOL_K * T_K * math.log(10.0) / F_KJ_MOL_V


def water_stability_bounds_vs_she(pH: float, T_K: float = 298.15) -> tuple[float, float]:
    """Thermodynamic HER and OER potentials (V vs. SHE) at a given pH."""
    slope = nernst_slope_V(T_K)
    e_her = -slope * float(pH)
    e_oer = 1.229 - slope * float(pH)
    return e_her, e_oer


def pure_et_potential_vs_she(
    G_ox_eV: float,
    G_red_eV: float,
    *,
    n_e: int = 1,
    she_abs_V: float = SHE_ABS_TRUHLAR_V,
    internal_offset_V: float = 0.0,
) -> dict:
    """Pure outer-sphere reduction potential O + n_e e- -> R in V vs. SHE.

    Since G_ox_eV and G_red_eV are in eV, E_abs(V) = -(G_red_eV - G_ox_eV) / n_e.
    """
    if n_e <= 0:
        raise ValueError("n_e must be a positive integer")
    dG_eV = float(G_red_eV) - float(G_ox_eV)
    E_abs_V = -dG_eV / float(n_e)
    E_vs_she_V = E_abs_V - float(she_abs_V) + float(internal_offset_V)
    return dict(
        mechanism="pure_ET",
        n_e=int(n_e),
        n_h=0,
        dG_red_eV=dG_eV,
        dG_red_kJ_mol=dG_eV * EV_KJ,
        E_abs_V=E_abs_V,
        she_abs_V=float(she_abs_V),
        internal_offset_V=float(internal_offset_V),
        E_vs_SHE_V=E_vs_she_V,
    )


def pcet_potential_vs_she(
    G_ox_eV: float,
    G_red_eV: float,
    G_h2_gas_eV: float,
    *,
    n_e: int = 2,
    n_h: int = 2,
    pH: float = 0.0,
    T_K: float = 298.15,
    pKa_red: tuple[float, ...] = (),
) -> dict:
    """Proton-coupled electron transfer potential vs. SHE via the H2(g) SHE half-cell.

    Parameters
    ----------
    G_ox_eV : float
        Solution-phase Gibbs free energy of the oxidized state Q (eV).
    G_red_eV : float
        Solution-phase Gibbs free energy of the fully protonated reduced state QH_{n_h} (eV).
    G_h2_gas_eV : float
        Gas-phase Gibbs free energy of H2(g) at the SAME DFT level and temperature (eV).
    n_e, n_h : int
        Number of electrons and protons transferred in the reference pH=0 reaction (must match).
    pH : float
        Target aqueous pH for the Nernst / Pourbaix evaluation.
    T_K : float
        Temperature in Kelvin (default 298.15 K).
    pKa_red : tuple[float, ...]
        Optional macroscopic acid dissociation constants (pKa1, pKa2, ...) of the reduced
        form QH_{n_h}. When provided, accounts for the exact Pourbaix leveling above pKa:
            E(pH) = E(pH=0) + (RT / n_e F) * ln([H+]^n_h + K_a1 [H+]^(n_h-1) + K_a1 K_a2 ...)
        which reproduces the -59 mV/pH slope below pKa1, -29.6 mV/pH between pKa1 and pKa2,
        and 0 mV/pH (pH-independent plateau) above pKa2.
    """
    if n_e <= 0 or n_h <= 0 or n_e != n_h:
        raise ValueError("Exact H2(g) SHE cancellation requires n_e == n_h > 0")
    dG_pH0_eV = float(G_red_eV) - float(G_ox_eV) - 0.5 * float(n_h) * float(G_h2_gas_eV)
    E_pH0_V = -dG_pH0_eV / float(n_e)
    slope = nernst_slope_V(T_K)

    if not pKa_red:
        E_pH_V = E_pH0_V - (float(n_h) / float(n_e)) * slope * float(pH)
    else:
        # Pourbaix polynomial: sum_{k=0}^{m} (prod_{j=1}^k 10^(-pKa_j)) * 10^(-(n_h - k)*pH)
        # Evaluated in log10 space for numerical stability.
        log10_terms = []
        cum_pka = 0.0
        for k in range(len(pKa_red) + 1):
            if k > 0:
                cum_pka += float(pKa_red[k - 1])
            log10_terms.append(-cum_pka - (n_h - k) * float(pH))
        m_max = max(log10_terms)
        log10_poly = m_max + math.log10(sum(10.0 ** (t - m_max) for t in log10_terms))
        # Note: [H+]^n_h term gives -n_h * pH -> -(n_h/n_e)*slope*pH.
        # Deprotonated terms increase log10_poly above -n_h*pH, raising E(pH) (leveling).
        E_pH_V = E_pH0_V + (slope / float(n_e)) * log10_poly

    e_her, e_oer = water_stability_bounds_vs_she(pH, T_K)
    return dict(
        mechanism="PCET",
        n_e=int(n_e),
        n_h=int(n_h),
        pH=float(pH),
        pKa_red=list(pKa_red),
        dG_pH0_eV=dG_pH0_eV,
        dG_pH0_kJ_mol=dG_pH0_eV * EV_KJ,
        E_pH0_vs_SHE_V=E_pH0_V,
        E_vs_SHE_V=E_pH_V,
        water_HER_V=e_her,
        water_OER_V=e_oer,
        within_thermodynamic_water_window=bool(e_her <= E_pH_V <= e_oer),
    )
