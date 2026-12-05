# Aqueous follow-up evidence

These inputs preserve the existing `results/next_steps_2026-12-01/` aggregate
records for a calculation-free replay. They do not replace the original QM logs,
geometries, conformer ensembles, or projected-thermal certificates.

| Pinned file | Original source |
|---|---|
| `aqueous_snapshot.json` | `aqueous/aqueous_benchmark_and_candidates.json` |
| `grafting_snapshot.json` | `grafting/aqueous_grafting_dg.json` |
| `counterion_snapshot.csv` | `counterion/counterion_validation.csv` |
| `literature_evidence.json` | Targeted primary-source assessment on 2026-12-04, including the three papers supplied in chat |
| `citation_metadata.json` | Crossref title/DOI checks; HTTP 429 responses remain explicitly marked unsuccessful |

Run from the repository root in an environment with RDKit:

```bash
OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 \
python scripts/validation/audit_aqueous_followup.py
```

The output is `results/aqueous_followup_audit.json`. It includes input SHA-256
hashes, recomputed grafting energies, atom/charge balance, recorded convergence
and mode checks, literature scope, individual pure-electron-transfer potentials,
and Pareto comparisons restricted to the same pH and mechanism. Passing these
checks establishes internal consistency of the historical records. It does not
establish experimental material performance or independently requalify geometries.

The original candidate ranking and historical literature strings are preserved
in the snapshots. Use the audit output for the revised comparison. In particular,
the phenylene-bridged comparison uses Pan et al., ACS Applied Materials &
Interfaces (2021), DOI 10.1021/acsami.1c09019. Their terminal ammonium substituents
and tetracationic starting state differ from the grafted benzyl/methyl dication.
The existing 2018 sulfonated-viologen reference is not a phenylene-bridge match.

## Interpretation

The historical grafting model uses 4-methylbenzyl chloride for a Merrifield site.
Base-assisted substitutions include DBU, protonated DBU, and separated chloride;
quaternizations include separated chloride. Both conserve solute count, so the
1 atm to 1 M correction cancels. Compare relative energies within each reaction
class: lawsone for base-assisted substitution and benzyl/methyl viologen for
quaternization. These are solution-phase local-site thermodynamics, not barriers,
grafting yields, or polymer solubility predictions. Water is a solvation reference;
its use in the model does not establish water as a practical grafting solvent.

Alloxazine, anthraquinone and phenazine literature supports aqueous two-electron
scaffolds. It does not validate the exact grafted derivatives. Methyl viologen is
a useful first-step control. Extended viologens provide stronger evidence for
using both electrons, provided the hydrophilic terminal groups and charge states
are retained. Overall PCET potentials do not establish separate first/second-step
potentials; assumed parent pKa values need verification after grafting, including
oxidized-state speciation. Molecular-model capacities omit full polymer and salt
mass and must not be presented as measured polymer capacities.

The counterion panel reports shifts below 10 mV for its four modeled systems.
Tetramethylammonium is a proxy for tetrabutylammonium; the contact-pair placement
does not sample an equilibrium ensemble. Consequently these results do not rule
out counterion effects in other electrolytes or identify the source of remaining
continuum-model errors. Wang et al., J. Phys. Chem. C (2020), DOI
10.1021/acs.jpcc.0c03632, supplies direct experimental/computational motivation
for comparisons with matched cycling ions and solvents.

## Next comparisons

Use exact published soluble molecules as an external validation set before
testing their grafted analogues: phenylene-bridged ammonium-terminated viologen,
thiazolothiazole-extended ammonium-terminated viologen, 2,6-dihydroxyanthraquinone,
7,8-dihydroxyphenazine-2-sulfonate, and alloxazine-7/8-carboxylate. Keep
first-step-only controls separate from demonstrated two-electron cycling. Extract
electrolyte, pH, reference electrode, concentration, reduced-state solubility,
cycling time and capacity loss per day alongside per-cycle figures.

A counterion sensitivity campaign should use the actual supporting ions,
matched hydration, multiple binding sites and conformers, and free/contact/
solvent-separated states for every redox state. Use binding polynomials at the
stated ion activity to calculate each potential shift. Reorganization energies
require separate consistent calculations. No new DFT, Hessians, or GPU jobs
are launched by this replay.
