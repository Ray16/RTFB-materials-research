# Aqueous validation of Merrifield-grafted redox motifs

The fixed water protocol reproduces the **order of the two-electron mean potentials** for all five published soluble viologen derivatives in the panel. The absolute predictions are **0.31 V too negative on average**, and the model misses some individual wave separations by 0.17–0.25 V. In the grafted series, **N-benzylated alloxazine and O-benzylated 2-hydroxyphenazine** form the provisional alkaline trade-off. **Thiazolothiazole-extended viologen** has the least negative second step among the three grafted viologens. The chloride contact-pair pilot shifts either methyl viologen step by only 0.12 mV at the modeled conditions. Eight grafting reactions reproduce as exergonic in both solvents, with lawsone and 1-methyl-4,4′-bipyridinium as the two route references.

## Figures

The [HTML figure guide](aqueous_validation_figures.html) explains the experimental and computed values shown in each figure.

For a short walkthrough, start with the published viologen means to show the
relative ordering and absolute bias. Follow with the grafted viologen steps
and the pH 14 PCET comparison to show what that benchmark supports for candidate
selection. Close with the counterion and grafting plots to explain the modeling
choices and the remaining limits on material claims.

| [Figure | What it shows |
| --- | --- |
| Published aqueous parity](figures/merrifield_aqueous/published_aqueous_parity.png) | Overall PCET, first and second reductions, and the collective phenylene wave. The shaded band shows ±0.20 V from parity. |
| [Published viologen means](figures/merrifield_aqueous/published_viologen_means.png) | The five soluble viologen means retain their order despite the absolute offset. |
| [Published viologen wave gaps](figures/merrifield_aqueous/published_viologen_wave_gaps.png) | Calculated and measured E1 − E2 for the four derivatives with individually reported waves. |
| [Grafted PCET at pH 7](figures/merrifield_aqueous/grafted_pcet_ph7.png) | Potential and capacity for the neutral-pH candidates. The dashed vertical line marks ideal hydrogen evolution. |
| [Grafted PCET at pH 14](figures/merrifield_aqueous/grafted_pcet_ph14.png) | Potential and capacity for the alkaline candidates. The unqualified 2,6-dihydroxyanthraquinone redox pair is omitted. |
| [Grafted viologen steps](figures/merrifield_aqueous/grafted_viologen_steps.png) | E1 and E2 for the three grafts with the ideal pH 7 hydrogen-evolution line. |
| [Explicit counterion sensitivity](figures/merrifield_aqueous/counterion_potential_shifts.png) | Signed E1 and E2 shifts in the four single-geometry contact-pair pilots. |
| [Relative grafting free energies](figures/merrifield_aqueous/grafting_free_energies.png) | Water and acetonitrile ΔΔG values within each reaction class. The upper group uses lawsone as its reference, and the lower group uses 1-methyl-4,4′-bipyridinium. |

## Aqueous literature and the benchmark

The parity figure uses AQS for anthraquinone-2-sulfonate, AQDS for anthraquinone-2,7-disulfonate, 2,6-DHAQ for 2,6-dihydroxyanthraquinone, DHPS for 7,8-dihydroxyphenazine-2-sulfonate, and ACA for alloxazine-7-carboxylic acid. The viologen labels BTMAP-Vi, Me(NPr)V, (NPr)(SPr)V, and TTz viologen refer to the bis(trimethylammoniopropyl), methyl/trimethylammoniopropyl, trimethylammoniopropyl/sulfopropyl, and thiazolothiazole-extended compounds, respectively.

Useful screening precedents span three different observables. Er et al. screened 1,710 quinone/hydroquinone pairs for their overall two-electron, two-proton potential. RedDB uses the same type of net couple for quinones and aza-aromatics. A recent computational/experimental negolyte screen calibrated a single one-electron reduction with aqueous continuum solvation. For both sequential one-electron steps, DeBruler et al. used electronic-structure analysis to design extended bipyridiniums and subsequently cycled them in neutral flow cells. Achazi et al. benchmarked both steps for benzazolyl-pyridinyl motifs with a conformer/DFT workflow in **acetonitrile**. [Er et al.](https://doi.org/10.1039/C4SC03030C) · [RedDB](https://doi.org/10.1038/s41597-022-01832-2) · [Aqueous single-reduction screen](https://doi.org/10.1021/acselectrochem.6c00233) · [DeBruler et al.](https://doi.org/10.1021/jacsau.2c00184) · [Achazi et al.](https://doi.org/10.1002/jcc.27299)

Here the calculations use the project’s water SMD/ALPB protocol with zero fitted offset. Potentials are in V versus SHE, treating literature NHE values on the same scale. Each potential cell gives **measured → calculated**. The mean of two sequential reductions is a thermodynamic endpoint quantity. The individual steps determine the voltage plateaus.

| Soluble reference | What the experiment supports | First step | Second step | Two-electron mean |
| --- | --- | ---: | ---: | ---: |
| Methyl viologen | First-electron flow control. The second wave has stripping/irreversibility in NaCl. [Liu et al.](https://doi.org/10.1002/aenm.201501449) · [DeBruler et al., Fig. 1](https://doi.org/10.1016/j.chempr.2017.11.001) | −0.446 → −0.650 | — | — |
| Bis(3-trimethylammoniopropyl)viologen | Both steps cycled in flow. CV in 0.5 M NaCl. [DeBruler et al., Table 1 and Fig. 5](https://doi.org/10.1016/j.chempr.2017.11.001) | −0.350 → −0.563 | −0.720 → −1.073 | −0.535 → −0.818 |
| Methyl-(3-trimethylammoniopropyl)viologen | Both steps cycled in flow, with separate voltage cutoffs also tested. [DeBruler et al., Table 1 and Fig. 5](https://doi.org/10.1016/j.chempr.2017.11.001) | −0.390 → −0.608 | −0.780 → −1.099 | −0.585 → −0.854 |
| Trimethylammoniopropyl-sulfopropyl viologen | Two reversible electrochemical steps in 0.5 M NaCl. Flow evidence in that paper concerns the other derivatives. [DeBruler et al., Table 1](https://doi.org/10.1016/j.chempr.2017.11.001) | −0.370 → −0.766 | −0.740 → −0.881 | −0.555 → −0.823 |
| Ammonium-terminated thiazolothiazole-extended viologen | Both steps cycled in flow in 2.0 M NaCl. The fitted CV waves were measured in 0.5 M NaCl. [Luo et al., Figs. 1A and S1](https://doi.org/10.1002/anie.201710517) | −0.380 → −0.610 | −0.500 → −0.899 | −0.440 → −0.754 |
| Ammonium-terminated phenylene-bridged bispyridinium | Two overlapping reductions and two-electron flow cycling in 2.0 M NaCl. CV in 0.5 M NaCl reports the collective wave. [Pan et al.](https://doi.org/10.1021/acsami.1c09019) | — | — | −0.770 → −1.189 |

All **10 of 10** pairwise mean-potential orders agree among the five literature derivatives. Pairwise voltage differences have **69 mV MAE**. Step gaps have **166 mV MAE** across the four derivatives with individual experimental targets. For example, the computed thiazolothiazole gap is **0.290 V** versus **0.120 V** measured, and the sulfopropyl derivative gives **0.115 V** versus **0.370 V**. Raising the absolute SHE constant from 4.28 to 4.44 V worsens the mean-potential MAE to **0.471 V** and leaves every gap unchanged. The potential-order result is retrospective and covers five preselected soluble derivatives. It supports ordering within that panel, while step accuracy and enrichment of working molecules across a broader screen remain unestablished. Both TEMPO controls are exploratory because their thermal receipts each contain one imaginary xTB mode.

The eight historical overall PCET targets give a **0.097 V MAE** against the archived literature values. Treat that as a pilot statistic. The compilation includes approximate targets and idealized speciation, including the unresolved primary source for the precise +0.360 V lawsone target. The stronger flow anchors are AQDS in acid (+0.213 V measured, +0.110 V calculated), 2,6-dihydroxyanthraquinone in alkali (−0.680 V, −0.662 V), alloxazine-7/8-carboxylic acid (−0.620 V, −0.574 V for the modeled 7-isomer), and 7,8-dihydroxyphenazine-2-sulfonate (−0.860 V, −0.544 V). These are overall two-electron comparisons. In Lin’s 2,6-dihydroxyanthraquinone experiment, the two endpoint states are deprotonated at pH 14 and the measured potential plateaus above about pH 11.7. The pilot uses a reduced-state-only acid/base correction, so the small numerical error there gives limited support for extrapolating to its O-graft. [AQDS](https://doi.org/10.1038/nature12909) · [2,6-Dihydroxyanthraquinone, Fig. S2](https://doi.org/10.1126/science.aab3033) · [Alloxazine-7/8-carboxylic acid](https://doi.org/10.1038/nenergy.2016.102) · [Dihydroxyphenazine sulfonate](https://doi.org/10.1038/s41560-018-0167-3) · [Free lawsone flow cell](https://doi.org/10.1016/j.ensm.2018.10.017)

## Grafted candidates at a common pH

The comparison uses anolyte potential (more negative favors cell voltage at a fixed catholyte potential) and theoretical repeat-unit capacity. The repeat-unit mass excludes counterions, solvent and inactive polymer mass. Potentials are in V versus SHE. For the net PCET rows, capacities assume the overall two-electron couple is accessed. Separate E1 and E2 are unresolved for those grafts.

| PCET graft | pH 7 net potential | pH 14 net potential | Two-electron capacity (mAh/g) | Aqueous anchor |
| --- | ---: | ---: | ---: | --- |
| O-Benzylated lawsone | +0.009 | — | 184.6 | Free lawsone cycled in alkaline electrolyte. [Hu et al.](https://doi.org/10.1016/j.ensm.2018.10.017) |
| O-Benzylated 2-hydroxyanthraquinone | −0.404 | — | 157.5 | Anthraquinone family precedent. [Huskinson et al.](https://doi.org/10.1038/nature12909) |
| O-Benzylated 2-hydroxyphenazine | −0.129 | −0.438 | 171.6 | Related hydroxylated sulfonated phenazine cycled in alkali. [Hollas et al.](https://doi.org/10.1038/s41560-018-0167-3) |
| N-Benzylated alloxazine | −0.309 | −0.590 | 162.3 | Carboxylated alloxazine cycled in alkali. [Lin et al.](https://doi.org/10.1038/nenergy.2016.102) |
| Mono-O-benzylated 2,6-dihydroxyanthraquinone | — | — | — | Unmodified parent cycled in alkali. The saved graft redox pair fails the connectivity check. [Lin et al.](https://doi.org/10.1126/science.aab3033) |

At pH 7 the four usable PCET rows trade voltage against capacity. 2-Hydroxyanthraquinone’s estimated margin to the ideal hydrogen line is only **10 mV**. At pH 14, the alloxazine graft has the lower potential and the hydroxyphenazine graft has the higher capacity among the two evaluated, connectivity-matched grafts. The errors of the free phenazine control limit confidence in the latter potential. The 2,6-dihydroxyanthraquinone precursor and **oxidized** graft pass the grafting balance. The saved **reduced** graft puts the remaining phenolic hydroxyl on a different ring position. Its former −0.716 V estimate is withdrawn. The reduced graph matching the oxidized graft is `Cc1ccc(COc2ccc3c(O)c4ccc(O)cc4c(O)c3c2)cc1`. This graph has no verified energy receipt for the redox cycle in the campaign.

| Grafted viologen at pH 7 | E1 | E2 | E1 − E2 | One- / two-electron theoretical capacity (mAh/g) |
| --- | ---: | ---: | ---: | ---: |
| Benzyl–methyl viologen | −0.635 | −1.106 | 0.471 | 92.9 / 185.9 |
| Thiazolothiazole-extended viologen | −0.641 | −0.970 | 0.330 | 62.5 / 125.1 |
| Phenylene-bridged bispyridinium | −1.138 | −1.349 | 0.212 | 73.5 / 147.1 |

Benzyl–methyl viologen is the first-step capacity control. The thiazolothiazole graft moves E2 **136 mV positive** relative to that control and is the strongest of these three candidates for testing access to the second reduction. The phenylene graft compresses the gap most, while moving both steps substantially negative. At pH 7 all six absolute predictions fall below the ideal hydrogen-evolution line (−0.414 V). Even applying the soluble methyl viologen first-step offset of +0.204 V as a sensitivity check leaves the best E2 at −0.766 V. Electrodes can sustain overpotential for hydrogen evolution. Luo et al. reported an onset near −1.0 V versus NHE with their CV setup. Neither this onset nor the performance of the soluble compounds directly transfers to the grafts. Janoschka et al. establish aqueous flow precedent for pendant viologen polymers. Kim et al. establish the same benzyl–methyl linkage on Merrifield resin in a nonaqueous battery. [Luo et al.](https://doi.org/10.1002/anie.201710517) · [Janoschka et al.](https://doi.org/10.1038/nature15746) · [Kim et al.](https://doi.org/10.1002/chem.202200149)

## Counterion sensitivity

The pilot compares free solutes and optimized contacts with one or two explicit counterions. Each association free energy uses the matched separated species and a −7.93 kJ/mol correction per associated ion at 298.15 K for the source 1-atm to 1-M convention. Binding polynomials then weight the free and paired states using ideal free-ion activities. E1 and E2 below are indexed by the experimental scan direction of the molecular ladder (reduction for the quinone and viologen, oxidation for the two positive-electrolyte motifs). The disproportionation reaction is two radical intermediates forming the two endpoint states.

| System and modeled electrolyte | ΔE1 (mV) | ΔE2 (mV) | ΔΔG disproportionation (kJ/mol) |
| --- | ---: | ---: | ---: |
| Methyl viologen, 1 M chloride in water | +0.118 | −0.118 | +0.023 |
| 1,4-Benzoquinone, 0.1 M tetramethylammonium in MeCN | +0.001 | +7.565 | −0.730 |
| N-Ethyl-3,7-dimethoxyphenothiazine, 0.1 M hexafluorophosphate in MeCN | −0.005 | −1.104 | −0.106 |
| 5,10-Bis(2-methoxyethyl)-5,10-dihydrophenazine, 0.1 M hexafluorophosphate in MeCN | −0.006 | −1.344 | −0.129 |

Aqueous chloride association is uphill by **33.71 kJ/mol** for the first chloride on the methyl viologen dication and **13.33 kJ/mol** for a chloride on the radical. The model estimates about **0.46%** of radicals as contact pairs at 1 M. These shifts are too small to explain the water benchmark’s potential errors. The MeCN rows are exploratory electrolyte comparisons. The benzoquinone calculation substitutes tetramethylammonium for tetrabutylammonium. The cited phenothiazine measurements used tetraethylammonium TFSI and the dihydrophenazine measurements used LiTFSI. The modeled pairs sample one optimized geometry per stoichiometry and omit solvent-separated structures. The pilot does not give a causal decomposition of solvation error or a change in reorganization energy. [Benzoquinone](https://doi.org/10.1021/acs.jpcc.0c03632) · [Phenothiazine](https://doi.org/10.1021/acs.chemmater.8b04770) · [Dihydrophenazine](https://doi.org/10.1016/j.chempr.2019.07.006)

Salt identity can matter through several mechanisms. Jang et al. report a **3 mV** first-wave difference between methyl viologen chloride and nitrate under their matched-anion conditions, with a **2.6-fold** difference in the reported diffusion coefficient. For aprotic anthraquinones, Kim et al. reduced the second-wave MAE from **329 to 145 mV** by modeling explicit supporting-cation pairing. For neutral aqueous bis(sulfopropyl)viologen, changing KCl to tetrabutylammonium chloride improved two-electron cycling. Aqueous redox-targeting experiments with styrenyl viologen polymers show salt-dependent swelling and accessible discharge across chloride, bromide and iodide. Small direct voltage shifts can coexist with large changes in transport, reduced-state solubility and polymer utilization. [Jang et al., Table II](https://doi.org/10.1149/1945-7111/ac2759) · [Kim et al.](https://doi.org/10.1021/acs.jpcc.6b07558) · [Bis(sulfopropyl)viologen study](https://doi.org/10.1002/batt.202500852) · [Aqueous styrenyl viologen redox targeting](https://doi.org/10.1002/chem.71148)

Use the implicit-solvent calculation as the intrinsic molecular baseline. For a lead with a strong-binding ion, multivalent or localized charges, or a measured salt-dependent step, evaluate state-specific association over multiple contact and solvent-separated geometries with matched salt and solvent. Treat salt uptake, swelling and transport separately when moving from a capped monomer to the polymer. The saved campaign lacks a matched explicit-ion calculation for the two-step ladder of an **exact aqueous Merrifield graft**.

## Local grafting ΔG

Both cycles use 4-methylbenzyl chloride as the local Merrifield site and separated solutes at 298.15 K. For O/N–H benzylation, the balanced cycle consumes DBU and releases DBUH⁺ and Cl⁻. For pyridyl quaternization, it releases Cl⁻ and uses no base. Both reactions conserve charge, atoms and total solute count. Within a reaction class, ΔΔG subtracts the matched reference cycle and cancels the shared site, chloride and any base terms. Values are in kJ/mol.

| Grafting precursor or motif | Reference | MeCN ΔG | MeCN ΔΔG | Water ΔG | Water ΔΔG |
| --- | --- | ---: | ---: | ---: | ---: |
| Lawsone | Lawsone | −33.37 | 0.00 | −27.63 | 0.00 |
| 2,6-Dihydroxyanthraquinone, mono-O attachment | Lawsone | −62.90 | −29.53 | −55.30 | −27.67 |
| 2-Hydroxyanthraquinone | Lawsone | −64.09 | −30.73 | −53.96 | −26.33 |
| 2-Hydroxyphenazine | Lawsone | −54.70 | −21.33 | −46.12 | −18.49 |
| Alloxazine, N attachment | Lawsone | −84.16 | −50.79 | −77.84 | −50.21 |
| 1-Methyl-4,4′-bipyridinium | 1-Methyl-4,4′-bipyridinium | −13.93 | 0.00 | −14.04 | 0.00 |
| Thiazolothiazole-extended viologen precursor | 1-Methyl-4,4′-bipyridinium | −12.38 | +1.56 | −11.97 | +2.07 |
| Phenylene-bridged bispyridinium precursor | 1-Methyl-4,4′-bipyridinium | −22.07 | −8.14 | −21.98 | −7.94 |

Alloxazine gives the most favorable modeled benzylation in the base-assisted class, about 50 kJ/mol below lawsone in either solvent. The two hydroxyanthraquinones exchange order between solvents and differ by only 1.2–1.3 kJ/mol. The phenylene-bridged precursor gains about 8 kJ/mol on the viologen reference, while the thiazolothiazole precursor is within about 2 kJ/mol. The calculated ΔG values are local thermodynamic descriptors at the stated conditions. Attachment barriers, N/O regioselectivity, product ion pairing, polymer accessibility and synthesis yield require independent evidence. The exact viologen replay provides a separate MeCN check at **−11.49 kJ/mol** with its documented 50 cm⁻¹ protocol and precursor selection. Kim et al. experimentally benzylated 1-methyl-4,4′-bipyridinium iodide on Merrifield resin in refluxing MeCN, yielding the chloride/iodide salt before exchange. [Exact viologen cached replay](../examples/exact_viologen_corrected_replay/README.md) · [Merrifield synthesis](https://doi.org/10.1002/chem.202200149)

## Reproduction

The focused literature search used scaffold and electrolyte queries against publisher records and their supporting information, with DOI and full-text cross-checks for the comparable measurement conditions.

Regenerate the figures from the [curated tables](../data/curated/merrifield_aqueous/figure_data.json) with Matplotlib. The figure script reads only those tables.

```bash
python scripts/plotting/validation/plot_merrifield_aqueous.py
```

To recompute the curated tables from the local calculation receipts, use the [aqueous validation commands](../scripts/README.md#aqueous-merrifield-validation). The grafting replay checks atom and charge balance and the pilot convergence and thermal flags. The redox replay requires matching heavy-atom connectivity. The ion replay recomputes the concentration-weighted shifts from the archived free energies. The protocol uses DFT/SMD electronic energies and xTB/ALPB thermal corrections at the saved geometries.
