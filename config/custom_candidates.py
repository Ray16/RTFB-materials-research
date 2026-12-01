"""Registered grafted motifs. Provenance is historical; current property QC comes from addressed calculation records.

Exactly one terminal [*:1] attachment and explicit (label, charge, multiplicity, n_e) ladder per motif.
Source parent measurements are not properties of these grafts.
"""
SCAFFOLD = 'Cc1ccc(C[*:1])cc1'
GROUPS = [{'id': 'exp_viologen_methoxyethyl',
  'name': "N-(4-methylbenzyl)-N'-(2-methoxyethyl)-4,4'-bipyridinium",
  'family': 'pyridine-multi-e',
  'frag': '[*:1][n+]1ccc(-c2cc[n+](CCOC)cc2)cc1',
  'states': [['ox2', 2, 1, 0], ['ox1', 1, 2, -1], ['neu', 0, 1, -2]],
  'provenance': {'type': 'uncomputed grafted proposal',
                 'source': 'https://patents.google.com/patent/US8773745B2/en',
                 'exact_grafted_experiment': False,
                 'production_qm': False,
                 'route_status': 'exact ether-cap precursor and benzylic-bromide polymer graft '
                                 'published; chloride transfer proposed',
                 'direct_merrifield_route_verified': False,
                 'experimental_parent_reference': '10.1016/j.jechem.2018.02.014',
                 'registration_stage': 'grafting and UMA warm-start only',
                 'registered': '2026-10-11'},
  'chemistry_notes': 'US8773745B2 publishes the exact monoquaternized ether-cap precursor and its '
                     'attachment to benzylic-bromide polystyrene. Borchers2022 demonstrates '
                     'chloromethylstyrene attachment with a different cap. Ether-cap transfer to '
                     'Merrifield chloride remains to establish.',
  'review_priority': 'pilot; physical metric gate pending'},
 {'id': 'exp_phthalimide_control',
  'name': 'N-(4-methylbenzyl)phthalimide',
  'family': 'mono-imide (n-type)',
  'frag': '[*:1]N1C(=O)c2ccccc2C1=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1]],
  'provenance': {'type': 'uncomputed grafted proposal',
                 'source': 'https://pubs.rsc.org/en/content/articlehtml/2019/ra/c9ra01131e',
                 'exact_grafted_experiment': False,
                 'production_qm': False,
                 'route_status': 'direct phthalimide substitution onto chloromethyl-polystyrene '
                                 'published; exact truncated proxy properties uncomputed',
                 'direct_merrifield_route_verified': True,
                 'experimental_parent_reference': '10.1021/acsaem.1c01490',
                 'registration_stage': 'grafting and UMA warm-start only',
                 'registered': '2026-10-11'},
  'chemistry_notes': 'RSC2019 C9RA01131E reports potassium phthalimide substitution onto '
                     'poly(4-chloromethylstyrene). This flag means a published direct support-reaction '
                     'precedent, not experimental execution here or validated electrochemical '
                     'performance. Daub provides monoimide one-electron evidence.',
  'review_priority': 'pilot; physical metric gate pending'},
 {'id': 'exp_ndi_hexyl_pentyloxy',
  'name': "N-[5-(4-methylbenzyloxy)pentyl]-N'-n-hexyl naphthalene diimide",
  'family': 'imide (n-type)',
  'frag': '[*:1]OCCCCCN1C(=O)c2ccc3c4c(ccc(c24)C1=O)C(=O)N(CCCCCC)C3=O',
  'states': [('neu', 0, 1, 0), ('red1', -1, 2, -1), ('red2', -2, 1, -2)],
  'provenance': {'type': 'uncomputed grafted proposal',
                 'source': 'https://pubs.rsc.org/en/content/articlehtml/2021/qm/d0qm00685h',
                 'exact_grafted_experiment': False,
                 'production_qm': False,
                 'route_status': 'exact isolated hydroxyalkyl precursor published; terminal-alcohol '
                                 'chloride graft proposed',
                 'direct_merrifield_route_verified': False,
                 'experimental_parent_reference': '10.1039/D0QM00685H',
                 'registration_stage': 'grafted inputs prepared; solution properties pending',
                 'registered': '2026-10-11'},
  'chemistry_notes': 'This removes the unestablished mono-N-H diimide requirement. The paper '
                     'esterifies the OH with norbornenecarboxylic acid; it does not report this ether '
                     'graft. Its redox data are in DCM and are not MeCN property anchors.',
  'review_priority': 'balanced first calculation batch; physical protocol gate pending'},
 {'id': 'exp_aq_1oxy',
  'name': '1-(4-methylbenzyloxy)anthracene-9,10-dione',
  'family': 'quinone (n-type)',
  'frag': '[*:1]Oc1cccc2c1C(=O)c1ccccc1C2=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'type': 'uncomputed grafted proposal',
                 'source': 'https://patents.google.com/patent/WO2004084891A1/en',
                 'exact_grafted_experiment': False,
                 'production_qm': False,
                 'route_status': 'hydroxy-AQ benzyl ether reaction-class precedent; exact 1-O resin '
                                 'route proposed',
                 'direct_merrifield_route_verified': False,
                 'experimental_parent_reference': '10.1021/acs.jpcc.2c03129',
                 'registration_stage': 'grafted inputs prepared; solution properties pending',
                 'registered': '2026-10-11'},
  'chemistry_notes': 'The cited reaction analog has a nitro substituent absent from this target. 1-O '
                     'is peri to a carbonyl; this changes intramolecular H-bonding relative to parent. '
                     'Parent benchmark half-peak potentials are not exact thermodynamic E values.',
  'review_priority': 'balanced first calculation batch; physical protocol gate pending'},
 {'id': 'design_pmdi_ethyl',
  'name': "N-(4-methylbenzyl)-N'-ethyl pyromellitic diimide",
  'family': 'imide (n-type)',
  'frag': '[*:1]n1c(=O)c2cc3c(=O)n(CC)c(=O)c3cc2c1=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'source_keys': ['pmdi'],
                 'type': 'source-inspired grafted design',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'origin': 'prior nine-imide proposal review',
                 'source': 'https://pubs.acs.org/doi/10.1021/acsaem.1c01490',
                 'registered': '2026-10-11',
                 'registration_stage': 'original39 exact graph/stereochemistry; computations pending',
                 'exact_grafted_experiment': False},
  'review_priority': 'series',
  'chemistry_notes': 'Single imide N-H precursor must be selectively prepared and isolated; '
                     'indiscriminate mixed-amine dianhydride condensation can give '
                     'symmetric/asymmetric mixtures. Both imide units/four carbonyls retained. Other N '
                     'capped; no residual imide NH. Parent paper supports scaffold, not measurements '
                     'of this benzyl structure.'},
 {'id': 'design_pmdi_methoxyethyl',
  'name': "N-(4-methylbenzyl)-N'-(2-methoxyethyl) pyromellitic diimide",
  'family': 'imide (n-type)',
  'frag': '[*:1]n1c(=O)c2cc3c(=O)n(CCOC)c(=O)c3cc2c1=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'source_keys': ['pmdi'],
                 'type': 'source-inspired grafted design',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'origin': 'prior nine-imide proposal review',
                 'source': 'https://pubs.acs.org/doi/10.1021/acsaem.1c01490',
                 'registered': '2026-10-11',
                 'registration_stage': 'original39 exact graph/stereochemistry; computations pending',
                 'exact_grafted_experiment': False},
  'review_priority': 'next chemistry smoke',
  'chemistry_notes': 'Single imide N-H precursor must be selectively prepared and isolated; '
                     'indiscriminate mixed-amine dianhydride condensation can give '
                     'symmetric/asymmetric mixtures. Both imide units/four carbonyls retained. Other N '
                     'capped; no residual imide NH. Parent paper supports scaffold, not measurements '
                     'of this benzyl structure.'},
 {'id': 'design_pmdi_methoxyethoxyethyl',
  'name': "N-(4-methylbenzyl)-N'-[2-(2-methoxyethoxy)ethyl] pyromellitic diimide",
  'family': 'imide (n-type)',
  'frag': '[*:1]n1c(=O)c2cc3c(=O)n(CCOCCOC)c(=O)c3cc2c1=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'source_keys': ['pmdi'],
                 'type': 'source-inspired grafted design',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'origin': 'prior nine-imide proposal review',
                 'source': 'https://pubs.acs.org/doi/10.1021/acsaem.1c01490',
                 'registered': '2026-10-11',
                 'registration_stage': 'original39 exact graph/stereochemistry; computations pending',
                 'exact_grafted_experiment': False},
  'review_priority': 'series',
  'chemistry_notes': 'Single imide N-H precursor must be selectively prepared and isolated; '
                     'indiscriminate mixed-amine dianhydride condensation can give '
                     'symmetric/asymmetric mixtures. Both imide units/four carbonyls retained. Other N '
                     'capped; no residual imide NH. Parent paper supports scaffold, not measurements '
                     'of this benzyl structure.'},
 {'id': 'design_pmdi_isopropyl',
  'name': "N-(4-methylbenzyl)-N'-isopropyl pyromellitic diimide",
  'family': 'imide (n-type)',
  'frag': '[*:1]n1c(=O)c2cc3c(=O)n(C(C)C)c(=O)c3cc2c1=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'source_keys': ['pmdi'],
                 'type': 'source-inspired grafted design',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'origin': 'prior nine-imide proposal review',
                 'source': 'https://pubs.acs.org/doi/10.1021/acsaem.1c01490',
                 'registered': '2026-10-11',
                 'registration_stage': 'original39 exact graph/stereochemistry; computations pending',
                 'exact_grafted_experiment': False},
  'review_priority': 'series',
  'chemistry_notes': 'Single imide N-H precursor must be selectively prepared and isolated; '
                     'indiscriminate mixed-amine dianhydride condensation can give '
                     'symmetric/asymmetric mixtures. Both imide units/four carbonyls retained. Other N '
                     'capped; no residual imide NH. Parent paper supports scaffold, not measurements '
                     'of this benzyl structure.'},
 {'id': 'design_ndi_methyl',
  'name': "N-(4-methylbenzyl)-N'-methyl naphthalene diimide",
  'family': 'imide (n-type)',
  'frag': '[*:1]N1C(=O)c2ccc3c4c(ccc(c24)C1=O)C(=O)N(C)C3=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'source_keys': ['ndi'],
                 'type': 'source-inspired grafted design',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'origin': 'prior nine-imide proposal review',
                 'source': 'https://chemistry-europe.onlinelibrary.wiley.com/doi/10.1002/cssc.202501011',
                 'registered': '2026-10-11',
                 'registration_stage': 'original39 exact graph/stereochemistry; computations pending',
                 'exact_grafted_experiment': False},
  'review_priority': 'next chemistry smoke',
  'chemistry_notes': 'Single imide N-H precursor must be selectively prepared and isolated; '
                     'indiscriminate mixed-amine dianhydride condensation can give '
                     'symmetric/asymmetric mixtures. Both imide units/four carbonyls retained. Other N '
                     'capped; no residual imide NH. Parent paper supports scaffold, not measurements '
                     'of this benzyl structure.'},
 {'id': 'design_ndi_ethyl',
  'name': "N-(4-methylbenzyl)-N'-ethyl naphthalene diimide",
  'family': 'imide (n-type)',
  'frag': '[*:1]N1C(=O)c2ccc3c4c(ccc(c24)C1=O)C(=O)N(CC)C3=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'source_keys': ['ndi'],
                 'type': 'source-inspired grafted design',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'origin': 'prior nine-imide proposal review',
                 'source': 'https://chemistry-europe.onlinelibrary.wiley.com/doi/10.1002/cssc.202501011',
                 'registered': '2026-10-11',
                 'registration_stage': 'original39 exact graph/stereochemistry; computations pending',
                 'exact_grafted_experiment': False},
  'review_priority': 'series',
  'chemistry_notes': 'Single imide N-H precursor must be selectively prepared and isolated; '
                     'indiscriminate mixed-amine dianhydride condensation can give '
                     'symmetric/asymmetric mixtures. Both imide units/four carbonyls retained. Other N '
                     'capped; no residual imide NH. Parent paper supports scaffold, not measurements '
                     'of this benzyl structure.'},
 {'id': 'design_ndi_methoxyethyl',
  'name': "N-(4-methylbenzyl)-N'-(2-methoxyethyl) naphthalene diimide",
  'family': 'imide (n-type)',
  'frag': '[*:1]N1C(=O)c2ccc3c4c(ccc(c24)C1=O)C(=O)N(CCOC)C3=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'source_keys': ['ndi'],
                 'type': 'source-inspired grafted design',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'origin': 'prior nine-imide proposal review',
                 'source': 'https://chemistry-europe.onlinelibrary.wiley.com/doi/10.1002/cssc.202501011',
                 'registered': '2026-10-11',
                 'registration_stage': 'original39 exact graph/stereochemistry; computations pending',
                 'exact_grafted_experiment': False},
  'review_priority': 'next chemistry smoke',
  'chemistry_notes': 'Single imide N-H precursor must be selectively prepared and isolated; '
                     'indiscriminate mixed-amine dianhydride condensation can give '
                     'symmetric/asymmetric mixtures. Both imide units/four carbonyls retained. Other N '
                     'capped; no residual imide NH. Parent paper supports scaffold, not measurements '
                     'of this benzyl structure.'},
 {'id': 'design_ndi_methoxyethoxyethyl',
  'name': "N-(4-methylbenzyl)-N'-[2-(2-methoxyethoxy)ethyl] naphthalene diimide",
  'family': 'imide (n-type)',
  'frag': '[*:1]N1C(=O)c2ccc3c4c(ccc(c24)C1=O)C(=O)N(CCOCCOC)C3=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'source_keys': ['ndi'],
                 'type': 'source-inspired grafted design',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'origin': 'prior nine-imide proposal review',
                 'source': 'https://chemistry-europe.onlinelibrary.wiley.com/doi/10.1002/cssc.202501011',
                 'registered': '2026-10-11',
                 'registration_stage': 'original39 exact graph/stereochemistry; computations pending',
                 'exact_grafted_experiment': False},
  'review_priority': 'series',
  'chemistry_notes': 'Single imide N-H precursor must be selectively prepared and isolated; '
                     'indiscriminate mixed-amine dianhydride condensation can give '
                     'symmetric/asymmetric mixtures. Both imide units/four carbonyls retained. Other N '
                     'capped; no residual imide NH. Parent paper supports scaffold, not measurements '
                     'of this benzyl structure.'},
 {'id': 'design_ndi_isopropyl',
  'name': "N-(4-methylbenzyl)-N'-isopropyl naphthalene diimide",
  'family': 'imide (n-type)',
  'frag': '[*:1]N1C(=O)c2ccc3c4c(ccc(c24)C1=O)C(=O)N(C(C)C)C3=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'source_keys': ['ndi'],
                 'type': 'source-inspired grafted design',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'origin': 'prior nine-imide proposal review',
                 'source': 'https://chemistry-europe.onlinelibrary.wiley.com/doi/10.1002/cssc.202501011',
                 'registered': '2026-10-11',
                 'registration_stage': 'original39 exact graph/stereochemistry; computations pending',
                 'exact_grafted_experiment': False},
  'review_priority': 'series',
  'chemistry_notes': 'Single imide N-H precursor must be selectively prepared and isolated; '
                     'indiscriminate mixed-amine dianhydride condensation can give '
                     'symmetric/asymmetric mixtures. Both imide units/four carbonyls retained. Other N '
                     'capped; no residual imide NH. Parent paper supports scaffold, not measurements '
                     'of this benzyl structure.'},
 {'id': 'd3_05ujsa',
  'name': 'D3TaLES 05UJSA N-benzyl (amine N-H) product (canonical structure supplied)',
  'family': 'quinone (n-type)',
  'frag': 'CCCCN(C1=C(Cl)C(=O)c2ccccc2C1=O)[*:1]',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'source_keys': ['d3tales', 'quinone'],
                 'type': 'source-inspired grafted design',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'origin': 'prior ten-front review',
                 'source_id': '05UJSA',
                 'parent_smiles': 'CCCCNC1=C(Cl)C(=O)c2ccccc2C1=O',
                 'd3_parent_electron_reorg_eV': '0.4833',
                 'source': 'https://doi.org/10.18126/v5sj-6q93; '
                           'https://pubs.acs.org/doi/10.1021/acs.jpcc.0c03632',
                 'registered': '2026-10-11',
                 'registration_stage': 'original39 exact graph/stereochemistry; computations pending',
                 'exact_grafted_experiment': False},
  'chemistry_notes': 'Ring halogen: competing nucleophilic substitution must be checked. Conjugated '
                     'aminoquinone N is a weak nucleophile; modeled graft is not a verified direct '
                     'Merrifield substitution route. Resin aminomethyl addition to quinone is an '
                     'alternate architecture. D3TaLES lambda is parent computed evidence only; no '
                     'second-step grafted lambda or potential is known.',
  'review_priority': 'defer route review'},
 {'id': 'd3_05lcla',
  'name': 'D3TaLES 05LCLA benzyl ester (carboxylate) product (canonical structure supplied)',
  'family': 'quinone (n-type)',
  'frag': 'O=C(CCSC1=CC(=O)C(=O)c2ccccc21)O[*:1]',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'source_keys': ['d3tales', 'quinone'],
                 'type': 'source-inspired grafted design',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'origin': 'prior ten-front review',
                 'source_id': '05LCLA',
                 'parent_smiles': 'O=C(O)CCSC1=CC(=O)C(=O)c2ccccc21',
                 'd3_parent_electron_reorg_eV': '0.6269',
                 'source': 'https://doi.org/10.18126/v5sj-6q93; '
                           'https://pubs.acs.org/doi/10.1021/acs.jpcc.0c03632',
                 'registered': '2026-10-11',
                 'registration_stage': 'original39 exact graph/stereochemistry; computations pending',
                 'exact_grafted_experiment': False},
  'chemistry_notes': 'Ester linkage cleavage and reactive o-quinone chemistry require stability '
                     'review. D3TaLES lambda is parent computed evidence only; no second-step grafted '
                     'lambda or potential is known.',
  'review_priority': 'defer route review'},
 {'id': 'd3_05mnmt',
  'name': 'D3TaLES 05MNMT N-benzyl (amine N-H) product (canonical structure supplied)',
  'family': 'quinone (n-type)',
  'frag': 'O=C1C(Br)=C(N[*:1])C(=O)c2ccccc21',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'source_keys': ['d3tales', 'quinone'],
                 'type': 'source-inspired grafted design',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'origin': 'prior ten-front review',
                 'source_id': '05MNMT',
                 'parent_smiles': 'NC1=C(Br)C(=O)c2ccccc2C1=O',
                 'd3_parent_electron_reorg_eV': '0.507',
                 'source': 'https://doi.org/10.18126/v5sj-6q93; '
                           'https://pubs.acs.org/doi/10.1021/acs.jpcc.0c03632',
                 'registered': '2026-10-11',
                 'registration_stage': 'original39 exact graph/stereochemistry; computations pending',
                 'exact_grafted_experiment': False},
  'chemistry_notes': 'Ring halogen: competing nucleophilic substitution must be checked. Conjugated '
                     'aminoquinone N is a weak nucleophile; modeled graft is not a verified direct '
                     'Merrifield substitution route. Resin aminomethyl addition to quinone is an '
                     'alternate architecture. Residual OH/NH donor remains; proton transfer and '
                     'competitive attachment require review. D3TaLES lambda is parent computed '
                     'evidence only; no second-step grafted lambda or potential is known.',
  'review_priority': 'defer route review'},
 {'id': 'd3_05txcn',
  'name': 'D3TaLES 05TXCN N-benzyl (amine N-H) product (canonical structure supplied)',
  'family': 'quinone (n-type)',
  'frag': 'O=C1C(Cl)=C(N[*:1])C(=O)c2ccccc21',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'source_keys': ['d3tales', 'quinone'],
                 'type': 'source-inspired grafted design',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'origin': 'prior ten-front review',
                 'source_id': '05TXCN',
                 'parent_smiles': 'NC1=C(Cl)C(=O)c2ccccc2C1=O',
                 'd3_parent_electron_reorg_eV': '0.5506',
                 'source': 'https://doi.org/10.18126/v5sj-6q93; '
                           'https://pubs.acs.org/doi/10.1021/acs.jpcc.0c03632',
                 'registered': '2026-10-11',
                 'registration_stage': 'original39 exact graph/stereochemistry; computations pending',
                 'exact_grafted_experiment': False},
  'chemistry_notes': 'Ring halogen: competing nucleophilic substitution must be checked. Conjugated '
                     'aminoquinone N is a weak nucleophile; modeled graft is not a verified direct '
                     'Merrifield substitution route. Resin aminomethyl addition to quinone is an '
                     'alternate architecture. Residual OH/NH donor remains; proton transfer and '
                     'competitive attachment require review. D3TaLES lambda is parent computed '
                     'evidence only; no second-step grafted lambda or potential is known.',
  'review_priority': 'defer route review'},
 {'id': 'd3_05czhi',
  'name': 'D3TaLES 05CZHI O-benzyl ether (phenol/enol, Williamson) product (canonical structure '
          'supplied)',
  'family': 'quinone (n-type)',
  'frag': 'O=C1C(Cl)=C(Cl)C(=O)c2c(O[*:1])ccc(O)c21',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'source_keys': ['d3tales', 'quinone'],
                 'type': 'source-inspired grafted design',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'origin': 'prior ten-front review',
                 'source_id': '05CZHI',
                 'parent_smiles': 'O=C1C(Cl)=C(Cl)C(=O)c2c(O)ccc(O)c21',
                 'd3_parent_electron_reorg_eV': '0.2449',
                 'source': 'https://doi.org/10.18126/v5sj-6q93; '
                           'https://pubs.acs.org/doi/10.1021/acs.jpcc.0c03632',
                 'registered': '2026-10-11',
                 'registration_stage': 'original39 exact graph/stereochemistry; computations pending',
                 'exact_grafted_experiment': False},
  'chemistry_notes': 'Ring halogen: competing nucleophilic substitution must be checked. Peripheral '
                     'phenol/alcohol O-benzylation leaves two quinone carbonyls intact. Residual OH/NH '
                     'donor remains; proton transfer and competitive attachment require review. '
                     'D3TaLES lambda is parent computed evidence only; no second-step grafted lambda '
                     'or potential is known.',
  'review_priority': 'defer route review'},
 {'id': 'd3_80xwvs',
  'name': 'D3TaLES 80XWVS N-benzyl (amine N-H) product (canonical structure supplied)',
  'family': 'quinone (n-type)',
  'frag': 'CN(C1=CC(=O)c2ccncc2C1=O)[*:1]',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'source_keys': ['d3tales', 'quinone'],
                 'type': 'source-inspired grafted design',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'origin': 'prior ten-front review',
                 'source_id': '80XWVS',
                 'parent_smiles': 'CNC1=CC(=O)c2ccncc2C1=O',
                 'd3_parent_electron_reorg_eV': '0.6123',
                 'source': 'https://doi.org/10.18126/v5sj-6q93; '
                           'https://pubs.acs.org/doi/10.1021/acs.jpcc.0c03632',
                 'registered': '2026-10-11',
                 'registration_stage': 'original39 exact graph/stereochemistry; computations pending',
                 'exact_grafted_experiment': False},
  'chemistry_notes': 'Conjugated aminoquinone N is a weak nucleophile; modeled graft is not a verified '
                     'direct Merrifield substitution route. Resin aminomethyl addition to quinone is '
                     'an alternate architecture. Aza ring N competes through Menshutkin alkylation and '
                     'can change core charge; attachment selectivity required. D3TaLES lambda is '
                     'parent computed evidence only; no second-step grafted lambda or potential is '
                     'known.',
  'review_priority': 'defer route review'},
 {'id': 'd3_80mdpm',
  'name': 'D3TaLES 80MDPM N-benzyl (amine N-H) product (canonical structure supplied)',
  'family': 'quinone (n-type)',
  'frag': 'CN(C1=C(Cl)C(=O)c2ccncc2C1=O)[*:1]',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'source_keys': ['d3tales', 'quinone'],
                 'type': 'source-inspired grafted design',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'origin': 'prior ten-front review',
                 'source_id': '80MDPM',
                 'parent_smiles': 'CNC1=C(Cl)C(=O)c2ccncc2C1=O',
                 'd3_parent_electron_reorg_eV': '0.4958',
                 'source': 'https://doi.org/10.18126/v5sj-6q93; '
                           'https://pubs.acs.org/doi/10.1021/acs.jpcc.0c03632',
                 'registered': '2026-10-11',
                 'registration_stage': 'original39 exact graph/stereochemistry; computations pending',
                 'exact_grafted_experiment': False},
  'chemistry_notes': 'Ring halogen: competing nucleophilic substitution must be checked. Conjugated '
                     'aminoquinone N is a weak nucleophile; modeled graft is not a verified direct '
                     'Merrifield substitution route. Resin aminomethyl addition to quinone is an '
                     'alternate architecture. Aza ring N competes through Menshutkin alkylation and '
                     'can change core charge; attachment selectivity required. D3TaLES lambda is '
                     'parent computed evidence only; no second-step grafted lambda or potential is '
                     'known.',
  'review_priority': 'defer route review'},
 {'id': 'd3_80necn',
  'name': 'D3TaLES 80NECN O-benzyl ether (phenol/enol, Williamson) product (canonical structure '
          'supplied)',
  'family': 'quinone (n-type)',
  'frag': 'CN(C)C1=CC(=O)c2cc(O[*:1])ccc2C1=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'source_keys': ['d3tales', 'quinone'],
                 'type': 'source-inspired grafted design',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'origin': 'additional D3TaLES pool candidate',
                 'source_id': '80NECN',
                 'parent_smiles': 'CN(C)C1=CC(=O)c2cc(O)ccc2C1=O',
                 'd3_parent_electron_reorg_eV': '0.6776',
                 'source': 'https://doi.org/10.18126/v5sj-6q93; '
                           'https://pubs.acs.org/doi/10.1021/acs.jpcc.0c03632',
                 'registered': '2026-10-11',
                 'registration_stage': 'original39 exact graph/stereochemistry; computations pending',
                 'exact_grafted_experiment': False},
  'chemistry_notes': 'Peripheral phenol/alcohol O-benzylation leaves two quinone carbonyls intact. '
                     'Conjugated tertiary amine may compete by quaternization; single phenolic handle '
                     'is not proof of selectivity. D3TaLES lambda is parent computed evidence only; no '
                     'second-step grafted lambda or potential is known.',
  'review_priority': 'defer route review'},
 {'id': 'd3_80nopt',
  'name': 'D3TaLES 80NOPT N-benzyl (amine N-H) product (canonical structure supplied)',
  'family': 'quinone (n-type)',
  'frag': 'CCCCN(C1=CC(=O)c2ccccc2C1=O)[*:1]',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'source_keys': ['d3tales', 'quinone'],
                 'type': 'source-inspired grafted design',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'origin': 'prior ten-front review',
                 'source_id': '80NOPT',
                 'parent_smiles': 'CCCCNC1=CC(=O)c2ccccc2C1=O',
                 'd3_parent_electron_reorg_eV': '0.5311',
                 'source': 'https://doi.org/10.18126/v5sj-6q93; '
                           'https://pubs.acs.org/doi/10.1021/acs.jpcc.0c03632',
                 'registered': '2026-10-11',
                 'registration_stage': 'original39 exact graph/stereochemistry; computations pending',
                 'exact_grafted_experiment': False},
  'chemistry_notes': 'Conjugated aminoquinone N is a weak nucleophile; modeled graft is not a verified '
                     'direct Merrifield substitution route. Resin aminomethyl addition to quinone is '
                     'an alternate architecture. D3TaLES lambda is parent computed evidence only; no '
                     'second-step grafted lambda or potential is known.',
  'review_priority': 'defer route review'},
 {'id': 'd3_80levd',
  'name': 'D3TaLES 80LEVD O-benzyl ether (phenol/enol, Williamson) product (canonical structure '
          'supplied)',
  'family': 'quinone (n-type)',
  'frag': 'CC(C)=CCC1=C(O[*:1])C(=O)c2ccccc2C1=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'source_keys': ['d3tales', 'quinone'],
                 'type': 'source-inspired grafted design',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'origin': 'prior ten-front review',
                 'source_id': '80LEVD',
                 'parent_smiles': 'CC(C)=CCC1=C(O)C(=O)c2ccccc2C1=O',
                 'd3_parent_electron_reorg_eV': '0.4171',
                 'source': 'https://doi.org/10.18126/v5sj-6q93; '
                           'https://pubs.acs.org/doi/10.1021/acs.jpcc.0c03632',
                 'registered': '2026-10-11',
                 'registration_stage': 'original39 exact graph/stereochemistry; computations pending',
                 'exact_grafted_experiment': False},
  'chemistry_notes': 'Enolic OH: O/C alkylation selectivity required; both carbonyls must survive. '
                     'D3TaLES lambda is parent computed evidence only; no second-step grafted lambda '
                     'or potential is known.',
  'review_priority': 'defer route review'},
 {'id': 'd3_80prff',
  'name': 'D3TaLES 80PRFF O-benzyl ether (phenol/enol, Williamson) product (canonical structure '
          'supplied)',
  'family': 'quinone (n-type)',
  'frag': 'O=C1C=CC(=O)c2c(O[*:1])cccc21',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'source_keys': ['d3tales', 'quinone'],
                 'type': 'source-inspired grafted design',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'origin': 'additional D3TaLES pool candidate',
                 'source_id': '80PRFF',
                 'parent_smiles': 'O=C1C=CC(=O)c2c(O)cccc21',
                 'd3_parent_electron_reorg_eV': '0.4552',
                 'source': 'https://doi.org/10.18126/v5sj-6q93; '
                           'https://pubs.acs.org/doi/10.1021/acs.jpcc.0c03632',
                 'registered': '2026-10-11',
                 'registration_stage': 'original39 exact graph/stereochemistry; computations pending',
                 'exact_grafted_experiment': False},
  'chemistry_notes': 'Peripheral phenol/alcohol O-benzylation leaves two quinone carbonyls intact. '
                     'Peri phenolic O graft removes OH-to-carbonyl H-bond; recompute grafted '
                     'properties. D3TaLES lambda is parent computed evidence only; no second-step '
                     'grafted lambda or potential is known.',
  'review_priority': 'next chemistry smoke'},
 {'id': 'd3_80gkvh',
  'name': 'D3TaLES 80GKVH O-benzyl ether (phenol/enol, Williamson) product (canonical structure '
          'supplied)',
  'family': 'quinone (n-type)',
  'frag': 'CC(C)=CC1=C(O[*:1])C(=O)c2ccccc2C1=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'source_keys': ['d3tales', 'quinone'],
                 'type': 'source-inspired grafted design',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'origin': 'prior ten-front review',
                 'source_id': '80GKVH',
                 'parent_smiles': 'CC(C)=CC1=C(O)C(=O)c2ccccc2C1=O',
                 'd3_parent_electron_reorg_eV': '0.4671',
                 'source': 'https://doi.org/10.18126/v5sj-6q93; '
                           'https://pubs.acs.org/doi/10.1021/acs.jpcc.0c03632',
                 'registered': '2026-10-11',
                 'registration_stage': 'original39 exact graph/stereochemistry; computations pending',
                 'exact_grafted_experiment': False},
  'chemistry_notes': 'Enolic OH: O/C alkylation selectivity required; both carbonyls must survive. '
                     'D3TaLES lambda is parent computed evidence only; no second-step grafted lambda '
                     'or potential is known.',
  'review_priority': 'defer route review'},
 {'id': 'd3_80gxwg',
  'name': 'D3TaLES 80GXWG O-benzyl ether (phenol/enol, Williamson) product (canonical structure '
          'supplied)',
  'family': 'quinone (n-type)',
  'frag': 'CC1=C(CO[*:1])C(=O)c2ccc(C)cc2C1=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'source_keys': ['d3tales', 'quinone'],
                 'type': 'source-inspired grafted design',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'origin': 'additional D3TaLES pool candidate',
                 'source_id': '80GXWG',
                 'parent_smiles': 'CC1=C(CO)C(=O)c2ccc(C)cc2C1=O',
                 'd3_parent_electron_reorg_eV': '1.558',
                 'source': 'https://doi.org/10.18126/v5sj-6q93; '
                           'https://pubs.acs.org/doi/10.1021/acs.jpcc.0c03632',
                 'registered': '2026-10-11',
                 'registration_stage': 'original39 exact graph/stereochemistry; computations pending',
                 'exact_grafted_experiment': False},
  'chemistry_notes': 'Peripheral phenol/alcohol O-benzylation leaves two quinone carbonyls intact. '
                     'D3TaLES lambda is parent computed evidence only; no second-step grafted lambda '
                     'or potential is known.',
  'review_priority': 'series'},
 {'id': 'd3_80eeoz',
  'name': 'D3TaLES 80EEOZ O-benzyl ether (phenol/enol, Williamson) product (canonical structure '
          'supplied)',
  'family': 'quinone (n-type)',
  'frag': 'CC1=C(CCCO[*:1])C(=O)c2ccc(C)cc2C1=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'source_keys': ['d3tales', 'quinone'],
                 'type': 'source-inspired grafted design',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'origin': 'additional D3TaLES pool candidate',
                 'source_id': '80EEOZ',
                 'parent_smiles': 'CC1=C(CCCO)C(=O)c2ccc(C)cc2C1=O',
                 'd3_parent_electron_reorg_eV': '1.411',
                 'source': 'https://doi.org/10.18126/v5sj-6q93; '
                           'https://pubs.acs.org/doi/10.1021/acs.jpcc.0c03632',
                 'registered': '2026-10-11',
                 'registration_stage': 'original39 exact graph/stereochemistry; computations pending',
                 'exact_grafted_experiment': False},
  'chemistry_notes': 'Peripheral phenol/alcohol O-benzylation leaves two quinone carbonyls intact. '
                     'D3TaLES lambda is parent computed evidence only; no second-step grafted lambda '
                     'or potential is known.',
  'review_priority': 'next chemistry smoke'},
 {'id': 'd3_80tbwr',
  'name': 'D3TaLES 80TBWR O-benzyl ether (phenol/enol, Williamson) product (canonical structure '
          'supplied)',
  'family': 'quinone (n-type)',
  'frag': 'CC1=C(CCO[*:1])C(=O)c2occc2C1=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'source_keys': ['d3tales', 'quinone'],
                 'type': 'source-inspired grafted design',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'origin': 'additional D3TaLES pool candidate',
                 'source_id': '80TBWR',
                 'parent_smiles': 'CC1=C(CCO)C(=O)c2occc2C1=O',
                 'd3_parent_electron_reorg_eV': '0.6437',
                 'source': 'https://doi.org/10.18126/v5sj-6q93; '
                           'https://pubs.acs.org/doi/10.1021/acs.jpcc.0c03632',
                 'registered': '2026-10-11',
                 'registration_stage': 'original39 exact graph/stereochemistry; computations pending',
                 'exact_grafted_experiment': False},
  'chemistry_notes': 'Peripheral phenol/alcohol O-benzylation leaves two quinone carbonyls intact. '
                     'D3TaLES lambda is parent computed evidence only; no second-step grafted lambda '
                     'or potential is known.',
  'review_priority': 'series'},
 {'id': 'exp_pmdi_n_butyl',
  'name': "N-(4-methylbenzyl)-N'-butyl PMDI",
  'family': 'imide (n-type)',
  'frag': '[*:1]n1c(=O)c2cc3c(=O)n(CCCC)c(=O)c3cc2c1=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'source_keys': ['pmdi'],
                 'type': 'source-inspired grafted design',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'origin': 'new expansion',
                 'source': 'https://pubs.acs.org/doi/10.1021/acsaem.1c01490',
                 'registered': '2026-10-11',
                 'registration_stage': 'original39 exact graph/stereochemistry; computations pending',
                 'exact_grafted_experiment': False},
  'chemistry_notes': 'Exactly one imide N-H precursor; isolate asymmetric mono-capped precursor before '
                     'N-benzylation. Both imide units/four carbonyls retained. No residual donor '
                     'proton. Longer chains add mass and conformers; no assumed solubility advantage '
                     'in polymer phase.',
  'review_priority': 'series'},
 {'id': 'exp_pmdi_trioxyethyl',
  'name': "N-(4-methylbenzyl)-N'-2-[2-(2-methoxyethoxy)ethoxy]ethyl PMDI",
  'family': 'imide (n-type)',
  'frag': '[*:1]n1c(=O)c2cc3c(=O)n(CCOCCOCCOC)c(=O)c3cc2c1=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'source_keys': ['pmdi'],
                 'type': 'source-inspired grafted design',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'origin': 'new expansion',
                 'source': 'https://pubs.acs.org/doi/10.1021/acsaem.1c01490',
                 'registered': '2026-10-11',
                 'registration_stage': 'original39 exact graph/stereochemistry; computations pending',
                 'exact_grafted_experiment': False},
  'chemistry_notes': 'Exactly one imide N-H precursor; isolate asymmetric mono-capped precursor before '
                     'N-benzylation. Both imide units/four carbonyls retained. No residual donor '
                     'proton. Longer chains add mass and conformers; no assumed solubility advantage '
                     'in polymer phase.',
  'review_priority': 'series'},
 {'id': 'exp_ndi_n_butyl',
  'name': "N-(4-methylbenzyl)-N'-butyl NDI",
  'family': 'imide (n-type)',
  'frag': '[*:1]N1C(=O)c2ccc3c4c(ccc(c24)C1=O)C(=O)N(CCCC)C3=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'source_keys': ['ndi'],
                 'type': 'source-inspired grafted design',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'origin': 'new expansion',
                 'source': 'https://chemistry-europe.onlinelibrary.wiley.com/doi/10.1002/cssc.202501011',
                 'registered': '2026-10-11',
                 'registration_stage': 'original39 exact graph/stereochemistry; computations pending',
                 'exact_grafted_experiment': False},
  'chemistry_notes': 'Exactly one imide N-H precursor; isolate asymmetric mono-capped precursor before '
                     'N-benzylation. Both imide units/four carbonyls retained. No residual donor '
                     'proton. Longer chains add mass and conformers; no assumed solubility advantage '
                     'in polymer phase.',
  'review_priority': 'series'},
 {'id': 'exp_ndi_trioxyethyl',
  'name': "N-(4-methylbenzyl)-N'-2-[2-(2-methoxyethoxy)ethoxy]ethyl NDI",
  'family': 'imide (n-type)',
  'frag': '[*:1]N1C(=O)c2ccc3c4c(ccc(c24)C1=O)C(=O)N(CCOCCOCCOC)C3=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'source_keys': ['ndi'],
                 'type': 'source-inspired grafted design',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'origin': 'new expansion',
                 'source': 'https://chemistry-europe.onlinelibrary.wiley.com/doi/10.1002/cssc.202501011',
                 'registered': '2026-10-11',
                 'registration_stage': 'original39 exact graph/stereochemistry; computations pending',
                 'exact_grafted_experiment': False},
  'chemistry_notes': 'Exactly one imide N-H precursor; isolate asymmetric mono-capped precursor before '
                     'N-benzylation. Both imide units/four carbonyls retained. No residual donor '
                     'proton. Longer chains add mass and conformers; no assumed solubility advantage '
                     'in polymer phase.',
  'review_priority': 'series'},
 {'id': 'exp_pmdi_pent2_r',
  'name': "N-(4-methylbenzyl)-N'-(R)-pentan-2-yl PMDI",
  'family': 'imide (n-type)',
  'frag': '[*:1]n1c(=O)c2cc3c(=O)n([C@H](C)CCC)c(=O)c3cc2c1=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'source_keys': ['pmdi'],
                 'type': 'source-inspired grafted design',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'origin': 'new expansion',
                 'source': 'https://pubs.acs.org/doi/10.1021/acsaem.1c01490',
                 'registered': '2026-10-11',
                 'registration_stage': 'original39 exact graph/stereochemistry; computations pending',
                 'exact_grafted_experiment': False},
  'chemistry_notes': 'Explicit pentan-2-yl stereoisomer; CIP identity exported from RDKit. Source '
                     'parent uses branched pentyl substitution but proposed asymmetric tethered '
                     'enantiomer is unmeasured. Isolate mono-N-H precursor; four imide carbonyls '
                     'retained.',
  'review_priority': 'series'},
 {'id': 'exp_pmdi_pent2_s',
  'name': "N-(4-methylbenzyl)-N'-(S)-pentan-2-yl PMDI",
  'family': 'imide (n-type)',
  'frag': '[*:1]n1c(=O)c2cc3c(=O)n([C@@H](C)CCC)c(=O)c3cc2c1=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'source_keys': ['pmdi'],
                 'type': 'source-inspired grafted design',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'origin': 'new expansion',
                 'source': 'https://pubs.acs.org/doi/10.1021/acsaem.1c01490',
                 'registered': '2026-10-11',
                 'registration_stage': 'original39 exact graph/stereochemistry; computations pending',
                 'exact_grafted_experiment': False},
  'chemistry_notes': 'Explicit pentan-2-yl stereoisomer; CIP identity exported from RDKit. Source '
                     'parent uses branched pentyl substitution but proposed asymmetric tethered '
                     'enantiomer is unmeasured. Isolate mono-N-H precursor; four imide carbonyls '
                     'retained.',
  'review_priority': 'series'},
 {'id': 'exp_aq_2oxy_6methoxy',
  'name': '2-(4-methylbenzyloxy)-6-methoxyanthracene-9,10-dione',
  'family': 'quinone (n-type)',
  'frag': '[*:1]Oc1ccc2c(c1)C(=O)c1ccc(OC)cc1C2=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'source_keys': ['quinone'],
                 'type': 'source-inspired grafted design',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'origin': 'new expansion',
                 'source': 'https://pubs.acs.org/doi/10.1021/acs.jpcc.0c03632',
                 'registered': '2026-10-11',
                 'registration_stage': 'original39 exact graph/stereochemistry; computations pending',
                 'exact_grafted_experiment': False},
  'chemistry_notes': 'Single non-peri phenolic handle and capped second oxygen. Preserve quinone '
                     'carbonyls and avoid residual OH/PCET. Rational ether derivative; exact parent is '
                     'not claimed as a measured paper compound.',
  'review_priority': 'next chemistry smoke'},
 {'id': 'exp_bq_oxy_methoxy',
  'name': '2-(4-methylbenzyloxy)-5-methoxy-1,4-benzoquinone',
  'family': 'quinone (n-type)',
  'frag': '[*:1]OC1=CC(=O)C(OC)=CC1=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'source_keys': ['quinone'],
                 'type': 'source-inspired grafted design',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'origin': 'new expansion',
                 'source': 'https://pubs.acs.org/doi/10.1021/acs.jpcc.0c03632',
                 'registered': '2026-10-11',
                 'registration_stage': 'original39 exact graph/stereochemistry; computations pending',
                 'exact_grafted_experiment': False},
  'chemistry_notes': 'Enolic hydroxyquinone precursor needs O/C alkylation selectivity check. Two '
                     'carbonyls retained and no residual OH. Unshielded ring positions may undergo '
                     'nucleophilic addition.',
  'review_priority': 'defer route review'},
 {'id': 'exp_bq_oxy_trimethyl',
  'name': '2-(4-methylbenzyloxy)-3,5,6-trimethyl-1,4-benzoquinone',
  'family': 'quinone (n-type)',
  'frag': '[*:1]OC1=C(C)C(=O)C(C)=C(C)C1=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'source_keys': ['quinone'],
                 'type': 'source-inspired grafted design',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'origin': 'new expansion',
                 'source': 'https://pubs.acs.org/doi/10.1021/acs.jpcc.0c03632',
                 'registered': '2026-10-11',
                 'registration_stage': 'original39 exact graph/stereochemistry; computations pending',
                 'exact_grafted_experiment': False},
  'chemistry_notes': 'Rational methyl shielding series, not a verified measured compound. Enolic OH '
                     'precursor requires O/C selectivity review; methyl substitution does not prove '
                     'cycling stability.',
  'review_priority': 'defer route review'},
 {'id': 'exp_viologen_methoxyethoxyethyl',
  'name': "N-(4-methylbenzyl)-N'-[2-(2-methoxyethoxy)ethyl]-4,4'-bipyridinium",
  'family': 'pyridine-multi-e',
  'frag': '[*:1][n+]1ccc(-c2cc[n+](CCOCCOC)cc2)cc1',
  'states': [['ox2', 2, 1, 0], ['ox1', 1, 2, -1], ['neu', 0, 1, -2]],
  'provenance': {'source_keys': ['viologen', 'glycol_viologen'],
                 'type': 'source-inspired grafted design',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'origin': 'new expansion',
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2095495617311403; '
                           'https://pubs.rsc.org/en/content/articlelanding/2022/ta/d2ta07876g',
                 'registered': '2026-10-11',
                 'registration_stage': 'original39 exact graph/stereochemistry; computations pending',
                 'exact_grafted_experiment': False},
  'chemistry_notes': 'One remaining pyridine N after mono-quaternization; +2/+1/0 ladder. Ether chain '
                     'is a deliberate polarity/mass control, not a solubility prediction.',
  'review_priority': 'series'},
 {'id': 'exp_naphthalimide_control',
  'name': 'N-(4-methylbenzyl)-1,8-naphthalimide',
  'family': 'mono-imide (n-type)',
  'frag': '[*:1]N1C(=O)c2cccc3cccc(c23)C1=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1]],
  'provenance': {'source_keys': ['pmdi'],
                 'type': 'source-inspired grafted design',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'origin': 'new expansion',
                 'source': 'https://pubs.acs.org/doi/10.1021/acsaem.1c01490',
                 'registered': '2026-10-11',
                 'registration_stage': 'original39 exact graph/stereochemistry; computations pending',
                 'exact_grafted_experiment': False},
  'chemistry_notes': 'Rational mono-imide core-size control, not a structure measured in cited PMDI '
                     'paper. One-electron proposed ladder; reversibility for this enlarged mono-imide '
                     'remains to test.',
  'review_priority': 'one-electron control'},
 {'id': 'exp_ptz_37dimethoxy',
  'name': 'N-(4-methylbenzyl)-3,7-dimethoxyphenothiazine',
  'family': 'phenothiazine (p-type)',
  'frag': '[*:1]N1c2ccc(OC)cc2Sc2cc(OC)ccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1]],
  'provenance': {'source_keys': ['phenothiazine', 'glycol_phenothiazine'],
                 'type': 'source-inspired grafted design',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'origin': 'new expansion',
                 'source': 'https://pubs.rsc.org/en/content/articlelanding/2017/ta/c7ta05883g; '
                           'https://pubs.acs.org/doi/10.1021/acs.chemmater.8b04770',
                 'registered': '2026-10-11',
                 'registration_stage': 'original39 exact graph/stereochemistry; computations pending',
                 'exact_grafted_experiment': False},
  'chemistry_notes': 'N-H alkylation preserves the two methoxy donors para to N that support the '
                     'parent radical cation. Reclassified 2026-11-16 to a single reversible 1e '
                     'oxidation (0/+1): the proposed second oxidation (+1/+2) was not reproduced by '
                     'the pipeline (benchmark error +0.55 V vs experiment on this dimethoxy core), '
                     'and phenothiazine is a validated 1e motif. Retained as a 1e catholyte '
                     'reference, not a two-electron candidate.',
  'review_priority': 'separate catholyte branch (1e)'}]


# Matched-comparison hypotheses registered 2026-10-18; exact-graft properties remain pending.
GROUPS += [{'id': 'hyp_pmdi_cyclopropyl',
  'name': "N-(4-methylbenzyl)-N'-cyclopropyl PMDI",
  'family': 'imide (n-type)',
  'frag': '[*:1]n1c(=O)c2cc3c(=O)n(C5CC5)c(=O)c3cc2c1=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'comparison_baseline': 'design_pmdi_isopropyl',
  'hypothesis': 'Test cap topology and conformer sensitivity against isopropyl; cyclization also '
                'removes two H atoms, so this is not a pure rigidity perturbation.',
  'provenance': {'type': 'matched-comparison computational hypothesis',
                 'source': 'https://pubs.acs.org/doi/10.1021/acsaem.1c01490',
                 'evidence_scope': 'Family rationale for imide multiredox screening; no '
                                   'measurements or synthesis proof for these grafts.',
                 'exact_grafted_experiment': False,
                 'production_qm': False,
                 'direct_merrifield_route_verified': False,
                 'registration_stage': 'exact structure/state definition; properties pending'},
  'chemistry_notes': 'Test cap topology and conformer sensitivity against isopropyl; cyclization '
                     'also removes two H atoms, so this is not a pure rigidity perturbation. Exact '
                     'graft/precursor synthesis is unverified; parent measurements are not graft '
                     'properties. Imide mono-N-H precursor isolation or selective phenothiazine '
                     'N-alkylation requires separate route review.'},
 {'id': 'hyp_pmdi_2fluoroethyl',
  'name': "N-(4-methylbenzyl)-N'-2fluoroethyl PMDI",
  'family': 'imide (n-type)',
  'frag': '[*:1]n1c(=O)c2cc3c(=O)n(CCF)c(=O)c3cc2c1=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'comparison_baseline': 'design_pmdi_ethyl',
  'hypothesis': 'Test replacing one terminal ethyl H by F against the ethyl cap; evaluate E1/E2, '
                'wave spacing and mass cost without assuming improved solubility.',
  'provenance': {'type': 'matched-comparison computational hypothesis',
                 'source': 'https://pubs.acs.org/doi/10.1021/acsaem.1c01490',
                 'evidence_scope': 'Family rationale for imide multiredox screening; no '
                                   'measurements or synthesis proof for these grafts.',
                 'exact_grafted_experiment': False,
                 'production_qm': False,
                 'direct_merrifield_route_verified': False,
                 'registration_stage': 'exact structure/state definition; properties pending'},
  'chemistry_notes': 'Test replacing one terminal ethyl H by F against the ethyl cap; evaluate '
                     'E1/E2, wave spacing and mass cost without assuming improved solubility. '
                     'Exact graft/precursor synthesis is unverified; parent measurements are not '
                     'graft properties. Imide mono-N-H precursor isolation or selective '
                     'phenothiazine N-alkylation requires separate route review.'},
 {'id': 'hyp_ndi_cyclopropyl',
  'name': "N-(4-methylbenzyl)-N'-cyclopropyl NDI",
  'family': 'imide (n-type)',
  'frag': '[*:1]N1C(=O)c2ccc3c4c(ccc(c24)C1=O)C(=O)N(C5CC5)C3=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'comparison_baseline': 'design_ndi_isopropyl',
  'hypothesis': 'Test cap topology and conformer sensitivity against isopropyl; cyclization also '
                'removes two H atoms, so this is not a pure rigidity perturbation.',
  'provenance': {'type': 'matched-comparison computational hypothesis',
                 'source': 'https://pubs.acs.org/doi/10.1021/acsaem.1c01490',
                 'evidence_scope': 'Family rationale for imide multiredox screening; no '
                                   'measurements or synthesis proof for these grafts.',
                 'exact_grafted_experiment': False,
                 'production_qm': False,
                 'direct_merrifield_route_verified': False,
                 'registration_stage': 'exact structure/state definition; properties pending'},
  'chemistry_notes': 'Test cap topology and conformer sensitivity against isopropyl; cyclization '
                     'also removes two H atoms, so this is not a pure rigidity perturbation. Exact '
                     'graft/precursor synthesis is unverified; parent measurements are not graft '
                     'properties. Imide mono-N-H precursor isolation or selective phenothiazine '
                     'N-alkylation requires separate route review.'},
 {'id': 'hyp_ndi_2fluoroethyl',
  'name': "N-(4-methylbenzyl)-N'-2fluoroethyl NDI",
  'family': 'imide (n-type)',
  'frag': '[*:1]N1C(=O)c2ccc3c4c(ccc(c24)C1=O)C(=O)N(CCF)C3=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'comparison_baseline': 'design_ndi_ethyl',
  'hypothesis': 'Test replacing one terminal ethyl H by F against the ethyl cap; evaluate E1/E2, '
                'wave spacing and mass cost without assuming improved solubility.',
  'provenance': {'type': 'matched-comparison computational hypothesis',
                 'source': 'https://pubs.acs.org/doi/10.1021/acsaem.1c01490',
                 'evidence_scope': 'Family rationale for imide multiredox screening; no '
                                   'measurements or synthesis proof for these grafts.',
                 'exact_grafted_experiment': False,
                 'production_qm': False,
                 'direct_merrifield_route_verified': False,
                 'registration_stage': 'exact structure/state definition; properties pending'},
  'chemistry_notes': 'Test replacing one terminal ethyl H by F against the ethyl cap; evaluate '
                     'E1/E2, wave spacing and mass cost without assuming improved solubility. '
                     'Exact graft/precursor synthesis is unverified; parent measurements are not '
                     'graft properties. Imide mono-N-H precursor isolation or selective '
                     'phenothiazine N-alkylation requires separate route review.'}]
# Removed 2026-11-16: hyp_ptz_37dimethyl and hyp_ptz_37difluoro. Both were speculative
# two-electron (0/+1/+2) phenothiazine proposals; phenothiazine is a validated 1e motif and
# the pipeline did not reproduce a second oxidation (benchmark +0.55 V error on the dimethoxy
# core). No production QM was spent on them. See exp_ptz_37dimethoxy, kept as a 1e catholyte.


# Matched-comparison hypotheses registered 2026-10-18; exact-graft properties remain pending.
GROUPS += [{'id': 'search_viologen_991d299c38be',
  'name': 'viologen / direct_N / npropyl / H',
  'family': 'pyridine-multi-e',
  'frag': 'CCC[n+]1ccc(-c2cc[n+]([*:1])cc2)cc1',
  'states': [['ox2', 2, 1, 0], ['ox1', 1, 2, -1], ['neu', 0, 1, -2]],
  'provenance': {'type': 'family-balanced computational comparison',
                 'exact_grafted_experiment': False,
                 'production_qm': False,
                 'route_status': 'Exact precursor and graft route unverified. Secondary-alkyl '
                                 'viologen caps and mono-N-H imide preparation require particular '
                                 'route review.',
                 'source_pool': '/nfs/lambda_stor_01/homes/rzhu/0_redox/results/discovery/systematic_families_2026-10-18/structures.json',
                 'source_pool_sha256': '17c8a9acbe62a81b902c8cc1bed443c43fec22f85d4e391b26b6f3a6952545ba',
                 'parent_metrics_inherited': False},
  'comparison_baseline': 'ethylviologen',
  'search_axes': {'core': 'viologen',
                  'anchor': 'direct_N',
                  'cap': 'npropyl',
                  'ring': 'H',
                  'template_atom': None},
  'comparison_contrast': 'cap_length',
  'hypothesis': 'Measure cap_length on viologen against the unchanged ethyl graft; no performance '
                'improvement assumed.'},
 {'id': 'search_viologen_1c2d9d5208a4',
  'name': 'viologen / direct_N / ethyl / F',
  'family': 'pyridine-multi-e',
  'frag': 'CC[n+]1ccc(-c2cc[n+]([*:1])c(F)c2)cc1',
  'states': [['ox2', 2, 1, 0], ['ox1', 1, 2, -1], ['neu', 0, 1, -2]],
  'provenance': {'type': 'family-balanced computational comparison',
                 'exact_grafted_experiment': False,
                 'production_qm': False,
                 'route_status': 'Exact precursor and graft route unverified. Secondary-alkyl '
                                 'viologen caps and mono-N-H imide preparation require particular '
                                 'route review.',
                 'source_pool': '/nfs/lambda_stor_01/homes/rzhu/0_redox/results/discovery/systematic_families_2026-10-18/structures.json',
                 'source_pool_sha256': '17c8a9acbe62a81b902c8cc1bed443c43fec22f85d4e391b26b6f3a6952545ba',
                 'parent_metrics_inherited': False},
  'comparison_baseline': 'ethylviologen',
  'search_axes': {'core': 'viologen',
                  'anchor': 'direct_N',
                  'cap': 'ethyl',
                  'ring': 'F',
                  'template_atom': 2},
  'comparison_contrast': 'ring_F',
  'hypothesis': 'Measure ring_F on viologen against the unchanged ethyl graft; no performance '
                'improvement assumed.'},
 {'id': 'search_viologen_e46c2caea23e',
  'name': 'viologen / direct_N / ethyl / CN',
  'family': 'pyridine-multi-e',
  'frag': 'CC[n+]1ccc(-c2cc[n+]([*:1])c(C#N)c2)cc1',
  'states': [['ox2', 2, 1, 0], ['ox1', 1, 2, -1], ['neu', 0, 1, -2]],
  'provenance': {'type': 'family-balanced computational comparison',
                 'exact_grafted_experiment': False,
                 'production_qm': False,
                 'route_status': 'Exact precursor and graft route unverified. Secondary-alkyl '
                                 'viologen caps and mono-N-H imide preparation require particular '
                                 'route review.',
                 'source_pool': '/nfs/lambda_stor_01/homes/rzhu/0_redox/results/discovery/systematic_families_2026-10-18/structures.json',
                 'source_pool_sha256': '17c8a9acbe62a81b902c8cc1bed443c43fec22f85d4e391b26b6f3a6952545ba',
                 'parent_metrics_inherited': False},
  'comparison_baseline': 'ethylviologen',
  'search_axes': {'core': 'viologen',
                  'anchor': 'direct_N',
                  'cap': 'ethyl',
                  'ring': 'CN',
                  'template_atom': 2},
  'comparison_contrast': 'ring_CN',
  'hypothesis': 'Measure ring_CN on viologen against the unchanged ethyl graft; no performance '
                'improvement assumed.'},
 {'id': 'search_viologen_6ddf8e94b88f',
  'name': 'viologen / ether_C2 / ethyl / H',
  'family': 'pyridine-multi-e',
  'frag': 'CC[n+]1ccc(-c2cc[n+](CCO[*:1])cc2)cc1',
  'states': [['ox2', 2, 1, 0], ['ox1', 1, 2, -1], ['neu', 0, 1, -2]],
  'provenance': {'type': 'family-balanced computational comparison',
                 'exact_grafted_experiment': False,
                 'production_qm': False,
                 'route_status': 'Exact precursor and graft route unverified. Secondary-alkyl '
                                 'viologen caps and mono-N-H imide preparation require particular '
                                 'route review.',
                 'source_pool': '/nfs/lambda_stor_01/homes/rzhu/0_redox/results/discovery/systematic_families_2026-10-18/structures.json',
                 'source_pool_sha256': '17c8a9acbe62a81b902c8cc1bed443c43fec22f85d4e391b26b6f3a6952545ba',
                 'parent_metrics_inherited': False},
  'comparison_baseline': 'ethylviologen',
  'search_axes': {'core': 'viologen',
                  'anchor': 'ether_C2',
                  'cap': 'ethyl',
                  'ring': 'H',
                  'template_atom': None},
  'comparison_contrast': 'linker_C2',
  'hypothesis': 'Measure linker_C2 on viologen against the unchanged ethyl graft; no performance '
                'improvement assumed.'},
 {'id': 'search_pmdi_0fe159524740',
  'name': 'pmdi / direct_N / npropyl / H',
  'family': 'imide (n-type)',
  'frag': 'CCCn1c(=O)c2cc3c(=O)n([*:1])c(=O)c3cc2c1=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'type': 'family-balanced computational comparison',
                 'exact_grafted_experiment': False,
                 'production_qm': False,
                 'route_status': 'Exact precursor and graft route unverified. Secondary-alkyl '
                                 'viologen caps and mono-N-H imide preparation require particular '
                                 'route review.',
                 'source_pool': '/nfs/lambda_stor_01/homes/rzhu/0_redox/results/discovery/systematic_families_2026-10-18/structures.json',
                 'source_pool_sha256': '17c8a9acbe62a81b902c8cc1bed443c43fec22f85d4e391b26b6f3a6952545ba',
                 'parent_metrics_inherited': False},
  'comparison_baseline': 'design_pmdi_ethyl',
  'search_axes': {'core': 'pmdi',
                  'anchor': 'direct_N',
                  'cap': 'npropyl',
                  'ring': 'H',
                  'template_atom': None},
  'comparison_contrast': 'cap_length',
  'hypothesis': 'Measure cap_length on pmdi against the unchanged ethyl graft; no performance '
                'improvement assumed.'},
 {'id': 'search_pmdi_e5caac5870e1',
  'name': 'pmdi / direct_N / ethyl / F',
  'family': 'imide (n-type)',
  'frag': 'CCn1c(=O)c2cc3c(=O)n([*:1])c(=O)c3c(F)c2c1=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'type': 'family-balanced computational comparison',
                 'exact_grafted_experiment': False,
                 'production_qm': False,
                 'route_status': 'Exact precursor and graft route unverified. Secondary-alkyl '
                                 'viologen caps and mono-N-H imide preparation require particular '
                                 'route review.',
                 'source_pool': '/nfs/lambda_stor_01/homes/rzhu/0_redox/results/discovery/systematic_families_2026-10-18/structures.json',
                 'source_pool_sha256': '17c8a9acbe62a81b902c8cc1bed443c43fec22f85d4e391b26b6f3a6952545ba',
                 'parent_metrics_inherited': False},
  'comparison_baseline': 'design_pmdi_ethyl',
  'search_axes': {'core': 'pmdi',
                  'anchor': 'direct_N',
                  'cap': 'ethyl',
                  'ring': 'F',
                  'template_atom': 5},
  'comparison_contrast': 'ring_F',
  'hypothesis': 'Measure ring_F on pmdi against the unchanged ethyl graft; no performance '
                'improvement assumed.'},
 {'id': 'search_pmdi_1864c2c74267',
  'name': 'pmdi / direct_N / ethyl / CN',
  'family': 'imide (n-type)',
  'frag': 'CCn1c(=O)c2cc3c(=O)n([*:1])c(=O)c3c(C#N)c2c1=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'type': 'family-balanced computational comparison',
                 'exact_grafted_experiment': False,
                 'production_qm': False,
                 'route_status': 'Exact precursor and graft route unverified. Secondary-alkyl '
                                 'viologen caps and mono-N-H imide preparation require particular '
                                 'route review.',
                 'source_pool': '/nfs/lambda_stor_01/homes/rzhu/0_redox/results/discovery/systematic_families_2026-10-18/structures.json',
                 'source_pool_sha256': '17c8a9acbe62a81b902c8cc1bed443c43fec22f85d4e391b26b6f3a6952545ba',
                 'parent_metrics_inherited': False},
  'comparison_baseline': 'design_pmdi_ethyl',
  'search_axes': {'core': 'pmdi',
                  'anchor': 'direct_N',
                  'cap': 'ethyl',
                  'ring': 'CN',
                  'template_atom': 5},
  'comparison_contrast': 'ring_CN',
  'hypothesis': 'Measure ring_CN on pmdi against the unchanged ethyl graft; no performance '
                'improvement assumed.'},
 {'id': 'search_pmdi_87840c94153a',
  'name': 'pmdi / ether_C2 / ethyl / H',
  'family': 'imide (n-type)',
  'frag': 'CCn1c(=O)c2cc3c(=O)n(CCO[*:1])c(=O)c3cc2c1=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'type': 'family-balanced computational comparison',
                 'exact_grafted_experiment': False,
                 'production_qm': False,
                 'route_status': 'Exact precursor and graft route unverified. Secondary-alkyl '
                                 'viologen caps and mono-N-H imide preparation require particular '
                                 'route review.',
                 'source_pool': '/nfs/lambda_stor_01/homes/rzhu/0_redox/results/discovery/systematic_families_2026-10-18/structures.json',
                 'source_pool_sha256': '17c8a9acbe62a81b902c8cc1bed443c43fec22f85d4e391b26b6f3a6952545ba',
                 'parent_metrics_inherited': False},
  'comparison_baseline': 'design_pmdi_ethyl',
  'search_axes': {'core': 'pmdi',
                  'anchor': 'ether_C2',
                  'cap': 'ethyl',
                  'ring': 'H',
                  'template_atom': None},
  'comparison_contrast': 'linker_C2',
  'hypothesis': 'Measure linker_C2 on pmdi against the unchanged ethyl graft; no performance '
                'improvement assumed.'},
 {'id': 'search_ndi_dd8125d2de65',
  'name': 'ndi / direct_N / npropyl / H',
  'family': 'imide (n-type)',
  'frag': 'CCCN1C(=O)c2ccc3c4c(ccc(c24)C1=O)C(=O)N([*:1])C3=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'type': 'family-balanced computational comparison',
                 'exact_grafted_experiment': False,
                 'production_qm': False,
                 'route_status': 'Exact precursor and graft route unverified. Secondary-alkyl '
                                 'viologen caps and mono-N-H imide preparation require particular '
                                 'route review.',
                 'source_pool': '/nfs/lambda_stor_01/homes/rzhu/0_redox/results/discovery/systematic_families_2026-10-18/structures.json',
                 'source_pool_sha256': '17c8a9acbe62a81b902c8cc1bed443c43fec22f85d4e391b26b6f3a6952545ba',
                 'parent_metrics_inherited': False},
  'comparison_baseline': 'design_ndi_ethyl',
  'search_axes': {'core': 'ndi',
                  'anchor': 'direct_N',
                  'cap': 'npropyl',
                  'ring': 'H',
                  'template_atom': None},
  'comparison_contrast': 'cap_length',
  'hypothesis': 'Measure cap_length on ndi against the unchanged ethyl graft; no performance '
                'improvement assumed.'},
 {'id': 'search_ndi_d2ac23774405',
  'name': 'ndi / direct_N / ethyl / F',
  'family': 'imide (n-type)',
  'frag': 'CCN1C(=O)c2ccc3c4c(c(F)cc(c24)C1=O)C(=O)N([*:1])C3=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'type': 'family-balanced computational comparison',
                 'exact_grafted_experiment': False,
                 'production_qm': False,
                 'route_status': 'Exact precursor and graft route unverified. Secondary-alkyl '
                                 'viologen caps and mono-N-H imide preparation require particular '
                                 'route review.',
                 'source_pool': '/nfs/lambda_stor_01/homes/rzhu/0_redox/results/discovery/systematic_families_2026-10-18/structures.json',
                 'source_pool_sha256': '17c8a9acbe62a81b902c8cc1bed443c43fec22f85d4e391b26b6f3a6952545ba',
                 'parent_metrics_inherited': False},
  'comparison_baseline': 'design_ndi_ethyl',
  'search_axes': {'core': 'ndi',
                  'anchor': 'direct_N',
                  'cap': 'ethyl',
                  'ring': 'F',
                  'template_atom': 5},
  'comparison_contrast': 'ring_F',
  'hypothesis': 'Measure ring_F on ndi against the unchanged ethyl graft; no performance '
                'improvement assumed.'},
 {'id': 'search_ndi_da4d3784d1e2',
  'name': 'ndi / direct_N / ethyl / CN',
  'family': 'imide (n-type)',
  'frag': 'CCN1C(=O)c2ccc3c4c(c(C#N)cc(c24)C1=O)C(=O)N([*:1])C3=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'type': 'family-balanced computational comparison',
                 'exact_grafted_experiment': False,
                 'production_qm': False,
                 'route_status': 'Exact precursor and graft route unverified. Secondary-alkyl '
                                 'viologen caps and mono-N-H imide preparation require particular '
                                 'route review.',
                 'source_pool': '/nfs/lambda_stor_01/homes/rzhu/0_redox/results/discovery/systematic_families_2026-10-18/structures.json',
                 'source_pool_sha256': '17c8a9acbe62a81b902c8cc1bed443c43fec22f85d4e391b26b6f3a6952545ba',
                 'parent_metrics_inherited': False},
  'comparison_baseline': 'design_ndi_ethyl',
  'search_axes': {'core': 'ndi',
                  'anchor': 'direct_N',
                  'cap': 'ethyl',
                  'ring': 'CN',
                  'template_atom': 5},
  'comparison_contrast': 'ring_CN',
  'hypothesis': 'Measure ring_CN on ndi against the unchanged ethyl graft; no performance '
                'improvement assumed.'},
 {'id': 'search_ndi_da0ff84e889c',
  'name': 'ndi / ether_C2 / ethyl / H',
  'family': 'imide (n-type)',
  'frag': 'CCN1C(=O)c2ccc3c4c(ccc(c24)C1=O)C(=O)N(CCO[*:1])C3=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'type': 'family-balanced computational comparison',
                 'exact_grafted_experiment': False,
                 'production_qm': False,
                 'route_status': 'Exact precursor and graft route unverified. Secondary-alkyl '
                                 'viologen caps and mono-N-H imide preparation require particular '
                                 'route review.',
                 'source_pool': '/nfs/lambda_stor_01/homes/rzhu/0_redox/results/discovery/systematic_families_2026-10-18/structures.json',
                 'source_pool_sha256': '17c8a9acbe62a81b902c8cc1bed443c43fec22f85d4e391b26b6f3a6952545ba',
                 'parent_metrics_inherited': False},
  'comparison_baseline': 'design_ndi_ethyl',
  'search_axes': {'core': 'ndi',
                  'anchor': 'ether_C2',
                  'cap': 'ethyl',
                  'ring': 'H',
                  'template_atom': None},
  'comparison_contrast': 'linker_C2',
  'hypothesis': 'Measure linker_C2 on ndi against the unchanged ethyl graft; no performance '
                'improvement assumed.'}]


# Matched-comparison hypotheses registered 2026-10-18; exact-graft properties remain pending.
GROUPS += [{'id': 'search_viologen_1ad45438b9e4',
  'name': 'viologen / direct_N / ethyl / OMe',
  'family': 'pyridine-multi-e',
  'frag': 'CC[n+]1ccc(-c2cc[n+]([*:1])c(OC)c2)cc1',
  'states': [['ox2', 2, 1, 0], ['ox1', 1, 2, -1], ['neu', 0, 1, -2]],
  'provenance': {'type': 'family-balanced computational comparison',
                 'exact_grafted_experiment': False,
                 'production_qm': False,
                 'route_status': 'Exact precursor and graft route unverified. Secondary-alkyl '
                                 'viologen caps and mono-N-H imide preparation require particular '
                                 'route review.',
                 'source_pool': '/nfs/lambda_stor_01/homes/rzhu/0_redox/results/discovery/systematic_families_2026-10-18/structures.json',
                 'source_pool_sha256': '17c8a9acbe62a81b902c8cc1bed443c43fec22f85d4e391b26b6f3a6952545ba',
                 'parent_metrics_inherited': False},
  'comparison_baseline': 'ethylviologen',
  'search_axes': {'core': 'viologen',
                  'anchor': 'direct_N',
                  'cap': 'ethyl',
                  'ring': 'OMe',
                  'template_atom': 2},
  'comparison_contrast': 'ring_OMe',
  'hypothesis': 'Measure ring_OMe on viologen against the unchanged ethyl graft; no performance '
                'improvement assumed.'},
 {'id': 'search_viologen_e1199c9f4288',
  'name': 'viologen / direct_N / ethyl / Me',
  'family': 'pyridine-multi-e',
  'frag': 'CC[n+]1ccc(-c2cc[n+]([*:1])c(C)c2)cc1',
  'states': [['ox2', 2, 1, 0], ['ox1', 1, 2, -1], ['neu', 0, 1, -2]],
  'provenance': {'type': 'family-balanced computational comparison',
                 'exact_grafted_experiment': False,
                 'production_qm': False,
                 'route_status': 'Exact precursor and graft route unverified. Secondary-alkyl '
                                 'viologen caps and mono-N-H imide preparation require particular '
                                 'route review.',
                 'source_pool': '/nfs/lambda_stor_01/homes/rzhu/0_redox/results/discovery/systematic_families_2026-10-18/structures.json',
                 'source_pool_sha256': '17c8a9acbe62a81b902c8cc1bed443c43fec22f85d4e391b26b6f3a6952545ba',
                 'parent_metrics_inherited': False},
  'comparison_baseline': 'ethylviologen',
  'search_axes': {'core': 'viologen',
                  'anchor': 'direct_N',
                  'cap': 'ethyl',
                  'ring': 'Me',
                  'template_atom': 2},
  'comparison_contrast': 'ring_Me',
  'hypothesis': 'Measure ring_Me on viologen against the unchanged ethyl graft; no performance '
                'improvement assumed.'},
 {'id': 'search_pmdi_6e49edb06a78',
  'name': 'pmdi / direct_N / ethyl / OMe',
  'family': 'imide (n-type)',
  'frag': 'CCn1c(=O)c2cc3c(=O)n([*:1])c(=O)c3c(OC)c2c1=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'type': 'family-balanced computational comparison',
                 'exact_grafted_experiment': False,
                 'production_qm': False,
                 'route_status': 'Exact precursor and graft route unverified. Secondary-alkyl '
                                 'viologen caps and mono-N-H imide preparation require particular '
                                 'route review.',
                 'source_pool': '/nfs/lambda_stor_01/homes/rzhu/0_redox/results/discovery/systematic_families_2026-10-18/structures.json',
                 'source_pool_sha256': '17c8a9acbe62a81b902c8cc1bed443c43fec22f85d4e391b26b6f3a6952545ba',
                 'parent_metrics_inherited': False},
  'comparison_baseline': 'design_pmdi_ethyl',
  'search_axes': {'core': 'pmdi',
                  'anchor': 'direct_N',
                  'cap': 'ethyl',
                  'ring': 'OMe',
                  'template_atom': 5},
  'comparison_contrast': 'ring_OMe',
  'hypothesis': 'Measure ring_OMe on pmdi against the unchanged ethyl graft; no performance '
                'improvement assumed.'},
 {'id': 'search_pmdi_6c8c35f7efd1',
  'name': 'pmdi / direct_N / ethyl / Me',
  'family': 'imide (n-type)',
  'frag': 'CCn1c(=O)c2cc3c(=O)n([*:1])c(=O)c3c(C)c2c1=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'type': 'family-balanced computational comparison',
                 'exact_grafted_experiment': False,
                 'production_qm': False,
                 'route_status': 'Exact precursor and graft route unverified. Secondary-alkyl '
                                 'viologen caps and mono-N-H imide preparation require particular '
                                 'route review.',
                 'source_pool': '/nfs/lambda_stor_01/homes/rzhu/0_redox/results/discovery/systematic_families_2026-10-18/structures.json',
                 'source_pool_sha256': '17c8a9acbe62a81b902c8cc1bed443c43fec22f85d4e391b26b6f3a6952545ba',
                 'parent_metrics_inherited': False},
  'comparison_baseline': 'design_pmdi_ethyl',
  'search_axes': {'core': 'pmdi',
                  'anchor': 'direct_N',
                  'cap': 'ethyl',
                  'ring': 'Me',
                  'template_atom': 5},
  'comparison_contrast': 'ring_Me',
  'hypothesis': 'Measure ring_Me on pmdi against the unchanged ethyl graft; no performance '
                'improvement assumed.'},
 {'id': 'search_ndi_9b5f09730b83',
  'name': 'ndi / direct_N / ethyl / OMe',
  'family': 'imide (n-type)',
  'frag': 'CCN1C(=O)c2ccc3c4c(c(OC)cc(c24)C1=O)C(=O)N([*:1])C3=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'type': 'family-balanced computational comparison',
                 'exact_grafted_experiment': False,
                 'production_qm': False,
                 'route_status': 'Exact precursor and graft route unverified. Secondary-alkyl '
                                 'viologen caps and mono-N-H imide preparation require particular '
                                 'route review.',
                 'source_pool': '/nfs/lambda_stor_01/homes/rzhu/0_redox/results/discovery/systematic_families_2026-10-18/structures.json',
                 'source_pool_sha256': '17c8a9acbe62a81b902c8cc1bed443c43fec22f85d4e391b26b6f3a6952545ba',
                 'parent_metrics_inherited': False},
  'comparison_baseline': 'design_ndi_ethyl',
  'search_axes': {'core': 'ndi',
                  'anchor': 'direct_N',
                  'cap': 'ethyl',
                  'ring': 'OMe',
                  'template_atom': 5},
  'comparison_contrast': 'ring_OMe',
  'hypothesis': 'Measure ring_OMe on ndi against the unchanged ethyl graft; no performance '
                'improvement assumed.'},
 {'id': 'search_ndi_573f69a7895b',
  'name': 'ndi / direct_N / ethyl / Me',
  'family': 'imide (n-type)',
  'frag': 'CCN1C(=O)c2ccc3c4c(c(C)cc(c24)C1=O)C(=O)N([*:1])C3=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'type': 'family-balanced computational comparison',
                 'exact_grafted_experiment': False,
                 'production_qm': False,
                 'route_status': 'Exact precursor and graft route unverified. Secondary-alkyl '
                                 'viologen caps and mono-N-H imide preparation require particular '
                                 'route review.',
                 'source_pool': '/nfs/lambda_stor_01/homes/rzhu/0_redox/results/discovery/systematic_families_2026-10-18/structures.json',
                 'source_pool_sha256': '17c8a9acbe62a81b902c8cc1bed443c43fec22f85d4e391b26b6f3a6952545ba',
                 'parent_metrics_inherited': False},
  'comparison_baseline': 'design_ndi_ethyl',
  'search_axes': {'core': 'ndi',
                  'anchor': 'direct_N',
                  'cap': 'ethyl',
                  'ring': 'Me',
                  'template_atom': 5},
  'comparison_contrast': 'ring_Me',
  'hypothesis': 'Measure ring_Me on ndi against the unchanged ethyl graft; no performance '
                'improvement assumed.'}]


# Matched-comparison hypotheses registered 2026-10-19; exact-graft properties remain pending.
GROUPS += [{'id': 'hyp_cata_ndi_ethyl',
  'name': 'N-(4-methylbenzyl)-N-ethyl 1,2,3,4-naphthalene diimide',
  'family': 'imide (n-type)',
  'frag': 'CCn1c(=O)c2c3ccccc3c3c(=O)n([*:1])c(=O)c3c2c1=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'hypothesis': 'Test cata vs conventional NDI as a core-topology isomer pair with the same '
                'formula, ethyl cap and N-graft anchor.',
  'comparison_baseline': 'design_ndi_ethyl',
  'provenance': {'type': 'source-directed alternative imide core',
                 'publication': 'https://doi.org/10.3762/bjoc.20.155',
                 'source_parent': '7-Ph',
                 'exact_grafted_experiment': False,
                 'parent_metrics_inherited': False,
                 'production_qm': False,
                 'route_status': 'Source parents are bis-phenyl/bis-hexyl. Mixed N-ethyl/N-graft '
                                 'precursor isolation and selectivity are unverified.',
                 'registered': '2026-10-19',
                 'source': 'https://doi.org/10.3762/bjoc.20.155'},
  'exact_grafted_smiles': 'CCn1c(=O)c2c3ccccc3c3c(=O)n(Cc4ccc(C)cc4)c(=O)c3c2c1=O',
  'inchikey': 'NANYKQXYZMYUQE-UHFFFAOYSA-N',
  'formula': 'C24H18N2O4',
  'total_atoms_including_H': 48,
  'MW': 398.41800000000023,
  'precursor_smiles': 'CCn1c(=O)c2c3ccccc3c3c(=O)[nH]c(=O)c3c2c1=O',
  'chemistry_notes': 'Test cata vs conventional NDI as a core-topology isomer pair with the same '
                     'formula, ethyl cap and N-graft anchor. Source parents are '
                     'bis-phenyl/bis-hexyl. Mixed N-ethyl/N-graft precursor isolation and '
                     'selectivity are unverified. Parent measurements are in CH2Cl2 and are not '
                     'exact-graft or MeCN labels.'},
 {'id': 'hyp_cata_adi_ethyl',
  'name': 'N-(4-methylbenzyl)-N-ethyl 1,2,3,4-anthracene diimide',
  'family': 'imide (n-type)',
  'frag': 'CCn1c(=O)c2c3cc4ccccc4cc3c3c(=O)n([*:1])c(=O)c3c2c1=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'hypothesis': 'Test adding one fused benzene to the cata-NDI core, with the same ethyl cap and '
                'N-graft anchor; core size changes explicitly.',
  'comparison_baseline': 'hyp_cata_ndi_ethyl',
  'provenance': {'type': 'source-directed alternative imide core',
                 'publication': 'https://doi.org/10.3762/bjoc.20.155',
                 'source_parent': '8-Ph',
                 'exact_grafted_experiment': False,
                 'parent_metrics_inherited': False,
                 'production_qm': False,
                 'route_status': 'Source parents are bis-phenyl/bis-hexyl. Mixed N-ethyl/N-graft '
                                 'precursor isolation and selectivity are unverified.',
                 'registered': '2026-10-19',
                 'source': 'https://doi.org/10.3762/bjoc.20.155'},
  'exact_grafted_smiles': 'CCn1c(=O)c2c3cc4ccccc4cc3c3c(=O)n(Cc4ccc(C)cc4)c(=O)c3c2c1=O',
  'inchikey': 'LKTOOBTUSSFQCC-UHFFFAOYSA-N',
  'formula': 'C28H20N2O4',
  'total_atoms_including_H': 54,
  'MW': 448.47800000000024,
  'precursor_smiles': 'CCn1c(=O)c2c3cc4ccccc4cc3c3c(=O)[nH]c(=O)c3c2c1=O',
  'chemistry_notes': 'Test adding one fused benzene to the cata-NDI core, with the same ethyl cap '
                     'and N-graft anchor; core size changes explicitly. Source parents are '
                     'bis-phenyl/bis-hexyl. Mixed N-ethyl/N-graft precursor isolation and '
                     'selectivity are unverified. Parent measurements are in CH2Cl2 and are not '
                     'exact-graft or MeCN labels.'}]


# Matched-comparison hypotheses registered 2026-10-19; exact-graft properties remain pending.
GROUPS += [{'id': 'study_aryl_0d7aa75989e9',
  'name': 'AV-3a ester at aryl C3',
  'family': 'pyridine-multi-e',
  'frag': 'O=C(O)c1cccc(-[n+]2ccc(-c3cc[n+](-c4cccc(C(=O)O[*:1])c4)cc3)cc2)c1',
  'states': [['ox2', 2, 1, 0], ['ox1', 1, 2, -1], ['neu', 0, 1, -2]],
  'hypothesis': 'Retain both N-aryl bonds while varying O-attachment; exact-graft behavior '
                'unverified.',
  'provenance': {'type': 'literature-parent-derived computational hypothesis',
                 'source_doi': '10.1021/acsaem.5c02255',
                 'source_parent_id': 'AV-3a',
                 'source_SI_page': 9,
                 'source_parent_component_smiles': 'O=C(O)c1cccc(-[n+]2ccc(-c3cc[n+](-c4cccc(C(=O)O)c4)cc3)cc2)c1',
                 'source_parent_salt_smiles': 'O=C(O)c1cccc(-[n+]2ccc(-c3cc[n+](-c4cccc(C(=O)O)c4)cc3)cc2)c1.[Cl-].[Cl-]',
                 'parent_metrics_inherited': False,
                 'exact_grafted_experiment': False,
                 'protonation_model': 'As-isolated acid/phenol component, modeled as bare dication '
                                      'in MeCN; aqueous pH14 speciation not inferred',
                 'route_status': 'Parent synthesis reported; exact Merrifield graft synthesis and '
                                 'its stability unverified',
                 'source_attachment_positions': [3]}},
 {'id': 'study_aryl_45a6c406cdc7',
  'name': 'AV-3b ester at aryl C4',
  'family': 'pyridine-multi-e',
  'frag': 'O=C(O)c1ccc(-[n+]2ccc(-c3cc[n+](-c4ccc(C(=O)O[*:1])cc4)cc3)cc2)cc1',
  'states': [['ox2', 2, 1, 0], ['ox1', 1, 2, -1], ['neu', 0, 1, -2]],
  'hypothesis': 'Retain both N-aryl bonds while varying O-attachment; exact-graft behavior '
                'unverified.',
  'provenance': {'type': 'literature-parent-derived computational hypothesis',
                 'source_doi': '10.1021/acsaem.5c02255',
                 'source_parent_id': 'AV-3b',
                 'source_SI_page': 10,
                 'source_parent_component_smiles': 'O=C(O)c1ccc(-[n+]2ccc(-c3cc[n+](-c4ccc(C(=O)O)cc4)cc3)cc2)cc1',
                 'source_parent_salt_smiles': 'O=C(O)c1ccc(-[n+]2ccc(-c3cc[n+](-c4ccc(C(=O)O)cc4)cc3)cc2)cc1.[Cl-].[Cl-]',
                 'parent_metrics_inherited': False,
                 'exact_grafted_experiment': False,
                 'protonation_model': 'As-isolated acid/phenol component, modeled as bare dication '
                                      'in MeCN; aqueous pH14 speciation not inferred',
                 'route_status': 'Parent synthesis reported; exact Merrifield graft synthesis and '
                                 'its stability unverified',
                 'source_attachment_positions': [4]}},
 {'id': 'study_aryl_c285539322fa',
  'name': 'AV-3c ester at aryl C3/5',
  'family': 'pyridine-multi-e',
  'frag': 'O=C(O)c1cc(C(=O)O)cc(-[n+]2ccc(-c3cc[n+](-c4cc(C(=O)O)cc(C(=O)O[*:1])c4)cc3)cc2)c1',
  'states': [['ox2', 2, 1, 0], ['ox1', 1, 2, -1], ['neu', 0, 1, -2]],
  'hypothesis': 'Retain both N-aryl bonds while varying O-attachment; exact-graft behavior '
                'unverified.',
  'provenance': {'type': 'literature-parent-derived computational hypothesis',
                 'source_doi': '10.1021/acsaem.5c02255',
                 'source_parent_id': 'AV-3c',
                 'source_SI_page': 10,
                 'source_parent_component_smiles': 'O=C(O)c1cc(C(=O)O)cc(-[n+]2ccc(-c3cc[n+](-c4cc(C(=O)O)cc(C(=O)O)c4)cc3)cc2)c1',
                 'source_parent_salt_smiles': 'O=C(O)c1cc(C(=O)O)cc(-[n+]2ccc(-c3cc[n+](-c4cc(C(=O)O)cc(C(=O)O)c4)cc3)cc2)c1.[Cl-].[Cl-]',
                 'parent_metrics_inherited': False,
                 'exact_grafted_experiment': False,
                 'protonation_model': 'As-isolated acid/phenol component, modeled as bare dication '
                                      'in MeCN; aqueous pH14 speciation not inferred',
                 'route_status': 'Parent synthesis reported; exact Merrifield graft synthesis and '
                                 'its stability unverified',
                 'source_attachment_positions': [3, 5]}},
 {'id': 'study_aryl_4602f4a856c7',
  'name': 'AV-3d ester at aryl C3',
  'family': 'pyridine-multi-e',
  'frag': 'O=C(O)c1ccc(-[n+]2ccc(-c3cc[n+](-c4ccc(C(=O)O)c(C(=O)O[*:1])c4)cc3)cc2)cc1C(=O)O',
  'states': [['ox2', 2, 1, 0], ['ox1', 1, 2, -1], ['neu', 0, 1, -2]],
  'hypothesis': 'Retain both N-aryl bonds while varying O-attachment; exact-graft behavior '
                'unverified.',
  'provenance': {'type': 'literature-parent-derived computational hypothesis',
                 'source_doi': '10.1021/acsaem.5c02255',
                 'source_parent_id': 'AV-3d',
                 'source_SI_page': 11,
                 'source_parent_component_smiles': 'O=C(O)c1ccc(-[n+]2ccc(-c3cc[n+](-c4ccc(C(=O)O)c(C(=O)O)c4)cc3)cc2)cc1C(=O)O',
                 'source_parent_salt_smiles': 'O=C(O)c1ccc(-[n+]2ccc(-c3cc[n+](-c4ccc(C(=O)O)c(C(=O)O)c4)cc3)cc2)cc1C(=O)O.[Cl-].[Cl-]',
                 'parent_metrics_inherited': False,
                 'exact_grafted_experiment': False,
                 'protonation_model': 'As-isolated acid/phenol component, modeled as bare dication '
                                      'in MeCN; aqueous pH14 speciation not inferred',
                 'route_status': 'Parent synthesis reported; exact Merrifield graft synthesis and '
                                 'its stability unverified',
                 'source_attachment_positions': [3]}},
 {'id': 'study_aryl_e2795f06393d',
  'name': 'AV-3d ester at aryl C4',
  'family': 'pyridine-multi-e',
  'frag': 'O=C(O)c1ccc(-[n+]2ccc(-c3cc[n+](-c4ccc(C(=O)O[*:1])c(C(=O)O)c4)cc3)cc2)cc1C(=O)O',
  'states': [['ox2', 2, 1, 0], ['ox1', 1, 2, -1], ['neu', 0, 1, -2]],
  'hypothesis': 'Retain both N-aryl bonds while varying O-attachment; exact-graft behavior '
                'unverified.',
  'provenance': {'type': 'literature-parent-derived computational hypothesis',
                 'source_doi': '10.1021/acsaem.5c02255',
                 'source_parent_id': 'AV-3d',
                 'source_SI_page': 11,
                 'source_parent_component_smiles': 'O=C(O)c1ccc(-[n+]2ccc(-c3cc[n+](-c4ccc(C(=O)O)c(C(=O)O)c4)cc3)cc2)cc1C(=O)O',
                 'source_parent_salt_smiles': 'O=C(O)c1ccc(-[n+]2ccc(-c3cc[n+](-c4ccc(C(=O)O)c(C(=O)O)c4)cc3)cc2)cc1C(=O)O.[Cl-].[Cl-]',
                 'parent_metrics_inherited': False,
                 'exact_grafted_experiment': False,
                 'protonation_model': 'As-isolated acid/phenol component, modeled as bare dication '
                                      'in MeCN; aqueous pH14 speciation not inferred',
                 'route_status': 'Parent synthesis reported; exact Merrifield graft synthesis and '
                                 'its stability unverified',
                 'source_attachment_positions': [4]}},
 {'id': 'study_aryl_c88a8d5645d4',
  'name': 'AV-3e ester at aryl C2',
  'family': 'pyridine-multi-e',
  'frag': 'O=C(O)c1cccc(-[n+]2ccc(-c3cc[n+](-c4cccc(C(=O)O)c4C(=O)O[*:1])cc3)cc2)c1C(=O)O',
  'states': [['ox2', 2, 1, 0], ['ox1', 1, 2, -1], ['neu', 0, 1, -2]],
  'hypothesis': 'Retain both N-aryl bonds while varying O-attachment; exact-graft behavior '
                'unverified.',
  'provenance': {'type': 'literature-parent-derived computational hypothesis',
                 'source_doi': '10.1021/acsaem.5c02255',
                 'source_parent_id': 'AV-3e',
                 'source_SI_page': 12,
                 'source_parent_component_smiles': 'O=C(O)c1cccc(-[n+]2ccc(-c3cc[n+](-c4cccc(C(=O)O)c4C(=O)O)cc3)cc2)c1C(=O)O',
                 'source_parent_salt_smiles': 'O=C(O)c1cccc(-[n+]2ccc(-c3cc[n+](-c4cccc(C(=O)O)c4C(=O)O)cc3)cc2)c1C(=O)O.[Cl-].[Cl-]',
                 'parent_metrics_inherited': False,
                 'exact_grafted_experiment': False,
                 'protonation_model': 'As-isolated acid/phenol component, modeled as bare dication '
                                      'in MeCN; aqueous pH14 speciation not inferred',
                 'route_status': 'Parent synthesis reported; exact Merrifield graft synthesis and '
                                 'its stability unverified',
                 'source_attachment_positions': [2]}},
 {'id': 'study_aryl_693080e8c287',
  'name': 'AV-3e ester at aryl C3',
  'family': 'pyridine-multi-e',
  'frag': 'O=C(O)c1cccc(-[n+]2ccc(-c3cc[n+](-c4cccc(C(=O)O[*:1])c4C(=O)O)cc3)cc2)c1C(=O)O',
  'states': [['ox2', 2, 1, 0], ['ox1', 1, 2, -1], ['neu', 0, 1, -2]],
  'hypothesis': 'Retain both N-aryl bonds while varying O-attachment; exact-graft behavior '
                'unverified.',
  'provenance': {'type': 'literature-parent-derived computational hypothesis',
                 'source_doi': '10.1021/acsaem.5c02255',
                 'source_parent_id': 'AV-3e',
                 'source_SI_page': 12,
                 'source_parent_component_smiles': 'O=C(O)c1cccc(-[n+]2ccc(-c3cc[n+](-c4cccc(C(=O)O)c4C(=O)O)cc3)cc2)c1C(=O)O',
                 'source_parent_salt_smiles': 'O=C(O)c1cccc(-[n+]2ccc(-c3cc[n+](-c4cccc(C(=O)O)c4C(=O)O)cc3)cc2)c1C(=O)O.[Cl-].[Cl-]',
                 'parent_metrics_inherited': False,
                 'exact_grafted_experiment': False,
                 'protonation_model': 'As-isolated acid/phenol component, modeled as bare dication '
                                      'in MeCN; aqueous pH14 speciation not inferred',
                 'route_status': 'Parent synthesis reported; exact Merrifield graft synthesis and '
                                 'its stability unverified',
                 'source_attachment_positions': [3]}},
 {'id': 'study_aryl_9992bd3479e1',
  'name': 'AV-3f ether at aryl C2',
  'family': 'pyridine-multi-e',
  'frag': 'Oc1ccc(O)c(-[n+]2ccc(-c3cc[n+](-c4cc(O)ccc4O[*:1])cc3)cc2)c1',
  'states': [['ox2', 2, 1, 0], ['ox1', 1, 2, -1], ['neu', 0, 1, -2]],
  'hypothesis': 'Retain both N-aryl bonds while varying O-attachment; exact-graft behavior '
                'unverified.',
  'provenance': {'type': 'literature-parent-derived computational hypothesis',
                 'source_doi': '10.1021/acsaem.5c02255',
                 'source_parent_id': 'AV-3f',
                 'source_SI_page': 15,
                 'source_parent_component_smiles': 'Oc1ccc(O)c(-[n+]2ccc(-c3cc[n+](-c4cc(O)ccc4O)cc3)cc2)c1',
                 'source_parent_salt_smiles': 'Oc1ccc(O)c(-[n+]2ccc(-c3cc[n+](-c4cc(O)ccc4O)cc3)cc2)c1.[Cl-].[Cl-]',
                 'parent_metrics_inherited': False,
                 'exact_grafted_experiment': False,
                 'protonation_model': 'As-isolated acid/phenol component, modeled as bare dication '
                                      'in MeCN; aqueous pH14 speciation not inferred',
                 'route_status': 'Parent synthesis reported; exact Merrifield graft synthesis and '
                                 'its stability unverified',
                 'source_attachment_positions': [2]}},
 {'id': 'study_aryl_6f1ff24b8d40',
  'name': 'AV-3f ether at aryl C5',
  'family': 'pyridine-multi-e',
  'frag': 'Oc1ccc(O)c(-[n+]2ccc(-c3cc[n+](-c4cc(O[*:1])ccc4O)cc3)cc2)c1',
  'states': [['ox2', 2, 1, 0], ['ox1', 1, 2, -1], ['neu', 0, 1, -2]],
  'hypothesis': 'Retain both N-aryl bonds while varying O-attachment; exact-graft behavior '
                'unverified.',
  'provenance': {'type': 'literature-parent-derived computational hypothesis',
                 'source_doi': '10.1021/acsaem.5c02255',
                 'source_parent_id': 'AV-3f',
                 'source_SI_page': 15,
                 'source_parent_component_smiles': 'Oc1ccc(O)c(-[n+]2ccc(-c3cc[n+](-c4cc(O)ccc4O)cc3)cc2)c1',
                 'source_parent_salt_smiles': 'Oc1ccc(O)c(-[n+]2ccc(-c3cc[n+](-c4cc(O)ccc4O)cc3)cc2)c1.[Cl-].[Cl-]',
                 'parent_metrics_inherited': False,
                 'exact_grafted_experiment': False,
                 'protonation_model': 'As-isolated acid/phenol component, modeled as bare dication '
                                      'in MeCN; aqueous pH14 speciation not inferred',
                 'route_status': 'Parent synthesis reported; exact Merrifield graft synthesis and '
                                 'its stability unverified',
                 'source_attachment_positions': [5]}}]


# New two-electron scaffold families (expansion 2026-11-16). The declared
# viologen/PMDI/NDI substituent space was saturated, so these add validated 2e CORES
# beyond it: 5,10-dihydrophenazine (a 2e p-type CATHOLYTE, the side the pool lacked)
# and 9,10-anthraquinone (a 2e n-type anolyte). Grafted via the standard 4-methylbenzyl
# tether proxy. Exact graft properties are uncomputed (production_qm False); these are
# definitions for the route-review + QM queue, not inherited parent measurements.
GROUPS += [
 {'id': 'exp_dmpz_mb_ethyl',
  'name': "N-(4-methylbenzyl)-N'-ethyl-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2ccccc2N(CC)c2ccccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'provenance': {'type': 'new 2e scaffold family (expansion 2026-11-16)',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'family_grounding': 'Parent N,N-dialkyl-5,10-dihydrophenazine (BMEPZ) is a '
                                     'two-electron nonaqueous catholyte: two 1e oxidations at '
                                     '-0.29 and +0.50 V vs Fc in MeCN, 0.5 M solubility, 99.94%/'
                                     'cycle over 200 cycles (Bio-inspired Molecular Redesign, 2019).',
                 'registration_stage': 'exact structure/state definition; properties pending'},
  'chemistry_notes': 'Fills the missing 2e p-type catholyte slot. N-H alkylation on 5,10-'
                     'dihydrophenazine; ethyl is the matched control cap. Second oxidation is '
                     'validated for the parent family (unlike the removed phenothiazine 2e). '
                     'Exact graft synthesis and its stability require separate route review.',
  'review_priority': 'catholyte 2e lead (new family)'},
 {'id': 'hyp_dmpz_mb_methoxyethyl',
  'name': "N-(4-methylbenzyl)-N'-(2-methoxyethyl)-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2ccccc2N(CCOC)c2ccccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'comparison_baseline': 'exp_dmpz_mb_ethyl',
  'hypothesis': 'Methoxyethyl cap mirrors the validated BMEPZ solubilizing substituent; test '
                'solubility/mass against the ethyl control. No performance improvement assumed.',
  'provenance': {'type': 'new 2e scaffold family (expansion 2026-11-16)',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'family_grounding': 'BMEPZ (the 2-methoxyethyl-capped parent) is the measured 2e '
                                     'catholyte; this graft substitutes one cap with the Merrifield tether.',
                 'registration_stage': 'exact structure/state definition; properties pending'},
  'chemistry_notes': 'Dihydrophenazine 2e catholyte with the BMEPZ-type glycol cap for MeCN '
                     'solubility. Exact graft synthesis and stability require separate route review.',
  'review_priority': 'catholyte 2e (new family)'},
 {'id': 'hyp_aq_2_benzyloxy',
  'name': '2-[(4-methylbenzyl)oxy]-9,10-anthraquinone',
  'family': 'quinone (n-type)',
  'frag': '[*:1]Oc1ccc2C(=O)c3ccccc3C(=O)c2c1',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'provenance': {'type': 'new 2e scaffold family (expansion 2026-11-16)',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'family_grounding': '9,10-anthraquinone is a tier-A two-wave 2e anolyte in the '
                                     'in-repo MeCN benchmark (config/benchmark_mecn.py).',
                 'registration_stage': 'exact structure/state definition; properties pending'},
  'chemistry_notes': 'Anthraquinone grafted through a 2-position ether (benzylic-Cl displacement by '
                     '2-hydroxyanthraquinone). Extends the quinone 2e anolyte family to the larger '
                     'anthraquinone core. Exact graft synthesis and stability require route review.',
  'review_priority': 'anolyte 2e (new core)'},
 {'id': 'hyp_aq_2_amino',
  'name': '2-[(4-methylbenzyl)amino]-9,10-anthraquinone',
  'family': 'quinone (n-type)',
  'frag': '[*:1]Nc1ccc2C(=O)c3ccccc3C(=O)c2c1',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'comparison_baseline': 'hyp_aq_2_benzyloxy',
  'hypothesis': 'Amino vs ether anchor on the anthraquinone 2-position; test the donor effect on '
                'E1/E2 and the two-wave spacing. No performance improvement assumed.',
  'provenance': {'type': 'new 2e scaffold family (expansion 2026-11-16)',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'family_grounding': '9,10-anthraquinone is a tier-A two-wave 2e anolyte in the '
                                     'in-repo MeCN benchmark (config/benchmark_mecn.py).',
                 'registration_stage': 'exact structure/state definition; properties pending'},
  'chemistry_notes': 'Anthraquinone grafted through a 2-position secondary amine (benzylic-Cl '
                     'displacement by 2-aminoanthraquinone). Exact graft synthesis and stability '
                     'require route review.',
  'review_priority': 'anolyte 2e (new core)'}]

# Catholyte-focused expansion (2026-11-17). The full-pool scorecard shows the catholyte
# Pareto front has only 3 members vs 7 anolytes, and all 3 are dihydrophenazine/phenothiazine
# — the 2e catholyte side is the real scarcity. These deepen the ONE validated 2e catholyte
# family (5,10-dihydrophenazine, BMEPZ parent) along two grounded levers: (a) a smaller N'-cap
# raises gravimetric capacity (less dead mass), (b) N'/ring electron-withdrawing vs -donating
# substituents tune the oxidation potential (EWG raise E -> higher cell voltage; EDG lower E,
# usually better radical-cation stability). Same 4-methylbenzyl Merrifield tether; properties
# uncomputed (production_qm False) — definitions for the QM queue, not inherited measurements.
GROUPS += [
 {'id': 'exp_dmpz_mb_methyl',
  'name': "N-(4-methylbenzyl)-N'-methyl-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2ccccc2N(C)c2ccccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'comparison_baseline': 'exp_dmpz_mb_ethyl',
  'hypothesis': 'Smallest alkyl cap on the validated DHP core -> lowest dead mass -> highest '
                'gravimetric capacity of the DHP catholyte series (~91 vs 89 mAh/g for ethyl). '
                'No change to the redox chemistry assumed.',
  'provenance': {'type': 'catholyte 2e expansion (2026-11-17)',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'family_grounding': 'N,N-dialkyl-5,10-dihydrophenazine (BMEPZ) is a measured 2e '
                                     'nonaqueous catholyte (-0.29/+0.50 V vs Fc, MeCN).',
                 'registration_stage': 'exact structure/state definition; properties pending'},
  'chemistry_notes': 'Capacity-maximizing member of the DHP 2e catholyte family. N-H methylation '
                     'on 5,10-dihydrophenazine. Route/stability require separate review.',
  'review_priority': 'catholyte 2e (capacity lead)'},
 {'id': 'hyp_dmpz_mb_trifluoroethyl',
  'name': "N-(4-methylbenzyl)-N'-(2,2,2-trifluoroethyl)-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2ccccc2N(CC(F)(F)F)c2ccccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'comparison_baseline': 'exp_dmpz_mb_ethyl',
  'hypothesis': 'Electron-withdrawing 2,2,2-trifluoroethyl cap lowers HOMO density -> raises both '
                'oxidation potentials vs the ethyl control -> higher full-cell voltage. Tests '
                'whether the 2nd oxidation stays reversible under an EWG. No value assumed.',
  'provenance': {'type': 'catholyte 2e expansion (2026-11-17)',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'family_grounding': 'BMEPZ 2e catholyte parent; substituent-potential trend '
                                     '(EWG raises oxidation potential) is standard for '
                                     'N-aryl/N-alkyl dihydrophenazine redox.',
                 'registration_stage': 'exact structure/state definition; properties pending'},
  'chemistry_notes': 'Potential-raising member of the DHP catholyte family via an N-CH2CF3 cap. '
                     'Route/stability require separate review.',
  'review_priority': 'catholyte 2e (voltage lead)'},
 {'id': 'hyp_dmpz_27dimethyl_ethyl',
  'name': "N-(4-methylbenzyl)-N'-ethyl-2,7-dimethyl-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2cc(C)ccc2N(CC)c2ccc(C)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'comparison_baseline': 'exp_dmpz_mb_ethyl',
  'hypothesis': 'Ring methyl donors at 2,7 lower the oxidation potentials modestly and can '
                'stabilize the oxidized states sterically/electronically vs the unsubstituted '
                'ethyl control. Tests the ring-donor lever. No value assumed.',
  'provenance': {'type': 'catholyte 2e expansion (2026-11-17)',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'family_grounding': 'BMEPZ 2e catholyte parent; ring-EDG lowers oxidation '
                                     'potential in dihydrophenazine/phenazine redox.',
                 'registration_stage': 'exact structure/state definition; properties pending'},
  'chemistry_notes': 'Ring-substituted DHP (2,7-dimethyl) probing the core-donor effect on E1/E2. '
                     'Route/stability require separate review.',
  'review_priority': 'catholyte 2e (ring-donor probe)'},
 {'id': 'hyp_dmpz_27dimethoxy_ethyl',
  'name': "N-(4-methylbenzyl)-N'-ethyl-2,7-dimethoxy-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2cc(OC)ccc2N(CC)c2ccc(OC)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'comparison_baseline': 'hyp_dmpz_27dimethyl_ethyl',
  'hypothesis': 'Stronger 2,7-methoxy donors lower the oxidation potentials further and typically '
                'improve radical-cation stability (as in dialkoxy p-type catholytes). Tests the '
                'strong ring-donor limit. No value assumed.',
  'provenance': {'type': 'catholyte 2e expansion (2026-11-17)',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'family_grounding': 'BMEPZ 2e catholyte parent; methoxy ring-donors lower '
                                     'oxidation potential and stabilize radical cations in '
                                     'dihydrophenazine/dialkoxyarene p-type redox.',
                 'registration_stage': 'exact structure/state definition; properties pending'},
  'chemistry_notes': 'Ring-substituted DHP (2,7-dimethoxy) probing the strong core-donor limit. '
                     'Route/stability require separate review.',
  'review_priority': 'catholyte 2e (ring-donor probe)'}]

# Targeted expansion registered 2026-11-26 from targeted_catholyte_2026-11-26
GROUPS += [{'id': 'hyp_poz_mb_unsub',
  'name': 'N-(4-methylbenzyl)phenoxazine',
  'family': 'phenoxazine (p-type)',
  'frag': '[*:1]N1c2ccccc2Oc2ccccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'design_axis': 'heteroatom_swap_S_to_O',
  'target_gap': 'phenoxazine_heteroatom_swap',
  'review_priority': 'catholyte 2e (capacity frontier)',
  'hypothesis': 'Replacing S with O and removing ring methoxy groups yields the lightest '
                'phenoxazine 2e catholyte (~179 mAh/g), testing the upper capacity edge of the '
                'catholyte Pareto front and 2nd-wave stability.',
  'provenance': {'type': 'targeted catholyte 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1021/acs.chemmater.8b04770',
                 'evidence_scope': 'Phenoxazine is the lighter O-for-S isoelectronic analog of '
                                   'phenothiazine with a direct N-H grafting handle; 2e '
                                   'reversibility and potentials of the 4-methylbenzyl grafts '
                                   'remain to be established by DFT and experiment.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; properties pending'},
  'chemistry_notes': 'Replacing S with O and removing ring methoxy groups yields the lightest '
                     'phenoxazine 2e catholyte (~179 mAh/g), testing the upper capacity edge of '
                     'the catholyte Pareto front and 2nd-wave stability. Direct N-H alkylation '
                     'onto chloromethylated Merrifield resin is the proposed attachment class; '
                     'exact precursor access, selectivity, and cycling stability require separate '
                     'experimental review.'},
 {'id': 'hyp_poz_37dimethoxy',
  'name': 'N-(4-methylbenzyl)-3,7-dimethoxyphenoxazine',
  'family': 'phenoxazine (p-type)',
  'frag': '[*:1]N1c2ccc(OC)cc2Oc2cc(OC)ccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'design_axis': 'heteroatom_swap_S_to_O',
  'target_gap': 'phenoxazine_heteroatom_swap',
  'review_priority': 'catholyte 2e (matched S->O pair)',
  'hypothesis': 'Exact O-for-S analog of exp_ptz_37dimethoxy (+0.78 V, 142.7 mAh/g). Tests whether '
                'phenoxazine raises active capacity (~149 mAh/g) while preserving stabilized '
                '3,7-dimethoxy 2e oxidation.',
  'provenance': {'type': 'targeted catholyte 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1021/acs.chemmater.8b04770',
                 'evidence_scope': 'Phenoxazine is the lighter O-for-S isoelectronic analog of '
                                   'phenothiazine with a direct N-H grafting handle; 2e '
                                   'reversibility and potentials of the 4-methylbenzyl grafts '
                                   'remain to be established by DFT and experiment.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; properties pending'},
  'chemistry_notes': 'Exact O-for-S analog of exp_ptz_37dimethoxy (+0.78 V, 142.7 mAh/g). Tests '
                     'whether phenoxazine raises active capacity (~149 mAh/g) while preserving '
                     'stabilized 3,7-dimethoxy 2e oxidation. Direct N-H alkylation onto '
                     'chloromethylated Merrifield resin is the proposed attachment class; exact '
                     'precursor access, selectivity, and cycling stability require separate '
                     'experimental review.'},
 {'id': 'hyp_poz_37dimethyl',
  'name': 'N-(4-methylbenzyl)-3,7-dimethylphenoxazine',
  'family': 'phenoxazine (p-type)',
  'frag': '[*:1]N1c2ccc(C)cc2Oc2cc(C)ccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'comparison_baseline': 'hyp_poz_mb_unsub',
  'design_axis': 'phenoxazine_37_substitution',
  'target_gap': 'phenoxazine_heteroatom_swap',
  'review_priority': 'catholyte 2e (POZ ring-donor series)',
  'hypothesis': 'Moderate 3,7-dimethyl donors on phenoxazine (~164 mAh/g) bridge the unsubstituted '
                'and 3,7-dimethoxy extremes to test ring-donor tuning and dication stabilization.',
  'provenance': {'type': 'targeted catholyte 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1021/acs.chemmater.8b04770',
                 'evidence_scope': 'Phenoxazine is the lighter O-for-S isoelectronic analog of '
                                   'phenothiazine with a direct N-H grafting handle; 2e '
                                   'reversibility and potentials of the 4-methylbenzyl grafts '
                                   'remain to be established by DFT and experiment.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; properties pending'},
  'chemistry_notes': 'Moderate 3,7-dimethyl donors on phenoxazine (~164 mAh/g) bridge the '
                     'unsubstituted and 3,7-dimethoxy extremes to test ring-donor tuning and '
                     'dication stabilization. Direct N-H alkylation onto chloromethylated '
                     'Merrifield resin is the proposed attachment class; exact precursor access, '
                     'selectivity, and cycling stability require separate experimental review.'},
 {'id': 'hyp_ptz_37dimethyl',
  'name': 'N-(4-methylbenzyl)-3,7-dimethylphenothiazine',
  'family': 'phenothiazine (p-type)',
  'frag': '[*:1]N1c2ccc(C)cc2Sc2cc(C)ccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'design_axis': 'phenothiazine_37_substitution',
  'target_gap': 'phenothiazine_ring_series',
  'review_priority': 'catholyte 2e (PTZ ring-donor series)',
  'hypothesis': 'Replaces 3,7-dimethoxy with lighter 3,7-dimethyl donors on phenothiazine (~156 '
                'mAh/g) to map the PTZ potential-capacity trade-off and test 2nd-wave '
                'accessibility.',
  'provenance': {'type': 'targeted catholyte 2e expansion (2026-11-26)',
                 'source': 'https://pubs.rsc.org/en/content/articlelanding/2017/ta/c7ta05883g',
                 'evidence_scope': '3,7-Dimethoxyphenothiazine stabilizes a 2e dication in MeCN; '
                                   '3,7-dimethyl and 3,7-difluoro grafts test ring-electronic '
                                   'tuning and 2nd-wave stability.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; properties pending'},
  'chemistry_notes': 'Replaces 3,7-dimethoxy with lighter 3,7-dimethyl donors on phenothiazine '
                     '(~156 mAh/g) to map the PTZ potential-capacity trade-off and test 2nd-wave '
                     'accessibility. Direct N-H alkylation onto chloromethylated Merrifield resin '
                     'is the proposed attachment class; exact precursor access, selectivity, and '
                     'cycling stability require separate experimental review.'},
 {'id': 'hyp_ptz_37difluoro',
  'name': 'N-(4-methylbenzyl)-3,7-difluorophenothiazine',
  'family': 'phenothiazine (p-type)',
  'frag': '[*:1]N1c2ccc(F)cc2Sc2cc(F)ccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'design_axis': 'phenothiazine_37_substitution',
  'target_gap': 'phenothiazine_ring_series',
  'review_priority': 'catholyte 2e (PTZ high-voltage probe)',
  'hypothesis': 'Electron-withdrawing 3,7-difluoro substituents on phenothiazine (~153 mAh/g) '
                'probe the high-potential edge (> +0.8 V vs Fc) and stress-test dication stability '
                'under ring withdrawal.',
  'provenance': {'type': 'targeted catholyte 2e expansion (2026-11-26)',
                 'source': 'https://pubs.rsc.org/en/content/articlelanding/2017/ta/c7ta05883g',
                 'evidence_scope': '3,7-Dimethoxyphenothiazine stabilizes a 2e dication in MeCN; '
                                   '3,7-dimethyl and 3,7-difluoro grafts test ring-electronic '
                                   'tuning and 2nd-wave stability.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; properties pending'},
  'chemistry_notes': 'Electron-withdrawing 3,7-difluoro substituents on phenothiazine (~153 mAh/g) '
                     'probe the high-potential edge (> +0.8 V vs Fc) and stress-test dication '
                     'stability under ring withdrawal. Direct N-H alkylation onto chloromethylated '
                     'Merrifield resin is the proposed attachment class; exact precursor access, '
                     'selectivity, and cycling stability require separate experimental review.'},
 {'id': 'hyp_dmpz_27difluoro_ethyl',
  'name': "N-(4-methylbenzyl)-N'-ethyl-2,7-difluoro-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2cc(F)ccc2N(CC)c2ccc(F)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'comparison_baseline': 'exp_dmpz_mb_ethyl',
  'design_axis': 'dmpz_ring_ewg',
  'target_gap': 'dmpz_ring_ewg_and_additivity',
  'review_priority': 'catholyte 2e (DMPZ ring-EWG probe)',
  'hypothesis': "Tests ring electron-withdrawing 2,7-difluoro substitution on the N'-ethyl DMPZ "
                'baseline (+0.43 V) to determine whether ring EWGs raise E° above +0.6 V while '
                "retaining higher capacity (~148 mAh/g) than N'-trifluoroethyl.",
  'provenance': {'type': 'targeted catholyte 2e expansion (2026-11-26)',
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'evidence_scope': "BMEPZ (N,N'-bis(2-methoxyethyl)-5,10-dihydrophenazine) "
                                   'establishes 2e dihydrophenazine catholyte behavior in MeCN; '
                                   'ring-fluorinated and double-substituted grafts are matched '
                                   'computational hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; properties pending'},
  'chemistry_notes': "Tests ring electron-withdrawing 2,7-difluoro substitution on the N'-ethyl "
                     'DMPZ baseline (+0.43 V) to determine whether ring EWGs raise E° above +0.6 V '
                     "while retaining higher capacity (~148 mAh/g) than N'-trifluoroethyl. Direct "
                     'N-H alkylation onto chloromethylated Merrifield resin is the proposed '
                     'attachment class; exact precursor access, selectivity, and cycling stability '
                     'require separate experimental review.'}]

# Targeted expansion registered 2026-11-26 from broad_tier1_2026-11-26
GROUPS += [{'id': 'enum_dmpz_27me_me',
  'name': "N-(4-methylbenzyl)-N'-methyl-2,7-dimethyl-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2cc(C)ccc2N(C)c2ccc(C)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dmpz_2d_additivity',
  'comparison_baseline': 'exp_dmpz_mb_ethyl',
  'hypothesis': "2D DMPZ grid probing N'-methyl combined with 2,7-dimethyl- ring.",
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'evidence_scope': "BMEPZ (N,N'-bis(2-methoxyethyl)-5,10-dihydrophenazine) "
                                   'establishes 2e dihydrophenazine catholyte behavior in MeCN; '
                                   'ring-fluorinated and double-substituted grafts are matched '
                                   'computational hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': "2D DMPZ grid probing N'-methyl combined with 2,7-dimethyl- ring. Proposed "
                     'Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dmpz_27ome_me',
  'name': "N-(4-methylbenzyl)-N'-methyl-2,7-dimethoxy-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2cc(OC)ccc2N(C)c2ccc(OC)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dmpz_2d_additivity',
  'comparison_baseline': 'exp_dmpz_mb_ethyl',
  'hypothesis': "2D DMPZ grid probing N'-methyl combined with 2,7-dimethoxy- ring.",
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'evidence_scope': "BMEPZ (N,N'-bis(2-methoxyethyl)-5,10-dihydrophenazine) "
                                   'establishes 2e dihydrophenazine catholyte behavior in MeCN; '
                                   'ring-fluorinated and double-substituted grafts are matched '
                                   'computational hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': "2D DMPZ grid probing N'-methyl combined with 2,7-dimethoxy- ring. Proposed "
                     'Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dmpz_27f_me',
  'name': "N-(4-methylbenzyl)-N'-methyl-2,7-difluoro-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2cc(F)ccc2N(C)c2ccc(F)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dmpz_2d_additivity',
  'comparison_baseline': 'exp_dmpz_mb_ethyl',
  'hypothesis': "2D DMPZ grid probing N'-methyl combined with 2,7-difluoro- ring.",
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'evidence_scope': "BMEPZ (N,N'-bis(2-methoxyethyl)-5,10-dihydrophenazine) "
                                   'establishes 2e dihydrophenazine catholyte behavior in MeCN; '
                                   'ring-fluorinated and double-substituted grafts are matched '
                                   'computational hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': "2D DMPZ grid probing N'-methyl combined with 2,7-difluoro- ring. Proposed "
                     'Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dmpz_27cl_me',
  'name': "N-(4-methylbenzyl)-N'-methyl-2,7-dichloro-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2cc(Cl)ccc2N(C)c2ccc(Cl)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dmpz_2d_additivity',
  'comparison_baseline': 'exp_dmpz_mb_ethyl',
  'hypothesis': "2D DMPZ grid probing N'-methyl combined with 2,7-dichloro- ring.",
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'evidence_scope': "BMEPZ (N,N'-bis(2-methoxyethyl)-5,10-dihydrophenazine) "
                                   'establishes 2e dihydrophenazine catholyte behavior in MeCN; '
                                   'ring-fluorinated and double-substituted grafts are matched '
                                   'computational hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': "2D DMPZ grid probing N'-methyl combined with 2,7-dichloro- ring. Proposed "
                     'Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dmpz_27cn_me',
  'name': "N-(4-methylbenzyl)-N'-methyl-2,7-dicyano-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2cc(C#N)ccc2N(C)c2ccc(C#N)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dmpz_2d_additivity',
  'comparison_baseline': 'exp_dmpz_mb_ethyl',
  'hypothesis': "2D DMPZ grid probing N'-methyl combined with 2,7-dicyano- ring.",
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'evidence_scope': "BMEPZ (N,N'-bis(2-methoxyethyl)-5,10-dihydrophenazine) "
                                   'establishes 2e dihydrophenazine catholyte behavior in MeCN; '
                                   'ring-fluorinated and double-substituted grafts are matched '
                                   'computational hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': "2D DMPZ grid probing N'-methyl combined with 2,7-dicyano- ring. Proposed "
                     'Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dmpz_27cl_et',
  'name': "N-(4-methylbenzyl)-N'-ethyl-2,7-dichloro-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2cc(Cl)ccc2N(CC)c2ccc(Cl)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dmpz_2d_additivity',
  'comparison_baseline': 'exp_dmpz_mb_ethyl',
  'hypothesis': "2D DMPZ grid probing N'-ethyl combined with 2,7-dichloro- ring.",
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'evidence_scope': "BMEPZ (N,N'-bis(2-methoxyethyl)-5,10-dihydrophenazine) "
                                   'establishes 2e dihydrophenazine catholyte behavior in MeCN; '
                                   'ring-fluorinated and double-substituted grafts are matched '
                                   'computational hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': "2D DMPZ grid probing N'-ethyl combined with 2,7-dichloro- ring. Proposed "
                     'Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dmpz_27cn_et',
  'name': "N-(4-methylbenzyl)-N'-ethyl-2,7-dicyano-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2cc(C#N)ccc2N(CC)c2ccc(C#N)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dmpz_2d_additivity',
  'comparison_baseline': 'exp_dmpz_mb_ethyl',
  'hypothesis': "2D DMPZ grid probing N'-ethyl combined with 2,7-dicyano- ring.",
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'evidence_scope': "BMEPZ (N,N'-bis(2-methoxyethyl)-5,10-dihydrophenazine) "
                                   'establishes 2e dihydrophenazine catholyte behavior in MeCN; '
                                   'ring-fluorinated and double-substituted grafts are matched '
                                   'computational hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': "2D DMPZ grid probing N'-ethyl combined with 2,7-dicyano- ring. Proposed "
                     'Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dmpz_h_pr',
  'name': "N-(4-methylbenzyl)-N'-propyl-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2ccccc2N(CCC)c2ccccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dmpz_2d_additivity',
  'comparison_baseline': 'exp_dmpz_mb_ethyl',
  'hypothesis': "2D DMPZ grid probing N'-propyl combined with unsubstituted ring.",
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'evidence_scope': "BMEPZ (N,N'-bis(2-methoxyethyl)-5,10-dihydrophenazine) "
                                   'establishes 2e dihydrophenazine catholyte behavior in MeCN; '
                                   'ring-fluorinated and double-substituted grafts are matched '
                                   'computational hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': "2D DMPZ grid probing N'-propyl combined with unsubstituted ring. Proposed "
                     'Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dmpz_27me_pr',
  'name': "N-(4-methylbenzyl)-N'-propyl-2,7-dimethyl-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2cc(C)ccc2N(CCC)c2ccc(C)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dmpz_2d_additivity',
  'comparison_baseline': 'exp_dmpz_mb_ethyl',
  'hypothesis': "2D DMPZ grid probing N'-propyl combined with 2,7-dimethyl- ring.",
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'evidence_scope': "BMEPZ (N,N'-bis(2-methoxyethyl)-5,10-dihydrophenazine) "
                                   'establishes 2e dihydrophenazine catholyte behavior in MeCN; '
                                   'ring-fluorinated and double-substituted grafts are matched '
                                   'computational hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': "2D DMPZ grid probing N'-propyl combined with 2,7-dimethyl- ring. Proposed "
                     'Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dmpz_27ome_pr',
  'name': "N-(4-methylbenzyl)-N'-propyl-2,7-dimethoxy-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2cc(OC)ccc2N(CCC)c2ccc(OC)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dmpz_2d_additivity',
  'comparison_baseline': 'exp_dmpz_mb_ethyl',
  'hypothesis': "2D DMPZ grid probing N'-propyl combined with 2,7-dimethoxy- ring.",
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'evidence_scope': "BMEPZ (N,N'-bis(2-methoxyethyl)-5,10-dihydrophenazine) "
                                   'establishes 2e dihydrophenazine catholyte behavior in MeCN; '
                                   'ring-fluorinated and double-substituted grafts are matched '
                                   'computational hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': "2D DMPZ grid probing N'-propyl combined with 2,7-dimethoxy- ring. Proposed "
                     'Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dmpz_27f_pr',
  'name': "N-(4-methylbenzyl)-N'-propyl-2,7-difluoro-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2cc(F)ccc2N(CCC)c2ccc(F)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dmpz_2d_additivity',
  'comparison_baseline': 'exp_dmpz_mb_ethyl',
  'hypothesis': "2D DMPZ grid probing N'-propyl combined with 2,7-difluoro- ring.",
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'evidence_scope': "BMEPZ (N,N'-bis(2-methoxyethyl)-5,10-dihydrophenazine) "
                                   'establishes 2e dihydrophenazine catholyte behavior in MeCN; '
                                   'ring-fluorinated and double-substituted grafts are matched '
                                   'computational hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': "2D DMPZ grid probing N'-propyl combined with 2,7-difluoro- ring. Proposed "
                     'Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dmpz_27cl_pr',
  'name': "N-(4-methylbenzyl)-N'-propyl-2,7-dichloro-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2cc(Cl)ccc2N(CCC)c2ccc(Cl)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dmpz_2d_additivity',
  'comparison_baseline': 'exp_dmpz_mb_ethyl',
  'hypothesis': "2D DMPZ grid probing N'-propyl combined with 2,7-dichloro- ring.",
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'evidence_scope': "BMEPZ (N,N'-bis(2-methoxyethyl)-5,10-dihydrophenazine) "
                                   'establishes 2e dihydrophenazine catholyte behavior in MeCN; '
                                   'ring-fluorinated and double-substituted grafts are matched '
                                   'computational hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': "2D DMPZ grid probing N'-propyl combined with 2,7-dichloro- ring. Proposed "
                     'Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dmpz_27cn_pr',
  'name': "N-(4-methylbenzyl)-N'-propyl-2,7-dicyano-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2cc(C#N)ccc2N(CCC)c2ccc(C#N)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dmpz_2d_additivity',
  'comparison_baseline': 'exp_dmpz_mb_ethyl',
  'hypothesis': "2D DMPZ grid probing N'-propyl combined with 2,7-dicyano- ring.",
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'evidence_scope': "BMEPZ (N,N'-bis(2-methoxyethyl)-5,10-dihydrophenazine) "
                                   'establishes 2e dihydrophenazine catholyte behavior in MeCN; '
                                   'ring-fluorinated and double-substituted grafts are matched '
                                   'computational hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': "2D DMPZ grid probing N'-propyl combined with 2,7-dicyano- ring. Proposed "
                     'Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dmpz_h_ipr',
  'name': "N-(4-methylbenzyl)-N'-isopropyl-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2ccccc2N(C(C)C)c2ccccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dmpz_2d_additivity',
  'comparison_baseline': 'exp_dmpz_mb_ethyl',
  'hypothesis': "2D DMPZ grid probing N'-isopropyl combined with unsubstituted ring.",
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'evidence_scope': "BMEPZ (N,N'-bis(2-methoxyethyl)-5,10-dihydrophenazine) "
                                   'establishes 2e dihydrophenazine catholyte behavior in MeCN; '
                                   'ring-fluorinated and double-substituted grafts are matched '
                                   'computational hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': "2D DMPZ grid probing N'-isopropyl combined with unsubstituted ring. Proposed "
                     'Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dmpz_27me_ipr',
  'name': "N-(4-methylbenzyl)-N'-isopropyl-2,7-dimethyl-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2cc(C)ccc2N(C(C)C)c2ccc(C)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dmpz_2d_additivity',
  'comparison_baseline': 'exp_dmpz_mb_ethyl',
  'hypothesis': "2D DMPZ grid probing N'-isopropyl combined with 2,7-dimethyl- ring.",
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'evidence_scope': "BMEPZ (N,N'-bis(2-methoxyethyl)-5,10-dihydrophenazine) "
                                   'establishes 2e dihydrophenazine catholyte behavior in MeCN; '
                                   'ring-fluorinated and double-substituted grafts are matched '
                                   'computational hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': "2D DMPZ grid probing N'-isopropyl combined with 2,7-dimethyl- ring. Proposed "
                     'Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dmpz_27ome_ipr',
  'name': "N-(4-methylbenzyl)-N'-isopropyl-2,7-dimethoxy-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2cc(OC)ccc2N(C(C)C)c2ccc(OC)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dmpz_2d_additivity',
  'comparison_baseline': 'exp_dmpz_mb_ethyl',
  'hypothesis': "2D DMPZ grid probing N'-isopropyl combined with 2,7-dimethoxy- ring.",
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'evidence_scope': "BMEPZ (N,N'-bis(2-methoxyethyl)-5,10-dihydrophenazine) "
                                   'establishes 2e dihydrophenazine catholyte behavior in MeCN; '
                                   'ring-fluorinated and double-substituted grafts are matched '
                                   'computational hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': "2D DMPZ grid probing N'-isopropyl combined with 2,7-dimethoxy- ring. "
                     'Proposed Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dmpz_27f_ipr',
  'name': "N-(4-methylbenzyl)-N'-isopropyl-2,7-difluoro-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2cc(F)ccc2N(C(C)C)c2ccc(F)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dmpz_2d_additivity',
  'comparison_baseline': 'exp_dmpz_mb_ethyl',
  'hypothesis': "2D DMPZ grid probing N'-isopropyl combined with 2,7-difluoro- ring.",
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'evidence_scope': "BMEPZ (N,N'-bis(2-methoxyethyl)-5,10-dihydrophenazine) "
                                   'establishes 2e dihydrophenazine catholyte behavior in MeCN; '
                                   'ring-fluorinated and double-substituted grafts are matched '
                                   'computational hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': "2D DMPZ grid probing N'-isopropyl combined with 2,7-difluoro- ring. Proposed "
                     'Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dmpz_27cl_ipr',
  'name': "N-(4-methylbenzyl)-N'-isopropyl-2,7-dichloro-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2cc(Cl)ccc2N(C(C)C)c2ccc(Cl)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dmpz_2d_additivity',
  'comparison_baseline': 'exp_dmpz_mb_ethyl',
  'hypothesis': "2D DMPZ grid probing N'-isopropyl combined with 2,7-dichloro- ring.",
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'evidence_scope': "BMEPZ (N,N'-bis(2-methoxyethyl)-5,10-dihydrophenazine) "
                                   'establishes 2e dihydrophenazine catholyte behavior in MeCN; '
                                   'ring-fluorinated and double-substituted grafts are matched '
                                   'computational hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': "2D DMPZ grid probing N'-isopropyl combined with 2,7-dichloro- ring. Proposed "
                     'Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dmpz_27cn_ipr',
  'name': "N-(4-methylbenzyl)-N'-isopropyl-2,7-dicyano-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2cc(C#N)ccc2N(C(C)C)c2ccc(C#N)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dmpz_2d_additivity',
  'comparison_baseline': 'exp_dmpz_mb_ethyl',
  'hypothesis': "2D DMPZ grid probing N'-isopropyl combined with 2,7-dicyano- ring.",
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'evidence_scope': "BMEPZ (N,N'-bis(2-methoxyethyl)-5,10-dihydrophenazine) "
                                   'establishes 2e dihydrophenazine catholyte behavior in MeCN; '
                                   'ring-fluorinated and double-substituted grafts are matched '
                                   'computational hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': "2D DMPZ grid probing N'-isopropyl combined with 2,7-dicyano- ring. Proposed "
                     'Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dmpz_27me_meoet',
  'name': "N-(4-methylbenzyl)-N'-2-methoxyethyl-2,7-dimethyl-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2cc(C)ccc2N(CCOC)c2ccc(C)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dmpz_2d_additivity',
  'comparison_baseline': 'exp_dmpz_mb_ethyl',
  'hypothesis': "2D DMPZ grid probing N'-2-methoxyethyl combined with 2,7-dimethyl- ring.",
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'evidence_scope': "BMEPZ (N,N'-bis(2-methoxyethyl)-5,10-dihydrophenazine) "
                                   'establishes 2e dihydrophenazine catholyte behavior in MeCN; '
                                   'ring-fluorinated and double-substituted grafts are matched '
                                   'computational hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': "2D DMPZ grid probing N'-2-methoxyethyl combined with 2,7-dimethyl- ring. "
                     'Proposed Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dmpz_27f_meoet',
  'name': "N-(4-methylbenzyl)-N'-2-methoxyethyl-2,7-difluoro-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2cc(F)ccc2N(CCOC)c2ccc(F)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dmpz_2d_additivity',
  'comparison_baseline': 'exp_dmpz_mb_ethyl',
  'hypothesis': "2D DMPZ grid probing N'-2-methoxyethyl combined with 2,7-difluoro- ring.",
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'evidence_scope': "BMEPZ (N,N'-bis(2-methoxyethyl)-5,10-dihydrophenazine) "
                                   'establishes 2e dihydrophenazine catholyte behavior in MeCN; '
                                   'ring-fluorinated and double-substituted grafts are matched '
                                   'computational hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': "2D DMPZ grid probing N'-2-methoxyethyl combined with 2,7-difluoro- ring. "
                     'Proposed Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dmpz_27cn_meoet',
  'name': "N-(4-methylbenzyl)-N'-2-methoxyethyl-2,7-dicyano-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2cc(C#N)ccc2N(CCOC)c2ccc(C#N)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dmpz_2d_additivity',
  'comparison_baseline': 'exp_dmpz_mb_ethyl',
  'hypothesis': "2D DMPZ grid probing N'-2-methoxyethyl combined with 2,7-dicyano- ring.",
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'evidence_scope': "BMEPZ (N,N'-bis(2-methoxyethyl)-5,10-dihydrophenazine) "
                                   'establishes 2e dihydrophenazine catholyte behavior in MeCN; '
                                   'ring-fluorinated and double-substituted grafts are matched '
                                   'computational hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': "2D DMPZ grid probing N'-2-methoxyethyl combined with 2,7-dicyano- ring. "
                     'Proposed Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dmpz_h_fet',
  'name': "N-(4-methylbenzyl)-N'-2-fluoroethyl-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2ccccc2N(CCF)c2ccccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dmpz_2d_additivity',
  'comparison_baseline': 'exp_dmpz_mb_ethyl',
  'hypothesis': "2D DMPZ grid probing N'-2-fluoroethyl combined with unsubstituted ring.",
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'evidence_scope': "BMEPZ (N,N'-bis(2-methoxyethyl)-5,10-dihydrophenazine) "
                                   'establishes 2e dihydrophenazine catholyte behavior in MeCN; '
                                   'ring-fluorinated and double-substituted grafts are matched '
                                   'computational hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': "2D DMPZ grid probing N'-2-fluoroethyl combined with unsubstituted ring. "
                     'Proposed Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dmpz_27me_fet',
  'name': "N-(4-methylbenzyl)-N'-2-fluoroethyl-2,7-dimethyl-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2cc(C)ccc2N(CCF)c2ccc(C)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dmpz_2d_additivity',
  'comparison_baseline': 'exp_dmpz_mb_ethyl',
  'hypothesis': "2D DMPZ grid probing N'-2-fluoroethyl combined with 2,7-dimethyl- ring.",
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'evidence_scope': "BMEPZ (N,N'-bis(2-methoxyethyl)-5,10-dihydrophenazine) "
                                   'establishes 2e dihydrophenazine catholyte behavior in MeCN; '
                                   'ring-fluorinated and double-substituted grafts are matched '
                                   'computational hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': "2D DMPZ grid probing N'-2-fluoroethyl combined with 2,7-dimethyl- ring. "
                     'Proposed Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dmpz_27ome_fet',
  'name': "N-(4-methylbenzyl)-N'-2-fluoroethyl-2,7-dimethoxy-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2cc(OC)ccc2N(CCF)c2ccc(OC)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dmpz_2d_additivity',
  'comparison_baseline': 'exp_dmpz_mb_ethyl',
  'hypothesis': "2D DMPZ grid probing N'-2-fluoroethyl combined with 2,7-dimethoxy- ring.",
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'evidence_scope': "BMEPZ (N,N'-bis(2-methoxyethyl)-5,10-dihydrophenazine) "
                                   'establishes 2e dihydrophenazine catholyte behavior in MeCN; '
                                   'ring-fluorinated and double-substituted grafts are matched '
                                   'computational hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': "2D DMPZ grid probing N'-2-fluoroethyl combined with 2,7-dimethoxy- ring. "
                     'Proposed Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dmpz_27f_fet',
  'name': "N-(4-methylbenzyl)-N'-2-fluoroethyl-2,7-difluoro-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2cc(F)ccc2N(CCF)c2ccc(F)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dmpz_2d_additivity',
  'comparison_baseline': 'exp_dmpz_mb_ethyl',
  'hypothesis': "2D DMPZ grid probing N'-2-fluoroethyl combined with 2,7-difluoro- ring.",
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'evidence_scope': "BMEPZ (N,N'-bis(2-methoxyethyl)-5,10-dihydrophenazine) "
                                   'establishes 2e dihydrophenazine catholyte behavior in MeCN; '
                                   'ring-fluorinated and double-substituted grafts are matched '
                                   'computational hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': "2D DMPZ grid probing N'-2-fluoroethyl combined with 2,7-difluoro- ring. "
                     'Proposed Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dmpz_27cn_fet',
  'name': "N-(4-methylbenzyl)-N'-2-fluoroethyl-2,7-dicyano-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2cc(C#N)ccc2N(CCF)c2ccc(C#N)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dmpz_2d_additivity',
  'comparison_baseline': 'exp_dmpz_mb_ethyl',
  'hypothesis': "2D DMPZ grid probing N'-2-fluoroethyl combined with 2,7-dicyano- ring.",
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'evidence_scope': "BMEPZ (N,N'-bis(2-methoxyethyl)-5,10-dihydrophenazine) "
                                   'establishes 2e dihydrophenazine catholyte behavior in MeCN; '
                                   'ring-fluorinated and double-substituted grafts are matched '
                                   'computational hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': "2D DMPZ grid probing N'-2-fluoroethyl combined with 2,7-dicyano- ring. "
                     'Proposed Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dmpz_27me_tfet',
  'name': "N-(4-methylbenzyl)-N'-2,2,2-trifluoroethyl-2,7-dimethyl-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2cc(C)ccc2N(CC(F)(F)F)c2ccc(C)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dmpz_2d_additivity',
  'comparison_baseline': 'exp_dmpz_mb_ethyl',
  'hypothesis': "2D DMPZ grid probing N'-2,2,2-trifluoroethyl combined with 2,7-dimethyl- ring.",
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'evidence_scope': "BMEPZ (N,N'-bis(2-methoxyethyl)-5,10-dihydrophenazine) "
                                   'establishes 2e dihydrophenazine catholyte behavior in MeCN; '
                                   'ring-fluorinated and double-substituted grafts are matched '
                                   'computational hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': "2D DMPZ grid probing N'-2,2,2-trifluoroethyl combined with 2,7-dimethyl- "
                     'ring. Proposed Merrifield benzyl-chloride graft; exact synthesis route and '
                     'cycling stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dmpz_h_cnet',
  'name': "N-(4-methylbenzyl)-N'-2-cyanoethyl-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2ccccc2N(CCC#N)c2ccccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dmpz_2d_additivity',
  'comparison_baseline': 'exp_dmpz_mb_ethyl',
  'hypothesis': "2D DMPZ grid probing N'-2-cyanoethyl combined with unsubstituted ring.",
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'evidence_scope': "BMEPZ (N,N'-bis(2-methoxyethyl)-5,10-dihydrophenazine) "
                                   'establishes 2e dihydrophenazine catholyte behavior in MeCN; '
                                   'ring-fluorinated and double-substituted grafts are matched '
                                   'computational hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': "2D DMPZ grid probing N'-2-cyanoethyl combined with unsubstituted ring. "
                     'Proposed Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dmpz_27me_cnet',
  'name': "N-(4-methylbenzyl)-N'-2-cyanoethyl-2,7-dimethyl-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2cc(C)ccc2N(CCC#N)c2ccc(C)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dmpz_2d_additivity',
  'comparison_baseline': 'exp_dmpz_mb_ethyl',
  'hypothesis': "2D DMPZ grid probing N'-2-cyanoethyl combined with 2,7-dimethyl- ring.",
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'evidence_scope': "BMEPZ (N,N'-bis(2-methoxyethyl)-5,10-dihydrophenazine) "
                                   'establishes 2e dihydrophenazine catholyte behavior in MeCN; '
                                   'ring-fluorinated and double-substituted grafts are matched '
                                   'computational hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': "2D DMPZ grid probing N'-2-cyanoethyl combined with 2,7-dimethyl- ring. "
                     'Proposed Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dmpz_27ome_cnet',
  'name': "N-(4-methylbenzyl)-N'-2-cyanoethyl-2,7-dimethoxy-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2cc(OC)ccc2N(CCC#N)c2ccc(OC)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dmpz_2d_additivity',
  'comparison_baseline': 'exp_dmpz_mb_ethyl',
  'hypothesis': "2D DMPZ grid probing N'-2-cyanoethyl combined with 2,7-dimethoxy- ring.",
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'evidence_scope': "BMEPZ (N,N'-bis(2-methoxyethyl)-5,10-dihydrophenazine) "
                                   'establishes 2e dihydrophenazine catholyte behavior in MeCN; '
                                   'ring-fluorinated and double-substituted grafts are matched '
                                   'computational hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': "2D DMPZ grid probing N'-2-cyanoethyl combined with 2,7-dimethoxy- ring. "
                     'Proposed Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dmpz_27f_cnet',
  'name': "N-(4-methylbenzyl)-N'-2-cyanoethyl-2,7-difluoro-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2cc(F)ccc2N(CCC#N)c2ccc(F)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dmpz_2d_additivity',
  'comparison_baseline': 'exp_dmpz_mb_ethyl',
  'hypothesis': "2D DMPZ grid probing N'-2-cyanoethyl combined with 2,7-difluoro- ring.",
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'evidence_scope': "BMEPZ (N,N'-bis(2-methoxyethyl)-5,10-dihydrophenazine) "
                                   'establishes 2e dihydrophenazine catholyte behavior in MeCN; '
                                   'ring-fluorinated and double-substituted grafts are matched '
                                   'computational hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': "2D DMPZ grid probing N'-2-cyanoethyl combined with 2,7-difluoro- ring. "
                     'Proposed Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dmpz_27cn_cnet',
  'name': "N-(4-methylbenzyl)-N'-2-cyanoethyl-2,7-dicyano-5,10-dihydrophenazine",
  'family': 'phenazine (p-type)',
  'frag': '[*:1]N1c2cc(C#N)ccc2N(CCC#N)c2ccc(C#N)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dmpz_2d_additivity',
  'comparison_baseline': 'exp_dmpz_mb_ethyl',
  'hypothesis': "2D DMPZ grid probing N'-2-cyanoethyl combined with 2,7-dicyano- ring.",
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://www.sciencedirect.com/science/article/pii/S2451929419303158',
                 'evidence_scope': "BMEPZ (N,N'-bis(2-methoxyethyl)-5,10-dihydrophenazine) "
                                   'establishes 2e dihydrophenazine catholyte behavior in MeCN; '
                                   'ring-fluorinated and double-substituted grafts are matched '
                                   'computational hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': "2D DMPZ grid probing N'-2-cyanoethyl combined with 2,7-dicyano- ring. "
                     'Proposed Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_ptz_28me',
  'name': 'N-(4-methylbenzyl)-2,8-dimethylphenothiazine',
  'family': 'phenothiazine (p-type)',
  'frag': '[*:1]N1c2cc(C)ccc2Sc2ccc(C)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'ptz_28_positional',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': '2,8-positional isomer of methyl phenothiazine.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://pubs.rsc.org/en/content/articlelanding/2017/ta/c7ta05883g',
                 'evidence_scope': '3,7-Dimethoxyphenothiazine stabilizes a 2e dication in MeCN; '
                                   '3,7-dimethyl and 3,7-difluoro grafts test ring-electronic '
                                   'tuning and 2nd-wave stability.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': '2,8-positional isomer of methyl phenothiazine. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_ptz_3me',
  'name': 'N-(4-methylbenzyl)-3-methylphenothiazine',
  'family': 'phenothiazine (p-type)',
  'frag': '[*:1]N1c2ccc(C)cc2Sc2ccccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'ptz_mono_capacity',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': 'Mono-3-methyl phenothiazine for higher capacity.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://pubs.rsc.org/en/content/articlelanding/2017/ta/c7ta05883g',
                 'evidence_scope': '3,7-Dimethoxyphenothiazine stabilizes a 2e dication in MeCN; '
                                   '3,7-dimethyl and 3,7-difluoro grafts test ring-electronic '
                                   'tuning and 2nd-wave stability.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Mono-3-methyl phenothiazine for higher capacity. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_ptz_37et',
  'name': 'N-(4-methylbenzyl)-3,7-diethylphenothiazine',
  'family': 'phenothiazine (p-type)',
  'frag': '[*:1]N1c2ccc(CC)cc2Sc2cc(CC)ccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'ptz_37_series',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': '3,7-diethyl phenothiazine 2e catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://pubs.rsc.org/en/content/articlelanding/2017/ta/c7ta05883g',
                 'evidence_scope': '3,7-Dimethoxyphenothiazine stabilizes a 2e dication in MeCN; '
                                   '3,7-dimethyl and 3,7-difluoro grafts test ring-electronic '
                                   'tuning and 2nd-wave stability.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': '3,7-diethyl phenothiazine 2e catholyte probe. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_ptz_28ome',
  'name': 'N-(4-methylbenzyl)-2,8-dimethoxyphenothiazine',
  'family': 'phenothiazine (p-type)',
  'frag': '[*:1]N1c2cc(OC)ccc2Sc2ccc(OC)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'ptz_28_positional',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': '2,8-positional isomer of methoxy phenothiazine.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://pubs.rsc.org/en/content/articlelanding/2017/ta/c7ta05883g',
                 'evidence_scope': '3,7-Dimethoxyphenothiazine stabilizes a 2e dication in MeCN; '
                                   '3,7-dimethyl and 3,7-difluoro grafts test ring-electronic '
                                   'tuning and 2nd-wave stability.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': '2,8-positional isomer of methoxy phenothiazine. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_ptz_3ome',
  'name': 'N-(4-methylbenzyl)-3-methoxyphenothiazine',
  'family': 'phenothiazine (p-type)',
  'frag': '[*:1]N1c2ccc(OC)cc2Sc2ccccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'ptz_mono_capacity',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': 'Mono-3-methoxy phenothiazine for higher capacity.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://pubs.rsc.org/en/content/articlelanding/2017/ta/c7ta05883g',
                 'evidence_scope': '3,7-Dimethoxyphenothiazine stabilizes a 2e dication in MeCN; '
                                   '3,7-dimethyl and 3,7-difluoro grafts test ring-electronic '
                                   'tuning and 2nd-wave stability.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Mono-3-methoxy phenothiazine for higher capacity. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_ptz_37oet',
  'name': 'N-(4-methylbenzyl)-3,7-diethoxyphenothiazine',
  'family': 'phenothiazine (p-type)',
  'frag': '[*:1]N1c2ccc(OCC)cc2Sc2cc(OCC)ccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'ptz_37_series',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': '3,7-diethoxy phenothiazine 2e catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://pubs.rsc.org/en/content/articlelanding/2017/ta/c7ta05883g',
                 'evidence_scope': '3,7-Dimethoxyphenothiazine stabilizes a 2e dication in MeCN; '
                                   '3,7-dimethyl and 3,7-difluoro grafts test ring-electronic '
                                   'tuning and 2nd-wave stability.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': '3,7-diethoxy phenothiazine 2e catholyte probe. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_ptz_28f',
  'name': 'N-(4-methylbenzyl)-2,8-difluorophenothiazine',
  'family': 'phenothiazine (p-type)',
  'frag': '[*:1]N1c2cc(F)ccc2Sc2ccc(F)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'ptz_28_positional',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': '2,8-positional isomer of fluoro phenothiazine.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://pubs.rsc.org/en/content/articlelanding/2017/ta/c7ta05883g',
                 'evidence_scope': '3,7-Dimethoxyphenothiazine stabilizes a 2e dication in MeCN; '
                                   '3,7-dimethyl and 3,7-difluoro grafts test ring-electronic '
                                   'tuning and 2nd-wave stability.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': '2,8-positional isomer of fluoro phenothiazine. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_ptz_3f',
  'name': 'N-(4-methylbenzyl)-3-fluorophenothiazine',
  'family': 'phenothiazine (p-type)',
  'frag': '[*:1]N1c2ccc(F)cc2Sc2ccccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'ptz_mono_capacity',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': 'Mono-3-fluoro phenothiazine for higher capacity.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://pubs.rsc.org/en/content/articlelanding/2017/ta/c7ta05883g',
                 'evidence_scope': '3,7-Dimethoxyphenothiazine stabilizes a 2e dication in MeCN; '
                                   '3,7-dimethyl and 3,7-difluoro grafts test ring-electronic '
                                   'tuning and 2nd-wave stability.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Mono-3-fluoro phenothiazine for higher capacity. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_ptz_37cl',
  'name': 'N-(4-methylbenzyl)-3,7-dichlorophenothiazine',
  'family': 'phenothiazine (p-type)',
  'frag': '[*:1]N1c2ccc(Cl)cc2Sc2cc(Cl)ccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'ptz_37_series',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': '3,7-dichloro phenothiazine 2e catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://pubs.rsc.org/en/content/articlelanding/2017/ta/c7ta05883g',
                 'evidence_scope': '3,7-Dimethoxyphenothiazine stabilizes a 2e dication in MeCN; '
                                   '3,7-dimethyl and 3,7-difluoro grafts test ring-electronic '
                                   'tuning and 2nd-wave stability.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': '3,7-dichloro phenothiazine 2e catholyte probe. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_ptz_37cn',
  'name': 'N-(4-methylbenzyl)-3,7-dicyanophenothiazine',
  'family': 'phenothiazine (p-type)',
  'frag': '[*:1]N1c2ccc(C#N)cc2Sc2cc(C#N)ccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'ptz_37_series',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': '3,7-dicyano phenothiazine 2e catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://pubs.rsc.org/en/content/articlelanding/2017/ta/c7ta05883g',
                 'evidence_scope': '3,7-Dimethoxyphenothiazine stabilizes a 2e dication in MeCN; '
                                   '3,7-dimethyl and 3,7-difluoro grafts test ring-electronic '
                                   'tuning and 2nd-wave stability.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': '3,7-dicyano phenothiazine 2e catholyte probe. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_ptz_28cn',
  'name': 'N-(4-methylbenzyl)-2,8-dicyanophenothiazine',
  'family': 'phenothiazine (p-type)',
  'frag': '[*:1]N1c2cc(C#N)ccc2Sc2ccc(C#N)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'ptz_28_positional',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': '2,8-positional isomer of cyano phenothiazine.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://pubs.rsc.org/en/content/articlelanding/2017/ta/c7ta05883g',
                 'evidence_scope': '3,7-Dimethoxyphenothiazine stabilizes a 2e dication in MeCN; '
                                   '3,7-dimethyl and 3,7-difluoro grafts test ring-electronic '
                                   'tuning and 2nd-wave stability.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': '2,8-positional isomer of cyano phenothiazine. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_ptz_3cn',
  'name': 'N-(4-methylbenzyl)-3-cyanophenothiazine',
  'family': 'phenothiazine (p-type)',
  'frag': '[*:1]N1c2ccc(C#N)cc2Sc2ccccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'ptz_mono_capacity',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': 'Mono-3-cyano phenothiazine for higher capacity.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://pubs.rsc.org/en/content/articlelanding/2017/ta/c7ta05883g',
                 'evidence_scope': '3,7-Dimethoxyphenothiazine stabilizes a 2e dication in MeCN; '
                                   '3,7-dimethyl and 3,7-difluoro grafts test ring-electronic '
                                   'tuning and 2nd-wave stability.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Mono-3-cyano phenothiazine for higher capacity. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_ptz_37nme2',
  'name': 'N-(4-methylbenzyl)-3,7-didimethylaminophenothiazine',
  'family': 'phenothiazine (p-type)',
  'frag': '[*:1]N1c2ccc(N(C)C)cc2Sc2cc(N(C)C)ccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'ptz_37_series',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': '3,7-didimethylamino phenothiazine 2e catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://pubs.rsc.org/en/content/articlelanding/2017/ta/c7ta05883g',
                 'evidence_scope': '3,7-Dimethoxyphenothiazine stabilizes a 2e dication in MeCN; '
                                   '3,7-dimethyl and 3,7-difluoro grafts test ring-electronic '
                                   'tuning and 2nd-wave stability.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': '3,7-didimethylamino phenothiazine 2e catholyte probe. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_ptz_3nme2',
  'name': 'N-(4-methylbenzyl)-3-dimethylaminophenothiazine',
  'family': 'phenothiazine (p-type)',
  'frag': '[*:1]N1c2ccc(N(C)C)cc2Sc2ccccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'ptz_mono_capacity',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': 'Mono-3-dimethylamino phenothiazine for higher capacity.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://pubs.rsc.org/en/content/articlelanding/2017/ta/c7ta05883g',
                 'evidence_scope': '3,7-Dimethoxyphenothiazine stabilizes a 2e dication in MeCN; '
                                   '3,7-dimethyl and 3,7-difluoro grafts test ring-electronic '
                                   'tuning and 2nd-wave stability.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Mono-3-dimethylamino phenothiazine for higher capacity. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_ptz_37sme',
  'name': 'N-(4-methylbenzyl)-3,7-dimethylthiophenothiazine',
  'family': 'phenothiazine (p-type)',
  'frag': '[*:1]N1c2ccc(SC)cc2Sc2cc(SC)ccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'ptz_37_series',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': '3,7-dimethylthio phenothiazine 2e catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://pubs.rsc.org/en/content/articlelanding/2017/ta/c7ta05883g',
                 'evidence_scope': '3,7-Dimethoxyphenothiazine stabilizes a 2e dication in MeCN; '
                                   '3,7-dimethyl and 3,7-difluoro grafts test ring-electronic '
                                   'tuning and 2nd-wave stability.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': '3,7-dimethylthio phenothiazine 2e catholyte probe. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_ptz_3ome_7me',
  'name': 'N-(4-methylbenzyl)-3-methoxy-7-methylphenothiazine',
  'family': 'phenothiazine (p-type)',
  'frag': '[*:1]N1c2ccc(OC)cc2Sc2cc(C)ccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'ptz_push_pull',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': 'Asymmetric 3-methoxy-7-methyl phenothiazine balancing dication stability and high '
                'E°.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://pubs.rsc.org/en/content/articlelanding/2017/ta/c7ta05883g',
                 'evidence_scope': '3,7-Dimethoxyphenothiazine stabilizes a 2e dication in MeCN; '
                                   '3,7-dimethyl and 3,7-difluoro grafts test ring-electronic '
                                   'tuning and 2nd-wave stability.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Asymmetric 3-methoxy-7-methyl phenothiazine balancing dication stability and '
                     'high E°. Proposed Merrifield benzyl-chloride graft; exact synthesis route '
                     'and cycling stability require separate evaluation after Tier-1/2/3 '
                     'screening.'},
 {'id': 'enum_ptz_3ome_7f',
  'name': 'N-(4-methylbenzyl)-3-methoxy-7-fluorophenothiazine',
  'family': 'phenothiazine (p-type)',
  'frag': '[*:1]N1c2ccc(OC)cc2Sc2cc(F)ccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'ptz_push_pull',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': 'Asymmetric 3-methoxy-7-fluoro phenothiazine balancing dication stability and high '
                'E°.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://pubs.rsc.org/en/content/articlelanding/2017/ta/c7ta05883g',
                 'evidence_scope': '3,7-Dimethoxyphenothiazine stabilizes a 2e dication in MeCN; '
                                   '3,7-dimethyl and 3,7-difluoro grafts test ring-electronic '
                                   'tuning and 2nd-wave stability.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Asymmetric 3-methoxy-7-fluoro phenothiazine balancing dication stability and '
                     'high E°. Proposed Merrifield benzyl-chloride graft; exact synthesis route '
                     'and cycling stability require separate evaluation after Tier-1/2/3 '
                     'screening.'},
 {'id': 'enum_ptz_3ome_7cl',
  'name': 'N-(4-methylbenzyl)-3-methoxy-7-chlorophenothiazine',
  'family': 'phenothiazine (p-type)',
  'frag': '[*:1]N1c2ccc(OC)cc2Sc2cc(Cl)ccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'ptz_push_pull',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': 'Asymmetric 3-methoxy-7-chloro phenothiazine balancing dication stability and high '
                'E°.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://pubs.rsc.org/en/content/articlelanding/2017/ta/c7ta05883g',
                 'evidence_scope': '3,7-Dimethoxyphenothiazine stabilizes a 2e dication in MeCN; '
                                   '3,7-dimethyl and 3,7-difluoro grafts test ring-electronic '
                                   'tuning and 2nd-wave stability.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Asymmetric 3-methoxy-7-chloro phenothiazine balancing dication stability and '
                     'high E°. Proposed Merrifield benzyl-chloride graft; exact synthesis route '
                     'and cycling stability require separate evaluation after Tier-1/2/3 '
                     'screening.'},
 {'id': 'enum_ptz_3ome_7cn',
  'name': 'N-(4-methylbenzyl)-3-methoxy-7-cyanophenothiazine',
  'family': 'phenothiazine (p-type)',
  'frag': '[*:1]N1c2ccc(OC)cc2Sc2cc(C#N)ccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'ptz_push_pull',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': 'Asymmetric 3-methoxy-7-cyano phenothiazine balancing dication stability and high '
                'E°.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://pubs.rsc.org/en/content/articlelanding/2017/ta/c7ta05883g',
                 'evidence_scope': '3,7-Dimethoxyphenothiazine stabilizes a 2e dication in MeCN; '
                                   '3,7-dimethyl and 3,7-difluoro grafts test ring-electronic '
                                   'tuning and 2nd-wave stability.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Asymmetric 3-methoxy-7-cyano phenothiazine balancing dication stability and '
                     'high E°. Proposed Merrifield benzyl-chloride graft; exact synthesis route '
                     'and cycling stability require separate evaluation after Tier-1/2/3 '
                     'screening.'},
 {'id': 'enum_poz_28me',
  'name': 'N-(4-methylbenzyl)-2,8-dimethylphenoxazine',
  'family': 'phenoxazine (p-type)',
  'frag': '[*:1]N1c2cc(C)ccc2Oc2ccc(C)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'poz_28_positional',
  'comparison_baseline': 'hyp_poz_37dimethoxy',
  'hypothesis': '2,8-positional isomer of methyl phenoxazine.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1021/acs.chemmater.8b04770',
                 'evidence_scope': 'Phenoxazine is the lighter O-for-S isoelectronic analog of '
                                   'phenothiazine with a direct N-H grafting handle; 2e '
                                   'reversibility and potentials of the 4-methylbenzyl grafts '
                                   'remain to be established by DFT and experiment.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': '2,8-positional isomer of methyl phenoxazine. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_poz_3me',
  'name': 'N-(4-methylbenzyl)-3-methylphenoxazine',
  'family': 'phenoxazine (p-type)',
  'frag': '[*:1]N1c2ccc(C)cc2Oc2ccccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'poz_mono_capacity',
  'comparison_baseline': 'hyp_poz_37dimethoxy',
  'hypothesis': 'Mono-3-methyl phenoxazine for higher capacity.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1021/acs.chemmater.8b04770',
                 'evidence_scope': 'Phenoxazine is the lighter O-for-S isoelectronic analog of '
                                   'phenothiazine with a direct N-H grafting handle; 2e '
                                   'reversibility and potentials of the 4-methylbenzyl grafts '
                                   'remain to be established by DFT and experiment.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Mono-3-methyl phenoxazine for higher capacity. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_poz_37et',
  'name': 'N-(4-methylbenzyl)-3,7-diethylphenoxazine',
  'family': 'phenoxazine (p-type)',
  'frag': '[*:1]N1c2ccc(CC)cc2Oc2cc(CC)ccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'poz_37_series',
  'comparison_baseline': 'hyp_poz_37dimethoxy',
  'hypothesis': '3,7-diethyl phenoxazine 2e catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1021/acs.chemmater.8b04770',
                 'evidence_scope': 'Phenoxazine is the lighter O-for-S isoelectronic analog of '
                                   'phenothiazine with a direct N-H grafting handle; 2e '
                                   'reversibility and potentials of the 4-methylbenzyl grafts '
                                   'remain to be established by DFT and experiment.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': '3,7-diethyl phenoxazine 2e catholyte probe. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_poz_28ome',
  'name': 'N-(4-methylbenzyl)-2,8-dimethoxyphenoxazine',
  'family': 'phenoxazine (p-type)',
  'frag': '[*:1]N1c2cc(OC)ccc2Oc2ccc(OC)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'poz_28_positional',
  'comparison_baseline': 'hyp_poz_37dimethoxy',
  'hypothesis': '2,8-positional isomer of methoxy phenoxazine.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1021/acs.chemmater.8b04770',
                 'evidence_scope': 'Phenoxazine is the lighter O-for-S isoelectronic analog of '
                                   'phenothiazine with a direct N-H grafting handle; 2e '
                                   'reversibility and potentials of the 4-methylbenzyl grafts '
                                   'remain to be established by DFT and experiment.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': '2,8-positional isomer of methoxy phenoxazine. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_poz_3ome',
  'name': 'N-(4-methylbenzyl)-3-methoxyphenoxazine',
  'family': 'phenoxazine (p-type)',
  'frag': '[*:1]N1c2ccc(OC)cc2Oc2ccccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'poz_mono_capacity',
  'comparison_baseline': 'hyp_poz_37dimethoxy',
  'hypothesis': 'Mono-3-methoxy phenoxazine for higher capacity.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1021/acs.chemmater.8b04770',
                 'evidence_scope': 'Phenoxazine is the lighter O-for-S isoelectronic analog of '
                                   'phenothiazine with a direct N-H grafting handle; 2e '
                                   'reversibility and potentials of the 4-methylbenzyl grafts '
                                   'remain to be established by DFT and experiment.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Mono-3-methoxy phenoxazine for higher capacity. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_poz_37oet',
  'name': 'N-(4-methylbenzyl)-3,7-diethoxyphenoxazine',
  'family': 'phenoxazine (p-type)',
  'frag': '[*:1]N1c2ccc(OCC)cc2Oc2cc(OCC)ccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'poz_37_series',
  'comparison_baseline': 'hyp_poz_37dimethoxy',
  'hypothesis': '3,7-diethoxy phenoxazine 2e catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1021/acs.chemmater.8b04770',
                 'evidence_scope': 'Phenoxazine is the lighter O-for-S isoelectronic analog of '
                                   'phenothiazine with a direct N-H grafting handle; 2e '
                                   'reversibility and potentials of the 4-methylbenzyl grafts '
                                   'remain to be established by DFT and experiment.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': '3,7-diethoxy phenoxazine 2e catholyte probe. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_poz_37f',
  'name': 'N-(4-methylbenzyl)-3,7-difluorophenoxazine',
  'family': 'phenoxazine (p-type)',
  'frag': '[*:1]N1c2ccc(F)cc2Oc2cc(F)ccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'poz_37_series',
  'comparison_baseline': 'hyp_poz_37dimethoxy',
  'hypothesis': '3,7-difluoro phenoxazine 2e catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1021/acs.chemmater.8b04770',
                 'evidence_scope': 'Phenoxazine is the lighter O-for-S isoelectronic analog of '
                                   'phenothiazine with a direct N-H grafting handle; 2e '
                                   'reversibility and potentials of the 4-methylbenzyl grafts '
                                   'remain to be established by DFT and experiment.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': '3,7-difluoro phenoxazine 2e catholyte probe. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_poz_28f',
  'name': 'N-(4-methylbenzyl)-2,8-difluorophenoxazine',
  'family': 'phenoxazine (p-type)',
  'frag': '[*:1]N1c2cc(F)ccc2Oc2ccc(F)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'poz_28_positional',
  'comparison_baseline': 'hyp_poz_37dimethoxy',
  'hypothesis': '2,8-positional isomer of fluoro phenoxazine.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1021/acs.chemmater.8b04770',
                 'evidence_scope': 'Phenoxazine is the lighter O-for-S isoelectronic analog of '
                                   'phenothiazine with a direct N-H grafting handle; 2e '
                                   'reversibility and potentials of the 4-methylbenzyl grafts '
                                   'remain to be established by DFT and experiment.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': '2,8-positional isomer of fluoro phenoxazine. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_poz_3f',
  'name': 'N-(4-methylbenzyl)-3-fluorophenoxazine',
  'family': 'phenoxazine (p-type)',
  'frag': '[*:1]N1c2ccc(F)cc2Oc2ccccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'poz_mono_capacity',
  'comparison_baseline': 'hyp_poz_37dimethoxy',
  'hypothesis': 'Mono-3-fluoro phenoxazine for higher capacity.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1021/acs.chemmater.8b04770',
                 'evidence_scope': 'Phenoxazine is the lighter O-for-S isoelectronic analog of '
                                   'phenothiazine with a direct N-H grafting handle; 2e '
                                   'reversibility and potentials of the 4-methylbenzyl grafts '
                                   'remain to be established by DFT and experiment.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Mono-3-fluoro phenoxazine for higher capacity. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_poz_37cl',
  'name': 'N-(4-methylbenzyl)-3,7-dichlorophenoxazine',
  'family': 'phenoxazine (p-type)',
  'frag': '[*:1]N1c2ccc(Cl)cc2Oc2cc(Cl)ccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'poz_37_series',
  'comparison_baseline': 'hyp_poz_37dimethoxy',
  'hypothesis': '3,7-dichloro phenoxazine 2e catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1021/acs.chemmater.8b04770',
                 'evidence_scope': 'Phenoxazine is the lighter O-for-S isoelectronic analog of '
                                   'phenothiazine with a direct N-H grafting handle; 2e '
                                   'reversibility and potentials of the 4-methylbenzyl grafts '
                                   'remain to be established by DFT and experiment.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': '3,7-dichloro phenoxazine 2e catholyte probe. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_poz_37cn',
  'name': 'N-(4-methylbenzyl)-3,7-dicyanophenoxazine',
  'family': 'phenoxazine (p-type)',
  'frag': '[*:1]N1c2ccc(C#N)cc2Oc2cc(C#N)ccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'poz_37_series',
  'comparison_baseline': 'hyp_poz_37dimethoxy',
  'hypothesis': '3,7-dicyano phenoxazine 2e catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1021/acs.chemmater.8b04770',
                 'evidence_scope': 'Phenoxazine is the lighter O-for-S isoelectronic analog of '
                                   'phenothiazine with a direct N-H grafting handle; 2e '
                                   'reversibility and potentials of the 4-methylbenzyl grafts '
                                   'remain to be established by DFT and experiment.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': '3,7-dicyano phenoxazine 2e catholyte probe. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_poz_28cn',
  'name': 'N-(4-methylbenzyl)-2,8-dicyanophenoxazine',
  'family': 'phenoxazine (p-type)',
  'frag': '[*:1]N1c2cc(C#N)ccc2Oc2ccc(C#N)cc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'poz_28_positional',
  'comparison_baseline': 'hyp_poz_37dimethoxy',
  'hypothesis': '2,8-positional isomer of cyano phenoxazine.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1021/acs.chemmater.8b04770',
                 'evidence_scope': 'Phenoxazine is the lighter O-for-S isoelectronic analog of '
                                   'phenothiazine with a direct N-H grafting handle; 2e '
                                   'reversibility and potentials of the 4-methylbenzyl grafts '
                                   'remain to be established by DFT and experiment.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': '2,8-positional isomer of cyano phenoxazine. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_poz_3cn',
  'name': 'N-(4-methylbenzyl)-3-cyanophenoxazine',
  'family': 'phenoxazine (p-type)',
  'frag': '[*:1]N1c2ccc(C#N)cc2Oc2ccccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'poz_mono_capacity',
  'comparison_baseline': 'hyp_poz_37dimethoxy',
  'hypothesis': 'Mono-3-cyano phenoxazine for higher capacity.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1021/acs.chemmater.8b04770',
                 'evidence_scope': 'Phenoxazine is the lighter O-for-S isoelectronic analog of '
                                   'phenothiazine with a direct N-H grafting handle; 2e '
                                   'reversibility and potentials of the 4-methylbenzyl grafts '
                                   'remain to be established by DFT and experiment.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Mono-3-cyano phenoxazine for higher capacity. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_poz_37nme2',
  'name': 'N-(4-methylbenzyl)-3,7-didimethylaminophenoxazine',
  'family': 'phenoxazine (p-type)',
  'frag': '[*:1]N1c2ccc(N(C)C)cc2Oc2cc(N(C)C)ccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'poz_37_series',
  'comparison_baseline': 'hyp_poz_37dimethoxy',
  'hypothesis': '3,7-didimethylamino phenoxazine 2e catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1021/acs.chemmater.8b04770',
                 'evidence_scope': 'Phenoxazine is the lighter O-for-S isoelectronic analog of '
                                   'phenothiazine with a direct N-H grafting handle; 2e '
                                   'reversibility and potentials of the 4-methylbenzyl grafts '
                                   'remain to be established by DFT and experiment.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': '3,7-didimethylamino phenoxazine 2e catholyte probe. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_poz_3nme2',
  'name': 'N-(4-methylbenzyl)-3-dimethylaminophenoxazine',
  'family': 'phenoxazine (p-type)',
  'frag': '[*:1]N1c2ccc(N(C)C)cc2Oc2ccccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'poz_mono_capacity',
  'comparison_baseline': 'hyp_poz_37dimethoxy',
  'hypothesis': 'Mono-3-dimethylamino phenoxazine for higher capacity.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1021/acs.chemmater.8b04770',
                 'evidence_scope': 'Phenoxazine is the lighter O-for-S isoelectronic analog of '
                                   'phenothiazine with a direct N-H grafting handle; 2e '
                                   'reversibility and potentials of the 4-methylbenzyl grafts '
                                   'remain to be established by DFT and experiment.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Mono-3-dimethylamino phenoxazine for higher capacity. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_poz_37sme',
  'name': 'N-(4-methylbenzyl)-3,7-dimethylthiophenoxazine',
  'family': 'phenoxazine (p-type)',
  'frag': '[*:1]N1c2ccc(SC)cc2Oc2cc(SC)ccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'poz_37_series',
  'comparison_baseline': 'hyp_poz_37dimethoxy',
  'hypothesis': '3,7-dimethylthio phenoxazine 2e catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1021/acs.chemmater.8b04770',
                 'evidence_scope': 'Phenoxazine is the lighter O-for-S isoelectronic analog of '
                                   'phenothiazine with a direct N-H grafting handle; 2e '
                                   'reversibility and potentials of the 4-methylbenzyl grafts '
                                   'remain to be established by DFT and experiment.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': '3,7-dimethylthio phenoxazine 2e catholyte probe. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_poz_3ome_7me',
  'name': 'N-(4-methylbenzyl)-3-methoxy-7-methylphenoxazine',
  'family': 'phenoxazine (p-type)',
  'frag': '[*:1]N1c2ccc(OC)cc2Oc2cc(C)ccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'poz_push_pull',
  'comparison_baseline': 'hyp_poz_37dimethoxy',
  'hypothesis': 'Asymmetric 3-methoxy-7-methyl phenoxazine balancing dication stability and high '
                'E°.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1021/acs.chemmater.8b04770',
                 'evidence_scope': 'Phenoxazine is the lighter O-for-S isoelectronic analog of '
                                   'phenothiazine with a direct N-H grafting handle; 2e '
                                   'reversibility and potentials of the 4-methylbenzyl grafts '
                                   'remain to be established by DFT and experiment.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Asymmetric 3-methoxy-7-methyl phenoxazine balancing dication stability and '
                     'high E°. Proposed Merrifield benzyl-chloride graft; exact synthesis route '
                     'and cycling stability require separate evaluation after Tier-1/2/3 '
                     'screening.'},
 {'id': 'enum_poz_3ome_7f',
  'name': 'N-(4-methylbenzyl)-3-methoxy-7-fluorophenoxazine',
  'family': 'phenoxazine (p-type)',
  'frag': '[*:1]N1c2ccc(OC)cc2Oc2cc(F)ccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'poz_push_pull',
  'comparison_baseline': 'hyp_poz_37dimethoxy',
  'hypothesis': 'Asymmetric 3-methoxy-7-fluoro phenoxazine balancing dication stability and high '
                'E°.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1021/acs.chemmater.8b04770',
                 'evidence_scope': 'Phenoxazine is the lighter O-for-S isoelectronic analog of '
                                   'phenothiazine with a direct N-H grafting handle; 2e '
                                   'reversibility and potentials of the 4-methylbenzyl grafts '
                                   'remain to be established by DFT and experiment.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Asymmetric 3-methoxy-7-fluoro phenoxazine balancing dication stability and '
                     'high E°. Proposed Merrifield benzyl-chloride graft; exact synthesis route '
                     'and cycling stability require separate evaluation after Tier-1/2/3 '
                     'screening.'},
 {'id': 'enum_poz_3ome_7cl',
  'name': 'N-(4-methylbenzyl)-3-methoxy-7-chlorophenoxazine',
  'family': 'phenoxazine (p-type)',
  'frag': '[*:1]N1c2ccc(OC)cc2Oc2cc(Cl)ccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'poz_push_pull',
  'comparison_baseline': 'hyp_poz_37dimethoxy',
  'hypothesis': 'Asymmetric 3-methoxy-7-chloro phenoxazine balancing dication stability and high '
                'E°.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1021/acs.chemmater.8b04770',
                 'evidence_scope': 'Phenoxazine is the lighter O-for-S isoelectronic analog of '
                                   'phenothiazine with a direct N-H grafting handle; 2e '
                                   'reversibility and potentials of the 4-methylbenzyl grafts '
                                   'remain to be established by DFT and experiment.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Asymmetric 3-methoxy-7-chloro phenoxazine balancing dication stability and '
                     'high E°. Proposed Merrifield benzyl-chloride graft; exact synthesis route '
                     'and cycling stability require separate evaluation after Tier-1/2/3 '
                     'screening.'},
 {'id': 'enum_poz_3ome_7cn',
  'name': 'N-(4-methylbenzyl)-3-methoxy-7-cyanophenoxazine',
  'family': 'phenoxazine (p-type)',
  'frag': '[*:1]N1c2ccc(OC)cc2Oc2cc(C#N)ccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'poz_push_pull',
  'comparison_baseline': 'hyp_poz_37dimethoxy',
  'hypothesis': 'Asymmetric 3-methoxy-7-cyano phenoxazine balancing dication stability and high '
                'E°.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1021/acs.chemmater.8b04770',
                 'evidence_scope': 'Phenoxazine is the lighter O-for-S isoelectronic analog of '
                                   'phenothiazine with a direct N-H grafting handle; 2e '
                                   'reversibility and potentials of the 4-methylbenzyl grafts '
                                   'remain to be established by DFT and experiment.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Asymmetric 3-methoxy-7-cyano phenoxazine balancing dication stability and '
                     'high E°. Proposed Merrifield benzyl-chloride graft; exact synthesis route '
                     'and cycling stability require separate evaluation after Tier-1/2/3 '
                     'screening.'},
 {'id': 'enum_poz_3ome_7cf3',
  'name': 'N-(4-methylbenzyl)-3-methoxy-7-trifluoromethylphenoxazine',
  'family': 'phenoxazine (p-type)',
  'frag': '[*:1]N1c2ccc(OC)cc2Oc2cc(C(F)(F)F)ccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'poz_push_pull',
  'comparison_baseline': 'hyp_poz_37dimethoxy',
  'hypothesis': 'Asymmetric 3-methoxy-7-trifluoromethyl phenoxazine balancing dication stability '
                'and high E°.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1021/acs.chemmater.8b04770',
                 'evidence_scope': 'Phenoxazine is the lighter O-for-S isoelectronic analog of '
                                   'phenothiazine with a direct N-H grafting handle; 2e '
                                   'reversibility and potentials of the 4-methylbenzyl grafts '
                                   'remain to be established by DFT and experiment.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Asymmetric 3-methoxy-7-trifluoromethyl phenoxazine balancing dication '
                     'stability and high E°. Proposed Merrifield benzyl-chloride graft; exact '
                     'synthesis route and cycling stability require separate evaluation after '
                     'Tier-1/2/3 screening.'},
 {'id': 'enum_cbz_h',
  'name': 'N-(4-methylbenzyl)carbazole',
  'family': 'carbazole (p-type)',
  'frag': '[*:1]n1c2ccccc2c2ccccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'carbazole_36_series',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': 'Direct N-grafted unsubstituted carbazole catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial catholyte enumeration (carbazoles, '
                                   'acridans, dialkoxybenzenes, PTZ, POZ, DMPZ) for Tier-1 UMA '
                                   'surrogate pre-screening; all exact grafts remain computational '
                                   'hypotheses until DFT+QC passes.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Direct N-grafted unsubstituted carbazole catholyte probe. Proposed '
                     'Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_cbz_me',
  'name': 'N-(4-methylbenzyl)-3,6-dimethylcarbazole',
  'family': 'carbazole (p-type)',
  'frag': '[*:1]n1c2ccc(C)cc2c2cc(C)ccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'carbazole_36_series',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': 'Direct N-grafted 3,6-dimethyl carbazole catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial catholyte enumeration (carbazoles, '
                                   'acridans, dialkoxybenzenes, PTZ, POZ, DMPZ) for Tier-1 UMA '
                                   'surrogate pre-screening; all exact grafts remain computational '
                                   'hypotheses until DFT+QC passes.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Direct N-grafted 3,6-dimethyl carbazole catholyte probe. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_cbz_ome',
  'name': 'N-(4-methylbenzyl)-3,6-dimethoxycarbazole',
  'family': 'carbazole (p-type)',
  'frag': '[*:1]n1c2ccc(OC)cc2c2cc(OC)ccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'carbazole_36_series',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': 'Direct N-grafted 3,6-dimethoxy carbazole catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial catholyte enumeration (carbazoles, '
                                   'acridans, dialkoxybenzenes, PTZ, POZ, DMPZ) for Tier-1 UMA '
                                   'surrogate pre-screening; all exact grafts remain computational '
                                   'hypotheses until DFT+QC passes.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Direct N-grafted 3,6-dimethoxy carbazole catholyte probe. Proposed '
                     'Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_cbz_oet',
  'name': 'N-(4-methylbenzyl)-3,6-diethoxycarbazole',
  'family': 'carbazole (p-type)',
  'frag': '[*:1]n1c2ccc(OCC)cc2c2cc(OCC)ccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'carbazole_36_series',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': 'Direct N-grafted 3,6-diethoxy carbazole catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial catholyte enumeration (carbazoles, '
                                   'acridans, dialkoxybenzenes, PTZ, POZ, DMPZ) for Tier-1 UMA '
                                   'surrogate pre-screening; all exact grafts remain computational '
                                   'hypotheses until DFT+QC passes.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Direct N-grafted 3,6-diethoxy carbazole catholyte probe. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_cbz_f',
  'name': 'N-(4-methylbenzyl)-3,6-difluorocarbazole',
  'family': 'carbazole (p-type)',
  'frag': '[*:1]n1c2ccc(F)cc2c2cc(F)ccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'carbazole_36_series',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': 'Direct N-grafted 3,6-difluoro carbazole catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial catholyte enumeration (carbazoles, '
                                   'acridans, dialkoxybenzenes, PTZ, POZ, DMPZ) for Tier-1 UMA '
                                   'surrogate pre-screening; all exact grafts remain computational '
                                   'hypotheses until DFT+QC passes.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Direct N-grafted 3,6-difluoro carbazole catholyte probe. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_cbz_cl',
  'name': 'N-(4-methylbenzyl)-3,6-dichlorocarbazole',
  'family': 'carbazole (p-type)',
  'frag': '[*:1]n1c2ccc(Cl)cc2c2cc(Cl)ccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'carbazole_36_series',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': 'Direct N-grafted 3,6-dichloro carbazole catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial catholyte enumeration (carbazoles, '
                                   'acridans, dialkoxybenzenes, PTZ, POZ, DMPZ) for Tier-1 UMA '
                                   'surrogate pre-screening; all exact grafts remain computational '
                                   'hypotheses until DFT+QC passes.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Direct N-grafted 3,6-dichloro carbazole catholyte probe. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_cbz_nme2',
  'name': 'N-(4-methylbenzyl)-3,6-bis(dimethylamino)carbazole',
  'family': 'carbazole (p-type)',
  'frag': '[*:1]n1c2ccc(N(C)C)cc2c2cc(N(C)C)ccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'carbazole_36_series',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': 'Direct N-grafted 3,6-bis(dimethylamino) carbazole catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial catholyte enumeration (carbazoles, '
                                   'acridans, dialkoxybenzenes, PTZ, POZ, DMPZ) for Tier-1 UMA '
                                   'surrogate pre-screening; all exact grafts remain computational '
                                   'hypotheses until DFT+QC passes.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Direct N-grafted 3,6-bis(dimethylamino) carbazole catholyte probe. Proposed '
                     'Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_cbz_sme',
  'name': 'N-(4-methylbenzyl)-3,6-bis(methylthio)carbazole',
  'family': 'carbazole (p-type)',
  'frag': '[*:1]n1c2ccc(SC)cc2c2cc(SC)ccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'carbazole_36_series',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': 'Direct N-grafted 3,6-bis(methylthio) carbazole catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial catholyte enumeration (carbazoles, '
                                   'acridans, dialkoxybenzenes, PTZ, POZ, DMPZ) for Tier-1 UMA '
                                   'surrogate pre-screening; all exact grafts remain computational '
                                   'hypotheses until DFT+QC passes.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Direct N-grafted 3,6-bis(methylthio) carbazole catholyte probe. Proposed '
                     'Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_cbz_tbu',
  'name': 'N-(4-methylbenzyl)-3,6-di-tert-butylcarbazole',
  'family': 'carbazole (p-type)',
  'frag': '[*:1]n1c2ccc(C(C)(C)C)cc2c2cc(C(C)(C)C)ccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'carbazole_36_series',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': 'Direct N-grafted 3,6-di-tert-butyl carbazole catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial catholyte enumeration (carbazoles, '
                                   'acridans, dialkoxybenzenes, PTZ, POZ, DMPZ) for Tier-1 UMA '
                                   'surrogate pre-screening; all exact grafts remain computational '
                                   'hypotheses until DFT+QC passes.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Direct N-grafted 3,6-di-tert-butyl carbazole catholyte probe. Proposed '
                     'Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_acr_h',
  'name': 'N-(4-methylbenzyl)-9,9-dimethyl-9,10-dihydroacridine',
  'family': 'acridan (p-type)',
  'frag': '[*:1]N1c2ccccc2C(C)(C)c2ccccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'acridan_27_series',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': 'Direct N-grafted unsubstituted acridan catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial catholyte enumeration (carbazoles, '
                                   'acridans, dialkoxybenzenes, PTZ, POZ, DMPZ) for Tier-1 UMA '
                                   'surrogate pre-screening; all exact grafts remain computational '
                                   'hypotheses until DFT+QC passes.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Direct N-grafted unsubstituted acridan catholyte probe. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_acr_me',
  'name': 'N-(4-methylbenzyl)-2,7-dimethyl-9,9-dimethyl-9,10-dihydroacridine',
  'family': 'acridan (p-type)',
  'frag': '[*:1]N1c2ccc(C)cc2C(C)(C)c2cc(C)ccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'acridan_27_series',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': 'Direct N-grafted 2,7-dimethyl- acridan catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial catholyte enumeration (carbazoles, '
                                   'acridans, dialkoxybenzenes, PTZ, POZ, DMPZ) for Tier-1 UMA '
                                   'surrogate pre-screening; all exact grafts remain computational '
                                   'hypotheses until DFT+QC passes.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Direct N-grafted 2,7-dimethyl- acridan catholyte probe. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_acr_ome',
  'name': 'N-(4-methylbenzyl)-2,7-dimethoxy-9,9-dimethyl-9,10-dihydroacridine',
  'family': 'acridan (p-type)',
  'frag': '[*:1]N1c2ccc(OC)cc2C(C)(C)c2cc(OC)ccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'acridan_27_series',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': 'Direct N-grafted 2,7-dimethoxy- acridan catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial catholyte enumeration (carbazoles, '
                                   'acridans, dialkoxybenzenes, PTZ, POZ, DMPZ) for Tier-1 UMA '
                                   'surrogate pre-screening; all exact grafts remain computational '
                                   'hypotheses until DFT+QC passes.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Direct N-grafted 2,7-dimethoxy- acridan catholyte probe. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_acr_f',
  'name': 'N-(4-methylbenzyl)-2,7-difluoro-9,9-dimethyl-9,10-dihydroacridine',
  'family': 'acridan (p-type)',
  'frag': '[*:1]N1c2ccc(F)cc2C(C)(C)c2cc(F)ccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'acridan_27_series',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': 'Direct N-grafted 2,7-difluoro- acridan catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial catholyte enumeration (carbazoles, '
                                   'acridans, dialkoxybenzenes, PTZ, POZ, DMPZ) for Tier-1 UMA '
                                   'surrogate pre-screening; all exact grafts remain computational '
                                   'hypotheses until DFT+QC passes.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Direct N-grafted 2,7-difluoro- acridan catholyte probe. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_acr_nme2',
  'name': 'N-(4-methylbenzyl)-2,7-bis(dimethylamino)-9,9-dimethyl-9,10-dihydroacridine',
  'family': 'acridan (p-type)',
  'frag': '[*:1]N1c2ccc(N(C)C)cc2C(C)(C)c2cc(N(C)C)ccc21',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'acridan_27_series',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': 'Direct N-grafted 2,7-bis(dimethylamino)- acridan catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial catholyte enumeration (carbazoles, '
                                   'acridans, dialkoxybenzenes, PTZ, POZ, DMPZ) for Tier-1 UMA '
                                   'surrogate pre-screening; all exact grafts remain computational '
                                   'hypotheses until DFT+QC passes.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Direct N-grafted 2,7-bis(dimethylamino)- acridan catholyte probe. Proposed '
                     'Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dab_ome_h',
  'name': '1-(4-methylbenzyloxy)-4-methoxybenzene',
  'family': 'dialkoxybenzene (p-type)',
  'frag': '[*:1]Oc1ccc(OC)cc1',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dialkoxybenzene_series',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': 'High-voltage dialkoxybenzene (4-methoxy) catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial catholyte enumeration (carbazoles, '
                                   'acridans, dialkoxybenzenes, PTZ, POZ, DMPZ) for Tier-1 UMA '
                                   'surrogate pre-screening; all exact grafts remain computational '
                                   'hypotheses until DFT+QC passes.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'High-voltage dialkoxybenzene (4-methoxy) catholyte probe. Proposed '
                     'Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dab_ome_25me',
  'name': '1-(4-methylbenzyloxy)-2,5-dimethyl-4-methoxybenzene',
  'family': 'dialkoxybenzene (p-type)',
  'frag': '[*:1]Oc1c(C)cc(OC)c(C)c1',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dialkoxybenzene_series',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': 'High-voltage dialkoxybenzene (2,5-dimethyl-4-methoxy) catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial catholyte enumeration (carbazoles, '
                                   'acridans, dialkoxybenzenes, PTZ, POZ, DMPZ) for Tier-1 UMA '
                                   'surrogate pre-screening; all exact grafts remain computational '
                                   'hypotheses until DFT+QC passes.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'High-voltage dialkoxybenzene (2,5-dimethyl-4-methoxy) catholyte probe. '
                     'Proposed Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dab_ome_25et',
  'name': '1-(4-methylbenzyloxy)-2,5-diethyl-4-methoxybenzene',
  'family': 'dialkoxybenzene (p-type)',
  'frag': '[*:1]Oc1c(CC)cc(OC)c(CC)c1',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dialkoxybenzene_series',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': 'High-voltage dialkoxybenzene (2,5-diethyl-4-methoxy) catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial catholyte enumeration (carbazoles, '
                                   'acridans, dialkoxybenzenes, PTZ, POZ, DMPZ) for Tier-1 UMA '
                                   'surrogate pre-screening; all exact grafts remain computational '
                                   'hypotheses until DFT+QC passes.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'High-voltage dialkoxybenzene (2,5-diethyl-4-methoxy) catholyte probe. '
                     'Proposed Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dab_ome_25ome',
  'name': '1-(4-methylbenzyloxy)-2,5-dimethoxy-4-methoxybenzene',
  'family': 'dialkoxybenzene (p-type)',
  'frag': '[*:1]Oc1c(OC)cc(OC)c(OC)c1',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dialkoxybenzene_series',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': 'High-voltage dialkoxybenzene (2,5-dimethoxy-4-methoxy) catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial catholyte enumeration (carbazoles, '
                                   'acridans, dialkoxybenzenes, PTZ, POZ, DMPZ) for Tier-1 UMA '
                                   'surrogate pre-screening; all exact grafts remain computational '
                                   'hypotheses until DFT+QC passes.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'High-voltage dialkoxybenzene (2,5-dimethoxy-4-methoxy) catholyte probe. '
                     'Proposed Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dab_ome_25f',
  'name': '1-(4-methylbenzyloxy)-2,5-difluoro-4-methoxybenzene',
  'family': 'dialkoxybenzene (p-type)',
  'frag': '[*:1]Oc1c(F)cc(OC)c(F)c1',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dialkoxybenzene_series',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': 'High-voltage dialkoxybenzene (2,5-difluoro-4-methoxy) catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial catholyte enumeration (carbazoles, '
                                   'acridans, dialkoxybenzenes, PTZ, POZ, DMPZ) for Tier-1 UMA '
                                   'surrogate pre-screening; all exact grafts remain computational '
                                   'hypotheses until DFT+QC passes.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'High-voltage dialkoxybenzene (2,5-difluoro-4-methoxy) catholyte probe. '
                     'Proposed Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dab_oet_h',
  'name': '1-(4-methylbenzyloxy)-4-ethoxybenzene',
  'family': 'dialkoxybenzene (p-type)',
  'frag': '[*:1]Oc1ccc(OCC)cc1',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dialkoxybenzene_series',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': 'High-voltage dialkoxybenzene (4-ethoxy) catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial catholyte enumeration (carbazoles, '
                                   'acridans, dialkoxybenzenes, PTZ, POZ, DMPZ) for Tier-1 UMA '
                                   'surrogate pre-screening; all exact grafts remain computational '
                                   'hypotheses until DFT+QC passes.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'High-voltage dialkoxybenzene (4-ethoxy) catholyte probe. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dab_oet_25me',
  'name': '1-(4-methylbenzyloxy)-2,5-dimethyl-4-ethoxybenzene',
  'family': 'dialkoxybenzene (p-type)',
  'frag': '[*:1]Oc1c(C)cc(OCC)c(C)c1',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dialkoxybenzene_series',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': 'High-voltage dialkoxybenzene (2,5-dimethyl-4-ethoxy) catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial catholyte enumeration (carbazoles, '
                                   'acridans, dialkoxybenzenes, PTZ, POZ, DMPZ) for Tier-1 UMA '
                                   'surrogate pre-screening; all exact grafts remain computational '
                                   'hypotheses until DFT+QC passes.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'High-voltage dialkoxybenzene (2,5-dimethyl-4-ethoxy) catholyte probe. '
                     'Proposed Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dab_oet_25et',
  'name': '1-(4-methylbenzyloxy)-2,5-diethyl-4-ethoxybenzene',
  'family': 'dialkoxybenzene (p-type)',
  'frag': '[*:1]Oc1c(CC)cc(OCC)c(CC)c1',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dialkoxybenzene_series',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': 'High-voltage dialkoxybenzene (2,5-diethyl-4-ethoxy) catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial catholyte enumeration (carbazoles, '
                                   'acridans, dialkoxybenzenes, PTZ, POZ, DMPZ) for Tier-1 UMA '
                                   'surrogate pre-screening; all exact grafts remain computational '
                                   'hypotheses until DFT+QC passes.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'High-voltage dialkoxybenzene (2,5-diethyl-4-ethoxy) catholyte probe. '
                     'Proposed Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dab_oet_25ome',
  'name': '1-(4-methylbenzyloxy)-2,5-dimethoxy-4-ethoxybenzene',
  'family': 'dialkoxybenzene (p-type)',
  'frag': '[*:1]Oc1c(OC)cc(OCC)c(OC)c1',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dialkoxybenzene_series',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': 'High-voltage dialkoxybenzene (2,5-dimethoxy-4-ethoxy) catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial catholyte enumeration (carbazoles, '
                                   'acridans, dialkoxybenzenes, PTZ, POZ, DMPZ) for Tier-1 UMA '
                                   'surrogate pre-screening; all exact grafts remain computational '
                                   'hypotheses until DFT+QC passes.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'High-voltage dialkoxybenzene (2,5-dimethoxy-4-ethoxy) catholyte probe. '
                     'Proposed Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dab_oet_25f',
  'name': '1-(4-methylbenzyloxy)-2,5-difluoro-4-ethoxybenzene',
  'family': 'dialkoxybenzene (p-type)',
  'frag': '[*:1]Oc1c(F)cc(OCC)c(F)c1',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dialkoxybenzene_series',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': 'High-voltage dialkoxybenzene (2,5-difluoro-4-ethoxy) catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial catholyte enumeration (carbazoles, '
                                   'acridans, dialkoxybenzenes, PTZ, POZ, DMPZ) for Tier-1 UMA '
                                   'surrogate pre-screening; all exact grafts remain computational '
                                   'hypotheses until DFT+QC passes.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'High-voltage dialkoxybenzene (2,5-difluoro-4-ethoxy) catholyte probe. '
                     'Proposed Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dab_omeoet_h',
  'name': '1-(4-methylbenzyloxy)-4-(2-methoxyethoxy)benzene',
  'family': 'dialkoxybenzene (p-type)',
  'frag': '[*:1]Oc1ccc(OCCOC)cc1',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dialkoxybenzene_series',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': 'High-voltage dialkoxybenzene (4-(2-methoxyethoxy)) catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial catholyte enumeration (carbazoles, '
                                   'acridans, dialkoxybenzenes, PTZ, POZ, DMPZ) for Tier-1 UMA '
                                   'surrogate pre-screening; all exact grafts remain computational '
                                   'hypotheses until DFT+QC passes.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'High-voltage dialkoxybenzene (4-(2-methoxyethoxy)) catholyte probe. Proposed '
                     'Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dab_omeoet_25me',
  'name': '1-(4-methylbenzyloxy)-2,5-dimethyl-4-(2-methoxyethoxy)benzene',
  'family': 'dialkoxybenzene (p-type)',
  'frag': '[*:1]Oc1c(C)cc(OCCOC)c(C)c1',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dialkoxybenzene_series',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': 'High-voltage dialkoxybenzene (2,5-dimethyl-4-(2-methoxyethoxy)) catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial catholyte enumeration (carbazoles, '
                                   'acridans, dialkoxybenzenes, PTZ, POZ, DMPZ) for Tier-1 UMA '
                                   'surrogate pre-screening; all exact grafts remain computational '
                                   'hypotheses until DFT+QC passes.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'High-voltage dialkoxybenzene (2,5-dimethyl-4-(2-methoxyethoxy)) catholyte '
                     'probe. Proposed Merrifield benzyl-chloride graft; exact synthesis route and '
                     'cycling stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dab_omeoet_25et',
  'name': '1-(4-methylbenzyloxy)-2,5-diethyl-4-(2-methoxyethoxy)benzene',
  'family': 'dialkoxybenzene (p-type)',
  'frag': '[*:1]Oc1c(CC)cc(OCCOC)c(CC)c1',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dialkoxybenzene_series',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': 'High-voltage dialkoxybenzene (2,5-diethyl-4-(2-methoxyethoxy)) catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial catholyte enumeration (carbazoles, '
                                   'acridans, dialkoxybenzenes, PTZ, POZ, DMPZ) for Tier-1 UMA '
                                   'surrogate pre-screening; all exact grafts remain computational '
                                   'hypotheses until DFT+QC passes.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'High-voltage dialkoxybenzene (2,5-diethyl-4-(2-methoxyethoxy)) catholyte '
                     'probe. Proposed Merrifield benzyl-chloride graft; exact synthesis route and '
                     'cycling stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dab_omeoet_25ome',
  'name': '1-(4-methylbenzyloxy)-2,5-dimethoxy-4-(2-methoxyethoxy)benzene',
  'family': 'dialkoxybenzene (p-type)',
  'frag': '[*:1]Oc1c(OC)cc(OCCOC)c(OC)c1',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dialkoxybenzene_series',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': 'High-voltage dialkoxybenzene (2,5-dimethoxy-4-(2-methoxyethoxy)) catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial catholyte enumeration (carbazoles, '
                                   'acridans, dialkoxybenzenes, PTZ, POZ, DMPZ) for Tier-1 UMA '
                                   'surrogate pre-screening; all exact grafts remain computational '
                                   'hypotheses until DFT+QC passes.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'High-voltage dialkoxybenzene (2,5-dimethoxy-4-(2-methoxyethoxy)) catholyte '
                     'probe. Proposed Merrifield benzyl-chloride graft; exact synthesis route and '
                     'cycling stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_dab_omeoet_25f',
  'name': '1-(4-methylbenzyloxy)-2,5-difluoro-4-(2-methoxyethoxy)benzene',
  'family': 'dialkoxybenzene (p-type)',
  'frag': '[*:1]Oc1c(F)cc(OCCOC)c(F)c1',
  'states': [['neu', 0, 1, 0], ['ox1', 1, 2, 1], ['ox2', 2, 1, 2]],
  'design_axis': 'dialkoxybenzene_series',
  'comparison_baseline': 'exp_ptz_37dimethoxy',
  'hypothesis': 'High-voltage dialkoxybenzene (2,5-difluoro-4-(2-methoxyethoxy)) catholyte probe.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial catholyte enumeration (carbazoles, '
                                   'acridans, dialkoxybenzenes, PTZ, POZ, DMPZ) for Tier-1 UMA '
                                   'surrogate pre-screening; all exact grafts remain computational '
                                   'hypotheses until DFT+QC passes.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'High-voltage dialkoxybenzene (2,5-difluoro-4-(2-methoxyethoxy)) catholyte '
                     'probe. Proposed Merrifield benzyl-chloride graft; exact synthesis route and '
                     'cycling stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_aq_1o_4me',
  'name': '1-(4-methylbenzyloxy)-4-methylanthracene-9,10-dione',
  'family': 'quinone (n-type)',
  'frag': '[*:1]Oc1ccc(C)c2C(=O)c3ccccc3C(=O)c12',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'design_axis': 'aq_edg_anolyte',
  'comparison_baseline': 'exp_aq_1oxy',
  'hypothesis': '4-methyl EDG to push 1-O-AQ below -1.5 V.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial anolyte enumeration (EDG-tuned AQ, '
                                   'NDI/PMDI, benzothiadiazoles, quinoxalines, fluorenones) '
                                   'targeting < -1.55 V vs Fc for Tier-1 UMA surrogate '
                                   'pre-screening; all exact grafts remain hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': '4-methyl EDG to push 1-O-AQ below -1.5 V. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_aq_2o_6me',
  'name': '2-(4-methylbenzyloxy)-6-methylanthracene-9,10-dione',
  'family': 'quinone (n-type)',
  'frag': '[*:1]Oc1ccc2C(=O)c3ccc(C)cc3C(=O)c2c1',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'design_axis': 'aq_edg_anolyte',
  'comparison_baseline': 'exp_aq_2oxy_6methoxy',
  'hypothesis': '6-methyl EDG on 2-O-AQ.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial anolyte enumeration (EDG-tuned AQ, '
                                   'NDI/PMDI, benzothiadiazoles, quinoxalines, fluorenones) '
                                   'targeting < -1.55 V vs Fc for Tier-1 UMA surrogate '
                                   'pre-screening; all exact grafts remain hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': '6-methyl EDG on 2-O-AQ. Proposed Merrifield benzyl-chloride graft; exact '
                     'synthesis route and cycling stability require separate evaluation after '
                     'Tier-1/2/3 screening.'},
 {'id': 'enum_aq_2o_67me',
  'name': '2-(4-methylbenzyloxy)-6,7-dimethylanthracene-9,10-dione',
  'family': 'quinone (n-type)',
  'frag': '[*:1]Oc1ccc2C(=O)c3cc(C)c(C)cc3C(=O)c2c1',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'design_axis': 'aq_edg_anolyte',
  'comparison_baseline': 'exp_aq_2oxy_6methoxy',
  'hypothesis': '6,7-dimethyl EDG on 2-O-AQ.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial anolyte enumeration (EDG-tuned AQ, '
                                   'NDI/PMDI, benzothiadiazoles, quinoxalines, fluorenones) '
                                   'targeting < -1.55 V vs Fc for Tier-1 UMA surrogate '
                                   'pre-screening; all exact grafts remain hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': '6,7-dimethyl EDG on 2-O-AQ. Proposed Merrifield benzyl-chloride graft; exact '
                     'synthesis route and cycling stability require separate evaluation after '
                     'Tier-1/2/3 screening.'},
 {'id': 'enum_aq_1o_4ome',
  'name': '1-(4-methylbenzyloxy)-4-methoxyanthracene-9,10-dione',
  'family': 'quinone (n-type)',
  'frag': '[*:1]Oc1ccc(OC)c2C(=O)c3ccccc3C(=O)c12',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'design_axis': 'aq_edg_anolyte',
  'comparison_baseline': 'exp_aq_1oxy',
  'hypothesis': '4-methoxy EDG to push 1-O-AQ below -1.5 V.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial anolyte enumeration (EDG-tuned AQ, '
                                   'NDI/PMDI, benzothiadiazoles, quinoxalines, fluorenones) '
                                   'targeting < -1.55 V vs Fc for Tier-1 UMA surrogate '
                                   'pre-screening; all exact grafts remain hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': '4-methoxy EDG to push 1-O-AQ below -1.5 V. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_aq_2o_6ome',
  'name': '2-(4-methylbenzyloxy)-6-methoxyanthracene-9,10-dione',
  'family': 'quinone (n-type)',
  'frag': '[*:1]Oc1ccc2C(=O)c3ccc(OC)cc3C(=O)c2c1',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'design_axis': 'aq_edg_anolyte',
  'comparison_baseline': 'exp_aq_2oxy_6methoxy',
  'hypothesis': '6-methoxy EDG on 2-O-AQ.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial anolyte enumeration (EDG-tuned AQ, '
                                   'NDI/PMDI, benzothiadiazoles, quinoxalines, fluorenones) '
                                   'targeting < -1.55 V vs Fc for Tier-1 UMA surrogate '
                                   'pre-screening; all exact grafts remain hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': '6-methoxy EDG on 2-O-AQ. Proposed Merrifield benzyl-chloride graft; exact '
                     'synthesis route and cycling stability require separate evaluation after '
                     'Tier-1/2/3 screening.'},
 {'id': 'enum_aq_2o_67ome',
  'name': '2-(4-methylbenzyloxy)-6,7-dimethoxyanthracene-9,10-dione',
  'family': 'quinone (n-type)',
  'frag': '[*:1]Oc1ccc2C(=O)c3cc(OC)c(OC)cc3C(=O)c2c1',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'design_axis': 'aq_edg_anolyte',
  'comparison_baseline': 'exp_aq_2oxy_6methoxy',
  'hypothesis': '6,7-dimethoxy EDG on 2-O-AQ.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial anolyte enumeration (EDG-tuned AQ, '
                                   'NDI/PMDI, benzothiadiazoles, quinoxalines, fluorenones) '
                                   'targeting < -1.55 V vs Fc for Tier-1 UMA surrogate '
                                   'pre-screening; all exact grafts remain hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': '6,7-dimethoxy EDG on 2-O-AQ. Proposed Merrifield benzyl-chloride graft; '
                     'exact synthesis route and cycling stability require separate evaluation '
                     'after Tier-1/2/3 screening.'},
 {'id': 'enum_aq_1o_4oet',
  'name': '1-(4-methylbenzyloxy)-4-ethoxyanthracene-9,10-dione',
  'family': 'quinone (n-type)',
  'frag': '[*:1]Oc1ccc(OCC)c2C(=O)c3ccccc3C(=O)c12',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'design_axis': 'aq_edg_anolyte',
  'comparison_baseline': 'exp_aq_1oxy',
  'hypothesis': '4-ethoxy EDG to push 1-O-AQ below -1.5 V.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial anolyte enumeration (EDG-tuned AQ, '
                                   'NDI/PMDI, benzothiadiazoles, quinoxalines, fluorenones) '
                                   'targeting < -1.55 V vs Fc for Tier-1 UMA surrogate '
                                   'pre-screening; all exact grafts remain hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': '4-ethoxy EDG to push 1-O-AQ below -1.5 V. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_aq_2o_6oet',
  'name': '2-(4-methylbenzyloxy)-6-ethoxyanthracene-9,10-dione',
  'family': 'quinone (n-type)',
  'frag': '[*:1]Oc1ccc2C(=O)c3ccc(OCC)cc3C(=O)c2c1',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'design_axis': 'aq_edg_anolyte',
  'comparison_baseline': 'exp_aq_2oxy_6methoxy',
  'hypothesis': '6-ethoxy EDG on 2-O-AQ.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial anolyte enumeration (EDG-tuned AQ, '
                                   'NDI/PMDI, benzothiadiazoles, quinoxalines, fluorenones) '
                                   'targeting < -1.55 V vs Fc for Tier-1 UMA surrogate '
                                   'pre-screening; all exact grafts remain hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': '6-ethoxy EDG on 2-O-AQ. Proposed Merrifield benzyl-chloride graft; exact '
                     'synthesis route and cycling stability require separate evaluation after '
                     'Tier-1/2/3 screening.'},
 {'id': 'enum_aq_1o_4nme2',
  'name': '1-(4-methylbenzyloxy)-4-dimethylaminoanthracene-9,10-dione',
  'family': 'quinone (n-type)',
  'frag': '[*:1]Oc1ccc(N(C)C)c2C(=O)c3ccccc3C(=O)c12',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'design_axis': 'aq_edg_anolyte',
  'comparison_baseline': 'exp_aq_1oxy',
  'hypothesis': '4-dimethylamino EDG to push 1-O-AQ below -1.5 V.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial anolyte enumeration (EDG-tuned AQ, '
                                   'NDI/PMDI, benzothiadiazoles, quinoxalines, fluorenones) '
                                   'targeting < -1.55 V vs Fc for Tier-1 UMA surrogate '
                                   'pre-screening; all exact grafts remain hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': '4-dimethylamino EDG to push 1-O-AQ below -1.5 V. Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_aq_2o_6nme2',
  'name': '2-(4-methylbenzyloxy)-6-dimethylaminoanthracene-9,10-dione',
  'family': 'quinone (n-type)',
  'frag': '[*:1]Oc1ccc2C(=O)c3ccc(N(C)C)cc3C(=O)c2c1',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'design_axis': 'aq_edg_anolyte',
  'comparison_baseline': 'exp_aq_2oxy_6methoxy',
  'hypothesis': '6-dimethylamino EDG on 2-O-AQ.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial anolyte enumeration (EDG-tuned AQ, '
                                   'NDI/PMDI, benzothiadiazoles, quinoxalines, fluorenones) '
                                   'targeting < -1.55 V vs Fc for Tier-1 UMA surrogate '
                                   'pre-screening; all exact grafts remain hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': '6-dimethylamino EDG on 2-O-AQ. Proposed Merrifield benzyl-chloride graft; '
                     'exact synthesis route and cycling stability require separate evaluation '
                     'after Tier-1/2/3 screening.'},
 {'id': 'enum_pmdi_dmae',
  'name': "N-(4-methylbenzyl)-N'-2-(dimethylamino)ethyl pyromellitic diimide",
  'family': 'imide (n-type)',
  'frag': '[*:1]n1c(=O)c2cc3c(=O)n(CCN(C)C)c(=O)c3cc2c1=O',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'design_axis': 'pmdi_cap_frontier',
  'comparison_baseline': 'search_pmdi_87840c94153a',
  'hypothesis': "Light/electron-rich N'-2-(dimethylamino)ethyl PMDI targeting < -1.55 V and high "
                'capacity.',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial anolyte enumeration (EDG-tuned AQ, '
                                   'NDI/PMDI, benzothiadiazoles, quinoxalines, fluorenones) '
                                   'targeting < -1.55 V vs Fc for Tier-1 UMA surrogate '
                                   'pre-screening; all exact grafts remain hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': "Light/electron-rich N'-2-(dimethylamino)ethyl PMDI targeting < -1.55 V and "
                     'high capacity. Proposed Merrifield benzyl-chloride graft; exact synthesis '
                     'route and cycling stability require separate evaluation after Tier-1/2/3 '
                     'screening.'},
 {'id': 'enum_btd_4o_h',
  'name': '4-(4-methylbenzyloxy)-2,1,3-benzothiadiazole',
  'family': 'benzothiadiazole (n-type)',
  'frag': '[*:1]Oc1cccc2nsnc12',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'design_axis': 'btd_anolyte',
  'comparison_baseline': 'exp_aq_1oxy',
  'hypothesis': 'Low-potential 2,1,3-benzothiadiazole anolyte (unsubstituted).',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial anolyte enumeration (EDG-tuned AQ, '
                                   'NDI/PMDI, benzothiadiazoles, quinoxalines, fluorenones) '
                                   'targeting < -1.55 V vs Fc for Tier-1 UMA surrogate '
                                   'pre-screening; all exact grafts remain hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Low-potential 2,1,3-benzothiadiazole anolyte (unsubstituted). Proposed '
                     'Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_btd_4o_me',
  'name': '4-(4-methylbenzyloxy)-7-methyl-2,1,3-benzothiadiazole',
  'family': 'benzothiadiazole (n-type)',
  'frag': '[*:1]Oc1ccc(C)c2nsnc12',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'design_axis': 'btd_anolyte',
  'comparison_baseline': 'exp_aq_1oxy',
  'hypothesis': 'Low-potential 2,1,3-benzothiadiazole anolyte (7-methyl-).',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial anolyte enumeration (EDG-tuned AQ, '
                                   'NDI/PMDI, benzothiadiazoles, quinoxalines, fluorenones) '
                                   'targeting < -1.55 V vs Fc for Tier-1 UMA surrogate '
                                   'pre-screening; all exact grafts remain hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Low-potential 2,1,3-benzothiadiazole anolyte (7-methyl-). Proposed '
                     'Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_btd_4o_ome',
  'name': '4-(4-methylbenzyloxy)-7-methoxy-2,1,3-benzothiadiazole',
  'family': 'benzothiadiazole (n-type)',
  'frag': '[*:1]Oc1ccc(OC)c2nsnc12',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'design_axis': 'btd_anolyte',
  'comparison_baseline': 'exp_aq_1oxy',
  'hypothesis': 'Low-potential 2,1,3-benzothiadiazole anolyte (7-methoxy-).',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial anolyte enumeration (EDG-tuned AQ, '
                                   'NDI/PMDI, benzothiadiazoles, quinoxalines, fluorenones) '
                                   'targeting < -1.55 V vs Fc for Tier-1 UMA surrogate '
                                   'pre-screening; all exact grafts remain hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Low-potential 2,1,3-benzothiadiazole anolyte (7-methoxy-). Proposed '
                     'Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_btd_4o_nme2',
  'name': '4-(4-methylbenzyloxy)-7-(dimethylamino)-2,1,3-benzothiadiazole',
  'family': 'benzothiadiazole (n-type)',
  'frag': '[*:1]Oc1ccc(N(C)C)c2nsnc12',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'design_axis': 'btd_anolyte',
  'comparison_baseline': 'exp_aq_1oxy',
  'hypothesis': 'Low-potential 2,1,3-benzothiadiazole anolyte (7-(dimethylamino)-).',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial anolyte enumeration (EDG-tuned AQ, '
                                   'NDI/PMDI, benzothiadiazoles, quinoxalines, fluorenones) '
                                   'targeting < -1.55 V vs Fc for Tier-1 UMA surrogate '
                                   'pre-screening; all exact grafts remain hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Low-potential 2,1,3-benzothiadiazole anolyte (7-(dimethylamino)-). Proposed '
                     'Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_btd_4o_f',
  'name': '4-(4-methylbenzyloxy)-7-fluoro-2,1,3-benzothiadiazole',
  'family': 'benzothiadiazole (n-type)',
  'frag': '[*:1]Oc1ccc(F)c2nsnc12',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'design_axis': 'btd_anolyte',
  'comparison_baseline': 'exp_aq_1oxy',
  'hypothesis': 'Low-potential 2,1,3-benzothiadiazole anolyte (7-fluoro-).',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial anolyte enumeration (EDG-tuned AQ, '
                                   'NDI/PMDI, benzothiadiazoles, quinoxalines, fluorenones) '
                                   'targeting < -1.55 V vs Fc for Tier-1 UMA surrogate '
                                   'pre-screening; all exact grafts remain hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Low-potential 2,1,3-benzothiadiazole anolyte (7-fluoro-). Proposed '
                     'Merrifield benzyl-chloride graft; exact synthesis route and cycling '
                     'stability require separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_qx_6o_h',
  'name': '6-(4-methylbenzyloxy)-quinoxaline',
  'family': 'quinoxaline (n-type)',
  'frag': '[*:1]Oc1ccc2nccnc2c1',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'design_axis': 'quinoxaline_anolyte',
  'comparison_baseline': 'exp_aq_1oxy',
  'hypothesis': 'Low-potential quinoxaline anolyte (unsubstituted).',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial anolyte enumeration (EDG-tuned AQ, '
                                   'NDI/PMDI, benzothiadiazoles, quinoxalines, fluorenones) '
                                   'targeting < -1.55 V vs Fc for Tier-1 UMA surrogate '
                                   'pre-screening; all exact grafts remain hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Low-potential quinoxaline anolyte (unsubstituted). Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_qx_6o_23me',
  'name': '6-(4-methylbenzyloxy)-2,3-dimethyl-quinoxaline',
  'family': 'quinoxaline (n-type)',
  'frag': '[*:1]Oc1ccc2nc(C)c(C)nc2c1',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'design_axis': 'quinoxaline_anolyte',
  'comparison_baseline': 'exp_aq_1oxy',
  'hypothesis': 'Low-potential quinoxaline anolyte (2,3-dimethyl-).',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial anolyte enumeration (EDG-tuned AQ, '
                                   'NDI/PMDI, benzothiadiazoles, quinoxalines, fluorenones) '
                                   'targeting < -1.55 V vs Fc for Tier-1 UMA surrogate '
                                   'pre-screening; all exact grafts remain hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Low-potential quinoxaline anolyte (2,3-dimethyl-). Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_qx_6o_23ome',
  'name': '6-(4-methylbenzyloxy)-2,3-dimethoxy-quinoxaline',
  'family': 'quinoxaline (n-type)',
  'frag': '[*:1]Oc1ccc2nc(OC)c(OC)nc2c1',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'design_axis': 'quinoxaline_anolyte',
  'comparison_baseline': 'exp_aq_1oxy',
  'hypothesis': 'Low-potential quinoxaline anolyte (2,3-dimethoxy-).',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial anolyte enumeration (EDG-tuned AQ, '
                                   'NDI/PMDI, benzothiadiazoles, quinoxalines, fluorenones) '
                                   'targeting < -1.55 V vs Fc for Tier-1 UMA surrogate '
                                   'pre-screening; all exact grafts remain hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Low-potential quinoxaline anolyte (2,3-dimethoxy-). Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_fl_2o_h',
  'name': '2-(4-methylbenzyloxy)-9H-fluoren-9-one',
  'family': 'fluorenone (n-type)',
  'frag': '[*:1]Oc1ccc2c(c1)C(=O)c1ccccc1-2',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'design_axis': 'fluorenone_anolyte',
  'comparison_baseline': 'exp_aq_1oxy',
  'hypothesis': 'Low-potential fluorenone anolyte (unsubstituted).',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial anolyte enumeration (EDG-tuned AQ, '
                                   'NDI/PMDI, benzothiadiazoles, quinoxalines, fluorenones) '
                                   'targeting < -1.55 V vs Fc for Tier-1 UMA surrogate '
                                   'pre-screening; all exact grafts remain hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Low-potential fluorenone anolyte (unsubstituted). Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_fl_2o_7me',
  'name': '2-(4-methylbenzyloxy)-7-methyl-9H-fluoren-9-one',
  'family': 'fluorenone (n-type)',
  'frag': '[*:1]Oc1ccc2c(c1)C(=O)c1cc(C)ccc1-2',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'design_axis': 'fluorenone_anolyte',
  'comparison_baseline': 'exp_aq_1oxy',
  'hypothesis': 'Low-potential fluorenone anolyte (7-methyl-).',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial anolyte enumeration (EDG-tuned AQ, '
                                   'NDI/PMDI, benzothiadiazoles, quinoxalines, fluorenones) '
                                   'targeting < -1.55 V vs Fc for Tier-1 UMA surrogate '
                                   'pre-screening; all exact grafts remain hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Low-potential fluorenone anolyte (7-methyl-). Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_fl_2o_7ome',
  'name': '2-(4-methylbenzyloxy)-7-methoxy-9H-fluoren-9-one',
  'family': 'fluorenone (n-type)',
  'frag': '[*:1]Oc1ccc2c(c1)C(=O)c1cc(OC)ccc1-2',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'design_axis': 'fluorenone_anolyte',
  'comparison_baseline': 'exp_aq_1oxy',
  'hypothesis': 'Low-potential fluorenone anolyte (7-methoxy-).',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial anolyte enumeration (EDG-tuned AQ, '
                                   'NDI/PMDI, benzothiadiazoles, quinoxalines, fluorenones) '
                                   'targeting < -1.55 V vs Fc for Tier-1 UMA surrogate '
                                   'pre-screening; all exact grafts remain hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Low-potential fluorenone anolyte (7-methoxy-). Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'},
 {'id': 'enum_fl_2o_7nme2',
  'name': '2-(4-methylbenzyloxy)-7-(dimethylamino)-9H-fluoren-9-one',
  'family': 'fluorenone (n-type)',
  'frag': '[*:1]Oc1ccc2c(c1)C(=O)c1cc(N(C)C)ccc1-2',
  'states': [['neu', 0, 1, 0], ['red1', -1, 2, -1], ['red2', -2, 1, -2]],
  'design_axis': 'fluorenone_anolyte',
  'comparison_baseline': 'exp_aq_1oxy',
  'hypothesis': 'Low-potential fluorenone anolyte (7-(dimethylamino)-).',
  'review_priority': 'tier1_uma_screen',
  'provenance': {'type': 'broad analysis-driven 2e expansion (2026-11-26)',
                 'source': 'https://doi.org/10.1039/C7CS00569E',
                 'evidence_scope': 'Systematic combinatorial anolyte enumeration (EDG-tuned AQ, '
                                   'NDI/PMDI, benzothiadiazoles, quinoxalines, fluorenones) '
                                   'targeting < -1.55 V vs Fc for Tier-1 UMA surrogate '
                                   'pre-screening; all exact grafts remain hypotheses.',
                 'measured_for_this_structure': False,
                 'production_qm': False,
                 'exact_grafted_experiment': False,
                 'direct_merrifield_route_verified': False,
                 'parent_metrics_inherited': False,
                 'registration_stage': 'exact structure/state definition; Tier-1 UMA pending'},
  'chemistry_notes': 'Low-potential fluorenone anolyte (7-(dimethylamino)-). Proposed Merrifield '
                     'benzyl-chloride graft; exact synthesis route and cycling stability require '
                     'separate evaluation after Tier-1/2/3 screening.'}]
