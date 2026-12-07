# Aqueous Merrifield figure data

`figure_data.json` contains the derived results used by the [validation figure generator](../../../scripts/plotting/validation/plot_merrifield_aqueous.py).
The top-level sections hold published comparison rows, the grafted screen, grafting
cycles, and contact-pair sensitivity. `source_sha256` identifies the local campaign
records used by the exporter. Potential fields specify V or mV relative to the
stated convention. Mass-specific capacities use repeat-unit mass without
counterions. Grafting and association energies are in kJ/mol.

See the [aqueous validation report](../../../docs/MERRIFIELD_AQUEOUS_VALIDATION.md)
for measurement conditions and limitations, and the [validation commands](../../../scripts/README.md#aqueous-merrifield-validation)
to regenerate these tables from the saved calculation receipts.
