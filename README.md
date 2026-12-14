# Enhancer_synergy

Analysis code for Bauman et al, including CRISPRi screens, power analyses, enhancer MPRA, and ENCODE-rE2G modeling.

- `Screen1/`
- `Screen2/`
- `MPRA/`
- `ENCODE_rE2G/`: enhancer–enhancer contact features for ENCODE-rE2G (see `ENCODE_rE2G/README.md`)

Large data files (pipeline outputs, matrices) are not in this repo; scripts take
their locations as command-line flags (or a per-screen `config.yaml`). Small
reference inputs live in each screen's `reference/` folder.

See each folder's README for more details.
