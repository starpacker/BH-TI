### Phase5: rigorous full-continuum D2 coefficient subtarget

The source and numerical proof are documented in
`theory/phase5/CORRELATED_CONTINUUM_D2_CERTIFICATION.md`.
The exact full-source canonical Gauss campaign is
`data/raw/p5/D2_main_gauss_campaign_v1` (278 completed profiles). The frozen
2450-cell positive norm selection is
`data/raw/p5/D2_main_parent_selection_v1/selection_manifest.json`.
Actual complex cells run from the immutable implementation snapshot, with
16 process workers, degree6 and384-bit Arb arithmetic:

```bash
PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src OPENBLAS_NUM_THREADS=1 python src/p5_main_complex_campaign.py --selection data/raw/p5/D2_main_parent_selection_v1/selection_manifest.json --outdir /tmp/D2_main_complex_cells_replay --workers 16 --degree 6
```

Each cell stores all cyclic/horizon/infinity error metadata and profile
hashes. Every uncomputed or failed cell keeps a positive complete-source
bound. Complete nonparent/repeated-history corrections and cross coefficients
are in `data/raw/p5/D2_main_actual_corrections_v1/certificate.json` and
`data/raw/p5/D2_cross_actual_coefficients_v1/certificate.json` respectively.
The final aggregator verifies the whole lineage and sums all error sources:

```bash
PYTHONPATH=/liuyutian/BH_TI/tools/python-phase4:src OPENBLAS_NUM_THREADS=1 python src/p5_d2_complete_coefficients.py --selection data/raw/p5/D2_main_parent_selection_v1/selection_manifest.json --cells data/raw/p5/D2_main_complex_cells_v1 --corrections data/raw/p5/D2_main_actual_corrections_v1/certificate.json --cross data/raw/p5/D2_cross_actual_coefficients_v1/certificate.json --outdir /tmp/D2_complete_coefficients_replay
```

No coefficient-only result awards the independent waveform/whole Phase5 gate.

The original REPRODUCE.md remains byte-for-byte frozen because the Phase4
snapshot regression verifies its SHA. These additive Phase5 commands live
here until the final Phase5 evidence packaging resolves that documentation
binding explicitly; no historical verification has been bypassed.
