# Simon (1989) reproduction

This track reproduces the 51 parameter cases reported in:

> Simon R. Optimal two-stage designs for phase II clinical trials. *Controlled Clinical Trials*. 1989;10(1):1–10.

Each case contains an Optimal and a Minimax design, giving 102 design comparisons.

Files:

- `test-cases.csv` — the 51 input cases.
- `published-designs.csv` — values transcribed from the published tables.
- `biostathub-results.csv` — BioStatHub calculation results for the same inputs.
- `comparison.csv` — exact integer comparisons, numerical differences, tolerances, and notes.

The published EN and PET values are rounded. Six comparisons are retained as `DOCUMENTED_DIFFERENCE` because the published value is outside the stated tolerance or is inconsistent with the published design parameters. The discrepancy and its explanation are included in the `notes` column.

The BioStatHub snapshot was generated from the private calculator implementation on 2026-08-04. It is committed so the comparison remains inspectable without requiring the production service.
