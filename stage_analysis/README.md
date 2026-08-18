# Stage-associated transcriptional-state module

This module is the reproducible analysis companion for the focused cervical-cancer mini-article:

> **Stage-Associated Transcriptional Reprogramming in Cervical Cancer Reveals Nonlinear Epithelial-Inflammatory and Stromal Expression States**

It is designed to live inside the existing `Cervical-Target-Evidence-Triangulation` repository and reuses only two archived inputs already deposited in that repository:

- `data/archived/clinical_metadata.csv`
- `data/archived/stage_expression.csv`

No GWAS/MR, Open Targets, DepMap, GDSC, LINCS, CELLxGENE or age-stratified results are consumed by this module because those data do not establish stage-wise progression or prognosis.

## Scientific boundary

This is an **audited stage-associated transcriptional-state analysis**, not a prognostic model.

The archived `stage_expression.csv` contains stage-level means and Spearman tests for 25 prespecified genes. It does not contain patient-level expression linked to PFI, OS, DSS or recurrence. Therefore the pipeline:

- corrects the tumour-only stage denominator;
- recalculates Benjamini-Hochberg FDR across all 25 stage tests;
- identifies nominal stage signals without promoting them to validated biomarkers;
- classifies four-stage mean-expression trajectories descriptively;
- audits broad histology by stage;
- generates manuscript-ready tables and figures;
- does **not** fit Kaplan-Meier curves, Cox models or a prognostic signature.

## Key locked audit result

The correct tumour-only cohort is:

- 306 tumours total;
- 299 tumours with valid FIGO I-IV stage;
- Stage I: 162;
- Stage II: 69;
- Stage III: 46;
- Stage IV: 22;
- 7 tumours with missing stage.

The previously quoted total of 302 stage-labelled samples included three solid-tissue normal records that retained the source patient's stage label.

Across the 25 stage tests, 9 have nominal `P < 0.05`, but **0/25** meet `BH FDR < 0.05`; the minimum FDR is approximately `0.07823`.

## Reproduce

From the repository root:

```bash
python stage_analysis/analysis/run_stage_analysis.py
python stage_analysis/tests/test_stage_analysis.py
```

The script verifies SHA-256 checksums for the two archived inputs before analysis and writes deterministic outputs to:

```text
stage_analysis/results/tables/
stage_analysis/results/figures/
```

## Figure typography

The plotting code requests **Times New Roman**. If that font is unavailable in a Linux CI runner, it falls back to a Times-compatible serif so the workflow remains executable. Editable SVG output keeps vector text and is the preferred source for final journal typography adjustment on a workstation with Times New Roman installed.

## Files produced

- `cohort_summary.csv`
- `stage_histology_counts.csv`
- `stage_corrected.csv`
- `nominal_stage_signals.csv`
- `analysis_summary.json`
- `Figure1_stage_histology_distribution.{png,svg}`
- `Figure2_stage_association_effects.{png,svg}`
- `Figure3_nominal_gene_stage_trajectories.{png,svg}`

## Prognostic extension

A separate prognostic paper requires reacquisition of patient-level TCGA-CESC expression linked to standardized outcomes and independent validation. See `PROGNOSTIC_EXTENSION_REQUIREMENTS.md`.
