# Requirements for a future prognostic extension

The present archived inputs are insufficient for a validated prognostic signature. The following must be added before any survival or clinical-prediction claim is made.

## Required patient-level inputs

1. TCGA-CESC RNA-seq counts or a frozen normalized patient-level expression matrix.
2. Patient identifiers mapped unambiguously to clinical records.
3. Standardized survival outcomes, preferably progression-free interval as the primary endpoint and overall survival as a secondary endpoint.
4. FIGO stage, age and histology for multivariable adjustment.
5. Tumour-purity estimates where available.
6. Optional HPV/subtype variables if sufficiently complete.

## Prespecified analysis

- Primary stage comparison: FIGO I-II versus III-IV.
- Secondary analyses: ordered I-IV, I versus II-IV, and histology-restricted sensitivity analyses.
- Genome-wide differential expression with multiplicity control.
- Univariable and multivariable Cox models using continuous expression.
- Proportional-hazards diagnostics.
- Penalized Cox model development inside nested/repeated resampling.
- Comparison of clinical, molecular and combined models.
- Harrell C-index, time-dependent discrimination, calibration and prediction error.
- Independent recurrence validation using a locked gene set and coefficients.

## Claim boundary

Do not call the current 25-gene archived analysis a "prognostic signature". It supports exploratory stage-associated transcriptional-state hypotheses only.
