# Cervical-cancer target-evidence reanalysis

This repository contains the auditable reconstruction of the RV2.0 cervical-cancer candidate analysis. It evaluates eight **legacy candidates prespecified for re-evaluation** and keeps transcriptomic association, phenotype-matched human genetics, CRISPR dependency/selectivity and exploratory pharmacogenomic evidence separate.

## Scientific boundary

This is a **multiplatform evidence-triangulation study**, not patient-level multi-omics. The archived submission package does not contain TCGA sample-level RNA-seq counts, matched mutation/CNV/methylation matrices, the full DepMap gene-effect matrix, or the complete GDSC drug universe. The repository therefore:

- treats the retained TCGA differential-expression table as an archived processed screen;
- reports stage/age results only as multiplicity recalculation of retained nominal P values;
- treats Open Targets rows as records, not independent colocalization events;
- interprets CDC20 as general essentiality and KRT6A as a single-model signal;
- moves the restricted 46-drug GDSC analysis to exploratory supplementary status;
- excludes LINCS and non-cervical CELLxGENE annotations from primary inference;
- never converts heterogeneous domains into a composite causal score.

## Repository layout

```text
data/archived/       retained source/processed tables used by the audit
data/manifest.csv    provenance, limitations and SHA-256 checksums
analysis/            deterministic analysis and figure code
results/tables/      generated numerical outputs
results/figures/     generated publication figures
manuscript/          journal manuscript and submission documents
supplement/          evidence workbook and audit report
tests/               numerical and claim-regression checks
```

## Reproduce

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python analysis/run_analysis.py
python tests/test_results.py
```

The analysis exits if an input checksum differs from `data/manifest.csv`. Generated outputs are deterministic from the retained files.

## What is required for a true multi-omics extension

`analysis/acquire_tcga_multiomics.R` is a transparent acquisition template for TCGA-CESC RNA counts, methylation, copy-number, mutation and clinical data. It is intentionally not represented as completed analysis. A manuscript may use the term “multi-omics” only after those matched-patient layers have been retrieved, frozen by file identifiers/checksums, analysed, and independently validated.

## Data-use note

Only small retained public-data derivatives are packaged. Users must comply with the original TCGA/GDC, DepMap, GDSC, GTEx, Open Targets, LINCS and CELLxGENE terms. No controlled-access data are included.

## Citation

Repository DOI and final citation: **to be added after Zenodo release**.

## Stage-associated transcriptional-state companion analysis

A separate audited module is available in `stage_analysis/` for the focused stage-expression mini-article. It reuses only the archived `clinical_metadata.csv` and `stage_expression.csv` inputs, corrects the tumour-only stage denominator to 299, recalculates FDR across the 25 retained stage tests, and generates the manuscript stage figures and tables. This module is explicitly **not** a prognostic model because patient-level survival-linked expression is absent from the archived package.

Reproduce it with:

```bash
python stage_analysis/analysis/run_stage_analysis.py
python stage_analysis/tests/test_stage_analysis.py
```
