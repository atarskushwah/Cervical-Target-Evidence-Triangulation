# Cervical-cancer target-evidence reanalysis

This repository is a code-and-data reproducibility deposit for the RV2.0 cervical-cancer candidate reanalysis. It evaluates eight **legacy candidates prespecified for re-evaluation** and keeps transcriptomic association, phenotype-matched human genetics, CRISPR dependency/selectivity and exploratory pharmacogenomic evidence separate.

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
results/figures/     generated analysis figures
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

Only the processed derivatives consumed by the executable analysis are deposited. Complete third-party TCGA/GDC, DepMap, GDSC, GTEx, Open Targets, LINCS and CELLxGENE datasets are not redistributed. Users must obtain source datasets under the providers' current terms. No controlled-access data, manuscript, submission documents, author emails or QA-render files are included.

## Citation

Repository DOI and final citation: **to be added after Zenodo release**.
