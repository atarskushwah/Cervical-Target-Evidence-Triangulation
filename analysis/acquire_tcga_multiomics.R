# Acquisition template; this script has not been executed in the archived reanalysis.
# Freeze Bioconductor/R versions and record GDC file UUIDs before using its outputs.
suppressPackageStartupMessages({
  library(TCGAbiolinks)
  library(SummarizedExperiment)
})

project <- "TCGA-CESC"
out_dir <- file.path("data", "external", "gdc")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

query_rna <- GDCquery(project = project,
                      data.category = "Transcriptome Profiling",
                      data.type = "Gene Expression Quantification",
                      workflow.type = "STAR - Counts",
                      sample.type = c("Primary Tumor", "Solid Tissue Normal"))
GDCdownload(query_rna, directory = out_dir)
rna <- GDCprepare(query_rna, directory = out_dir)
saveRDS(rna, file.path(out_dir, "TCGA_CESC_STAR_counts.rds"))

# Add separately versioned queries for methylation, masked copy-number segments,
# somatic mutation and clinical endpoints. Do not merge samples until aliquot,
# case and sample-type identifiers have been audited.
