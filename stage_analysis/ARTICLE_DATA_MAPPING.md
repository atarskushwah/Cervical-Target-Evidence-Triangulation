# Article-to-pipeline mapping

This file prevents manuscript numbers from drifting away from executable outputs.

| Article element | Pipeline source |
|---|---|
| 306 tumours / 3 normals | `results/tables/cohort_summary.csv` |
| 299 stage-known tumours | `results/tables/cohort_summary.csv` |
| FIGO I=162, II=69, III=46, IV=22 | `results/tables/stage_histology_counts.csv` |
| 258 squamous / 48 adenocarcinoma tumours | `results/tables/cohort_summary.csv` |
| 9/25 nominal stage associations | `results/tables/analysis_summary.json` |
| 0/25 at FDR<0.05 | `results/tables/analysis_summary.json` |
| minimum FDR 0.07823 | `results/tables/analysis_summary.json` |
| PKP1 stage-III peak | `results/tables/stage_corrected.csv` |
| DES monotonic decline | `results/tables/stage_corrected.csv` |
| Figure 1 | `results/figures/Figure1_stage_histology_distribution.*` |
| Figure 2 | `results/figures/Figure2_stage_association_effects.*` |
| Figure 3 | `results/figures/Figure3_nominal_gene_stage_trajectories.*` |

## Hard claim boundary

No article text should report a Cox hazard ratio, Kaplan-Meier result, C-index, time-dependent AUC, recurrence model or "validated prognostic signature" from this module. Those outputs do not exist in the archived input package.
