from pathlib import Path
import json
import math
import pandas as pd

MODULE = Path(__file__).resolve().parents[1]
T = MODULE / "results" / "tables"
F = MODULE / "results" / "figures"

summary = json.loads((T / "analysis_summary.json").read_text(encoding="utf-8"))
assert summary["all_records"] == 309
assert summary["n_tumour"] == 306
assert summary["n_normal"] == 3
assert summary["n_stage_known_tumour"] == 299
assert summary["n_stage_missing_tumour"] == 7
assert summary["n_stage_labelled_normal_excluded"] == 3
assert summary["stage_counts_tumour_only"] == {"I": 162, "II": 69, "III": 46, "IV": 22}
assert summary["histology_counts_tumour"]["Squamous cell carcinoma"] == 258
assert summary["histology_counts_tumour"]["Adenocarcinoma"] == 48
assert summary["n_stage_tests"] == 25
assert summary["n_nominal_p_lt_0_05"] == 9
assert summary["n_fdr_lt_0_05"] == 0
assert math.isclose(summary["minimum_fdr"], 0.07822975096608249, rel_tol=1e-12, abs_tol=1e-12)

stage = pd.read_csv(T / "stage_corrected.csv").set_index("gene")
assert stage.shape[0] == 25
assert bool(stage.loc["PKP1", "nominal_p_lt_0_05"])
assert stage.loc["PKP1", "trajectory"] == "Stage III peak"
assert stage.loc["DES", "trajectory"] == "Monotonic decrease"
assert stage.loc["CNN1", "trajectory"] == "Monotonic decrease"
assert stage.loc["OGN", "trajectory"] == "Non-monotonic"
for gene in ["PKP1", "LGALS7B", "KRT6A", "KRT5", "S100A9", "S100A8"]:
    assert stage.loc[gene, "trajectory"] == "Stage III peak"

nominal = pd.read_csv(T / "nominal_stage_signals.csv")
assert nominal.shape[0] == 9
assert set(nominal.gene) == {"PKP1", "DES", "LGALS7B", "KRT6A", "KRT5", "S100A9", "OGN", "S100A8", "CNN1"}

cohort = pd.read_csv(T / "stage_histology_counts.csv").set_index("FIGO_stage")
assert int(cohort.loc["I", "Total"]) == 162
assert int(cohort.loc["II", "Total"]) == 69
assert int(cohort.loc["III", "Total"]) == 46
assert int(cohort.loc["IV", "Total"]) == 22

for stem in ["Figure1_stage_histology_distribution", "Figure2_stage_association_effects", "Figure3_nominal_gene_stage_trajectories"]:
    assert (F / f"{stem}.png").exists()
    assert (F / f"{stem}.svg").exists()

print("All stage-analysis numerical and claim-boundary tests passed.")
