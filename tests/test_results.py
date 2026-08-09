from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
T = ROOT / "results" / "tables"

dep = pd.read_csv(T / "dependency_summary.csv").set_index("gene")
assert int(dep.loc["CDC20", "cervical_n_lt_m1"]) == 18
assert float(dep.loc["CDC20", "pancancer_pct_lt_m0_5"]) == 100.0
assert int(dep.loc["KRT6A", "cervical_n_lt_m0_5"]) == 1
assert int(dep.drop(index=["CDC20", "KRT6A"])["cervical_n_lt_m0_5"].sum()) == 0

gen = pd.read_csv(T / "genetic_summary.csv").set_index("gene")
assert int(gen["n_cervical_cin_high_h4"].sum()) == 0
assert int(gen["n_hpv_proxy_high_h4"].sum()) == 16

clin = pd.read_csv(T / "clinical_multiplicity_summary.csv").set_index("analysis")
assert int(clin.loc["stage", "n_fdr_lt_0_05"]) == 0
assert int(clin.loc["age", "n_fdr_lt_0_05"]) == 0

print("All numerical regression tests passed.")
