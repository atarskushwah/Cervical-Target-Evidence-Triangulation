from __future__ import annotations

from pathlib import Path
import hashlib
import json
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np
import pandas as pd

MODULE = Path(__file__).resolve().parents[1]
ROOT = MODULE.parent
ARCHIVED = ROOT / "data" / "archived"
MANIFEST = MODULE / "data" / "manifest.csv"
TABLES = MODULE / "results" / "tables"
FIGURES = MODULE / "results" / "figures"
TABLES.mkdir(parents=True, exist_ok=True)
FIGURES.mkdir(parents=True, exist_ok=True)
STAGES = ["I", "II", "III", "IV"]


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_inputs() -> None:
    manifest = pd.read_csv(MANIFEST)
    for row in manifest.itertuples(index=False):
        path = ROOT / row.repo_path
        if not path.exists():
            raise FileNotFoundError(f"Missing archived input: {path}")
        observed = sha256(path)
        if observed != row.sha256:
            raise RuntimeError(f"Checksum mismatch for {row.repo_path}: expected {row.sha256}, observed {observed}")


def bh(values) -> np.ndarray:
    p = np.asarray(values, float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order]
    adj = np.minimum.accumulate((ranked * n / np.arange(1, n + 1))[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(adj, 1)
    return out


def histology_group(dx: str) -> str:
    s = str(dx).lower()
    if "squamous" in s:
        return "Squamous cell carcinoma"
    if "adenocarcinoma" in s:
        return "Adenocarcinoma"
    return "Other"


def trajectory(row: pd.Series) -> str:
    v = [float(row[f"mean_{s}"]) for s in STAGES]
    if v[0] > v[1] > v[2] > v[3]:
        return "Monotonic decrease"
    if v[0] < v[1] < v[2] < v[3]:
        return "Monotonic increase"
    if v[0] < v[1] < v[2] and v[3] < v[2]:
        return "Stage III peak"
    return "Non-monotonic"


def configure_font() -> str:
    available = {f.name for f in font_manager.fontManager.ttflist}
    if "Times New Roman" in available:
        chosen = "Times New Roman"
    elif "Tinos" in available:
        chosen = "Tinos"
        warnings.warn("Times New Roman not installed; using Tinos fallback in raster figures.")
    else:
        chosen = "Liberation Serif"
        warnings.warn("Times New Roman not installed; using Liberation Serif fallback in raster figures.")
    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": [chosen, "Times New Roman", "Tinos", "Liberation Serif"],
        "font.size": 10,
        "axes.titlesize": 12,
        "axes.labelsize": 10,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "legend.fontsize": 8,
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
    })
    return chosen


def save_figure(fig, stem: str) -> None:
    png = FIGURES / f"{stem}.png"
    svg = FIGURES / f"{stem}.svg"
    fig.savefig(png, dpi=600, bbox_inches="tight")
    fig.savefig(svg, bbox_inches="tight")
    plt.close(fig)
    text = svg.read_text(encoding="utf-8")
    text = text.replace("Tinos", "Times New Roman").replace("Liberation Serif", "Times New Roman")
    svg.write_text(text, encoding="utf-8")


def main() -> None:
    verify_inputs()
    font_used = configure_font()
    clinical = pd.read_csv(ARCHIVED / "clinical_metadata.csv")
    stage = pd.read_csv(ARCHIVED / "stage_expression.csv")

    tumours = clinical.loc[clinical.sample_type.eq("tumour")].copy()
    normals = clinical.loc[clinical.sample_type.eq("normal")].copy()
    staged = tumours.loc[tumours.stage.isin(STAGES)].copy()
    staged_normals = normals.loc[normals.stage.isin(STAGES)].copy()
    tumours["histology_group"] = tumours.primary_dx.map(histology_group)
    staged["histology_group"] = staged.primary_dx.map(histology_group)

    counts = staged.stage.value_counts().reindex(STAGES, fill_value=0)
    hcounts = tumours.histology_group.value_counts()
    cohort_summary = pd.DataFrame([
        {"metric": "all_records", "value": len(clinical)},
        {"metric": "tumours", "value": len(tumours)},
        {"metric": "normals", "value": len(normals)},
        {"metric": "stage_known_tumours", "value": len(staged)},
        {"metric": "stage_missing_tumours", "value": int(tumours.stage.isna().sum())},
        {"metric": "stage_labelled_normals_excluded", "value": len(staged_normals)},
        *[{"metric": f"stage_{s}", "value": int(counts[s])} for s in STAGES],
        {"metric": "squamous_tumours", "value": int(hcounts.get("Squamous cell carcinoma", 0))},
        {"metric": "adenocarcinoma_tumours", "value": int(hcounts.get("Adenocarcinoma", 0))},
    ])

    stage_hist = []
    for s in STAGES:
        sub = staged.loc[staged.stage.eq(s)]
        c = sub.histology_group.value_counts()
        stage_hist.append({
            "FIGO_stage": s,
            "Total": len(sub),
            "Squamous_cell_carcinoma": int(c.get("Squamous cell carcinoma", 0)),
            "Adenocarcinoma": int(c.get("Adenocarcinoma", 0)),
            "Other": int(c.get("Other", 0)),
        })
    stage_hist = pd.DataFrame(stage_hist)

    stage = stage.copy()
    stage["fdr_bh_25"] = bh(stage.spearman_p)
    stage["nominal_p_lt_0_05"] = stage.spearman_p < 0.05
    stage["fdr_lt_0_05"] = stage.fdr_bh_25 < 0.05
    stage["trajectory"] = stage.apply(trajectory, axis=1)
    nominal = stage.loc[stage.nominal_p_lt_0_05].sort_values("spearman_p").copy()

    cohort_summary.to_csv(TABLES / "cohort_summary.csv", index=False)
    stage_hist.to_csv(TABLES / "stage_histology_counts.csv", index=False)
    stage.to_csv(TABLES / "stage_corrected.csv", index=False)
    nominal.to_csv(TABLES / "nominal_stage_signals.csv", index=False)

    summary = {
        "all_records": int(len(clinical)),
        "n_tumour": int(len(tumours)),
        "n_normal": int(len(normals)),
        "n_stage_known_tumour": int(len(staged)),
        "n_stage_missing_tumour": int(tumours.stage.isna().sum()),
        "n_stage_labelled_normal_excluded": int(len(staged_normals)),
        "stage_counts_tumour_only": {s: int(counts[s]) for s in STAGES},
        "histology_counts_tumour": {
            "Squamous cell carcinoma": int(hcounts.get("Squamous cell carcinoma", 0)),
            "Adenocarcinoma": int(hcounts.get("Adenocarcinoma", 0)),
            "Other": int(hcounts.get("Other", 0)),
        },
        "n_stage_tests": int(len(stage)),
        "n_nominal_p_lt_0_05": int(stage.nominal_p_lt_0_05.sum()),
        "n_fdr_lt_0_05": int(stage.fdr_lt_0_05.sum()),
        "minimum_fdr": float(stage.fdr_bh_25.min()),
        "scientific_boundary": "exploratory stage-associated transcriptional-state analysis; not a prognostic model",
        "raster_font_used": font_used,
        "vector_font_request": "Times New Roman",
    }
    (TABLES / "analysis_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    fig, ax = plt.subplots(figsize=(6.8, 4.3))
    x = np.arange(len(STAGES)); bottom = np.zeros(len(STAGES))
    for col, label in [("Squamous_cell_carcinoma", "Squamous cell carcinoma"), ("Adenocarcinoma", "Adenocarcinoma"), ("Other", "Other")]:
        vals = stage_hist[col].to_numpy(); ax.bar(x, vals, bottom=bottom, label=label); bottom += vals
    for i, total in enumerate(stage_hist.Total):
        ax.text(i, float(total) + 2, f"n={int(total)}", ha="center")
    ax.set_xticks(x, STAGES); ax.set_xlabel("FIGO stage"); ax.set_ylabel("Number of tumours")
    ax.set_title("TCGA-CESC tumour cohort with valid FIGO stage"); ax.legend(frameon=False)
    ax.spines[["top", "right"]].set_visible(False); fig.tight_layout()
    save_figure(fig, "Figure1_stage_histology_distribution")

    plot_df = stage.sort_values("spearman_rho").reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(7.4, 7.0)); y = np.arange(len(plot_df))
    non = ~plot_df.nominal_p_lt_0_05.to_numpy(); nom = plot_df.nominal_p_lt_0_05.to_numpy()
    ax.scatter(plot_df.loc[non, "spearman_rho"], y[non], marker="x", s=36, label="P >= 0.05")
    ax.scatter(plot_df.loc[nom, "spearman_rho"], y[nom], marker="o", s=42, label="Nominal P < 0.05")
    ax.axvline(0, lw=0.8, ls="--"); ax.set_yticks(y, plot_df.gene)
    ax.set_xlabel("Spearman correlation with ordered FIGO stage (rho)")
    ax.set_title("Stage association across the archived 25-gene panel"); ax.legend(frameon=False, loc="lower right")
    ax.text(0.02, 0.02, f"No gene remained significant after BH correction (minimum FDR = {stage.fdr_bh_25.min():.3f}).", transform=ax.transAxes, fontsize=9)
    ax.spines[["top", "right"]].set_visible(False); fig.tight_layout()
    save_figure(fig, "Figure2_stage_association_effects")

    traj = nominal.set_index("gene")[[f"mean_{s}" for s in STAGES]].copy()
    z = traj.sub(traj.mean(axis=1), axis=0).div(traj.std(axis=1, ddof=0).replace(0, np.nan), axis=0)
    fig, ax = plt.subplots(figsize=(8.1, 5.0))
    for gene, row in z.iterrows():
        ax.plot(STAGES, row.values, marker="o", lw=1.3, label=gene)
    ax.axhline(0, lw=0.8, ls="--"); ax.set_xlabel("FIGO stage")
    ax.set_ylabel("Within-gene standardized mean expression (z-score)")
    ax.set_title("Expression trajectories of the nine nominal stage-associated genes")
    ax.legend(frameon=False, ncol=3, bbox_to_anchor=(1.02, 1), loc="upper left")
    ax.spines[["top", "right"]].set_visible(False); fig.tight_layout()
    save_figure(fig, "Figure3_nominal_gene_stage_trajectories")

    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
