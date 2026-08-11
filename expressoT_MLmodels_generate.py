"""
expresso_compare_models.py
==========================
Statistical comparison of ML models from EXPRESSO LOCOCV results.

LASSO/EXPRESSO-T AUCs come from expresso_all.R output TSVs.
This script loads all model AUC TSVs, runs Wilcoxon signed-rank tests
and bootstrap CIs, and produces a boxplot with significance annotations.

Produces:
  1. Wilcoxon signed-rank tests (each model vs reference) → TSV
  2. Bootstrap confidence intervals for AUC per model     → TSV
  3. AUC boxplot with significance brackets               → PDF + PNG

Usage:
    python expresso_compare_models.py \\
        --results_dir results \\
        --intervention DrugA \\
        --reference lasso \\
        --min_cohort_size 20 \\
        --output_dir figures
"""

import os
import glob
import argparse
import warnings
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon
import matplotlib
matplotlib.use("Agg")  # non-interactive backend for server/cluster use
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore")

# ── Aesthetics ────────────────────────────────────────────────────────────────
MODEL_COLORS = {
    "lasso":      "#4169E1",   # Royal blue
    "rf":         "#2E7D32",   # dark green
    "xgb":        "#F9A825",   # amber
    "svm_rbf":    "#00838F",   # dark cyan
    "svm_linear": "#AD1457",   # dark pink
    "svm":        "#E65100",   # orange
    "knn":        "#558B2F",   # olive green
    "nn":         "#4E342E",   # brown
    "mlp":        "#546E7A",   # blue grey
}

MODEL_LABELS = {
    "lasso":      "EXPRESSO-T",
    "rf":         "Random Forest",
    "xgb":        "XGBoost",
    "svm_rbf":    "SVM (RBF)",
    "svm_linear": "SVM (Linear)",
    "svm":        "SVM",
    "knn":        "KNN",
    "nn":         "Neural Net",
    "mlp":        "Deep MLP",
}

INTERVENTION_LABELS = {
    "ICBmel":      "ICB-melanoma",
    "ICBoth":      "ICB-non-melanoma",
    "trastuzumab": "Trastuzumab",
    "bevacizumab": "Bevacizumab",
    "BRAFi":       "BRAFi",
    "paclitaxel":  "Paclitaxel",
    "cyclophos":   "Chemo-FAC-FEC",
}

plt.rcParams.update({
    "font.family":     "sans-serif",
    "font.sans-serif": ["Arial"],
    "font.size":       24,
    "axes.titlesize":  36,
    "axes.labelsize":  24,
    "figure.dpi":      300,
})


# =============================================================================
# DATA LOADING
# =============================================================================

def load_auc_results(results_dir: str, intervention: str,
                     min_cohort_size: int = 0) -> pd.DataFrame:
    """
    Load all *_AUCs.tsv files for a given intervention and merge into
    a single wide DataFrame: rows = cohorts, columns = models.

    Expected filename format:  <intervention>_LOCOCV_<model>_AUCs.tsv
    e.g.  ICBmel_LOCOCV_lasso_AUCs.tsv
          ICBmel_LOCOCV_rf_AUCs.tsv
    """
    pattern = os.path.join(results_dir, f"{intervention}_LOCOCV_*_AUCs.tsv")
    files   = glob.glob(pattern)

    if not files:
        raise FileNotFoundError(
            f"No AUC files found for intervention '{intervention}' in '{results_dir}'.\n"
            f"Expected pattern: {pattern}"
        )

    frames = []
    for f in sorted(files):
        basename   = os.path.basename(f)
        model_name = basename.replace(f"{intervention}_LOCOCV_", "").replace("_AUCs.tsv", "")

        df = pd.read_csv(f, sep="\t")

        # Drop summary rows (Mean / Median appended by expresso_all.R)
        df = df[~df["cohort"].str.startswith(("Mean", "Median"), na=False)].copy()
        df = df.dropna(subset=["AUC"])

        # Optional cohort-size filter (column present only if cohsize was written)
        if min_cohort_size > 0 and "cohsize" in df.columns:
            df = df[df["cohsize"] >= min_cohort_size]

        df = df.rename(columns={"AUC": model_name})
        frames.append(df[["cohort", model_name]])

    # Outer-join all models on cohort
    merged = frames[0]
    for df in frames[1:]:
        merged = merged.merge(df, on="cohort", how="outer")

    return merged


def get_model_columns(df: pd.DataFrame) -> list:
    """Return model-name columns (exclude cohort and cohsize)."""
    return [c for c in df.columns if c not in ("cohort", "cohsize")]


# =============================================================================
# BOOTSTRAP CONFIDENCE INTERVALS
# =============================================================================

def bootstrap_ci(values: np.ndarray, n_boot: int = 2000,
                 ci: float = 0.95) -> tuple:
    """Bootstrap CI for the mean. Returns (mean, lower, upper)."""
    values = values[~np.isnan(values)]
    if len(values) < 2:
        return float(np.nanmean(values)), np.nan, np.nan

    rng        = np.random.default_rng(42)
    boot_means = np.array([
        np.mean(rng.choice(values, size=len(values), replace=True))
        for _ in range(n_boot)
    ])
    alpha = (1 - ci) / 2
    return (
        float(np.mean(values)),
        float(np.percentile(boot_means, 100 * alpha)),
        float(np.percentile(boot_means, 100 * (1 - alpha))),
    )


# =============================================================================
# WILCOXON TESTS + BOOTSTRAP STATS TABLE
# =============================================================================

def run_wilcoxon_tests(df: pd.DataFrame, reference: str = "lasso",
                       n_boot: int = 2000) -> pd.DataFrame:
    """
    Paired Wilcoxon signed-rank test: each model vs reference.
    Only uses cohorts where both models have non-NaN AUC.
    """
    models = get_model_columns(df)
    if reference not in models:
        raise ValueError(
            f"Reference model '{reference}' not found. Available: {models}"
        )

    ref_aucs = df[reference].values
    rows     = []

    for model in models:
        model_aucs = df[model].values
        mask       = ~np.isnan(ref_aucs) & ~np.isnan(model_aucs)
        r          = ref_aucs[mask]
        m          = model_aucs[mask]
        n_pairs    = int(mask.sum())

        mean_ref, ci_lo_ref, ci_hi_ref = bootstrap_ci(r, n_boot)
        mean_mod, ci_lo_mod, ci_hi_mod = bootstrap_ci(m, n_boot)
        delta = mean_mod - mean_ref

        if model == reference or n_pairs < 2:
            stat, p = np.nan, np.nan
        else:
            try:
                stat, p = wilcoxon(r, m, alternative="two-sided")
            except Exception:
                stat, p = np.nan, np.nan

        if   np.isnan(p):  sig = "—"
        elif p < 0.001:    sig = "***"
        elif p < 0.01:     sig = "**"
        elif p < 0.05:     sig = "*"
        else:              sig = "ns"

        rows.append({
            "model":                    model,
            "label":                    MODEL_LABELS.get(model, model),
            "n_cohorts":                n_pairs,
            "mean_AUC":                 round(mean_mod,  4),
            "CI_lower":                 round(ci_lo_mod, 4),
            "CI_upper":                 round(ci_hi_mod, 4),
            f"mean_{reference}_AUC":    round(mean_ref,  4),
            "delta_AUC":                round(delta,     4),
            "wilcoxon_stat":            round(stat, 4) if not np.isnan(stat) else np.nan,
            "p_value":                  round(p,    4) if not np.isnan(p)    else np.nan,
            "significance":             sig,
        })

    return pd.DataFrame(rows).sort_values("mean_AUC", ascending=False)


# =============================================================================
# BOXPLOT WITH SIGNIFICANCE ANNOTATIONS
# =============================================================================

def plot_boxplot(df: pd.DataFrame, reference: str, stats_df: pd.DataFrame,
                 intervention: str, output_dir: str):
    """AUC boxplot per model with Wilcoxon significance labels."""
    models = get_model_columns(df)

    # Sort models by mean AUC descending
    means  = [df[m].mean() for m in models]
    order  = np.argsort(means)[::-1]
    models = [models[i] for i in order]

    labels = [MODEL_LABELS.get(m, m)     for m in models]
    colors = [MODEL_COLORS.get(m, "#999999") for m in models]
    data   = [df[m].dropna().values      for m in models]

    fig, ax = plt.subplots(figsize=(max(8, len(models) * 1.2), 6))

    bp = ax.boxplot(
        data,
        patch_artist=True,
        medianprops=dict(color="black", linewidth=2),
        whiskerprops=dict(linewidth=1.2, color="black"),
        capprops=dict(linewidth=1.2, color="black"),
        flierprops=dict(marker="o", markersize=4, alpha=0.5),
        boxprops=dict(linewidth=1.2, edgecolor="black"),
        widths=0.6,
    )

    for patch, color in zip(bp["boxes"], colors):
        patch.set_facecolor(color)
        patch.set_alpha(0.75)
        patch.set_edgecolor("black")
        patch.set_linewidth(1.2)

    # Jitter points
    for i, (vals, color) in enumerate(zip(data, colors), start=1):
        x = np.random.normal(i, 0.07, size=len(vals))
        ax.scatter(x, vals, alpha=0.5, s=18, color="black", zorder=3)

    # Random-chance reference line
    ax.axhline(0.5, color="gray", linestyle="--", linewidth=1, alpha=0.7)

    # Thicker border on reference model box
    if reference in models:
        ref_idx = models.index(reference)
        bp["boxes"][ref_idx].set_linewidth(2.5)
        bp["boxes"][ref_idx].set_edgecolor("black")

    ax.set_xticks(range(1, len(models) + 1))
    ax.set_xticklabels(labels, rotation=30, ha="right")
    ax.set_ylabel("ROC-AUC")
    ax.set_title(INTERVENTION_LABELS.get(intervention, intervention),
                 loc="left", fontsize=30)
    ax.set_ylim(0, 1.15)
    ax.spines["top"].set_visible(True)
    ax.spines["right"].set_visible(True)

    # Mean AUC value above each box
    y_max = max(np.nanmax(d) if len(d) > 0 else 0 for d in data)
    for i, vals in enumerate(data, start=1):
        ax.text(i, y_max + 0.02, f"{np.nanmean(vals):.2f}",
                ha="center", va="bottom", fontsize=14, color="black")

    # Significance stars above mean labels
    for i, model in enumerate(models, start=1):
        if model == reference:
            continue
        row = stats_df[stats_df["model"] == model]
        if row.empty:
            continue
        sig = row["significance"].values[0]
        if sig not in ("—", "ns"):
            ax.text(i, y_max + 0.09, sig,
                    ha="center", va="bottom", fontsize=14, color="black")

    plt.tight_layout()
    out = os.path.join(output_dir, f"{intervention}_boxplot_AUC.pdf")
    plt.savefig(out, bbox_inches="tight")
    plt.savefig(out.replace(".pdf", ".png"), bbox_inches="tight", dpi=150)
    plt.close()
    print(f"  Saved: {out}")


# =============================================================================
# MAIN
# =============================================================================

def run_comparison(
    results_dir:    str,
    intervention:   str,
    reference:      str = "lasso",
    min_cohort_size: int = 0,
    output_dir:     str = "figures",
    n_boot:         int = 2000,
):
    os.makedirs(output_dir, exist_ok=True)

    print(f"\n{'='*60}")
    print(f"EXPRESSO Model Comparison: {intervention}")
    print(f"Reference model  : {reference}")
    print(f"Min cohort size  : {min_cohort_size}")
    print(f"Bootstrap iters  : {n_boot}")
    print(f"{'='*60}")

    # Load AUC TSVs (one per model, produced by expresso_all.R and other runners)
    print("\nLoading AUC results...")
    df     = load_auc_results(results_dir, intervention, min_cohort_size)
    models = get_model_columns(df)
    print(f"  Models found : {models}")
    print(f"  Cohorts      : {len(df)}  (after size filter >= {min_cohort_size})")

    # Wilcoxon tests + bootstrap CIs
    print("\nRunning Wilcoxon tests and bootstrap CIs...")
    stats_df  = run_wilcoxon_tests(df, reference=reference, n_boot=n_boot)
    stats_out = os.path.join(output_dir, f"{intervention}_model_stats.tsv")
    stats_df.to_csv(stats_out, sep="\t", index=False)
    print(f"\n  Statistical summary saved: {stats_out}")
    print(f"\n{stats_df.to_string(index=False)}\n")

    # Boxplot
    print("Generating boxplot...")
    plot_boxplot(df, reference, stats_df, intervention, output_dir)

    print(f"\nAll outputs saved to: {output_dir}/")


# =============================================================================
# CLI
# =============================================================================

def parse_args():
    parser = argparse.ArgumentParser(
        description="Statistical comparison of EXPRESSO ML model AUCs"
    )
    parser.add_argument("--results_dir",      required=True,
                        help="Directory containing <intervention>_LOCOCV_<model>_AUCs.tsv files")
    parser.add_argument("--intervention",     required=True,
                        help="Drug/intervention name matching output file prefix")
    parser.add_argument("--reference",        default="lasso",
                        help="Reference model for Wilcoxon test (default: lasso)")
    parser.add_argument("--min_cohort_size",  type=int, default=0,
                        help="Minimum cohort size to include (default: 0 = all)")
    parser.add_argument("--output_dir",       default="figures",
                        help="Directory for outputs (default: figures/)")
    parser.add_argument("--n_boot",           type=int, default=2000,
                        help="Bootstrap iterations for CI (default: 2000)")
    return parser.parse_args()


if __name__ == "__main__":
    args = parse_args()
    run_comparison(
        results_dir=args.results_dir,
        intervention=args.intervention,
        reference=args.reference,
        min_cohort_size=args.min_cohort_size,
        output_dir=args.output_dir,
        n_boot=args.n_boot,
    )



