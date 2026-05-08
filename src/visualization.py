"""
Publication-style visualizations for the Cancer Rearrangement QC Toolkit.

All figures are saved to reports/figures/ as high-resolution PNGs.
"""

from __future__ import annotations

import logging
from pathlib import Path

import matplotlib
matplotlib.use("Agg")  # non-interactive backend for headless environments
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.gridspec import GridSpec
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

from src.utils import figures_dir

log = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# Aesthetics
# ---------------------------------------------------------------------------

PALETTE_CANCER = {
    "LUAD": "#4E79A7",
    "BRCA": "#F28E2B",
    "COAD": "#E15759",
    "GBM": "#76B7B2",
    "PRAD": "#59A14F",
    "OV": "#EDC948",
}

PALETTE_EVENT = {
    "deletion": "#d62728",
    "duplication": "#2ca02c",
    "inversion": "#1f77b4",
    "translocation": "#ff7f0e",
}

STATUS_COLORS = {"PASS": "#2ca02c", "WARN": "#ff7f0e", "FAIL": "#d62728"}

plt.rcParams.update(
    {
        "figure.dpi": 150,
        "savefig.dpi": 150,
        "font.family": "DejaVu Sans",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.labelsize": 11,
        "axes.titlesize": 12,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "legend.fontsize": 9,
    }
)


def _save(fig: plt.Figure, name: str, out_dir: Path) -> Path:
    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / name
    fig.savefig(path, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    log.info("Saved figure → %s", path)
    return path


# ---------------------------------------------------------------------------
# 1. Rearrangement burden by cancer type
# ---------------------------------------------------------------------------

def plot_burden_by_cancer_type(
    sample_qc: pd.DataFrame,
    out_dir: Path | None = None,
) -> Path:
    out_dir = out_dir or figures_dir()
    fig, ax = plt.subplots(figsize=(9, 5))

    order = (
        sample_qc.groupby("cancer_type")["total_rearrangements"]
        .median()
        .sort_values(ascending=False)
        .index.tolist()
    )
    colors = [PALETTE_CANCER.get(c, "#888888") for c in order]

    sns.boxplot(
        data=sample_qc,
        x="cancer_type",
        y="total_rearrangements",
        hue="cancer_type",
        order=order,
        palette=PALETTE_CANCER,
        width=0.55,
        flierprops={"marker": "o", "markersize": 3, "alpha": 0.5},
        legend=False,
        ax=ax,
    )
    sns.stripplot(
        data=sample_qc,
        x="cancer_type",
        y="total_rearrangements",
        hue="cancer_type",
        order=order,
        palette=PALETTE_CANCER,
        alpha=0.35,
        size=3,
        jitter=True,
        legend=False,
        ax=ax,
    )

    ax.set_xlabel("Cancer Type")
    ax.set_ylabel("Total Rearrangements per Sample")
    ax.set_title("Structural Variant Burden by Cancer Type")
    ax.yaxis.grid(True, linestyle="--", alpha=0.5)
    ax.set_axisbelow(True)

    return _save(fig, "01_burden_by_cancer_type.png", out_dir)


# ---------------------------------------------------------------------------
# 2. Event-type stacked bar chart
# ---------------------------------------------------------------------------

def plot_event_type_stacked(
    sample_qc: pd.DataFrame,
    out_dir: Path | None = None,
) -> Path:
    out_dir = out_dir or figures_dir()

    etype_cols = ["deletion_frac", "duplication_frac", "inversion_frac", "translocation_frac"]
    label_map = {
        "deletion_frac": "Deletion",
        "duplication_frac": "Duplication",
        "inversion_frac": "Inversion",
        "translocation_frac": "Translocation",
    }

    mean_fracs = (
        sample_qc.groupby("cancer_type")[etype_cols].mean().reset_index()
    )
    order = (
        sample_qc.groupby("cancer_type")["total_rearrangements"]
        .median()
        .sort_values(ascending=False)
        .index.tolist()
    )
    mean_fracs = mean_fracs.set_index("cancer_type").loc[order]

    fig, ax = plt.subplots(figsize=(9, 5))
    bottom = np.zeros(len(mean_fracs))
    colors_list = list(PALETTE_EVENT.values())

    for col, color in zip(etype_cols, colors_list):
        vals = mean_fracs[col].values
        ax.bar(mean_fracs.index, vals, bottom=bottom, color=color, label=label_map[col], width=0.6)
        bottom += vals

    ax.set_xlabel("Cancer Type")
    ax.set_ylabel("Mean Event-Type Fraction")
    ax.set_title("Event-Type Composition by Cancer Type")
    ax.set_ylim(0, 1.05)
    ax.yaxis.grid(True, linestyle="--", alpha=0.5)
    ax.set_axisbelow(True)
    ax.legend(loc="upper right", framealpha=0.9)

    return _save(fig, "02_event_type_stacked.png", out_dir)


# ---------------------------------------------------------------------------
# 3. Batch artifact heatmap
# ---------------------------------------------------------------------------

def plot_batch_artifact_heatmap(
    sample_qc: pd.DataFrame,
    out_dir: Path | None = None,
) -> Path:
    out_dir = out_dir or figures_dir()

    metric_cols = [
        "mean_low_support",
        "mean_total_sv",
        "mean_translocation",
        "mean_coverage_norm",
    ]
    label_map = {
        "mean_low_support": "Low-Support\nFraction",
        "mean_total_sv": "Mean Total\nSVs",
        "mean_translocation": "Mean Transloc.\nBurden",
        "mean_coverage_norm": "Coverage-Norm.\nBurden",
    }

    batch_metrics = sample_qc.groupby("batch").agg(
        mean_low_support=("low_support_frac", "mean"),
        mean_total_sv=("total_rearrangements", "mean"),
        mean_translocation=("translocation_burden", "mean"),
        mean_coverage_norm=("coverage_normalized_burden", "mean"),
    ).reset_index()

    heatmap_data = batch_metrics.set_index("batch")[metric_cols].copy()
    # Z-score normalize each column for visual comparability
    heatmap_z = (heatmap_data - heatmap_data.mean()) / (heatmap_data.std() + 1e-9)
    heatmap_z.columns = [label_map[c] for c in heatmap_z.columns]

    fig, ax = plt.subplots(figsize=(8, 4))
    sns.heatmap(
        heatmap_z,
        annot=True,
        fmt=".2f",
        cmap="RdYlGn_r",
        center=0,
        linewidths=0.5,
        ax=ax,
        cbar_kws={"label": "Z-score"},
    )
    ax.set_title("Batch-Level QC Metric Heatmap (Z-scored)")
    ax.set_ylabel("Batch")
    ax.set_xlabel("")

    return _save(fig, "03_batch_artifact_heatmap.png", out_dir)


# ---------------------------------------------------------------------------
# 4. Sample QC dashboard
# ---------------------------------------------------------------------------

def plot_sample_qc_dashboard(
    sample_qc: pd.DataFrame,
    out_dir: Path | None = None,
) -> Path:
    out_dir = out_dir or figures_dir()

    fig = plt.figure(figsize=(14, 10))
    gs = GridSpec(2, 3, figure=fig, hspace=0.45, wspace=0.35)

    status_colors = [STATUS_COLORS[s] for s in sample_qc["qc_status"]]

    # --- Panel A: low_support_frac vs total_rearrangements ---
    ax1 = fig.add_subplot(gs[0, 0])
    ax1.scatter(
        sample_qc["total_rearrangements"],
        sample_qc["low_support_frac"],
        c=status_colors,
        s=18,
        alpha=0.7,
        edgecolors="none",
    )
    ax1.axhline(0.20, color="orange", linestyle="--", linewidth=1, label="Warn threshold")
    ax1.set_xlabel("Total Rearrangements")
    ax1.set_ylabel("Low-Support Fraction")
    ax1.set_title("A: Low-Quality Event Rate")
    ax1.legend(fontsize=7)

    # --- Panel B: coverage_normalized_burden by cancer type ---
    ax2 = fig.add_subplot(gs[0, 1])
    order = sample_qc.groupby("cancer_type")["coverage_normalized_burden"].median().sort_values(ascending=False).index
    sns.boxplot(
        data=sample_qc,
        x="cancer_type",
        y="coverage_normalized_burden",
        hue="cancer_type",
        order=order,
        palette=PALETTE_CANCER,
        width=0.55,
        flierprops={"marker": "o", "markersize": 2},
        legend=False,
        ax=ax2,
    )
    ax2.set_xlabel("Cancer Type")
    ax2.set_ylabel("SV Burden / Depth")
    ax2.set_title("B: Coverage-Normalized Burden")
    ax2.tick_params(axis="x", labelsize=7)

    # --- Panel C: QC status pie ---
    ax3 = fig.add_subplot(gs[0, 2])
    status_counts = sample_qc["qc_status"].value_counts()
    wedge_colors = [STATUS_COLORS[s] for s in status_counts.index]
    ax3.pie(
        status_counts.values,
        labels=status_counts.index,
        colors=wedge_colors,
        autopct="%1.1f%%",
        startangle=140,
        textprops={"fontsize": 9},
    )
    ax3.set_title("C: QC Status Distribution")

    # --- Panel D: mapping quality distribution ---
    ax4 = fig.add_subplot(gs[1, 0])
    for status, grp in sample_qc.groupby("qc_status"):
        ax4.hist(
            grp["mean_mapping_quality"],
            bins=20,
            alpha=0.6,
            color=STATUS_COLORS[status],
            label=status,
            density=True,
        )
    ax4.set_xlabel("Mean Mapping Quality")
    ax4.set_ylabel("Density")
    ax4.set_title("D: Mapping Quality by QC Status")
    ax4.legend()

    # --- Panel E: batch low-support fraction violin ---
    ax5 = fig.add_subplot(gs[1, 1])
    batch_order = sorted(sample_qc["batch"].unique())
    sns.violinplot(
        data=sample_qc,
        x="batch",
        y="low_support_frac",
        hue="batch",
        order=batch_order,
        palette="Set2",
        inner="box",
        legend=False,
        ax=ax5,
    )
    ax5.set_xlabel("Batch")
    ax5.set_ylabel("Low-Support Fraction")
    ax5.set_title("E: Batch Low-Support Distribution")

    # --- Panel F: outlier score distribution ---
    ax6 = fig.add_subplot(gs[1, 2])
    ax6.hist(
        sample_qc["outlier_score_zscore"],
        bins=30,
        color="#4E79A7",
        edgecolor="white",
        alpha=0.85,
    )
    ax6.axvline(3.5, color="red", linestyle="--", linewidth=1.2, label="FAIL threshold")
    ax6.axvline(2.0, color="orange", linestyle="--", linewidth=1.2, label="WARN threshold")
    ax6.set_xlabel("Outlier Score (Robust Z-score)")
    ax6.set_ylabel("# Samples")
    ax6.set_title("F: Outlier Score Distribution")
    ax6.legend(fontsize=7)

    # Legend for status colors
    handles = [mpatches.Patch(color=v, label=k) for k, v in STATUS_COLORS.items()]
    fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=9, title="QC Status", bbox_to_anchor=(0.5, -0.01))

    fig.suptitle("Sample QC Dashboard — Cancer Rearrangement Cohort", fontsize=14, fontweight="bold", y=1.01)

    return _save(fig, "04_sample_qc_dashboard.png", out_dir)


# ---------------------------------------------------------------------------
# 5. PCA of sample-level QC features
# ---------------------------------------------------------------------------

def plot_pca_qc_features(
    sample_qc: pd.DataFrame,
    out_dir: Path | None = None,
) -> Path:
    out_dir = out_dir or figures_dir()

    features = [
        "total_rearrangements",
        "low_support_frac",
        "translocation_burden",
        "coverage_normalized_burden",
        "mean_supporting_reads",
        "mean_mapping_quality",
        "mean_gc_content",
        "purity",
        "ploidy",
        "sequencing_depth",
    ]

    X = sample_qc[features].fillna(0).values
    X_scaled = StandardScaler().fit_transform(X)

    pca = PCA(n_components=2, random_state=42)
    coords = pca.fit_transform(X_scaled)
    ev = pca.explained_variance_ratio_

    fig, axes = plt.subplots(1, 2, figsize=(13, 5))

    # --- Left: colored by cancer type ---
    ax = axes[0]
    for ctype, color in PALETTE_CANCER.items():
        mask = sample_qc["cancer_type"] == ctype
        ax.scatter(coords[mask, 0], coords[mask, 1], c=color, label=ctype, s=20, alpha=0.75, edgecolors="none")
    ax.set_xlabel(f"PC1 ({ev[0]*100:.1f}%)")
    ax.set_ylabel(f"PC2 ({ev[1]*100:.1f}%)")
    ax.set_title("PCA of QC Features — by Cancer Type")
    ax.legend(markerscale=1.5, fontsize=8)

    # --- Right: colored by QC status ---
    ax = axes[1]
    for status, color in STATUS_COLORS.items():
        mask = sample_qc["qc_status"] == status
        ax.scatter(coords[mask, 0], coords[mask, 1], c=color, label=status, s=20, alpha=0.75, edgecolors="none")
    ax.set_xlabel(f"PC1 ({ev[0]*100:.1f}%)")
    ax.set_ylabel(f"PC2 ({ev[1]*100:.1f}%)")
    ax.set_title("PCA of QC Features — by QC Status")
    ax.legend(markerscale=1.5, fontsize=8)

    fig.tight_layout()
    return _save(fig, "05_pca_qc_features.png", out_dir)


# ---------------------------------------------------------------------------
# Run all figures
# ---------------------------------------------------------------------------

def generate_all_figures(
    sample_qc: pd.DataFrame,
    out_dir: Path | None = None,
) -> list[Path]:
    out_dir = out_dir or figures_dir()
    paths = [
        plot_burden_by_cancer_type(sample_qc, out_dir),
        plot_event_type_stacked(sample_qc, out_dir),
        plot_batch_artifact_heatmap(sample_qc, out_dir),
        plot_sample_qc_dashboard(sample_qc, out_dir),
        plot_pca_qc_features(sample_qc, out_dir),
    ]
    return paths
