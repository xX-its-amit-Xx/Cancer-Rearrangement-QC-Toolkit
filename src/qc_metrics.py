"""
QC metric computation for the Cancer Rearrangement QC Toolkit.

Computes sample-level and batch-level metrics, flags outliers, and assigns
PASS / WARN / FAIL status.
"""

from __future__ import annotations

import logging
from typing import Optional

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.ensemble import IsolationForest
from sklearn.preprocessing import StandardScaler

from src.utils import robust_zscore, categorize_qc

log = logging.getLogger(__name__)

LOW_SUPPORT_THRESHOLD = 5  # supporting reads below this = low-quality event
MIN_MAPQ = 20.0            # mapping quality floor


# ---------------------------------------------------------------------------
# Event-level filters
# ---------------------------------------------------------------------------

def flag_low_quality_events(events: pd.DataFrame) -> pd.DataFrame:
    """Add a boolean 'low_quality' column to the events DataFrame."""
    events = events.copy()
    events["low_quality"] = (
        (events["supporting_reads"] < LOW_SUPPORT_THRESHOLD)
        | (events["mapping_quality"] < MIN_MAPQ)
    )
    return events


# ---------------------------------------------------------------------------
# Sample-level QC metrics
# ---------------------------------------------------------------------------

def compute_sample_metrics(
    events: pd.DataFrame,
    sample_meta: pd.DataFrame,
) -> pd.DataFrame:
    """Aggregate per-sample QC metrics from event-level data."""
    events = flag_low_quality_events(events)

    grp = events.groupby("sample_id")

    # --- Basic counts ---
    total_sv = grp.size().rename("total_rearrangements")

    # --- Event-type fractions ---
    def _etype_frac(etype: str) -> pd.Series:
        counts = grp.apply(lambda g: (g["event_type"] == etype).sum(), include_groups=False)
        return (counts / total_sv).rename(f"{etype}_frac")

    del_frac = _etype_frac("deletion")
    dup_frac = _etype_frac("duplication")
    inv_frac = _etype_frac("inversion")
    tra_frac = _etype_frac("translocation")

    # --- Low-support fraction ---
    low_support_frac = grp.apply(
        lambda g: g["low_quality"].sum() / len(g), include_groups=False
    ).rename("low_support_frac")

    # --- Translocation burden (raw count) ---
    translocation_burden = grp.apply(
        lambda g: (g["event_type"] == "translocation").sum(), include_groups=False
    ).rename("translocation_burden")

    # --- Mean supporting reads ---
    mean_supporting = grp["supporting_reads"].mean().rename("mean_supporting_reads")
    mean_mapq = grp["mapping_quality"].mean().rename("mean_mapping_quality")
    mean_gc = grp["gc_content"].mean().rename("mean_gc_content")

    # Combine
    metrics = pd.concat(
        [
            total_sv,
            del_frac,
            dup_frac,
            inv_frac,
            tra_frac,
            low_support_frac,
            translocation_burden,
            mean_supporting,
            mean_mapq,
            mean_gc,
        ],
        axis=1,
    ).reset_index()

    # Merge with sample metadata
    metrics = sample_meta.merge(metrics, on="sample_id", how="left")
    metrics["total_rearrangements"] = metrics["total_rearrangements"].fillna(0).astype(int)

    # --- Coverage-normalized burden ---
    metrics["coverage_normalized_burden"] = (
        metrics["total_rearrangements"] / metrics["sequencing_depth"]
    )

    return metrics


# ---------------------------------------------------------------------------
# Batch-level artifact enrichment
# ---------------------------------------------------------------------------

def compute_batch_metrics(sample_metrics: pd.DataFrame) -> pd.DataFrame:
    """Compute batch-level summaries and flag artifact-enriched batches."""
    batch_grp = sample_metrics.groupby("batch")

    batch_df = batch_grp.agg(
        n_samples=("sample_id", "count"),
        mean_total_sv=("total_rearrangements", "mean"),
        mean_low_support=("low_support_frac", "mean"),
        mean_translocation=("translocation_burden", "mean"),
        mean_coverage_norm=("coverage_normalized_burden", "mean"),
        median_purity=("purity", "median"),
        median_depth=("sequencing_depth", "median"),
    ).reset_index()

    # Batch artifact score: high low_support_frac relative to others
    batch_df["artifact_zscore"] = robust_zscore(batch_df["mean_low_support"])
    batch_df["artifact_flag"] = batch_df["artifact_zscore"].abs() > 2.0

    return batch_df


# ---------------------------------------------------------------------------
# Outlier detection
# ---------------------------------------------------------------------------

QC_FEATURES = [
    "total_rearrangements",
    "low_support_frac",
    "translocation_burden",
    "coverage_normalized_burden",
    "mean_supporting_reads",
    "mean_mapping_quality",
]


def detect_outliers_robust_zscore(
    sample_metrics: pd.DataFrame,
    threshold: float = 3.5,
) -> pd.DataFrame:
    """Flag samples whose robust z-score exceeds threshold on any QC feature."""
    df = sample_metrics.copy()
    max_rz = pd.Series(0.0, index=df.index)
    for feat in QC_FEATURES:
        rz = robust_zscore(df[feat].fillna(0)).abs()
        max_rz = np.maximum(max_rz, rz)
    df["outlier_score_zscore"] = max_rz
    df["outlier_zscore"] = max_rz > threshold
    return df


def detect_outliers_isolation_forest(
    sample_metrics: pd.DataFrame,
    contamination: float = 0.05,
    seed: int = 42,
) -> pd.DataFrame:
    """Flag samples using Isolation Forest on the joint QC feature space."""
    df = sample_metrics.copy()
    feature_matrix = df[QC_FEATURES].fillna(0).values

    scaler = StandardScaler()
    X = scaler.fit_transform(feature_matrix)

    iso = IsolationForest(contamination=contamination, random_state=seed, n_estimators=200)
    iso.fit(X)
    scores = iso.decision_function(X)  # higher = more normal
    preds = iso.predict(X)             # -1 = outlier, 1 = inlier

    df["outlier_score_iso"] = -scores  # invert so higher = more anomalous
    df["outlier_iso"] = preds == -1
    return df


def assign_qc_status(sample_metrics: pd.DataFrame) -> pd.DataFrame:
    """Assign PASS / WARN / FAIL to each sample based on combined evidence."""
    df = detect_outliers_robust_zscore(sample_metrics)
    df = detect_outliers_isolation_forest(df)

    # Combine flags
    df["combined_outlier_score"] = 0.6 * df["outlier_score_zscore"] + 0.4 * df["outlier_score_iso"]

    def _status(row: pd.Series) -> str:
        if row["outlier_zscore"] and row["outlier_iso"]:
            return "FAIL"
        if row["outlier_zscore"] or row["outlier_iso"]:
            return "WARN"
        if row["low_support_frac"] > 0.20:
            return "WARN"
        return "PASS"

    df["qc_status"] = df.apply(_status, axis=1)
    return df


# ---------------------------------------------------------------------------
# Cross-cancer statistical comparison
# ---------------------------------------------------------------------------

def compare_burden_across_cancer_types(
    sample_metrics: pd.DataFrame,
) -> pd.DataFrame:
    """Kruskal-Wallis test for rearrangement burden differences across cancer types."""
    groups = [
        grp["total_rearrangements"].dropna().values
        for _, grp in sample_metrics.groupby("cancer_type")
    ]
    stat, pvalue = stats.kruskal(*groups)

    result = pd.DataFrame(
        [{"test": "Kruskal-Wallis", "statistic": round(stat, 4), "p_value": round(pvalue, 6)}]
    )
    return result


def pairwise_burden_comparison(
    sample_metrics: pd.DataFrame,
) -> pd.DataFrame:
    """Mann-Whitney U pairwise comparisons between cancer types (Bonferroni corrected)."""
    ctypes = sample_metrics["cancer_type"].unique()
    rows = []
    for i, a in enumerate(ctypes):
        for b in ctypes[i + 1 :]:
            ga = sample_metrics.loc[sample_metrics["cancer_type"] == a, "total_rearrangements"]
            gb = sample_metrics.loc[sample_metrics["cancer_type"] == b, "total_rearrangements"]
            stat, p = stats.mannwhitneyu(ga, gb, alternative="two-sided")
            rows.append({"cancer_type_A": a, "cancer_type_B": b, "U_stat": round(stat, 2), "p_value": round(p, 6)})

    df = pd.DataFrame(rows)
    n_tests = len(df)
    df["p_bonferroni"] = np.minimum(df["p_value"] * n_tests, 1.0).round(6)
    df["significant"] = df["p_bonferroni"] < 0.05
    return df


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

def run_all_qc(
    sample_meta: pd.DataFrame,
    events: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Run the full QC pipeline and return (sample_qc, batch_qc, kw_test, pairwise)."""
    log.info("Computing sample-level QC metrics…")
    sample_metrics = compute_sample_metrics(events, sample_meta)

    log.info("Assigning QC status (robust z-score + Isolation Forest)…")
    sample_qc = assign_qc_status(sample_metrics)

    log.info("Computing batch-level metrics…")
    batch_qc = compute_batch_metrics(sample_qc)

    log.info("Running cross-cancer statistical comparisons…")
    kw_test = compare_burden_across_cancer_types(sample_qc)
    pairwise = pairwise_burden_comparison(sample_qc)

    return sample_qc, batch_qc, kw_test, pairwise
