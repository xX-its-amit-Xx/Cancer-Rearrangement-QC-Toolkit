"""Tests for QC metric computation."""

import numpy as np
import pandas as pd
import pytest

from src.qc_metrics import (
    LOW_SUPPORT_THRESHOLD,
    compare_burden_across_cancer_types,
    compute_batch_metrics,
    compute_sample_metrics,
    flag_low_quality_events,
    pairwise_burden_comparison,
)
from src.simulate_data import generate_rearrangement_events, generate_sample_metadata


@pytest.fixture(scope="module")
def cohort():
    meta = generate_sample_metadata(n_samples=80, seed=42)
    events = generate_rearrangement_events(meta, seed=42)
    return meta, events


@pytest.fixture(scope="module")
def sample_metrics(cohort):
    meta, events = cohort
    return compute_sample_metrics(events, meta)


# ---------------------------------------------------------------------------
# flag_low_quality_events
# ---------------------------------------------------------------------------

class TestFlagLowQualityEvents:
    def test_adds_low_quality_column(self, cohort):
        _, events = cohort
        result = flag_low_quality_events(events)
        assert "low_quality" in result.columns

    def test_low_support_flagged(self):
        df = pd.DataFrame(
            {
                "supporting_reads": [2, 10],
                "mapping_quality": [50.0, 50.0],
                "event_type": ["deletion", "deletion"],
            }
        )
        result = flag_low_quality_events(df)
        assert result.loc[0, "low_quality"] is True or result.loc[0, "low_quality"] == True
        assert result.loc[1, "low_quality"] is False or result.loc[1, "low_quality"] == False

    def test_low_mapq_flagged(self):
        df = pd.DataFrame(
            {
                "supporting_reads": [20, 20],
                "mapping_quality": [10.0, 50.0],
                "event_type": ["deletion", "deletion"],
            }
        )
        result = flag_low_quality_events(df)
        assert result.loc[0, "low_quality"] == True
        assert result.loc[1, "low_quality"] == False

    def test_original_unchanged(self, cohort):
        _, events = cohort
        original_cols = set(events.columns)
        flag_low_quality_events(events)
        assert set(events.columns) == original_cols  # should not modify in place


# ---------------------------------------------------------------------------
# compute_sample_metrics
# ---------------------------------------------------------------------------

class TestComputeSampleMetrics:
    def test_returns_dataframe(self, sample_metrics):
        assert isinstance(sample_metrics, pd.DataFrame)

    def test_one_row_per_sample(self, cohort, sample_metrics):
        meta, _ = cohort
        assert len(sample_metrics) == len(meta)

    def test_required_columns_present(self, sample_metrics):
        expected = {
            "sample_id", "cancer_type", "total_rearrangements",
            "deletion_frac", "duplication_frac", "inversion_frac",
            "translocation_frac", "low_support_frac",
            "translocation_burden", "coverage_normalized_burden",
            "mean_supporting_reads", "mean_mapping_quality",
        }
        assert expected.issubset(set(sample_metrics.columns))

    def test_event_fracs_sum_to_one(self, sample_metrics):
        frac_sum = (
            sample_metrics["deletion_frac"]
            + sample_metrics["duplication_frac"]
            + sample_metrics["inversion_frac"]
            + sample_metrics["translocation_frac"]
        )
        assert np.allclose(frac_sum, 1.0, atol=1e-3)

    def test_low_support_frac_range(self, sample_metrics):
        assert sample_metrics["low_support_frac"].between(0.0, 1.0).all()

    def test_total_rearrangements_positive(self, sample_metrics):
        assert (sample_metrics["total_rearrangements"] > 0).all()

    def test_coverage_normalized_burden_positive(self, sample_metrics):
        assert (sample_metrics["coverage_normalized_burden"] >= 0).all()

    def test_translocation_burden_lte_total(self, sample_metrics):
        assert (sample_metrics["translocation_burden"] <= sample_metrics["total_rearrangements"]).all()


# ---------------------------------------------------------------------------
# compute_batch_metrics
# ---------------------------------------------------------------------------

class TestComputeBatchMetrics:
    def test_returns_dataframe(self, sample_metrics):
        result = compute_batch_metrics(sample_metrics)
        assert isinstance(result, pd.DataFrame)

    def test_one_row_per_batch(self, sample_metrics):
        result = compute_batch_metrics(sample_metrics)
        assert result["batch"].nunique() == len(result)

    def test_has_artifact_flag_column(self, sample_metrics):
        result = compute_batch_metrics(sample_metrics)
        assert "artifact_flag" in result.columns

    def test_artifact_flag_is_boolean(self, sample_metrics):
        result = compute_batch_metrics(sample_metrics)
        assert result["artifact_flag"].dtype == bool or set(result["artifact_flag"].unique()).issubset({True, False})


# ---------------------------------------------------------------------------
# Statistical tests
# ---------------------------------------------------------------------------

class TestStatisticalComparisons:
    def test_kruskal_wallis_returns_df(self, sample_metrics):
        result = compare_burden_across_cancer_types(sample_metrics)
        assert isinstance(result, pd.DataFrame)
        assert "p_value" in result.columns
        assert len(result) == 1

    def test_kruskal_wallis_pvalue_range(self, sample_metrics):
        result = compare_burden_across_cancer_types(sample_metrics)
        assert 0.0 <= result.iloc[0]["p_value"] <= 1.0

    def test_pairwise_comparison_returns_df(self, sample_metrics):
        result = pairwise_burden_comparison(sample_metrics)
        assert isinstance(result, pd.DataFrame)
        assert "p_bonferroni" in result.columns

    def test_pairwise_bonferroni_range(self, sample_metrics):
        result = pairwise_burden_comparison(sample_metrics)
        assert result["p_bonferroni"].between(0.0, 1.0).all()

    def test_pairwise_significant_column_is_boolean(self, sample_metrics):
        result = pairwise_burden_comparison(sample_metrics)
        assert result["significant"].dtype == bool
