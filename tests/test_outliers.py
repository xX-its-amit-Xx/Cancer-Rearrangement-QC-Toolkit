"""Tests for outlier detection and QC status assignment."""

import numpy as np
import pandas as pd
import pytest

from src.qc_metrics import (
    assign_qc_status,
    compute_sample_metrics,
    detect_outliers_isolation_forest,
    detect_outliers_robust_zscore,
)
from src.simulate_data import generate_rearrangement_events, generate_sample_metadata
from src.utils import robust_zscore, flag_outliers


@pytest.fixture(scope="module")
def sample_metrics():
    meta = generate_sample_metadata(n_samples=100, seed=77)
    events = generate_rearrangement_events(meta, seed=77)
    return compute_sample_metrics(events, meta)


# ---------------------------------------------------------------------------
# robust_zscore utility
# ---------------------------------------------------------------------------

class TestRobustZscore:
    def test_median_is_zero(self):
        s = pd.Series([1.0, 2.0, 3.0, 4.0, 5.0])
        rz = robust_zscore(s)
        assert abs(rz.median()) < 1e-6

    def test_constant_series_returns_zeros(self):
        s = pd.Series([5.0] * 10)
        rz = robust_zscore(s)
        assert (rz == 0.0).all()

    def test_extreme_outlier_has_high_score(self):
        rng = np.random.default_rng(0)
        # Use values with natural variation so MAD > 0, then add a clear outlier
        base = rng.normal(10.0, 1.0, size=50).tolist()
        s = pd.Series(base + [1000.0])
        rz = robust_zscore(s)
        assert rz.iloc[-1] > 10


# ---------------------------------------------------------------------------
# detect_outliers_robust_zscore
# ---------------------------------------------------------------------------

class TestRobustZscoreOutliers:
    def test_adds_outlier_columns(self, sample_metrics):
        result = detect_outliers_robust_zscore(sample_metrics)
        assert "outlier_score_zscore" in result.columns
        assert "outlier_zscore" in result.columns

    def test_outlier_score_non_negative(self, sample_metrics):
        result = detect_outliers_robust_zscore(sample_metrics)
        assert (result["outlier_score_zscore"] >= 0).all()

    def test_outlier_flag_is_boolean(self, sample_metrics):
        result = detect_outliers_robust_zscore(sample_metrics)
        assert set(result["outlier_zscore"].unique()).issubset({True, False})

    def test_injected_outlier_is_detected(self, sample_metrics):
        modified = sample_metrics.copy()
        modified.loc[modified.index[0], "total_rearrangements"] = 99999
        result = detect_outliers_robust_zscore(modified, threshold=3.5)
        assert result.loc[result.index[0], "outlier_zscore"] == True


# ---------------------------------------------------------------------------
# detect_outliers_isolation_forest
# ---------------------------------------------------------------------------

class TestIsolationForestOutliers:
    def test_adds_iso_columns(self, sample_metrics):
        result = detect_outliers_isolation_forest(sample_metrics)
        assert "outlier_score_iso" in result.columns
        assert "outlier_iso" in result.columns

    def test_iso_flag_proportion_near_contamination(self, sample_metrics):
        contamination = 0.05
        result = detect_outliers_isolation_forest(sample_metrics, contamination=contamination)
        actual_rate = result["outlier_iso"].mean()
        # Within ±3 percentage points
        assert abs(actual_rate - contamination) < 0.03

    def test_reproducible_with_same_seed(self, sample_metrics):
        r1 = detect_outliers_isolation_forest(sample_metrics, seed=1)
        r2 = detect_outliers_isolation_forest(sample_metrics, seed=1)
        pd.testing.assert_series_equal(r1["outlier_iso"], r2["outlier_iso"])


# ---------------------------------------------------------------------------
# assign_qc_status
# ---------------------------------------------------------------------------

class TestAssignQCStatus:
    def test_adds_qc_status_column(self, sample_metrics):
        result = assign_qc_status(sample_metrics)
        assert "qc_status" in result.columns

    def test_valid_status_values(self, sample_metrics):
        result = assign_qc_status(sample_metrics)
        assert set(result["qc_status"].unique()).issubset({"PASS", "WARN", "FAIL"})

    def test_most_samples_pass(self, sample_metrics):
        result = assign_qc_status(sample_metrics)
        pass_rate = (result["qc_status"] == "PASS").mean()
        assert pass_rate > 0.50, f"Expected >50% PASS, got {pass_rate:.1%}"

    def test_combined_outlier_score_present(self, sample_metrics):
        result = assign_qc_status(sample_metrics)
        assert "combined_outlier_score" in result.columns

    def test_fail_implies_both_flags(self, sample_metrics):
        result = assign_qc_status(sample_metrics)
        fails = result[result["qc_status"] == "FAIL"]
        if len(fails) > 0:
            assert (fails["outlier_zscore"] & fails["outlier_iso"]).all()

    def test_high_low_support_frac_gets_warn_or_fail(self, sample_metrics):
        modified = sample_metrics.copy()
        # Force one sample to have very high low_support_frac
        modified.loc[modified.index[0], "low_support_frac"] = 0.95
        result = assign_qc_status(modified)
        status = result.loc[result.index[0], "qc_status"]
        assert status in {"WARN", "FAIL"}
