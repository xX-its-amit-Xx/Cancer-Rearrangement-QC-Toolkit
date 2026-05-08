"""Tests for synthetic data generation."""

import pandas as pd
import pytest

from src.simulate_data import (
    CANCER_TYPES,
    EVENT_TYPES,
    generate_rearrangement_events,
    generate_sample_metadata,
)


# ---------------------------------------------------------------------------
# Sample metadata tests
# ---------------------------------------------------------------------------

class TestGenerateSampleMetadata:
    def test_returns_dataframe(self):
        df = generate_sample_metadata(n_samples=10, seed=0)
        assert isinstance(df, pd.DataFrame)

    def test_row_count(self):
        df = generate_sample_metadata(n_samples=50, seed=1)
        assert len(df) == 50

    def test_required_columns(self):
        df = generate_sample_metadata(n_samples=5, seed=2)
        expected = {
            "sample_id", "cancer_type", "purity", "ploidy",
            "sequencing_depth", "batch", "library_prep_date",
        }
        assert expected.issubset(set(df.columns))

    def test_sample_ids_unique(self):
        df = generate_sample_metadata(n_samples=100, seed=3)
        assert df["sample_id"].nunique() == 100

    def test_cancer_types_valid(self):
        df = generate_sample_metadata(n_samples=200, seed=4)
        assert set(df["cancer_type"].unique()).issubset(set(CANCER_TYPES))

    def test_purity_range(self):
        df = generate_sample_metadata(n_samples=100, seed=5)
        assert df["purity"].between(0.0, 1.0).all()

    def test_ploidy_range(self):
        df = generate_sample_metadata(n_samples=100, seed=6)
        assert (df["ploidy"] >= 1.0).all()
        assert (df["ploidy"] <= 6.0).all()

    def test_sequencing_depth_positive(self):
        df = generate_sample_metadata(n_samples=50, seed=7)
        assert (df["sequencing_depth"] > 0).all()

    def test_reproducible_with_same_seed(self):
        df1 = generate_sample_metadata(n_samples=20, seed=99)
        df2 = generate_sample_metadata(n_samples=20, seed=99)
        pd.testing.assert_frame_equal(df1, df2)

    def test_different_seed_produces_different_data(self):
        df1 = generate_sample_metadata(n_samples=20, seed=1)
        df2 = generate_sample_metadata(n_samples=20, seed=2)
        assert not df1["cancer_type"].equals(df2["cancer_type"])

    def test_library_prep_date_parseable(self):
        df = generate_sample_metadata(n_samples=10, seed=8)
        pd.to_datetime(df["library_prep_date"])  # should not raise


# ---------------------------------------------------------------------------
# Rearrangement events tests
# ---------------------------------------------------------------------------

class TestGenerateRearrangementEvents:
    @pytest.fixture
    def small_meta(self):
        return generate_sample_metadata(n_samples=20, seed=42)

    def test_returns_dataframe(self, small_meta):
        df = generate_rearrangement_events(small_meta, seed=42)
        assert isinstance(df, pd.DataFrame)

    def test_has_events(self, small_meta):
        df = generate_rearrangement_events(small_meta, seed=42)
        assert len(df) > 0

    def test_required_columns(self, small_meta):
        df = generate_rearrangement_events(small_meta, seed=42)
        expected = {
            "event_id", "sample_id", "chromosome_1", "breakpoint_1",
            "chromosome_2", "breakpoint_2", "event_type",
            "supporting_reads", "split_reads", "discordant_pairs",
            "local_coverage", "mapping_quality", "gc_content",
        }
        assert expected.issubset(set(df.columns))

    def test_event_types_valid(self, small_meta):
        df = generate_rearrangement_events(small_meta, seed=42)
        assert set(df["event_type"].unique()).issubset(set(EVENT_TYPES))

    def test_event_ids_unique(self, small_meta):
        df = generate_rearrangement_events(small_meta, seed=42)
        assert df["event_id"].nunique() == len(df)

    def test_supporting_reads_positive(self, small_meta):
        df = generate_rearrangement_events(small_meta, seed=42)
        assert (df["supporting_reads"] > 0).all()

    def test_gc_content_range(self, small_meta):
        df = generate_rearrangement_events(small_meta, seed=42)
        assert df["gc_content"].between(0.0, 1.0).all()

    def test_mapping_quality_range(self, small_meta):
        df = generate_rearrangement_events(small_meta, seed=42)
        assert df["mapping_quality"].between(0.0, 60.0).all()

    def test_all_samples_have_events(self, small_meta):
        df = generate_rearrangement_events(small_meta, seed=42)
        assert set(df["sample_id"].unique()) == set(small_meta["sample_id"])

    def test_translocation_uses_different_chromosomes(self, small_meta):
        df = generate_rearrangement_events(small_meta, seed=42)
        tras = df[df["event_type"] == "translocation"]
        if len(tras) > 0:
            assert (tras["chromosome_1"] != tras["chromosome_2"]).all()

    def test_non_translocation_uses_same_chromosome(self, small_meta):
        df = generate_rearrangement_events(small_meta, seed=42)
        non_tra = df[df["event_type"] != "translocation"]
        if len(non_tra) > 0:
            assert (non_tra["chromosome_1"] == non_tra["chromosome_2"]).all()
