"""Shared utility functions used across the toolkit."""

from __future__ import annotations

from pathlib import Path
from typing import Union

import numpy as np
import pandas as pd


# ---------------------------------------------------------------------------
# Path helpers
# ---------------------------------------------------------------------------

def project_root() -> Path:
    """Return the absolute path to the project root (parent of src/)."""
    return Path(__file__).resolve().parent.parent


def data_raw() -> Path:
    return project_root() / "data" / "raw"


def data_processed() -> Path:
    return project_root() / "data" / "processed"


def reports_dir() -> Path:
    return project_root() / "reports"


def figures_dir() -> Path:
    return reports_dir() / "figures"


# ---------------------------------------------------------------------------
# Statistical helpers
# ---------------------------------------------------------------------------

def robust_zscore(series: pd.Series) -> pd.Series:
    """Median-based robust z-score: (x - median) / (1.4826 * MAD)."""
    median = series.median()
    mad = (series - median).abs().median()
    if mad == 0:
        return pd.Series(np.zeros(len(series)), index=series.index)
    return (series - median) / (1.4826 * mad)


def flag_outliers(
    series: pd.Series,
    threshold: float = 3.5,
) -> pd.Series:
    """Return boolean Series; True where |robust z-score| > threshold."""
    return robust_zscore(series).abs() > threshold


# ---------------------------------------------------------------------------
# Data loading convenience
# ---------------------------------------------------------------------------

def load_raw(
    meta_file: Union[str, Path] = "sample_metadata.csv",
    events_file: Union[str, Path] = "rearrangement_events.csv",
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Load raw CSVs and return (sample_metadata, events) DataFrames."""
    raw = data_raw()
    meta = pd.read_csv(raw / meta_file)
    events = pd.read_csv(raw / events_file)
    return meta, events


def load_processed(filename: str) -> pd.DataFrame:
    return pd.read_csv(data_processed() / filename)


# ---------------------------------------------------------------------------
# Formatting helpers
# ---------------------------------------------------------------------------

def fmt_pct(value: float, decimals: int = 1) -> str:
    return f"{value * 100:.{decimals}f}%"


def categorize_qc(score: float) -> str:
    """Map a numeric outlier score to a QC label."""
    if score < 2.0:
        return "PASS"
    if score < 3.5:
        return "WARN"
    return "FAIL"
