"""
CLI entry point: run the full QC pipeline.

Usage:
    python -m src.run_qc [--data-dir DATA_DIR] [--out-dir OUT_DIR]
"""

from __future__ import annotations

import argparse
import logging
from pathlib import Path

import pandas as pd

from src.qc_metrics import run_all_qc
from src.utils import data_raw, data_processed
from src.visualization import generate_all_figures, figures_dir

logging.basicConfig(level=logging.INFO, format="%(levelname)s  %(message)s")
log = logging.getLogger(__name__)


def _parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Run the Cancer Rearrangement QC pipeline.")
    p.add_argument(
        "--data-dir",
        type=str,
        default=str(data_raw()),
        help="Directory containing raw CSVs (default: data/raw)",
    )
    p.add_argument(
        "--out-dir",
        type=str,
        default=str(data_processed()),
        help="Directory for processed outputs (default: data/processed)",
    )
    p.add_argument(
        "--figures-dir",
        type=str,
        default=str(figures_dir()),
        help="Directory for figure outputs (default: reports/figures)",
    )
    p.add_argument("--seed", type=int, default=42)
    return p.parse_args()


def main() -> None:
    args = _parse_args()
    raw_dir = Path(args.data_dir)
    out_dir = Path(args.out_dir)
    fig_dir = Path(args.figures_dir)

    # -----------------------------------------------------------------------
    # Load raw data
    # -----------------------------------------------------------------------
    log.info("Loading raw data from %s …", raw_dir)
    sample_meta = pd.read_csv(raw_dir / "sample_metadata.csv")
    events = pd.read_csv(raw_dir / "rearrangement_events.csv")
    log.info("  %d samples, %d events", len(sample_meta), len(events))

    # -----------------------------------------------------------------------
    # Run QC metrics
    # -----------------------------------------------------------------------
    sample_qc, batch_qc, kw_test, pairwise = run_all_qc(sample_meta, events)

    # -----------------------------------------------------------------------
    # Save processed outputs
    # -----------------------------------------------------------------------
    out_dir.mkdir(parents=True, exist_ok=True)

    sample_qc_path = out_dir / "sample_qc.csv"
    batch_qc_path = out_dir / "batch_qc.csv"
    kw_path = out_dir / "kruskal_wallis.csv"
    pairwise_path = out_dir / "pairwise_burden.csv"

    sample_qc.to_csv(sample_qc_path, index=False)
    batch_qc.to_csv(batch_qc_path, index=False)
    kw_test.to_csv(kw_path, index=False)
    pairwise.to_csv(pairwise_path, index=False)

    log.info("Saved sample QC table  → %s", sample_qc_path)
    log.info("Saved batch QC table   → %s", batch_qc_path)
    log.info("Saved Kruskal-Wallis   → %s", kw_path)
    log.info("Saved pairwise tests   → %s", pairwise_path)

    # -----------------------------------------------------------------------
    # Generate figures
    # -----------------------------------------------------------------------
    log.info("Generating publication-style figures …")
    paths = generate_all_figures(sample_qc, fig_dir)
    log.info("Generated %d figures in %s", len(paths), fig_dir)

    # -----------------------------------------------------------------------
    # Summary to console
    # -----------------------------------------------------------------------
    status_counts = sample_qc["qc_status"].value_counts()
    log.info("")
    log.info("=== QC Summary ===")
    log.info("  Total samples : %d", len(sample_qc))
    log.info("  Total events  : %d", len(events))
    for status in ["PASS", "WARN", "FAIL"]:
        n = status_counts.get(status, 0)
        log.info("  %-6s        : %d (%.1f%%)", status, n, 100 * n / len(sample_qc))

    artifact_batches = batch_qc.loc[batch_qc["artifact_flag"], "batch"].tolist()
    if artifact_batches:
        log.info("  Artifact-enriched batches: %s", ", ".join(artifact_batches))
    else:
        log.info("  No artifact-enriched batches detected.")

    log.info("Done.")


if __name__ == "__main__":
    main()
