"""
Generate a Markdown QC report from processed outputs.

Usage:
    python -m src.make_report [--out reports/qc_report.md]
"""

from __future__ import annotations

import argparse
import logging
from datetime import date
from pathlib import Path

import pandas as pd

from src.utils import data_processed, reports_dir, figures_dir

logging.basicConfig(level=logging.INFO, format="%(levelname)s  %(message)s")
log = logging.getLogger(__name__)

FIGURE_NAMES = [
    ("01_burden_by_cancer_type.png", "Rearrangement Burden by Cancer Type"),
    ("02_event_type_stacked.png", "Event-Type Composition by Cancer Type"),
    ("03_batch_artifact_heatmap.png", "Batch Artifact Heatmap"),
    ("04_sample_qc_dashboard.png", "Sample QC Dashboard"),
    ("05_pca_qc_features.png", "PCA of QC Features"),
]


def _load_processed() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    proc = data_processed()
    sample_qc = pd.read_csv(proc / "sample_qc.csv")
    batch_qc = pd.read_csv(proc / "batch_qc.csv")
    kw_test = pd.read_csv(proc / "kruskal_wallis.csv")
    pairwise = pd.read_csv(proc / "pairwise_burden.csv")
    return sample_qc, batch_qc, kw_test, pairwise


def _figure_tag(filename: str, caption: str, rel_path: str = "figures") -> str:
    return f"![{caption}]({rel_path}/{filename})\n*Figure: {caption}*\n"


def _df_to_md(df: pd.DataFrame, max_rows: int = 20) -> str:
    return df.head(max_rows).to_markdown(index=False)


def _cohort_overview(sample_qc: pd.DataFrame) -> str:
    n = len(sample_qc)
    cancer_counts = sample_qc["cancer_type"].value_counts().reset_index()
    cancer_counts.columns = ["Cancer Type", "N Samples"]
    batch_counts = sample_qc["batch"].value_counts().sort_index().reset_index()
    batch_counts.columns = ["Batch", "N Samples"]

    return f"""## 1. Cohort Overview

| Metric | Value |
|--------|-------|
| Total samples | {n} |
| Cancer types | {sample_qc["cancer_type"].nunique()} |
| Sequencing batches | {sample_qc["batch"].nunique()} |
| Mean purity | {sample_qc["purity"].mean():.3f} ± {sample_qc["purity"].std():.3f} |
| Mean ploidy | {sample_qc["ploidy"].mean():.2f} ± {sample_qc["ploidy"].std():.2f} |
| Mean sequencing depth | {sample_qc["sequencing_depth"].mean():.1f}× |
| Total SV events | {int(sample_qc["total_rearrangements"].sum()):,} |

### Samples by Cancer Type

{_df_to_md(cancer_counts)}

### Samples by Batch

{_df_to_md(batch_counts)}

> **Note:** All data in this report are entirely synthetic and do not represent any real patient.
"""


def _qc_metric_definitions() -> str:
    return """## 2. QC Metric Definitions

| Metric | Description |
|--------|-------------|
| `total_rearrangements` | Total number of SV events detected per sample |
| `deletion_frac` | Fraction of events classified as deletions |
| `duplication_frac` | Fraction of events classified as duplications |
| `inversion_frac` | Fraction of events classified as inversions |
| `translocation_frac` | Fraction of events classified as translocations |
| `low_support_frac` | Fraction of events with < 5 supporting reads OR mapping quality < 20 |
| `translocation_burden` | Raw count of inter-chromosomal translocations |
| `coverage_normalized_burden` | Total SVs divided by mean sequencing depth |
| `mean_supporting_reads` | Mean number of reads supporting each SV call |
| `mean_mapping_quality` | Mean mapping quality of SV-spanning reads |
| `outlier_score_zscore` | Max robust z-score across all QC features |
| `outlier_score_iso` | Anomaly score from Isolation Forest (higher = more anomalous) |
| `qc_status` | PASS / WARN / FAIL — see thresholds below |

### QC Status Thresholds

- **PASS** — no outlier flags from either method; `low_support_frac` ≤ 0.20
- **WARN** — flagged by one method, OR `low_support_frac` > 0.20
- **FAIL** — flagged by both robust z-score (|z| > 3.5) AND Isolation Forest simultaneously
"""


def _flagged_samples(sample_qc: pd.DataFrame) -> str:
    flagged = sample_qc[sample_qc["qc_status"] != "PASS"].sort_values(
        ["qc_status", "outlier_score_zscore"], ascending=[False, False]
    )

    cols = [
        "sample_id", "cancer_type", "batch", "qc_status",
        "total_rearrangements", "low_support_frac",
        "outlier_score_zscore", "outlier_score_iso",
    ]
    flagged_display = flagged[cols].copy()
    flagged_display["low_support_frac"] = flagged_display["low_support_frac"].round(3)
    flagged_display["outlier_score_zscore"] = flagged_display["outlier_score_zscore"].round(2)
    flagged_display["outlier_score_iso"] = flagged_display["outlier_score_iso"].round(3)

    fail_n = (flagged["qc_status"] == "FAIL").sum()
    warn_n = (flagged["qc_status"] == "WARN").sum()

    return f"""## 3. Flagged Samples

**{fail_n}** samples received a **FAIL** status; **{warn_n}** received a **WARN** status.

{_df_to_md(flagged_display, max_rows=30)}

*Only WARN/FAIL samples are shown above (up to 30 rows). Full table available in `data/processed/sample_qc.csv`.*
"""


def _batch_effects(batch_qc: pd.DataFrame) -> str:
    artifact_batches = batch_qc[batch_qc["artifact_flag"]]
    flag_text = (
        f"**{len(artifact_batches)} batch(es) flagged** for elevated artifact rate: "
        + ", ".join(artifact_batches["batch"].tolist())
        if len(artifact_batches) > 0
        else "No batches flagged for artifact enrichment."
    )

    display_cols = [
        "batch", "n_samples", "mean_total_sv", "mean_low_support",
        "mean_translocation", "median_depth", "artifact_zscore", "artifact_flag",
    ]
    batch_display = batch_qc[display_cols].copy()
    batch_display["mean_low_support"] = batch_display["mean_low_support"].round(3)
    batch_display["artifact_zscore"] = batch_display["artifact_zscore"].round(2)

    return f"""## 4. Batch Effect Findings

{flag_text}

### Batch Summary Table

{_df_to_md(batch_display)}

Batches are flagged if their mean low-support fraction has an absolute robust z-score > 2.0
relative to other batches. Flagged batches should be reviewed for systematic library
preparation artifacts or reagent lot issues.
"""


def _statistical_findings(kw_test: pd.DataFrame, pairwise: pd.DataFrame) -> str:
    kw_stat = kw_test.iloc[0]["statistic"]
    kw_p = kw_test.iloc[0]["p_value"]
    sig_pairs = pairwise[pairwise["significant"]]

    return f"""## 5. Statistical Comparisons

### Kruskal-Wallis Test (Rearrangement Burden Across Cancer Types)

| Statistic | P-value |
|-----------|---------|
| {kw_stat:.4f} | {kw_p:.2e} |

{"**Result:** Significant difference in rearrangement burden across cancer types (p < 0.05)." if kw_p < 0.05 else "**Result:** No significant difference detected (p ≥ 0.05)."}

### Significant Pairwise Comparisons (Bonferroni-corrected, α = 0.05)

{_df_to_md(sig_pairs[["cancer_type_A","cancer_type_B","U_stat","p_value","p_bonferroni"]]) if len(sig_pairs) > 0 else "*No significant pairwise differences after Bonferroni correction.*"}
"""


def _recommendations() -> str:
    return """## 6. Recommended Follow-Up Checks

1. **FAIL samples** — Examine raw BAM files for mapping artifacts, PCR duplicates, or
   chimeric alignments; consider re-sequencing if purity is borderline.

2. **Artifact-enriched batches** — Cross-reference library prep dates and reagent lot
   numbers; assess whether QC-failed samples cluster by batch date.

3. **High translocation burden** — Verify that inter-chromosomal events are not driven by
   alignment artifacts near centromeric or repeat-rich regions.

4. **Low-purity samples** — Samples with purity < 0.30 may have inflated low-support
   fractions due to subclonal allele frequency dilution; apply purity-aware thresholds.

5. **Coverage outliers** — Coverage-normalized burden can help distinguish biologically
   hypermutated samples from technical over-calling artifacts.
"""


def _figures_section(fig_dir: Path) -> str:
    lines = ["## 7. Figures\n"]
    for fname, caption in FIGURE_NAMES:
        path = fig_dir / fname
        if path.exists():
            lines.append(_figure_tag(fname, caption))
        else:
            lines.append(f"*Figure not found: {fname}*\n")
    return "\n".join(lines)


def build_report(out_path: Path) -> None:
    sample_qc, batch_qc, kw_test, pairwise = _load_processed()
    fig_dir = figures_dir()

    header = f"""# Cancer Rearrangement QC Report

**Generated:** {date.today().isoformat()}
**Toolkit:** Cancer Rearrangement QC Toolkit v1.0.0
**Data:** Synthetic cohort — all samples and events are computationally simulated.

---

"""

    sections = [
        header,
        _cohort_overview(sample_qc),
        _qc_metric_definitions(),
        _flagged_samples(sample_qc),
        _batch_effects(batch_qc),
        _statistical_findings(kw_test, pairwise),
        _recommendations(),
        _figures_section(fig_dir),
    ]

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text("\n\n".join(sections), encoding="utf-8")
    log.info("Report written → %s", out_path)


def _parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Generate the QC Markdown report.")
    p.add_argument(
        "--out",
        type=str,
        default=str(reports_dir() / "qc_report.md"),
        help="Output Markdown path (default: reports/qc_report.md)",
    )
    return p.parse_args()


def main() -> None:
    args = _parse_args()
    build_report(Path(args.out))
    log.info("Done.")


if __name__ == "__main__":
    main()
