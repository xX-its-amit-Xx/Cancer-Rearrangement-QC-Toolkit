# Cancer Rearrangement QC Report

**Generated:** 2026-05-08
**Toolkit:** Cancer Rearrangement QC Toolkit v1.0.0
**Data:** Synthetic cohort — all samples and events are computationally simulated.

---



## 1. Cohort Overview

| Metric | Value |
|--------|-------|
| Total samples | 200 |
| Cancer types | 6 |
| Sequencing batches | 5 |
| Mean purity | 0.654 ± 0.177 |
| Mean ploidy | 2.47 ± 0.59 |
| Mean sequencing depth | 78.3× |
| Total SV events | 5,292 |

### Samples by Cancer Type

| Cancer Type   |   N Samples |
|:--------------|------------:|
| PRAD          |          45 |
| COAD          |          41 |
| LUAD          |          33 |
| GBM           |          31 |
| OV            |          25 |
| BRCA          |          25 |

### Samples by Batch

| Batch   |   N Samples |
|:--------|------------:|
| B1      |          50 |
| B2      |          34 |
| B3      |          41 |
| B4      |          32 |
| B5      |          43 |

> **Note:** All data in this report are entirely synthetic and do not represent any real patient.


## 2. QC Metric Definitions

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


## 3. Flagged Samples

**9** samples received a **FAIL** status; **46** received a **WARN** status.

| sample_id   | cancer_type   | batch   | qc_status   |   total_rearrangements |   low_support_frac |   outlier_score_zscore |   outlier_score_iso |
|:------------|:--------------|:--------|:------------|-----------------------:|-------------------:|-----------------------:|--------------------:|
| S0006       | OV            | B4      | WARN        |                     41 |              0.073 |                   9.45 |              -0     |
| S0187       | LUAD          | B1      | WARN        |                     37 |              0.081 |                   6.97 |              -0.057 |
| S0037       | OV            | B5      | WARN        |                     49 |              0.102 |                   6.07 |              -0.014 |
| S0048       | OV            | B3      | WARN        |                     48 |              0.125 |                   6.07 |              -0.003 |
| S0056       | LUAD          | B4      | WARN        |                     32 |              0.062 |                   5.49 |              -0.089 |
| S0064       | OV            | B1      | WARN        |                     47 |              0     |                   5.06 |              -0.032 |
| S0141       | OV            | B5      | WARN        |                     53 |              0.075 |                   5.06 |              -0.039 |
| S0179       | OV            | B5      | WARN        |                     49 |              0.102 |                   5.01 |              -0.03  |
| S0151       | OV            | B4      | WARN        |                     44 |              0.023 |                   4.72 |              -0.094 |
| S0081       | OV            | B5      | WARN        |                     46 |              0.022 |                   4.38 |              -0.042 |
| S0125       | OV            | B2      | WARN        |                     50 |              0.02  |                   4.38 |              -0.079 |
| S0136       | BRCA          | B5      | WARN        |                     22 |              0.136 |                   4.27 |              -0.093 |
| S0142       | BRCA          | B4      | WARN        |                     22 |              0.045 |                   4.27 |              -0.058 |
| S0095       | OV            | B1      | WARN        |                     46 |              0.022 |                   4.05 |              -0.085 |
| S0146       | OV            | B5      | WARN        |                     42 |              0.048 |                   4.05 |              -0.114 |
| S0200       | OV            | B4      | WARN        |                     50 |              0.04  |                   4.05 |              -0.097 |
| S0150       | LUAD          | B3      | WARN        |                     29 |              0.379 |                   3.93 |              -0.012 |
| S0171       | LUAD          | B1      | WARN        |                     22 |              0.091 |                   3.75 |              -0.12  |
| S0122       | PRAD          | B3      | WARN        |                     14 |              0.286 |                   3.73 |              -0.079 |
| S0046       | OV            | B2      | WARN        |                     49 |              0.061 |                   3.71 |              -0.099 |
| S0077       | BRCA          | B3      | WARN        |                     17 |              0.353 |                   3.59 |              -0.068 |
| S0036       | LUAD          | B1      | WARN        |                     34 |              0.059 |                   3.56 |              -0.101 |
| S0144       | COAD          | B3      | WARN        |                     38 |              0.342 |                   3.45 |              -0.033 |
| S0160       | PRAD          | B3      | WARN        |                      9 |              0.333 |                   3.4  |              -0.011 |
| S0132       | GBM           | B3      | WARN        |                     23 |              0.304 |                   3.28 |              -0.079 |
| S0083       | LUAD          | B3      | WARN        |                     28 |              0.321 |                   3.19 |              -0.064 |
| S0097       | BRCA          | B3      | WARN        |                     19 |              0.316 |                   3.11 |              -0.103 |
| S0044       | COAD          | B3      | WARN        |                     40 |              0.25  |                   3.04 |              -0.048 |
| S0014       | PRAD          | B3      | WARN        |                     13 |              0.308 |                   3.01 |              -0.108 |
| S0033       | LUAD          | B3      | WARN        |                     23 |              0.304 |                   2.97 |              -0.114 |

*Only WARN/FAIL samples are shown above (up to 30 rows). Full table available in `data/processed/sample_qc.csv`.*


## 4. Batch Effect Findings

**1 batch(es) flagged** for elevated artifact rate: B3

### Batch Summary Table

| batch   |   n_samples |   mean_total_sv |   mean_low_support |   mean_translocation |   median_depth |   artifact_zscore | artifact_flag   |
|:--------|------------:|----------------:|-------------------:|---------------------:|---------------:|------------------:|:----------------|
| B1      |          50 |         26.98   |              0.049 |              6.58    |          79.4  |             -0.67 | False           |
| B2      |          34 |         26.5588 |              0.053 |              5.88235 |          81.8  |             -0.47 | False           |
| B3      |          41 |         24.9756 |              0.257 |              6.39024 |          81.9  |             11.06 | True            |
| B4      |          32 |         24.9688 |              0.061 |              5.84375 |          79.55 |              0    | False           |
| B5      |          43 |         28.3023 |              0.091 |              6.97674 |          69.9  |              1.69 | False           |

Batches are flagged if their mean low-support fraction has an absolute robust z-score > 2.0
relative to other batches. Flagged batches should be reviewed for systematic library
preparation artifacts or reagent lot issues.


## 5. Statistical Comparisons

### Kruskal-Wallis Test (Rearrangement Burden Across Cancer Types)

| Statistic | P-value |
|-----------|---------|
| 163.5257 | 0.00e+00 |

**Result:** Significant difference in rearrangement burden across cancer types (p < 0.05).

### Significant Pairwise Comparisons (Bonferroni-corrected, α = 0.05)

| cancer_type_A   | cancer_type_B   |   U_stat |   p_value |   p_bonferroni |
|:----------------|:----------------|---------:|----------:|---------------:|
| LUAD            | PRAD            |   1440.5 |  0        |       0        |
| LUAD            | GBM             |    769   |  0.000541 |       0.008115 |
| LUAD            | COAD            |    218   |  1e-06    |       1.5e-05  |
| LUAD            | OV              |      3   |  0        |       0        |
| LUAD            | BRCA            |    752.5 |  0        |       0        |
| PRAD            | GBM             |    144.5 |  0        |       0        |
| PRAD            | COAD            |      1.5 |  0        |       0        |
| PRAD            | OV              |      0   |  0        |       0        |
| PRAD            | BRCA            |    163.5 |  1e-06    |       1.5e-05  |
| GBM             | COAD            |     36   |  0        |       0        |
| GBM             | OV              |      0   |  0        |       0        |
| COAD            | OV              |     84   |  0        |       0        |
| COAD            | BRCA            |   1025   |  0        |       0        |
| OV              | BRCA            |    625   |  0        |       0        |


## 6. Recommended Follow-Up Checks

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


## 7. Figures

![Rearrangement Burden by Cancer Type](figures/01_burden_by_cancer_type.png)
*Figure: Rearrangement Burden by Cancer Type*

![Event-Type Composition by Cancer Type](figures/02_event_type_stacked.png)
*Figure: Event-Type Composition by Cancer Type*

![Batch Artifact Heatmap](figures/03_batch_artifact_heatmap.png)
*Figure: Batch Artifact Heatmap*

![Sample QC Dashboard](figures/04_sample_qc_dashboard.png)
*Figure: Sample QC Dashboard*

![PCA of QC Features](figures/05_pca_qc_features.png)
*Figure: PCA of QC Features*
