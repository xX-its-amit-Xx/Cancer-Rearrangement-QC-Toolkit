"""
Synthetic cohort generator for cancer structural rearrangement QC studies.

Produces two CSV files:
  data/raw/sample_metadata.csv  — one row per tumor sample
  data/raw/rearrangement_events.csv — one row per SV event

All data are entirely synthetic and do not represent any real patient.
"""

from __future__ import annotations

import argparse
import logging
import random
from pathlib import Path

import numpy as np
import pandas as pd

logging.basicConfig(level=logging.INFO, format="%(levelname)s  %(message)s")
log = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

CANCER_TYPES = ["LUAD", "BRCA", "COAD", "GBM", "PRAD", "OV"]
CHROMOSOMES = [str(i) for i in range(1, 23)] + ["X"]
EVENT_TYPES = ["deletion", "duplication", "inversion", "translocation"]

# Per-cancer-type rearrangement burden (mean events per sample)
CANCER_BURDEN = {
    "LUAD": 28,
    "BRCA": 18,
    "COAD": 35,
    "GBM": 22,
    "PRAD": 14,
    "OV": 45,
}

# Event-type probability weights per cancer type
CANCER_EVENT_WEIGHTS = {
    "LUAD": [0.35, 0.25, 0.20, 0.20],
    "BRCA": [0.30, 0.30, 0.15, 0.25],
    "COAD": [0.40, 0.20, 0.20, 0.20],
    "GBM": [0.25, 0.35, 0.20, 0.20],
    "PRAD": [0.20, 0.40, 0.20, 0.20],
    "OV": [0.30, 0.20, 0.15, 0.35],
}

# Batches — batch B3 is deliberately artifact-enriched (higher low-quality events)
BATCHES = ["B1", "B2", "B3", "B4", "B5"]
BATCH_ARTIFACT_RATES = {"B1": 0.05, "B2": 0.06, "B3": 0.25, "B4": 0.07, "B5": 0.08}

CHROM_LENGTHS = {
    "1": 248_956_422, "2": 242_193_529, "3": 198_295_559, "4": 190_214_555,
    "5": 181_538_259, "6": 170_805_979, "7": 159_345_973, "8": 145_138_636,
    "9": 138_394_717, "10": 133_797_422, "11": 135_086_622, "12": 133_275_309,
    "13": 114_364_328, "14": 107_043_718, "15": 101_991_189, "16": 90_338_345,
    "17": 83_257_441, "18": 80_373_285, "19": 58_617_616, "20": 64_444_167,
    "21": 46_709_983, "22": 50_818_468, "X": 156_040_895,
}


# ---------------------------------------------------------------------------
# Sample metadata
# ---------------------------------------------------------------------------

def _library_prep_dates(n: int, rng: np.random.Generator) -> list[str]:
    """Generate library prep dates spanning ~18 months."""
    base = pd.Timestamp("2022-01-01")
    offsets = rng.integers(0, 540, size=n)
    return [(base + pd.Timedelta(days=int(d))).strftime("%Y-%m-%d") for d in offsets]


def generate_sample_metadata(
    n_samples: int = 200,
    seed: int = 42,
) -> pd.DataFrame:
    """Return a DataFrame with one row per synthetic tumor sample."""
    rng = np.random.default_rng(seed)
    random.seed(seed)

    sample_ids = [f"S{i:04d}" for i in range(1, n_samples + 1)]
    cancer_types = rng.choice(CANCER_TYPES, size=n_samples, replace=True).tolist()

    # Assign batches; roughly balance but allow some skew
    batch_weights = [0.20, 0.20, 0.20, 0.20, 0.20]
    batches = rng.choice(BATCHES, size=n_samples, p=batch_weights, replace=True).tolist()

    purity = np.clip(rng.normal(0.65, 0.18, size=n_samples), 0.15, 0.98)
    ploidy = np.clip(rng.normal(2.5, 0.6, size=n_samples), 1.5, 5.0)
    seq_depth = np.clip(rng.normal(80, 30, size=n_samples), 20, 180)

    df = pd.DataFrame(
        {
            "sample_id": sample_ids,
            "cancer_type": cancer_types,
            "purity": np.round(purity, 3),
            "ploidy": np.round(ploidy, 2),
            "sequencing_depth": np.round(seq_depth, 1),
            "batch": batches,
            "library_prep_date": _library_prep_dates(n_samples, rng),
        }
    )
    return df


# ---------------------------------------------------------------------------
# Rearrangement events
# ---------------------------------------------------------------------------

def _random_breakpoint(chrom: str, rng: np.random.Generator) -> int:
    return int(rng.integers(1_000_000, CHROM_LENGTHS[chrom] - 1_000_000))


def _make_events_for_sample(
    sample_id: str,
    cancer_type: str,
    batch: str,
    seq_depth: float,
    rng: np.random.Generator,
) -> list[dict]:
    """Generate all SV events for a single sample."""
    mean_burden = CANCER_BURDEN[cancer_type]
    n_events = max(1, int(rng.poisson(mean_burden)))

    event_weights = CANCER_EVENT_WEIGHTS[cancer_type]
    artifact_rate = BATCH_ARTIFACT_RATES[batch]

    events = []
    for _ in range(n_events):
        etype = rng.choice(EVENT_TYPES, p=event_weights)

        chr1 = rng.choice(CHROMOSOMES)
        bp1 = _random_breakpoint(chr1, rng)

        # For non-translocations chr2 == chr1
        if etype == "translocation":
            chr2 = rng.choice([c for c in CHROMOSOMES if c != chr1])
        else:
            chr2 = chr1

        bp2 = _random_breakpoint(chr2, rng)

        # Artifact events (batch B3): low support, low mapping quality
        is_artifact = rng.random() < artifact_rate
        if is_artifact:
            supporting = int(rng.integers(1, 5))
            split = int(rng.integers(0, 3))
            discord = int(rng.integers(1, 4))
            mapq = float(np.clip(rng.normal(15, 8), 0, 60))
        else:
            supporting = int(rng.integers(5, 80))
            split = int(rng.integers(3, int(supporting * 0.8) + 4))
            discord = int(rng.integers(2, int(supporting * 0.6) + 3))
            mapq = float(np.clip(rng.normal(52, 6), 20, 60))

        local_cov = float(np.clip(rng.normal(seq_depth, seq_depth * 0.15), 5, seq_depth * 2))
        gc = float(np.clip(rng.normal(0.50, 0.10), 0.20, 0.80))

        events.append(
            {
                "sample_id": sample_id,
                "chromosome_1": chr1,
                "breakpoint_1": bp1,
                "chromosome_2": chr2,
                "breakpoint_2": bp2,
                "event_type": etype,
                "supporting_reads": supporting,
                "split_reads": split,
                "discordant_pairs": discord,
                "local_coverage": round(local_cov, 1),
                "mapping_quality": round(mapq, 1),
                "gc_content": round(gc, 3),
            }
        )
    return events


def generate_rearrangement_events(
    sample_metadata: pd.DataFrame,
    seed: int = 42,
) -> pd.DataFrame:
    """Return a DataFrame with all simulated SV events for the cohort."""
    rng = np.random.default_rng(seed)
    all_events: list[dict] = []

    for _, row in sample_metadata.iterrows():
        sample_events = _make_events_for_sample(
            sample_id=row["sample_id"],
            cancer_type=row["cancer_type"],
            batch=row["batch"],
            seq_depth=row["sequencing_depth"],
            rng=rng,
        )
        all_events.extend(sample_events)

    df = pd.DataFrame(all_events)
    df.insert(0, "event_id", [f"EV{i:06d}" for i in range(1, len(df) + 1)])
    return df


# ---------------------------------------------------------------------------
# I/O
# ---------------------------------------------------------------------------

def save_data(
    sample_meta: pd.DataFrame,
    events: pd.DataFrame,
    out_dir: Path,
) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    meta_path = out_dir / "sample_metadata.csv"
    events_path = out_dir / "rearrangement_events.csv"
    sample_meta.to_csv(meta_path, index=False)
    events.to_csv(events_path, index=False)
    log.info("Saved %d samples → %s", len(sample_meta), meta_path)
    log.info("Saved %d events  → %s", len(events), events_path)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def _parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Generate synthetic cancer rearrangement cohort data.")
    p.add_argument("--n-samples", type=int, default=200, help="Number of tumor samples (default: 200)")
    p.add_argument("--seed", type=int, default=42, help="Random seed (default: 42)")
    p.add_argument("--out-dir", type=str, default="data/raw", help="Output directory (default: data/raw)")
    return p.parse_args()


def main() -> None:
    args = _parse_args()
    log.info("Generating synthetic cohort: n_samples=%d, seed=%d", args.n_samples, args.seed)

    sample_meta = generate_sample_metadata(n_samples=args.n_samples, seed=args.seed)
    events = generate_rearrangement_events(sample_meta, seed=args.seed)

    save_data(sample_meta, events, Path(args.out_dir))
    log.info("Done.")


if __name__ == "__main__":
    main()
