# ossv

An independent short-read structural variant (SV) caller supporting germline, tumor-only, and tumor-normal somatic calling from BAM and CRAM files.

## Precision-Recall Progress

![ossv Precision-Recall Curve](docs/pr_curve.png)

See [docs/hill-climb-history.md](docs/hill-climb-history.md) and [docs/log.md](docs/log.md) for benchmark results, and [ack.md](ack.md) for literature citations.

## Usage

```bash
cargo build --release
./target/release/ossv --bam sample.cram --ref GRCh38.fa --out calls.vcf [--normal normal.bam] [--region chr20] [--threads 4]
```

On x86-64 the build needs a CPU with AVX2 (2013 or later); remove `.cargo/config.toml` for older ones.

## HG002 results

| Caller | Precision | Recall | F1 |
|---|---:|---:|---:|
| Manta baseline (chr21+22) | 87.88% | 15.93% | 26.97% |
| ossv `a686be0` (chr21+22) | 74.29% | 41.60% | 53.33% |

Held-out chr18 at `df9331e`: 82.41% precision, 40.72% recall and 54.51% F1 (`06c5ce6`: 83.08%, 20.60%, 33.01%).
On a second HG002 library (chr21+22) the same build scores 75.20% precision, 44.04% recall and 55.55% F1.
Insertions of 250 bp or more in tandem repeats are the largest remaining class of missed calls.

COLO829 tumor-normal at `06c5ce6`: 2.52% precision and 72.06% recall (49 of 68 events). Most of the 1,899 false positives are
assembled indels under 500 bp, so somatic calls are not usable yet.

COLO829 tumor-only at `06c5ce6`: 0.32% precision and 80.88% recall (55 of 68 events). Of the 17,396 false positives, 14,692 also have
support in the matched normal, so they are mostly germline; 2,704 do not.
