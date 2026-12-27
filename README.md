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

## HG002 results

| Caller | Precision | Recall | F1 |
|---|---:|---:|---:|
| Manta baseline (chr21+22) | 87.88% | 15.93% | 26.97% |
| ossv `df9331e` (chr21+22) | 74.43% | 39.08% | 51.25% |

Held-out chr18 was last scored at `06c5ce6`: 83.08% precision, 20.60% recall and 33.01% F1.
Insertions of 250 bp or more in tandem repeats are the largest remaining class of missed calls.

Whole-genome COLO829 tumor-normal and tumor-only scores are pending. Somatic accuracy remains unknown.
