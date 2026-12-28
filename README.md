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
| Manta baseline (chr21+22, CRAM) | 87.88% | 15.93% | 26.97% |
| ossv `9a71e2d` (chr21+22, CRAM) | 74.29% | 41.60% | 53.33% |
| ossv `9a71e2d` (chr21+22, 30x BAM) | 74.23% | 45.60% | 56.50% |
| ossv `42f2f5c` (chr21+22, 30x BAM) | 74.27% | 45.69% | 56.58% |
| ossv `e80a310` (chr21+22, 30x BAM) | 74.04% | 45.69% | 56.51% |
| ossv `d0ff9d6` (chr21+22, 30x BAM) | 76.18% | 46.04% | 57.39% |
| ossv `7d0a360` (chr21+22, 30x BAM) | 79.21% | 49.43% | 60.88% |
| ossv `2c17a2a` (chr21+22, 30x BAM) | 80.06% | 52.22% | 63.21% |

Held-out chr18 at `df9331e`: 82.41% precision, 40.72% recall and 54.51% F1 (`06c5ce6`: 83.08%, 20.60%, 33.01%).
Insertions of 250 bp or more in tandem repeats are the largest remaining class of missed calls.

COLO829 tumor-normal:
- Whole-genome baseline at `06c5ce6`: 2.52% precision and 72.06% recall (49 of 68 events, 1,899 FPs).
- Single-chromosome fast benchmark (`chr20`, 6 events): `9a71e2d` 4.62% P / 50.00% R (3/6 TP, 62 FP) -> `42f2f5c` 50.00% P / 50.00% R (3/6 TP, 3 FP) -> `e80a310` **85.71% P / 100.00% R** (6/6 TP, 1 FP).
- Unseen chromosome check (`chr15`, 7 events): `e80a310` **70.00% P / 100.00% R** (7/7 TP: 5 BND, 1 DUP, 1 INV; 3 FP).

COLO829 tumor-only:
- Whole-genome baseline at `06c5ce6`: 0.32% precision and 80.88% recall (55 of 68 events; 17,396 FPs, 14,692 germline in normal).
- Single-chromosome fast benchmark (`chr20`, 6 events): `e80a310` 0.58% P / 83.33% R (5/6 TP, 855 FP: ~710 germline, ~145 artifacts).
