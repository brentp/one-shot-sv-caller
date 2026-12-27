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
