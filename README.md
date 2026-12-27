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

The best accepted caller (`06c5ce6`) scored 70.45% precision, 18.45% recall and
29.24% F1 on pooled chr21 and chr22. The supplied Manta baseline scored 87.88%
precision, 15.93% recall and 26.97% F1. The gain in recall came with lower
precision. On the second NovaSeq library, ossv scored 64.53% precision,
18.80% recall and 29.12% F1.
The final held-out chr18 run reproduced the first milestone with 83.08% precision,
20.60% recall and 33.01% F1.

Iteration stopped after 12 consecutive accuracy experiments missed the merge
criteria. Local graph assembly and two-sided evidence checks delivered the
accepted gains. Repeat sizing, mate recruitment, alternative genotyping and
breakpoint reconstruction did not improve enough to merge.

Long insertions remain the main limitation. On development chr20, ossv recovered
only 5 of 217 insertions at least two read lengths long. Fragment linkage could
resolve synthetic branches, but exact seed requirements and repeated sequence
still limited recovery. Comparing assemblies across k-mer sizes recovered eight
missed chr20 alleles and lost three. On pooled chr21 and chr22, that change
cost 3.35 percentage points of precision for 0.26 points of recall.

Whole-genome COLO829 tumor-normal and tumor-only scores are pending. Somatic accuracy remains unknown.
