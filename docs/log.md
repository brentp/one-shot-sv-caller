commit-id,idea evaluated,precision,recall,benchmark
58fde1a,Initial ossv v0 (CIGAR + SA split + discordant PE + opposing-clip consensus),60.41,10.44,HG002
6a30b1a,Local de Bruijn graph haplotype assembly + read-to-haplotype validation (50-800bp DEL/INS),61.29,18.80,HG002
06c5ce6,Precision overhaul: templated INS reconstruction + two-sided MAPQ/PE validation + VNTR DUP filtering,70.45,18.45,HG002
b0f5a37,REJECTED: Opposing-clip DEL + single-sided clip + multi-indel CIGAR (subsumed by DBG assembly; +0.78pp R / -2.30pp P on top of A+B),68.15,19.23,HG002
ff99b0e,REJECTED: Repeat dosage and fragment sizing admitted extra false positives without recall gain,69.73,18.45,HG002
b427d95,REJECTED: Regional discordant mate recruitment recovered one truth event at excessive precision cost,69.83,18.54,HG002
32f6efe,REJECTED: Assembly shortcuts with looser early stop added a false positive at unchanged recall (high-depth gate inactive),70.21,18.45,HG002
60c7fe4,EXPERIMENT ONLY: Scratch reuse and scoring shortcuts matched main accuracy and reduced chr20 interval CPU time from 38.4s to 28.0s,70.45,18.45,HG002
4026995,REJECTED: Sequence-resolved tandem duplications added a false positive without recall gain and risk losing the second breakend,70.21,18.45,HG002
eb972a7,REJECTED: Capped diploid read likelihoods gained only 0.17 points of recall and showed insertion length bias,70.45,18.62,HG002
fdc6a72,REJECTED: Extending both insertion flanks from a single seed pair left pooled scores unchanged,70.45,18.45,HG002
6de9a49,REJECTED: Preassembly repeat depth and fragment spans added false positives without recall gain,69.97,18.45,HG002
a44d2f8,REJECTED: Comparing short insertion alleles within one k-mer size gained only 0.24 points of precision at unchanged recall,70.69,18.45,HG002
43f157b,REJECTED: Anchored unmapped mate consensus and independent bridge validation left pooled scores unchanged,70.45,18.45,HG002
dca0228,REJECTED: Fragment linkage resolved synthetic forks but restrictive junction seeding limited recovery and pooled scores were unchanged,70.45,18.45,HG002
414df78,REJECTED: Comparing assemblies across k-mer sizes gained 0.26 points of recall but lost 3.35 points of precision,67.10,18.71,HG002
c5c4d70,Recruit mates genome-wide and assemble dispersed and novel insertions from both flanks with donor-copy gap fill,72.21,23.32,HG002
df9331e,Assemble diploid haplotype pairs over whole repeats and choose them with a fragment likelihood,74.43,39.08,HG002
475ec22,REJECTED: Repeat copy-number genotyper added only 0.61 points of recall on top of diploid repeat assembly (alone on c5c4d70 it reached 73.36/28.89),74.35,39.69,HG002
3eb68cb,REJECTED: Length of repeat insertions over 250 bp is not predictable from depth/clips/mates (50% within 0.7 vs 43% for a constant guess; median locus has 15% of allele k-mers); caller unchanged and gate not rerun,74.43,39.08,HG002
06c5ce6,Baseline for tumor-normal (49 of 68 events; 1899 FPs mostly assembled indels under 500 bp that the matched-normal check misses),2.52,72.06,COLO829-TN
f835efb,REJECTED: Completeness of repeat alleles (crossing fragments + k-mer excess) separates truncated calls (AUC 0.76) but is redundant with fragment support; chr19+20 76.19/40.58 vs 76.22/40.53; gate not rerun,74.43,39.08,HG002
f95f875,REJECTED: Read tail trimming and a softer foreign-fragment likelihood gained 0.5 points of recall on chr19+20 but lost precision and recall on the gate,72.33,38.38,HG002
a686be0,Recruit reads for long insertions in up to 6 rounds and try sites with clips on one flank,74.29,41.60,HG002
06c5ce6,Baseline for tumor-only (55 of 68 events; 17396 FPs of which 14692 have support in the matched normal and 2704 do not),0.32,80.88,COLO829-TO
3b27dab,REJECTED (below gate; +0.75 P and +0.70 R): Exact joins with incremental contig growth and sites opened by facing anchor clusters; its incremental growth halves insertion CPU and is offered to the run time work,75.04,42.30,HG002
9a71e2d,Optimization round (tiles; faster repeat assembly; bounded insertion rounds at high depth); calls unchanged on chr21+22,74.29,41.60,HG002
9a71e2d,Fast-eval baseline on HG002 30x BAM chr21+22 (3m59s; 481 TP-comp 167 FP 524 TP-base 625 FN),74.23,45.60,HG002
9a71e2d,Fast-eval baseline on COLO829 chr20 TN (3/6 TP 62 FP; 7m09s),4.62,50.00,COLO829-TN
9a71e2d,Fast-eval baseline on COLO829 chr20 TO (4/6 TP 854 FP: ~705 germline ~149 artifacts; 5m46s),0.47,66.67,COLO829-TO
42f2f5c,Junction test in all modes + allele-aware matched-normal check + local_asm window restriction + tandem-copy DUP reporting (COLO829 chr20 TN: 3/6 TP 3 FP; 4m26s),50.00,50.00,COLO829-TN
42f2f5c,Junction test in all modes + allele-aware matched-normal check (HG002 30x BAM chr21+22: 3m32s; +0.04P +0.09R vs 9a71e2d),74.27,45.69,HG002
e80a310,Somatic recall/precision fixes: cross-region pairs + TN repeat_asm with normal junction test + needs_pairs + imprecise SA support + faidx hygiene (COLO829 chr20 TN: 6/6 TP 1 FP; unseen chr15 TN: 7/7 TP 3 FP),85.71,100.00,COLO829-TN
e80a310,Somatic recall/precision fixes (COLO829 chr20 TO: 5/6 TP 855 FP),0.58,83.33,COLO829-TO
e80a310,Somatic recall/precision fixes (HG002 30x BAM chr21+22: -0.23P 0.00R vs 42f2f5c; 0 faidx warnings),74.04,45.69,HG002
d0ff9d6,Repeat-allele probability from junction LLR + signed margin; arbitration of overlapping repeat and recruited calls (HG002 30x BAM chr21+22: +2.14P +0.35R vs e80a310; chr19+20 78.28P 48.82R),76.18,46.04,HG002
d0ff9d6,Repeat-allele probability from junction LLR + arbitration (COLO829 chr20 TN unchanged: 6/6 TP 1 FP),85.71,100.00,COLO829-TN
7d0a360,Idea AD: asm5 scores and separate neighbouring alleles when splitting haplotypes into indels (partly agreement with the truth's alignment convention) + refitted probability with fragment lengths + observed insert sizes + 2.5 kb periods (HG002 30x BAM chr21+22: +3.03P +3.39R vs d0ff9d6; chr19+20 79.52P 50.73R),79.21,49.43,HG002
7d0a360,Idea AD (COLO829 chr20 TN unchanged: 6/6 TP 1 FP; before the review fixes chr15 TN 7/7 TP 3 FP),85.71,100.00,COLO829-TN
73a54f0,Idea AD before its review fixes (COLO829 chr20 TO: 5/6 TP 895 FP: 711 germline 184 not; e80a310 had 855 FP),0.56,83.33,COLO829-TO
c86c811,Idea AB alone: repeat assembly with fetched mates mapped elsewhere; rejected: dev chr19+20 +2.0R but chr21+22 -0.91P +0.61R vs d0ff9d6; orphans and insertion-contig seeds add nothing; no likelihood change fixes repeat lengths,75.27,46.65,HG002
7e952cc,Idea AB on top of 73a54f0; rejected: dev chr19+20 79.11P 53.76R but chr21+22 only -0.76P +0.35R vs 77.10/49.52,76.34,49.87,HG002
d445da6,Idea AE alone: repeat alleles judged from model counts and depth along the allele instead of a BAM re-read; misses gate (-0.80P +0.87R vs 7d0a360); testing alleles within their haplotype changes only 6 of 199 low-probability alleles,78.41,50.30,HG002
96a35de,Idea AE + AB (mates mapped elsewhere); misses gate (-0.80P +1.57R vs 7d0a360),78.41,51.00,HG002
fd7b696,Idea AF alone: base-quality-aware mismatches + threaded haplotypes + cost per allele; misses gate (-1.35P +1.57R vs 7d0a360; with the old intercept +3.24P -0.69R); phasing flank SNPs gives nothing,77.86,51.00,HG002
2c17a2a,Ideas AE+AB+AF combined (HG002 30x BAM chr21+22: +0.85P +2.79R vs 7d0a360). Intercept -5.09 chosen from three gate runs: -4.89 77.87/53.61; -5.29 81.17/51.17,80.06,52.22,HG002
2c17a2a,Ideas AE+AB+AF combined (COLO829 chr20 TN unchanged: 6/6 TP 1 FP),85.71,100.00,COLO829-TN
2c17a2a,Ideas AE+AB+AF combined (COLO829 chr20 TO: 5/6 TP 786 FP: 607 germline 179 not; before 895 FP),0.63,83.33,COLO829-TO
ad3ceec,Idea AG failed: score repeat reads only up to where base qualities collapse; mates of clipped anchors; misfit and agreement features; refitted probability (recall +2.9 but precision -3.2; only +0.5 recall at equal precision; the dev gain 81.70/57.90 was mostly in-sample; fetching more reads has a ceiling of about 29 of 514 missed events even when the truth selects them),76.87,55.09,HG002
ad3ceec,Idea AG failed: same build on chr20 only (6/6 events; 2 FP),75.00,100.00,COLO829-TN
