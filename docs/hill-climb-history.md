commit-hash,precision,recall,runtime,memory,short change description
58fde1a,60.41,10.44,18.0s,413MB,Initial ossv v0 (CIGAR + SA + PE + opposing-clip)
6a30b1a,61.29,18.80,46.1s,409MB,Local DBG haplotype assembly (50-800bp DEL/INS)
06c5ce6,70.45,18.45,53.8s,322MB,Precision overhaul (templated INS + two-sided validation + VNTR filter)
c5c4d70,72.21,23.32,230s,433MB,Dispersed and novel insertions from recruited mates (loaded machine: runtime inflated)
df9331e,74.43,39.08,225s,556MB,Diploid repeat-aware assembly (4 threads; shared machine)
a686be0,74.29,41.60,477s,684MB,Iterative recruitment for long insertions (4 threads; heavily loaded machine)
9a71e2d,74.29,41.60,324s,380MB,Optimization round: 40% less CPU (2 threads; before: 596s and 501MB on the same machine load)
42f2f5c,74.27,45.69,212s,657MB,Junction test + allele-aware normal check (HG002 30x BAM chr21+22; COLO829-TN chr20 P: 4.62->50.00%)
