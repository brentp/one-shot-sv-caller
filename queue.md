# ossv Idea Queue

Counter restarted at 0 after 06c5ce6 (round 2). Last gain: df9331e. Failed ideas since: 3.

Missed chr20 truth at df9331e (about 458 of 802): tandem repeat INS 322, tandem repeat DEL 88, other INS 30, other DEL 12,
mobile elements 6. Of the missed repeat INS, 175 are at least 250 bp: 66 have a passing call that is too short, 106 have none.
Of the smaller repeat INS, 104 have no call within 1 kb; the same holds for 66 of the 88 repeat DEL.

- [ ] (in progress) Idea S: repeat loci under 250 bp with no call. Find the stage that loses them (activation, window, proposal, likelihood) and fix the largest.
- [ ] (in progress, whole-genome run pending on branch wip/u) Idea U: test the called allele in the matched normal. On slices around the baseline calls FPs fall from 1899 to 26 with all 49 events kept.
- [ ] (in progress) Idea V: long insertions in src/insertion.rs. One-sided sites, further bounded recruitment rounds over 1 kb, and first a genome scan to learn where the reads of missed long alleles are.
- [ ] Use the count of fragments crossing each point of an allele inside the repeat search, to choose where to keep extending a haplotype. As a filter afterwards it is redundant (Idea T).
- [ ] COLO829 recall: MEI_DISPERSED removes 3 true events with 18-44 split reads because its limit of 4 partner chromosomes ignores depth; the junction test could replace it. Weak candidates (LOW_SUPPORT) could be recounted on the junction haplotype.
- [ ] COLO829: report resolved tandem copies as DUP (2-3 true events are called as INS of the right place and size).
- [ ] src/local_asm.rs: reads reaching beyond the +-300 bp reference window make reference sequence look inserted (461 unsupported COLO829 calls). Clip them or widen the reference; affects tumor-only and germline precision.

Do not report a typical or guessed length for an unresolved insertion: truvari's sequence check passes 98% of shuffled fills at the
right length, so that would score hits without evidence.
