# ossv Idea Queue

Counter restarted at 0 after 06c5ce6 (round 2). Last gain: df9331e. Failed ideas since: 4.

Missed chr20 truth at df9331e (about 458 of 802): tandem repeat INS 322, tandem repeat DEL 88, other INS 30, other DEL 12,
mobile elements 6. Of the missed repeat INS, 175 are at least 250 bp: 66 have a passing call that is too short, 106 have none.
Of the smaller repeat INS, 104 have no call within 1 kb; the same holds for 66 of the 88 repeat DEL.

- [ ] (in progress, whole-genome run pending on branch wip/u) Idea U: test the called allele in the matched normal. On slices around the baseline calls FPs fall from 1899 to 26 with all 49 events kept.
- [ ] (in progress) Idea V: long insertions in src/insertion.rs. One-sided sites, further bounded recruitment rounds over 1 kb, and first a genome scan to learn where the reads of missed long alleles are.
- [ ] Use the count of fragments crossing each point of an allele inside the repeat search, to choose where to keep extending a haplotype. As a filter afterwards it is redundant (Idea T).
- [ ] src/local_asm.rs: reads reaching beyond the +-300 bp reference window make reference sequence look inserted (461 unsupported COLO829 calls). Clip them or widen the reference; affects tumor-only and germline precision.
- [ ] (in progress) Idea W: COLO829 tumor-normal recall. Replace depth-blind filters (MEI_DISPERSED) by the junction test, recount weak candidates on the junction haplotype, and report resolved tandem copies as DUP.
- [ ] Repeat insertions whose middle has almost no reads (C-rich or purine-only): size them from fragment lengths in a separate caller that runs only when assembly finds nothing.

Lesson from Idea S (386 missed repeat events under 250 bp without a call, chr19+20): search never finds the likelier truth pair 134, likelihood
prefers a wrong pair 117, probability below 0.4 87, activation only 23. A perfect search gives about 50% recall at 80% precision at these loci.
Judge repeat ideas on truth loci plus random empty loci, not on the missed loci alone: gains there do not carry over.

Do not report a typical or guessed length for an unresolved insertion: truvari's sequence check passes 98% of shuffled fills at the
right length, so that would score hits without evidence.
