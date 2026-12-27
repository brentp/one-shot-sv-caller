# ossv Idea Queue

Counter restarted at 0 after 06c5ce6 (round 2). Last gain: a686be0 (Idea V). Failed ideas since: 1.

Missed chr20 truth at df9331e (about 458 of 802): tandem repeat INS 322, tandem repeat DEL 88, other INS 30, other DEL 12,
mobile elements 6. Of the missed repeat INS, 175 are at least 250 bp: 66 have a passing call that is too short, 106 have none.
Of the smaller repeat INS, 104 have no call within 1 kb; the same holds for 66 of the 88 repeat DEL.

- [ ] (whole-genome run pending, branch wip/all) Idea U: test the called allele in the matched normal. On slices around the baseline calls FPs fall from 1899 to 26 with all 49 events kept.
- [ ] Use the count of fragments crossing each point of an allele inside the repeat search, to choose where to keep extending a haplotype. As a filter afterwards it is redundant (Idea T).
- [ ] src/local_asm.rs: reads reaching beyond the +-300 bp reference window make reference sequence look inserted (461 unsupported COLO829 calls). Clip them or widen the reference; affects tumor-only and germline precision.
- [ ] (whole-genome run pending, branch wip/all) Idea W: let the junction test overrule indirect filters and recount weak candidates. Slices: 64 of 68 events with 2 FPs around the truth; 53 with 19 FPs around the baseline calls.
- [ ] Repeat insertions whose middle has almost no reads (C-rich or purine-only): size them from fragment lengths in a separate caller that runs only when assembly finds nothing.
- [ ] Robustness: a 1% change of estimated depth or insert size moves chr21+22 recall by 1.1 points. Find which step of the repeat search flips, and make it stable.
- [ ] (whole-genome run pending, branch wip/all) Idea Z: junction test in all modes. Tumor-only truth slices 59 -> 66 of 68 at an unchanged number of calls in 40 Mb of random blocks; HG002 chr21+22 73.79/41.60.
- [ ] Pass alleles from recruited contigs to the repeat search as proposals where their novel k-mers are covered locally (repeats are the largest missed class).
- [ ] Test finished insertion contigs for collapsed repeats by read depth on the contig.
- [ ] Use junction confirmation as an input to the call probability of repeat alleles, not as a filter: confirmed repeat DEL are right about 90% of the time against 64%, INS 78% against 48% (chr19+20).

Lesson from Idea Y: stalled long insertions need MAPQ-0 clipped reads placed on arbitrary copies of the element; looser site opening, linkage between
copies, 20 rounds and one genome-wide scan for such reads all added wrong calls and no or few events.

Lesson from Idea S (386 missed repeat events under 250 bp without a call, chr19+20): search never finds the likelier truth pair 134, likelihood
prefers a wrong pair 117, probability below 0.4 87, activation only 23. A perfect search gives about 50% recall at 80% precision at these loci.
Judge repeat ideas on truth loci plus random empty loci, not on the missed loci alone: gains there do not carry over.

Do not report a typical or guessed length for an unresolved insertion: truvari's sequence check passes 98% of shuffled fills at the
right length, so that would score hits without evidence.
