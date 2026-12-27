# ossv Idea Queue

Counter restarted at 0 after 06c5ce6 (round 2). Last gain: 7d0a360 (Idea AD: HG002 chr21+22 79.21% P / 49.43% R). Failed ideas since: 1 (AB).

Fast evaluation protocol (per user directive):
- Germline (HG002): 30x BAM (`/media/brentp/external4tb/workspace/hg002-30x/input/HG002.novaseq.pcr-free.30x.dedup.grch38.bam`), `chr19+20` dev (79.52% P / 50.73% R at 7d0a360), `chr21+22` gate (79.21% P / 49.43% R at 7d0a360).
- Somatic (COLO829): single chromosome `chr20` (6 events: 4 DEL + 2 BND), TN (85.71% P / 100.00% R, 6 TP / 1 FP at e80a310) and TO (0.58% P / 83.33% R, 5 TP / 855 FP at e80a310); unseen generalization check `chr15` TN (70.00% P / 100.00% R, 7/7 TP, 3 FP).

HG002 30x BAM chr19+20 error breakdown at 9a71e2d (251 FPs, 914 FNs):
- FPs: 178 from repeat_asm (128 INS, 50 DEL; 107 have MARGIN < 5, 26 have MARGIN < 0); 38 from insertion_recruited; 30 duplicate/overlapping calls at already-called truth loci; 152 at true SV loci with wrong size/seq.
- FNs: 666 INS (117 of 50-99bp, 183 of 100-249bp, 217 of 250-999bp, 149 of 1000+bp), 248 DEL (96 of 50-99bp, 83 of 100-249bp, 51 of 250-999bp, 18 of 1000+bp).

- [~] (in progress: Idea AE, with the end-to-end coverage check and Idea AB's mates below) Junction test with haplotype context: neighbouring alleles of one assembled haplotype are tested one by one against the reference, so no read supports either alone. Test the allele within its assembled haplotype.
- [~] (in progress: Idea AF) Repeat likelihood with base qualities instead of one cost per mismatch, and the sample's flanking SNPs on the haplotypes so that reads separate by phase (wrong pairs often have one allele too long and the other too short).
- [ ] Insertions of the wrong size at true loci are the largest group of FPs (82 of 213 on chr19+20). Idea AB: lengths differing by several units are within 1-5 log-likelihood units, likelihood tuning does not help; a third of the loci have a better pair that the search misses.
- [ ] Repeat loci with mates mapped elsewhere (Idea AB, c86c811): +2.6 recall on chr19+20 on top of AD but not on chr21+22. New calls are only 61% right; needs an end-to-end coverage check of the inserted sequence. Revisit with the haplotype-context test.
- [ ] Repeats over 4 kb: assemble sub-windows (26 missed DELs on chr19+20, in few loci). Homozygous DELs with 18-22 split reads dropped as HIGH_DEPTH (3 events).
- [ ] Repeat insertions whose middle has almost no reads (C-rich or purine-only): size them from fragment lengths in a separate caller that runs only when assembly finds nothing.
- [ ] Robustness: a 1% change of estimated depth or insert size moves chr21+22 recall by 1.1 points. Find which step of the repeat search flips, and make it stable.
- [ ] Test finished insertion contigs for collapsed repeats by read depth on the contig.
- [ ] Review finding: low-VAF somatic calls (~0.10 VAF) can be marked GERMLINE by a single stray normal fragment under the 10:1 prior in src/junction.rs.

Lesson from Idea AD (245 missed DELs on chr19+20): right size but probability below the threshold 64, search misses the likelier truth pair 56, likelihood
prefers another pair 42, repeat too long 26, no active locus 18. A wider search with more reference deletions costs 2-3x CPU without gain.

Lesson from Idea Y: stalled long insertions need MAPQ-0 clipped reads placed on arbitrary copies of the element; looser site opening, linkage between
copies, 20 rounds and one genome-wide scan for such reads all added wrong calls and no or few events.

Lesson from Idea S (386 missed repeat events under 250 bp without a call, chr19+20): search never finds the likelier truth pair 134, likelihood
prefers a wrong pair 117, probability below 0.4 87, activation only 23. A perfect search gives about 50% recall at 80% precision at these loci.
Judge repeat ideas on truth loci plus random empty loci, not on the missed loci alone: gains there do not carry over.

Do not report a typical or guessed length for an unresolved insertion: truvari's sequence check passes 98% of shuffled fills at the
right length, so that would score hits without evidence.
