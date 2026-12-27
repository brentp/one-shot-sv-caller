# ossv Idea Queue

Counter restarted at 0 after 06c5ce6 (round 2). Last gain: e80a310 (Idea AC: COLO829-TN chr20 85.71% P / 100.00% R; unseen chr15 70.00% P / 100.00% R). Failed ideas since: 0.

Fast evaluation protocol (per user directive):
- Germline (HG002): 30x BAM (`/media/brentp/external4tb/workspace/hg002-30x/input/HG002.novaseq.pcr-free.30x.dedup.grch38.bam`), `chr19+20` dev (75.57% P / 48.88% R at 42f2f5c), `chr21+22` gate (74.04% P / 45.69% R at e80a310).
- Somatic (COLO829): single chromosome `chr20` (6 events: 4 DEL + 2 BND), TN (85.71% P / 100.00% R, 6 TP / 1 FP at e80a310) and TO (0.58% P / 83.33% R, 5 TP / 855 FP at e80a310); unseen generalization check `chr15` TN (70.00% P / 100.00% R, 7/7 TP, 3 FP).

HG002 30x BAM chr19+20 error breakdown at 9a71e2d (251 FPs, 914 FNs):
- FPs: 178 from repeat_asm (128 INS, 50 DEL; 107 have MARGIN < 5, 26 have MARGIN < 0); 38 from insertion_recruited; 30 duplicate/overlapping calls at already-called truth loci; 152 at true SV loci with wrong size/seq.
- FNs: 666 INS (117 of 50-99bp, 183 of 100-249bp, 217 of 250-999bp, 149 of 1000+bp), 248 DEL (96 of 50-99bp, 83 of 100-249bp, 51 of 250-999bp, 18 of 1000+bp).

- [~] (in progress: Idea AA) Repeat-allele probability calibration (junction confirmation + signed negative margin) and cross-caller / same-locus deduplication (repeat_asm vs insertion_recruited and overlapping repeat_asm alleles).
- [~] (in progress: Idea AB) Repeat-assembly recall & sizing: crossing-fragment guidance inside repeat search + passing recruited insertion contigs as candidate proposals into repeat_asm.
- [~] (in progress: Idea AD) Missed deletions recall (248 DEL FNs on chr19+20: 96 of 50-99bp, 83 of 100-249bp, 51 of 250-999bp, 18 of 1000+bp) — inspect why medium/large and repeat-flanked DELs are missed and fix the dominant class(es).
- [ ] Repeat insertions whose middle has almost no reads (C-rich or purine-only): size them from fragment lengths in a separate caller that runs only when assembly finds nothing.
- [ ] Robustness: a 1% change of estimated depth or insert size moves chr21+22 recall by 1.1 points. Find which step of the repeat search flips, and make it stable.
- [ ] Test finished insertion contigs for collapsed repeats by read depth on the contig.
- [ ] Review finding: low-VAF somatic calls (~0.10 VAF) can be marked GERMLINE by a single stray normal fragment under the 10:1 prior in src/junction.rs.

Lesson from Idea Y: stalled long insertions need MAPQ-0 clipped reads placed on arbitrary copies of the element; looser site opening, linkage between
copies, 20 rounds and one genome-wide scan for such reads all added wrong calls and no or few events.

Lesson from Idea S (386 missed repeat events under 250 bp without a call, chr19+20): search never finds the likelier truth pair 134, likelihood
prefers a wrong pair 117, probability below 0.4 87, activation only 23. A perfect search gives about 50% recall at 80% precision at these loci.
Judge repeat ideas on truth loci plus random empty loci, not on the missed loci alone: gains there do not carry over.

Do not report a typical or guessed length for an unresolved insertion: truvari's sequence check passes 98% of shuffled fills at the
right length, so that would score hits without evidence.
