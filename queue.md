# ossv Idea Queue

Counter restarted at 0 after 06c5ce6 (round 2). Last gain: df9331e. Failed ideas since: 1.

Missed chr20 truth at df9331e (about 458 of 802): tandem repeat INS 322, tandem repeat DEL 88, other INS 30, other DEL 12,
mobile elements 6. Of the missed repeat INS, 175 are at least 250 bp: 66 have a passing call that is too short, 106 have none.
Of the smaller repeat INS, 104 have no call within 1 kb; the same holds for 66 of the 88 repeat DEL.

- [ ] (in progress) Idea R: long repeat expansions. Estimate the added length from fragments and depth, fill it from recruited reads and unit sequence.
- [ ] (in progress) Idea S: repeat loci under 250 bp with no call. Find the stage that loses them (activation, window, proposal, likelihood) and fix the largest.
- [ ] Idea F (remaining): haplotype-aware matched-normal filtering for COLO829-TN only
- [ ] One-sided insertion sites: clips on only one flank are never tried (at least 4 missed chr20 loci).
- [ ] Second bounded round of mate recruitment for partial insertions over 1 kb.
