# ossv Idea Queue

Counter restarted at 0 after 06c5ce6 (round 2). Last gain: df9331e. Failed ideas since: 3.

Missed chr20 truth at df9331e (about 458 of 802): tandem repeat INS 322, tandem repeat DEL 88, other INS 30, other DEL 12,
mobile elements 6. Of the missed repeat INS, 175 are at least 250 bp: 66 have a passing call that is too short, 106 have none.
Of the smaller repeat INS, 104 have no call within 1 kb; the same holds for 66 of the 88 repeat DEL.

- [ ] (in progress) Idea S: repeat loci under 250 bp with no call. Find the stage that loses them (activation, window, proposal, likelihood) and fix the largest.
- [ ] (in progress) Idea U: test the called allele in the matched normal. The current check counts nearby CIGAR indels and clips only, so germline alleles in repeats pass as somatic (1899 FPs, 2.52% precision, 72.06% recall on COLO829-TN).
- [ ] (in progress) Idea V: long insertions in src/insertion.rs. One-sided sites, further bounded recruitment rounds over 1 kb, and first a genome scan to learn where the reads of missed long alleles are.
- [ ] Use the count of fragments crossing each point of an allele inside the repeat search, to choose where to keep extending a haplotype. As a filter afterwards it is redundant (Idea T).

Do not report a typical or guessed length for an unresolved insertion: truvari's sequence check passes 98% of shuffled fills at the
right length, so that would score hits without evidence.
