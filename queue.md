# ossv Idea Queue

Counter restarted at 0 after 06c5ce6 (round 2).

Missed chr20 truth (648 of 802), by class: tandem repeat INS 413, tandem repeat DEL 144, mobile element INS 21,
other INS 46. For 217 of the 413 repeat insertions, reads near the locus contain at least 70% of the novel 31-mers,
yet most have no candidate. For 85 of the 144 repeat deletions the true allele has no novel 31-mer at all.

- [ ] (in progress) Idea O: dispersed and novel insertions. Recruit mates that map elsewhere, build consensus from both breakpoints, fill a remaining gap from the reference copy the mates map to.
- [ ] (in progress) Idea P: repeat-aware assembly. Extend the window to unique sequence on both sides of a repeat, allow cycles with coverage-guided copy number, keep copy-loss paths without novel k-mers.
- [ ] (in progress) Idea Q: repeat copy-number genotyper. Enumerate unit gain and loss haplotypes from reference self-similarity and score diploid pairs with a Poisson fragment model (read placement, insert size, depth).
- [ ] Idea F (remaining): haplotype-aware matched-normal filtering for COLO829-TN only
