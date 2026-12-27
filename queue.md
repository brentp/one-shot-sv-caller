# ossv Idea Queue

- [~] Local de Bruijn graph haplotype assembly + banded alignment around active soft-clip/unmapped-mate loci (50-800bp INS & DEL)
- [~] Precision overhaul: reciprocal BND->INS detection, stricter two-sided MAPQ/PE validation for BND/INV/DUP, tandem-repeat SA artifact filtering
- [~] Opposing-clip deletion stitching (up to 1kb), mate-rescued low-MAPQ clips, and multi-indel CIGAR aggregation + left-normalization
- [ ] Realignment / Smith-Waterman read-to-haplotype scoring for ALT vs REF support, VAF, and genotype likelihoods
- [ ] Reference-guided tandem duplication sequence resolution and local repeat expansion calling
- [ ] COLO829 baseline + tumor-normal somatic scoring (matched-normal k-mer/clip/pair evidence + allele-fraction model)
