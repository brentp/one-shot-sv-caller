# Acknowledgments and Citations

Ideas incorporated into `ossv` from published structural variant calling literature:

- **LUMPY** — Layer, R. M., Chiang, C., Quinlan, A. R., & Hall, I. M. (2014). *LUMPY: a probabilistic framework for structural variant discovery.* Genome Biology, 15(6), R84.
  `ossv` draws on LUMPY's core principle of jointly integrating orthogonal alignment signatures (discordant read-pair clusters and split-read alignments) into unified breakend clusters rather than filtering each signal type independently. Breakpoint uncertainty intervals and discordant insert-size thresholds are derived directly from each sample's empirical insert-size distribution.

- **Manta** — Chen, X., Schulz-Trieglaff, O., Shaw, R., Barnes, B., Schlesinger, F., Källberg, M., Cox, A. J., Kruglyak, S., & Saunders, C. T. (2016). *Manta: rapid detection of structural variants and indels for germline and cancer sequencing applications.* Bioinformatics, 32(8), 1220–1222.
  `ossv` adopts Manta's two-stage strategy of lightweight genome-wide breakend graph/cluster discovery followed by local sequence assembly and realignment around candidate junctions, with a unified scoring framework supporting both germline diploid and paired tumor-normal somatic calling. When local assembly succeeds it yields base-pair resolution and resolved insertion sequences, while falling back to paired-end/split-read evidence when assembly is unavailable.

- **GRIDSS** — Cameron, D. L., Schröder, J., Penington, J. S., Do, H., Molania, R., Dobrovic, A., Speed, T. P., & Papenfuss, A. T. (2017). *GRIDSS: sensitive and specific genomic rearrangement detection using positional de Bruijn graph assembly.* Genome Research, 27(12), 2050–2060.
  `ossv` draws on GRIDSS's insight of representing rearrangements uniformly as oriented breakend pairs and using soft-clipped alignment anchoring to assemble breakpoint-spanning sequences locally without global de novo assembly. Anchoring clipped reads to their genomic coordinates enables sensitive breakend reconstruction even near repetitive regions.

- **SvABA** — Wala, J. A., Bandopadhayay, P., Greenwald, N. F., O'Rourke, R., Sharpe, T., Stewart, C., Schumacher, S., Li, Y., Weischenfeldt, J., Yao, X., Nusbaum, C., Campbell, P., Getz, G., Meyerson, M., Zhang, C.-Z., Imielinski, M., & Beroukhim, R. (2018). *SvABA: genome-wide detection of structural variants and indels by local assembly.* Genome Research, 28(4), 581–591.
  `ossv` draws on SvABA's observation that medium-sized structural variants (30–300 bp) sit in the gap between small-indel callers and discordant-pair callers and are best captured by combining intra-read CIGAR indels, split-reads, and local sequence assembly. Evaluating raw read support against reconstructed alleles bridges small indels and large rearrangements in a single caller.

- **INSurVeyor** — Rajaby, R., & Sung, W.-K. (2023). *INSurVeyor: improving insertion discovery from short-read sequencing data.* Nature Communications, 14, 3243.
  `ossv` adopts INSurVeyor's insight that short-read insertion calling benefits greatly from combining opposing soft-clip consensus overlap assembly with unmapped/discordant mate recruitment to reconstruct complete alternative insertion sequences. Resolving the inserted sequence directly is essential for accurate sequence-level insertion evaluation and genotyping.
