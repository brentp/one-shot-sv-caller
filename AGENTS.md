your job is to iterate on a structural variant caller. We'll call it `ossv`
do a bit of research to find what existing methods do.
you can read code of projects that are compatible with MIT license, otherwise just read the paper.
If you get an idea from a paper, cite it and explain in 2 sentences in ack.md.

`ossv` must be an independent implementation. Do not read, run, copy or port any other SV caller found on this machine
directories and `*svx*` / `gridss_to` files on the external disk are such results. Do not read memories or session
transcripts from earlier work (~/.claude/projects, ~/.codex, etc). Reading published papers and
MIT-compatible projects online is fine, as is comparing scores with the manta baseline below.
Pass this rule on to every sub-agent and claude session.

After an initial caller is created, then continue to iterate.
Have 2 or 3 sub-agents each try a new idea. Check the queue.md file for ideas
or if that is empty, have 3 agents look at the FP and FN from current best output and come up
with ideas to improve `ossv` and add them to the queue. If an agents takes on an item from the queue
mark it as in progress and then remove it once complete.
Each sub-agent works in its own git worktree; only the coordinating agent edits queue.md and the logs or merges to main.
The machine has 8 cores and 15GB of RAM, so limit threads and do not run several whole-genome jobs at once.
You can use claude via tmux or your own sub-agents for the ideas depending on how much usage is left.
If memory-use or run-time start to increase, there can be several optimization rounds.
Prefer large structural changes over small parameter tweaks. Overfitting is a
danger and we want to avoid it.
Watch out for overfitting. Do not pick a threshold because it flips particular cases. Inspect failures to find a class of problem; the fix must address the class.
Never hard-code coordinates, contigs or read names, and never read the truth set from `ossv`. Express thresholds relative to
the sample's own depth, read length and insert-size distribution.


Each idea should be logged as a single-line in docs/log.md with the format:
commit-id,idea evaluated,precision,recall,benchmark

Log ideas that failed too, with a short reason in the idea field, so they are not retried.
A commit can not contain its own hash, so add log and history lines in a follow-up commit.

where 'benchmark' is one of HG002, COLO829-TO (tumor-only) or COLO829-TN (tumor-normal). The agent should look at missed calls, added
false positives, etc and see how to improve precision and recall. Add those ideas to
queue.md.

An idea can be added to the main branch if it improves precision or recall by at least 2 percentage points
on HG002 (chr21 and chr22 pooled) without lowering the other by more than 0.5 points. COLO829 has only 68 events, so there (in either mode) the
gain must be at least 5 points and the other metric may not drop by more than 1.5 points (about 1 event).

Count consecutive ideas without such a gain; a gain resets the count.
- After 6, switch to a different tactic (see "After progress halts" below), not a variation of what was just tried.
- After 12, stop and summarize what was tried and what limits further progress.

Before committing, ask claude opus to review by running:

claude --permission-mode auto --no-session-persistence --model opus --effort medium -p "review the current git diff. make sure it is simple and correct"

ensure that all new files are added in a way that git diff will show them for claude. Read and incorporate the 
output from claude as you see fit. Remember that code simplicity and brevity is important and you can discern what to incorporate from the review.
The review can also be done in a tmux session so you can communicate iteratively with claude,otherwise you can resume after incorporating feedback 
so it retains context.

For each commit that goes into main, add a line to docs/hill-climb-history.md with commit-hash,precision,recall,runtime,memory,short change description.
And for each commit, update a precision-recall plot png in README.md

# Evaluation

HG002 chromosomes have fixed roles:
- chr19, chr20: development. Inspect any call, FP or FN.
- chr21, chr22: decide what is merged. Look only at aggregate counts, precision and recall, never at individual calls or loci.
- chr18: held out. Run only at milestones (first beating manta, then at the end) and report the aggregate scores.

Start with chr20. The first goal is to exceed manta in F1 on chr21 and chr22 pooled; then keep improving.

COLO829 is scored in both modes, from the same `ossv` program:
- tumor-only (COLO829-TO): tumor BAM alone.
- tumor-normal (COLO829-TN): tumor BAM with the matched normal.

After progress halts, it maybe helpful to focus only on insertions or only on deletions. Or to improve 
recall at the expense of precision and then recover precision in later iterations. 

HG002 reads: /media/brentp/external4tb/genomic-data/hg002-60x-cram/HG002_Illumina_30x_BWA-MEM2.cram
This is 30x despite the directory name. The manta baseline used these reads, so use them for all scores.
Use /media/brentp/external4tb/workspace/hg002-30x/input/HG002.novaseq.pcr-free.30x.dedup.grch38.bam only to check that
gains hold on a second library.

COLO829 reads: /media/brentp/external4tb/colo829/COLO829T_dedup.realigned.bam (197GB; the workspace/colo829/ copy is truncated).

## Truth sets

HG002 (GRCh38, GIAB v5.0q stvar), in /media/brentp/external4tb/hg002-bwamem2-eval/ (chr18-22):
- truth: eval_manta_chr{N}/truth.no-star.vcf.gz; regions: chr{N}.confident.bed; ref: GRCh38_no_alt.fa
- truvari: `uvx truvari==5.5.0 bench --passonly --pick ac --dup-to-ins -r 2000 -p 0.7 -P 0.7 -s 50 -S 30 --sizemax 50000 --includebed chr{N}.confident.bed --reference GRCh38_no_alt.fa`

COLO829 (GRCh37, 68 somatic SVs), in /media/brentp/external4tb/colo829/:
- truth: truth/truthset_somaticSVs_COLO829.vcf; ref: ref/human_g1k_v37.fasta (the hg38lifted VCF does not match the BAM)
- matched normal: COLO829R_dedup.realigned.bam (md5 verified against ENA)
- the truth VCF has 134 records for 68 events, because each breakend has its own record. Pair mates and count events, not records.
- truvari does not suit the breakends, so write one small scoring script and keep it fixed: a call matches an event if both
  breakends are within 200bp and the orientations agree; each event and each call can match only once.
- COLO829-TN: every unmatched PASS call is a FP.
- COLO829-TO: report the same precision, where germline calls count as FPs. Also report how many of the FPs have support in the
  matched normal, to separate germline calls from artifacts. The normal is used for scoring only, never as input to `ossv`.
