use crate::cluster::{SvCandidate, SvType};
use crate::evidence::Dir;
use crate::hts::{
    parallel, ref_length, BamReader, FastaReader, BAM_FDUP, BAM_FMUNMAP, BAM_FPAIRED, BAM_FPROPER_PAIR,
    BAM_FQCFAIL, BAM_FREAD1, BAM_FSECONDARY, BAM_FSUPPLEMENTARY, BAM_FUNMAP,
    CIGAR_D, CIGAR_EQ, CIGAR_I, CIGAR_M, CIGAR_N, CIGAR_S, CIGAR_X,
};
use crate::repeat_asm::MIN_CALL_PROB;
use crate::stats::SampleProfile;
use std::collections::HashMap;
use std::sync::Mutex;

/// Support criterion combining exact (SR/CIGAR/CLIP) and PE counts using unique fragments.
pub fn has_sufficient_support(cand: &SvCandidate, profile: &SampleProfile) -> bool {
    let min_sr = profile.min_sr_support();
    let min_comb = profile.min_combined_support();
    let min_pe_only = profile.min_pe_only_support();
    let exact = cand.exact_support();
    let total = cand.total_support();
    exact >= min_sr
        || cand.pe_count >= min_pe_only
        || (exact >= 2 && cand.pe_count >= 2 && total >= min_comb)
}

/// Does this SV require discordant read-pair support in a paired-end library?
pub fn needs_pairs(c: &SvCandidate, profile: &SampleProfile) -> bool {
    let has_pe_lib = profile.isize_median > 1.5 * profile.read_len as f64;
    let large = profile.isize_max + 2 * profile.read_len;
    has_pe_lib
        && match c.svtype {
            SvType::Bnd => true,
            SvType::Inv => (c.pos2 - c.pos1).abs() >= profile.isize_max,
            SvType::Del => c.svlen.abs() >= large,
            SvType::Dup => c.svlen.abs() >= large && c.both_hi_mapq_sr < profile.min_sr_support(),
            SvType::Ins => false,
        }
}

/// Per-breakend alignment statistics collected in a single indexed BAM seek.
#[derive(Debug, Default)]
pub struct BreakendProbe {
    pub dp: usize,
    pub ref_span: usize,
    pub win_reads: usize,
    pub win_dp: f64,
    pub low_mapq_frac: f32,
    pub xa_frac: f32,
    pub inter_chroms: usize,
    pub inter_total: usize,
    pub inter_to_partner: usize,
    /// `(qhash, is_read1, mapq, has_xa)` for reads belonging to `cand.frags`.
    pub frag_hits: Vec<(u64, bool, u8, bool)>,
}

/// Two-sided paired-end confirmation counts across breakend 1 and breakend 2.
#[derive(Debug, Default, Clone, Copy)]
pub struct TwoSidedPeStats {
    pub paired: usize,
    pub both_hi20: usize,
    pub both_hi20_noxa: usize,
    pub both_hi30_noxa: usize,
}

/// Match `frag_hits` from breakend 1 and breakend 2 requiring the same fragment (`qhash`)
/// and OPPOSITE mate (`is_read1 != is_read2`), guaranteeing both mates are evaluated.
pub fn compute_two_sided_pe(
    hits1: &[(u64, bool, u8, bool)],
    hits2: &[(u64, bool, u8, bool)],
) -> TwoSidedPeStats {
    let mut stats = TwoSidedPeStats::default();
    if hits1.is_empty() || hits2.is_empty() {
        return stats;
    }
    let mut seen_q: Vec<u64> = Vec::new();
    for &(q1, r1, mq1, xa1) in hits1 {
        if seen_q.contains(&q1) {
            continue;
        }
        // Find the best mate hit on breakend 2 (opposite read1/read2 bit)
        let mut best: Option<(u8, bool)> = None;
        for &(q2, r2, mq2, xa2) in hits2 {
            if q2 == q1 && r2 != r1 {
                let better = match best {
                    None => true,
                    Some((pmq, pxa)) => (!xa2 && pxa) || (xa2 == pxa && mq2 > pmq),
                };
                if better {
                    best = Some((mq2, xa2));
                }
            }
        }
        if let Some((mq2, xa2)) = best {
            seen_q.push(q1);
            stats.paired += 1;
            if mq1 >= 20 && mq2 >= 20 {
                stats.both_hi20 += 1;
                if !xa1 && !xa2 {
                    stats.both_hi20_noxa += 1;
                    if mq1 >= 30 && mq2 >= 30 {
                        stats.both_hi30_noxa += 1;
                    }
                }
            }
        }
    }
    stats
}

/// Compute 4-mer sequence uniqueness (0..1) and max tandem-repeat self-similarity (0..1)
/// over periods 1..=60. Low `k4` + high `tsim` identifies VNTR / tandem-repeat regions.
pub fn seq_repeat_metrics(seq: &[u8]) -> (f32, f32) {
    let n = seq.len();
    if n < 12 {
        return (1.0, 0.0);
    }
    let mut seen = [false; 256];
    let mut valid_kmers = 0usize;
    let mut uniq_kmers = 0usize;
    for w in seq.windows(4) {
        let mut code = 0usize;
        let mut ok = true;
        for &b in w {
            let v = match b {
                b'A' | b'a' => 0,
                b'C' | b'c' => 1,
                b'G' | b'g' => 2,
                b'T' | b't' => 3,
                _ => {
                    ok = false;
                    break;
                }
            };
            code = (code << 2) | v;
        }
        if ok {
            valid_kmers += 1;
            if !seen[code] {
                seen[code] = true;
                uniq_kmers += 1;
            }
        }
    }
    let denom = valid_kmers.min(256).max(1);
    let k4 = uniq_kmers as f32 / denom as f32;

    let max_p = (n / 2).min(60);
    let mut best_sim = 0.0f32;
    for p in 1..=max_p {
        let mut matches = 0usize;
        let span = n - p;
        for i in 0..span {
            if seq[i] == seq[i + p] {
                matches += 1;
            }
        }
        let sim = matches as f32 / span as f32;
        if sim > best_sim {
            best_sim = sim;
        }
    }
    (k4, best_sim)
}

/// Collects the statistics of the breakend `(tid, pos)` from the reads that overlap `start..end`.
struct Probe<'a> {
    /// Twice the candidate's index, plus one for its second breakend.
    id: usize,
    tid: i32,
    pos: i64,
    partner_tid: i32,
    track_frags: Option<&'a [u64]>,
    start: i64,
    end: i64,
    win_low_mq: usize,
    win_xa: usize,
    inter_tids: Vec<i32>,
    out: BreakendProbe,
    /// Depth is so high that the candidate fails whatever follows.
    full: bool,
}

impl<'a> Probe<'a> {
    fn new(id: usize, tid: i32, pos: i64, dir: Dir, partner_tid: i32, track_frags: Option<&'a [u64]>, wide_pe: bool, profile: &SampleProfile) -> Self {
        let wide = (profile.isize_max + 200).clamp(700, 1400);
        let (before, after) = match dir {
            Dir::Plus if wide_pe => (wide, 150),
            Dir::Minus if wide_pe => (150, wide),
            _ => (150, 150),
        };
        Self {
            id,
            tid,
            pos,
            partner_tid,
            track_frags,
            start: (pos - before).max(0),
            end: pos + after,
            win_low_mq: 0,
            win_xa: 0,
            inter_tids: Vec::new(),
            out: BreakendProbe::default(),
            full: false,
        }
    }

    /// Share of the reads overlapping the ±100bp window that cover any one position.
    fn window_scale(profile: &SampleProfile) -> f64 {
        let rlen = profile.read_len.max(50) as f64;
        rlen / (200.0 + rlen)
    }

    /// Count the current record of `reader`, a mapped primary read.
    fn add(&mut self, reader: &BamReader, profile: &SampleProfile) {
        let (pos, out) = (self.pos, &mut self.out);
        let flag = reader.flag();
        let rstart = reader.pos();
        let mapq = reader.mapq();
        let cigar = reader.cigar();
        let mut rpos = rstart;
        let mut has_big_indel = false;
        let mut has_near_clip = false;
        let n_c = cigar.len();
        for (idx, &c) in cigar.iter().enumerate() {
            let op = c & 0xF;
            let len = (c >> 4) as i64;
            match op {
                CIGAR_M | CIGAR_EQ | CIGAR_X | CIGAR_N => rpos += len,
                CIGAR_D => {
                    if len >= 20 && (rpos - pos).abs() <= 60 {
                        has_big_indel = true;
                    }
                    rpos += len;
                }
                CIGAR_I => {
                    if len >= 20 && (rpos - pos).abs() <= 60 {
                        has_big_indel = true;
                    }
                }
                CIGAR_S => {
                    if len >= 10 && (idx == 0 || idx + 1 == n_c) && (rpos - pos).abs() <= 25 {
                        has_near_clip = true;
                    }
                }
                _ => {}
            }
        }
        let rend = rpos;

        // 1. Exact breakpoint coverage and ref-spanning count
        if rstart <= pos && rend > pos {
            out.dp += 1;
            let is_proper = (flag & BAM_FPAIRED) == 0 || (flag & BAM_FPROPER_PAIR) != 0;
            let has_sa = reader.aux_str(b"SA").is_some();
            if rstart + 12 <= pos
                && rend >= pos + 12
                && !has_big_indel
                && !has_near_clip
                && !has_sa
                && is_proper
            {
                out.ref_span += 1;
            }
        }

        // 2. Local ±100bp window mapping-quality and XA paralog stats
        let mut xa_cached: Option<bool> = None;
        if rend > pos - 100 && rstart <= pos + 100 {
            out.win_reads += 1;
            if mapq < 20 {
                self.win_low_mq += 1;
            }
            let has_xa = *xa_cached.get_or_insert_with(|| reader.aux_str(b"XA").is_some());
            if has_xa {
                self.win_xa += 1;
            }
        }

        // 3. Inter-chromosomal mate dispersion in ±150bp (mobile element insertion signature)
        if rend > pos - 150
            && rstart <= pos + 150
            && (flag & BAM_FPAIRED) != 0
            && (flag & BAM_FMUNMAP) == 0
            && mapq >= 15
        {
            let mtid = reader.mtid();
            if mtid >= 0 && mtid != self.tid {
                out.inter_total += 1;
                if mtid == self.partner_tid {
                    out.inter_to_partner += 1;
                }
                if !self.inter_tids.contains(&mtid) {
                    self.inter_tids.push(mtid);
                }
            }
        }

        // 4. Exact supporting-fragment mate verification
        if let Some(frags) = self.track_frags {
            let qh = reader.qname_hash();
            if frags.binary_search(&qh).is_ok() {
                let has_xa = *xa_cached.get_or_insert_with(|| reader.aux_str(b"XA").is_some());
                let is_r1 = (flag & BAM_FREAD1) != 0;
                out.frag_hits.push((qh, is_r1, mapq, has_xa));
            }
        }
        if out.win_reads > ((profile.max_local_depth() / Self::window_scale(profile)) * 1.5).max(300.0) as usize {
            self.full = true;
        }
    }

    fn finish(self, profile: &SampleProfile) -> BreakendProbe {
        let mut out = self.out;
        out.win_dp = out.win_reads as f64 * Self::window_scale(profile);
        if out.win_reads > 0 {
            out.low_mapq_frac = self.win_low_mq as f32 / out.win_reads as f32;
            out.xa_frac = self.win_xa as f32 / out.win_reads as f32;
        }
        out.inter_chroms = self.inter_tids.len();
        out
    }
}

/// Run probes of one contig, sorted by `start`, reading what they share once.
fn run_probes(reader: &mut BamReader, probes: &mut [Probe], profile: &SampleProfile) -> Result<(), String> {
    const SKIP: u16 = BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FDUP | BAM_FSUPPLEMENTARY;
    const MIN_JUMP: i64 = 1000;
    let end = probes.iter().map(|p| p.end).max().unwrap_or(0);
    let (mut first, mut seen) = (0, -1); // probes before `first` are done, as are reads up to `seen`
    reader.seek_coords(probes[0].tid, probes[0].start, end)?;
    while first < probes.len() && reader.next_record()? {
        let pos = reader.pos();
        if pos <= seen {
            continue;
        }
        if (reader.flag() & SKIP) == 0 {
            let ref_end = pos + ref_length(reader.cigar()).max(1);
            for p in probes[first..].iter_mut().take_while(|p| p.start < ref_end) {
                if !p.full && pos < p.end {
                    p.add(reader, profile);
                }
            }
        }
        let full = probes[first].full;
        while probes.get(first).is_some_and(|p| p.full || p.end <= pos) {
            first += 1;
        }
        // Jump over the rest of a pileup
        if let Some(p) = probes.get(first).filter(|p| full && p.start > pos + MIN_JUMP) {
            seen = pos;
            reader.seek_coords(p.tid, p.start, end)?;
        }
    }
    Ok(())
}

/// Evaluate two-sided rearrangement filters (BND and INV). Returns `Some(reason)` to filter.
fn check_rearr_filter(
    c: &SvCandidate,
    p1: &BreakendProbe,
    p2: Option<&BreakendProbe>,
    profile: &SampleProfile,
) -> Option<&'static str> {
    let min_pe_only = profile.min_pe_only_support();
    if c.pe_count > 0 {
        let pe_stats = match p2 {
            Some(q) => compute_two_sided_pe(&p1.frag_hits, &q.frag_hits),
            None => TwoSidedPeStats::default(),
        };
        if pe_stats.paired == 0 {
            return Some("UNCONFIRMED_MATE");
        }
        if c.sr_count == 0 {
            if pe_stats.both_hi30_noxa < min_pe_only || pe_stats.both_hi30_noxa * 2 < pe_stats.paired
            {
                return Some("LOW_QUAL_MATE");
            }
        } else if pe_stats.both_hi30_noxa < 2
            || (c.both_hi_mapq_sr < 2 && pe_stats.both_hi30_noxa < min_pe_only)
        {
            return Some("LOW_QUAL_MATE");
        }
    }

    // Dispersed inter-chromosomal mate check (mobile element / dispersed repeat signature),
    // scaled relative to the sample's mean depth.
    if c.svtype == SvType::Bnd {
        let min_inter = ((profile.mean_depth * 0.25).round() as usize).max(6);
        let is_disp = |p: &BreakendProbe| {
            p.inter_chroms >= 4
                && p.inter_total >= min_inter
                && (p.inter_to_partner as f32 / p.inter_total as f32) < 0.65
        };
        if is_disp(p1) || p2.is_some_and(is_disp) {
            return Some("MEI_DISPERSED");
        }
    } else {
        let min_inv_inter = ((profile.mean_depth * 0.50).round() as usize).max(12);
        let is_inv_mei = |p: &BreakendProbe| p.inter_chroms >= 5 && p.inter_total >= min_inv_inter;
        if is_inv_mei(p1) || p2.is_some_and(is_inv_mei) {
            return Some("MEI_DISPERSED");
        }
    }
    None
}

/// Evaluate two-sided paralog/mate/VNTR filters for DEL and DUP. Returns `Some(reason)` to filter.
fn check_del_dup_filter(
    c: &SvCandidate,
    p1: &BreakendProbe,
    p2: Option<&BreakendProbe>,
    max_dp_obs: usize,
    max_win_dp: f64,
    max_lmq: f32,
    max_xa: f32,
    contigs: &[(String, i64)],
    fasta: &FastaReader,
    profile: &SampleProfile,
) -> Option<&'static str> {
    if max_xa >= 0.80 && (max_lmq >= 0.25 || c.mean_mapq < 35.0) {
        return Some("HIGH_XA_PARALOG");
    }
    if c.exact_support() == 0 && c.pe_count > 0 {
        let min_pe_only = profile.min_pe_only_support();
        let pe_stats = match p2 {
            Some(q) => compute_two_sided_pe(&p1.frag_hits, &q.frag_hits),
            None => TwoSidedPeStats::default(),
        };
        if pe_stats.paired == 0 {
            return Some("UNCONFIRMED_MATE");
        }
        let min_clean = (min_pe_only.saturating_sub(1)).max(3);
        let min_noxa = (min_pe_only / 2).max(2);
        if pe_stats.both_hi20 < min_clean
            || pe_stats.both_hi20 * 2 < pe_stats.paired
            || pe_stats.both_hi20_noxa < min_noxa
            || pe_stats.both_hi20_noxa * 3 < pe_stats.paired
        {
            return Some("LOW_QUAL_MATE");
        }
    }

    // Tandem-repeat / VNTR expansion artifact filtering for DUP calls
    if c.svtype == SvType::Dup && c.svlen.abs() <= 2000 {
        let chrom = &contigs[c.tid1 as usize].0;
        if let Some(dup_seq) = fasta.fetch(chrom, c.pos1, c.pos2.min(c.pos1 + 500)) {
            let (k4, tsim) = seq_repeat_metrics(&dup_seq);
            if k4 < 0.45 && tsim >= 0.60 {
                let vntr_pileup = (max_dp_obs as f64) > profile.mean_depth * 2.5
                    || max_win_dp > profile.mean_depth * 2.5;
                let vntr_ambig = (c.mean_mapq < 45.0 && (max_lmq >= 0.18 || max_xa >= 0.30))
                    || c.mean_mapq < 20.0;
                let single_strand =
                    c.pe_count == 0 && c.sr_count >= 3 && (c.fwd_sr == 0 || c.rev_sr == 0);
                let pe_only_vntr = c.sr_count == 0 && c.pe_count > 0;
                if vntr_pileup || vntr_ambig || single_strand || pe_only_vntr {
                    return Some("VNTR_DUP_ARTIFACT");
                }
            }
        }
    }
    None
}

pub fn genotype(vaf: f32, ref_reads: usize) -> &'static str {
    if vaf >= 0.78 && ref_reads <= 2 { "1/1" } else { "0/1" }
}

/// Filter and genotype candidates in-place.
pub fn filter_and_genotype(
    cands: &mut [SvCandidate],
    bam_path: &str,
    ref_path: &str,
    contigs: &[(String, i64)],
    fasta: &FastaReader,
    profile: &SampleProfile,
    threads: usize,
) -> Result<(), String> {
    let min_sr = profile.min_sr_support();
    let min_pe_only = profile.min_pe_only_support();
    let max_dp = profile.max_local_depth();
    let has_pe_lib = profile.isize_median > 1.5 * profile.read_len as f64;

    // Identify reciprocal inversion breakends (++ paired with -- at the same locus)
    let mut has_recip_inv = vec![false; cands.len()];
    let inv_tol = profile.isize_max.max(600);
    for i in 0..cands.len() {
        if cands[i].svtype != SvType::Inv {
            continue;
        }
        for j in (i + 1)..cands.len() {
            if cands[j].svtype != SvType::Inv || cands[j].tid1 != cands[i].tid1 {
                continue;
            }
            if cands[j].dir1 != cands[i].dir1
                && (cands[j].pos1 - cands[i].pos1).abs() <= inv_tol
                && (cands[j].pos2 - cands[i].pos2).abs() <= inv_tol
                && (cands[i].sr_count >= min_sr || cands[i].pe_count >= min_pe_only)
                && (cands[j].sr_count >= min_sr || cands[j].pe_count >= min_pe_only)
            {
                has_recip_inv[i] = true;
                has_recip_inv[j] = true;
            }
        }
    }

    // Candidates that pass the checks on their own evidence are looked up in the alignments
    let mut probed: Vec<(usize, bool)> = Vec::new(); // with whether both sides are needed
    for (idx, c) in cands.iter_mut().enumerate() {
        // Alleles from repeat assembly are already genotyped against all local fragments
        if let Some(r) = &c.repeat {
            c.gt = r.gt;
            c.filter = if r.prob < MIN_CALL_PROB { "LOW_REPEAT_PROB" } else { "PASS" };
            continue;
        }
        let abs_len = c.svlen.abs();
        if matches!(c.svtype, SvType::Del | SvType::Ins | SvType::Dup) && abs_len < 30 {
            c.filter = "MIN_SIZE";
            continue;
        }
        if c.svtype == SvType::Ins && c.alt_seq.is_empty() {
            c.filter = "UNRESOLVED_INS";
            continue;
        }
        if c.max_mapq < 20 || c.mean_mapq < 15.0 {
            c.filter = "LOW_MAPQ";
            continue;
        }
        if !has_sufficient_support(c, profile) {
            c.filter = "LOW_SUPPORT";
            continue;
        }

        // Uncorroborated assembly-only calls (no SR/PE/CIGAR/CLIP evidence) require higher
        // depth-scaled fragment support and anchor MAPQ to suppress repeat/chimeric artifacts.
        let asm_only = c.asm_validated
            && c.sr_count == 0
            && c.pe_count == 0
            && c.cigar_count == 0
            && c.clip_count == 0;
        let min_asm_only = ((profile.mean_depth * 0.18).round() as usize).clamp(4, 14);
        if asm_only {
            if c.asm_count < min_asm_only {
                c.filter = "LOW_ASM_SUPPORT";
                continue;
            }
            if c.max_mapq < 30 || c.mean_mapq < 25.0 {
                c.filter = "LOW_ASM_MAPQ";
                continue;
            }
            if c.is_long_local_repeat_ins {
                c.filter = "UNRESOLVED_REPEAT_INS";
                continue;
            }
        }

        // Pre-seek structural sanity checks for rearrangements and large SR-only calls
        if matches!(c.svtype, SvType::Bnd | SvType::Inv) {
            if c.max_mapq < 30 || (c.sr_count == 0 && c.pe_count < min_pe_only + 2) {
                c.filter = "LOW_QUAL_REARR";
                continue;
            }
            if c.pe_count == 0 && has_pe_lib {
                if c.svtype == SvType::Bnd {
                    c.filter = "SR_ONLY_REARR";
                    continue;
                }
                let inv_span = (c.pos2 - c.pos1).abs();
                if inv_span >= profile.isize_max || !has_recip_inv[idx] || c.sr_count < min_sr + 2 {
                    c.filter = "SR_ONLY_REARR";
                    continue;
                }
            }
            if c.svtype == SvType::Inv
                && c.sr_count == 0
                && (c.pos2 - c.pos1).abs() < profile.isize_max
            {
                c.filter = "SMALL_PE_INV";
                continue;
            }
        }
        if c.pe_count == 0 && needs_pairs(c, profile) {
            c.filter = "NO_PE_LARGE_SV";
            continue;
        }

        let need_two_sides = matches!(c.svtype, SvType::Bnd | SvType::Inv)
            || (matches!(c.svtype, SvType::Del | SvType::Dup)
                && ((c.pos2 - c.pos1).abs() > 300 || c.pe_count > 0));
        probed.push((idx, need_two_sides));
    }

    let mut probes: Vec<Probe> = Vec::new();
    for &(idx, two_sides) in &probed {
        let c = &cands[idx];
        let track_pe = c.pe_count > 0
            && (matches!(c.svtype, SvType::Bnd | SvType::Inv) || c.exact_support() == 0);
        let frags = (track_pe && !c.frags.is_empty()).then_some(c.frags.as_slice());
        probes.push(Probe::new(2 * idx, c.tid1, c.pos1, c.dir1, c.tid2, frags, track_pe, profile));
        if two_sides {
            probes.push(Probe::new(2 * idx + 1, c.tid2, c.pos2, c.dir2, c.tid1, frags, track_pe, profile));
        }
    }
    probes.sort_by_key(|p| (p.tid, p.start));
    let groups: Vec<Mutex<&mut [Probe]>> =
        probes.chunk_by_mut(|a, b| profile.read_on((a.tid, a.end), (b.tid, b.start))).map(Mutex::new).collect();
    parallel(groups.len(), threads, bam_path, ref_path, false, |i, reader, _| {
        run_probes(reader, &mut groups[i].lock().unwrap(), profile)
    })?;
    drop(groups);
    let mut found: HashMap<usize, BreakendProbe> =
        probes.into_iter().map(|p| (p.id, p.finish(profile))).collect();

    for (idx, _) in probed {
        let c = &mut cands[idx];
        let (p1, p2) = (found.remove(&(2 * idx)).expect("probed"), found.remove(&(2 * idx + 1)));

        c.local_dp = p1.dp;
        let effective_ref = if c.asm_validated {
            c.asm_ref_count
        } else {
            p1.ref_span
        };
        c.ref_reads = effective_ref;

        let max_dp_obs = p2.as_ref().map_or(p1.dp, |q| p1.dp.max(q.dp));
        let max_win_dp = p2.as_ref().map_or(p1.win_dp, |q| p1.win_dp.max(q.win_dp));
        let max_lmq = p2
            .as_ref()
            .map_or(p1.low_mapq_frac, |q| p1.low_mapq_frac.max(q.low_mapq_frac));
        let max_xa = p2
            .as_ref()
            .map_or(p1.xa_frac, |q| p1.xa_frac.max(q.xa_frac));

        if (max_dp_obs as f64) > max_dp || max_win_dp > max_dp {
            c.filter = "HIGH_DEPTH";
            continue;
        }
        if matches!(c.svtype, SvType::Bnd | SvType::Inv) {
            if max_lmq > 0.40 {
                c.filter = "LOW_MAPQ_REGION";
                continue;
            }
            if let Some(reason) = check_rearr_filter(c, &p1, p2.as_ref(), profile) {
                c.filter = reason;
                continue;
            }
        } else {
            if max_lmq > 0.55
                && c.mean_mapq < 35.0
                && c.both_hi_mapq_sr < min_sr
                && !(c.asm_validated && c.max_mapq >= 40)
            {
                c.filter = "LOW_MAPQ_REGION";
                continue;
            }
            if matches!(c.svtype, SvType::Del | SvType::Dup) {
                if let Some(reason) = check_del_dup_filter(
                    c,
                    &p1,
                    p2.as_ref(),
                    max_dp_obs,
                    max_win_dp,
                    max_lmq,
                    max_xa,
                    contigs,
                    fasta,
                    profile,
                ) {
                    c.filter = reason;
                    continue;
                }
            }
        }

        let alt = c.total_support();
        // For assembled calls, floor the VAF denominator by 3/4 of local_dp so tied repeat reads
        // that score equally on REF and ALT cannot artificially inflate VAF.
        let denom = if c.asm_validated {
            (alt + effective_ref).max(p1.dp * 3 / 4).max(1) as f32
        } else {
            (alt + effective_ref).max(1) as f32
        };
        c.vaf = alt as f32 / denom;
        let min_vaf = if profile.germline { 0.12 } else { 0.06 };
        if c.vaf < min_vaf {
            c.filter = "LOW_VAF";
            continue;
        }
        if c.svtype == SvType::Bnd {
            if let Some(ref q) = p2 {
                let vaf2 = alt as f32 / (alt + q.ref_span).max(1) as f32;
                if vaf2 < min_vaf * 0.5 {
                    c.filter = "LOW_VAF_MATE";
                    continue;
                }
            }
        }

        c.gt = c.recruited_gt.unwrap_or(genotype(c.vaf, effective_ref));

        c.filter = "PASS";
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_stray_sr_does_not_reject_strong_pe() {
        let profile = SampleProfile::default(); // 30x -> min_sr=3, min_pe_only=5
        let c = SvCandidate {
            sr_count: 1,
            pe_count: 20,
            frags: (0..20).collect(),
            ..Default::default()
        };
        assert!(has_sufficient_support(&c, &profile));
    }

    #[test]
    fn test_two_sided_pe_confirmation_requires_opposite_mates_and_clean_mapq() {
        // Fragment 1: R1 at pos1 (MQ=60, no XA), R2 at pos2 (MQ=60, no XA) -> clean!
        // Fragment 2: R1 at pos1 (MQ=60, no XA), R2 at pos2 (MQ=0, XA=true) -> fails both_hi20!
        // Fragment 3: R1 at pos1 (MQ=60, no XA), SAME R1 seen in overlapping pos2 window -> MUST NOT count!
        // Fragment 4: R1 at pos1 (MQ=45, XA=true), R2 at pos2 (MQ=60, no XA) -> hi20 but NOT noxa!
        let hits1 = vec![
            (1, true, 60, false),
            (2, true, 60, false),
            (3, true, 60, false),
            (4, true, 45, true),
        ];
        let hits2 = vec![
            (1, false, 60, false),
            (2, false, 0, true),
            (3, true, 60, false),
            (4, false, 60, false),
        ];
        let stats = compute_two_sided_pe(&hits1, &hits2);
        assert_eq!(stats.paired, 3);
        assert_eq!(stats.both_hi20, 2);
        assert_eq!(stats.both_hi20_noxa, 1);
        assert_eq!(stats.both_hi30_noxa, 1);
    }

    #[test]
    fn test_seq_repeat_metrics_distinguishes_vntr_from_unique() {
        let vntr = b"AGGGAGGAGGGAGGAGGGAGGAGGGAGGAGGGAGGAGGGAGGAGGGAGGAGGGAGGAGGG";
        let (k4_v, tsim_v) = seq_repeat_metrics(vntr);
        assert!(k4_v < 0.35 && tsim_v > 0.85, "k4={} tsim={}", k4_v, tsim_v);

        let uniq = b"CAGTGGTCATAGCTTGAACCGGTTATCCGGAATGCTAGCATCGATCGATTCGGCCAATT";
        let (k4_u, tsim_u) = seq_repeat_metrics(uniq);
        assert!(k4_u > 0.65 && tsim_u < 0.50, "k4={} tsim={}", k4_u, tsim_u);
    }
}
