use crate::hts::{
    ref_length, revcomp, BamReader, FastaReader, BAM_FDUP, BAM_FMREVERSE, BAM_FMUNMAP, BAM_FPAIRED,
    BAM_FQCFAIL, BAM_FREAD1, BAM_FREVERSE, BAM_FSECONDARY, BAM_FSUPPLEMENTARY, BAM_FUNMAP,
    CIGAR_D, CIGAR_EQ, CIGAR_H, CIGAR_I, CIGAR_M, CIGAR_N, CIGAR_S, CIGAR_X,
};
use crate::insertion::Anchor;
use crate::local_asm::{assemble_locus_with_ref, ActiveLocus, AssembledSv, LocalRead, ASM_FLANK};
use crate::repeat_asm::{
    call_repeat_locus, repeat_interval, wanted_mates, DeferredRepeat, RepeatLocus, MAX_CORE, MAX_PERIOD,
};
use crate::stats::SampleProfile;
use std::collections::{HashMap, VecDeque};
use std::ops::Range;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord, Default)]
pub enum Dir {
    #[default]
    Plus,  // sequence extends to the right (keeps left of pos: t[p[ or t]p])
    Minus, // sequence extends to the left (keeps right of pos: ]p]t or [p[t)
}

#[derive(Debug, Clone)]
pub struct IndelEv {
    pub tid: i32,
    pub pos: i64, // 0-based anchor position (base before indel)
    pub is_ins: bool,
    pub len: i64,
    pub seq: Vec<u8>,
    pub mapq: u8,
    pub qhash: u64,
}

#[derive(Debug, Clone)]
pub struct SplitEv {
    pub tid1: i32,
    pub pos1: i64, // 0-based breakend coordinate
    pub dir1: Dir,
    pub tid2: i32,
    pub pos2: i64,
    pub dir2: Dir,
    pub ins_seq: Vec<u8>,
    pub mapq: u8, // min(a.mapq, b.mapq)
    pub is_rev: bool,
    pub has_xa: bool,
    pub qhash: u64,
}

#[derive(Debug, Clone)]
pub struct ClipEv {
    pub pos: i64,
    pub is_right: bool,
    pub seq: Vec<u8>,
    /// `seq` with low-quality bases masked to N.
    pub masked: Vec<u8>,
    pub mapq: u8,
    pub qhash: u64,
}

#[derive(Debug, Clone)]
pub struct DiscPair {
    pub tid1: i32,
    pub pos1: i64,
    pub dir1: Dir,
    pub tid2: i32,
    pub pos2: i64,
    pub dir2: Dir,
    pub mapq: u8,
    pub has_xa: bool,
    pub qhash: u64,
}

pub const DEPTH_BIN: i64 = 100;

#[derive(Default)]
pub struct ChunkEvidence {
    pub indels: Vec<IndelEv>,
    pub intra_splits: Vec<SplitEv>,
    pub inter_splits: Vec<SplitEv>,
    pub clips: Vec<ClipEv>,
    pub intra_pairs: Vec<DiscPair>,
    pub inter_pairs: Vec<DiscPair>,
    pub assembled_svs: Vec<AssembledSv>,
    /// Repeat loci that wait for mates mapped elsewhere.
    pub deferred_repeats: Vec<DeferredRepeat>,
    pub anchors: Vec<Anchor>,
    /// Clip positions `(pos, is_right)` of supplementary records, whose sequence is not available.
    pub supp_clips: Vec<(i64, bool)>,
    /// Primary read starts per `DEPTH_BIN` bases from `depth_start`.
    pub read_starts: Vec<u32>,
    pub depth_start: i64,
}

/// Reads needed beyond a range: room for the window of a repeat at either end of it.
pub fn read_margin(profile: &SampleProfile) -> i64 {
    MAX_CORE as i64 + 2 * profile.repeat_flank() + 1000
}

#[derive(Debug, Clone)]
struct AlnSeg {
    tid: i32,
    ref_start: i64,
    ref_end: i64,
    q_start: i64,
    q_end: i64,
    is_rev: bool,
    mapq: u8,
}

pub fn canonicalize_pair(
    tid1: i32,
    pos1: i64,
    dir1: Dir,
    tid2: i32,
    pos2: i64,
    dir2: Dir,
) -> (i32, i64, Dir, i32, i64, Dir, bool) {
    if (tid1, pos1, dir1) <= (tid2, pos2, dir2) {
        (tid1, pos1, dir1, tid2, pos2, dir2, false)
    } else {
        (tid2, pos2, dir2, tid1, pos1, dir1, true)
    }
}

fn parse_cigar_str(s: &str) -> Vec<(u8, i64)> {
    let mut ops = Vec::new();
    let mut num = 0i64;
    for b in s.bytes() {
        if b.is_ascii_digit() {
            num = num * 10 + (b - b'0') as i64;
        } else {
            if num > 0 {
                ops.push((b, num));
            }
            num = 0;
        }
    }
    ops
}

fn seg_from_cigar_ops(
    tid: i32,
    ref_start: i64,
    is_rev: bool,
    same_strand_as_primary: bool,
    ops: &[(u8, i64)],
    mapq: u8,
) -> AlnSeg {
    let mut lead_clip = 0i64;
    let mut aligned_q = 0i64;
    let mut ref_len = 0i64;
    let mut total_q = 0i64;
    let mut seen_aln = false;

    for &(op, len) in ops {
        match op {
            b'S' | b'H' => {
                if !seen_aln {
                    lead_clip += len;
                }
                total_q += len;
            }
            b'M' | b'=' | b'X' => {
                seen_aln = true;
                aligned_q += len;
                ref_len += len;
                total_q += len;
            }
            b'I' => {
                seen_aln = true;
                aligned_q += len;
                total_q += len;
            }
            b'D' | b'N' => {
                seen_aln = true;
                ref_len += len;
            }
            _ => {}
        }
    }

    let (q_start, q_end) = if same_strand_as_primary {
        (lead_clip, lead_clip + aligned_q)
    } else {
        let qs = total_q - (lead_clip + aligned_q);
        (qs, qs + aligned_q)
    };

    AlnSeg {
        tid,
        ref_start,
        ref_end: ref_start + ref_len,
        q_start,
        q_end,
        is_rev,
        mapq,
    }
}

/// Convert two adjacent alignment segments (ordered along primary read query coordinates,
/// `a.q_start < b.q_start`) into a canonical breakend junction.
fn junction_from_segments(
    a: &AlnSeg,
    b: &AlnSeg,
    primary_seq: &[u8],
    primary_is_rev: bool,
    has_xa: bool,
    qhash: u64,
) -> Option<SplitEv> {
    let q_overlap = a.q_end - b.q_start;
    if q_overlap > 40 {
        return None;
    }
    if (a.q_end - a.q_start) < 20 || (b.q_end - b.q_start) < 20 {
        return None;
    }

    let a_same = a.is_rev == primary_is_rev;
    let b_same = b.is_rev == primary_is_rev;
    let mh = q_overlap.max(0);

    let (pos1, dir1) = if a_same {
        ((a.ref_end - 1).max(0), Dir::Plus)
    } else {
        (a.ref_start.max(0), Dir::Minus)
    };
    let (pos2, dir2) = if b_same {
        ((b.ref_start + mh).max(0), Dir::Minus)
    } else {
        ((b.ref_end - 1 - mh).max(0), Dir::Plus)
    };

    let mut ins_seq = Vec::new();
    if b.q_start > a.q_end && (b.q_start as usize) <= primary_seq.len() {
        let slice = &primary_seq[a.q_end as usize..b.q_start as usize];
        if a_same {
            ins_seq.extend_from_slice(slice);
        } else {
            ins_seq = revcomp(slice);
        }
    }

    let min_mq = a.mapq.min(b.mapq);

    // Handle same-strand insertions (including those with a short target-site duplication
    // where pos2 <= pos1) BEFORE canonicalization would otherwise turn them into a tiny DUP.
    if a.tid == b.tid && dir1 == Dir::Plus && dir2 == Dir::Minus {
        let ref_gap = pos2 - pos1 - 1;
        if ins_seq.len() as i64 >= 25 && ref_gap >= -50 && ref_gap <= 25 {
            // If there is a TSD overlap (ref_gap < 0), include the duplicated ref bases from the read
            let tsd = (-ref_gap).max(0) as usize;
            let mut full_ins = Vec::with_capacity(tsd + ins_seq.len());
            if tsd > 0 && a_same {
                let end_q = (a.q_end as usize).min(primary_seq.len());
                let start_q = end_q.saturating_sub(tsd);
                full_ins.extend_from_slice(&primary_seq[start_q..end_q]);
            }
            full_ins.extend_from_slice(&ins_seq);
            let anchor = pos1.min(pos2.saturating_sub(1)).max(0);
            return Some(SplitEv {
                tid1: a.tid,
                pos1: anchor,
                dir1: Dir::Plus,
                tid2: a.tid,
                pos2: anchor + 1,
                dir2: Dir::Minus,
                ins_seq: full_ins,
                mapq: min_mq,
                is_rev: primary_is_rev,
                has_xa,
                qhash,
            });
        }
        if ref_gap.abs() < 25 && (ins_seq.len() as i64) < 25 {
            return None;
        }
    }

    let (ct1, cp1, cd1, ct2, cp2, cd2, swapped) =
        canonicalize_pair(a.tid, pos1, dir1, b.tid, pos2, dir2);
    // Swapping breakends of an opposite-strand (++ or --) junction reverses traversal direction.
    if swapped && !ins_seq.is_empty() && cd1 == cd2 {
        ins_seq = revcomp(&ins_seq);
    }

    Some(SplitEv {
        tid1: ct1,
        pos1: cp1,
        dir1: cd1,
        tid2: ct2,
        pos2: cp2,
        dir2: cd2,
        ins_seq,
        mapq: min_mq,
        is_rev: primary_is_rev,
        has_xa,
        qhash,
    })
}

/// Detect a 3-segment spanning templated insertion within a single read:
/// flanking segments `a` and `b` map to the same contig/strand within [-50, 5]bp on the reference
/// while jumping over a middle segment (donor from another contig or distant locus).
fn spanning_templated_ins(
    a: &AlnSeg,
    b: &AlnSeg,
    primary_seq: &[u8],
    primary_is_rev: bool,
    has_xa: bool,
    qhash: u64,
) -> Option<SplitEv> {
    if a.tid != b.tid || a.is_rev != primary_is_rev || b.is_rev != primary_is_rev {
        return None;
    }
    if a.mapq.min(b.mapq) < 20 {
        return None;
    }
    if (a.q_end - a.q_start) < 20 || (b.q_end - b.q_start) < 20 {
        return None;
    }
    let ref_gap = b.ref_start - a.ref_end;
    if ref_gap < -50 || ref_gap > 5 {
        return None;
    }
    if b.q_start <= a.q_end || (b.q_start as usize) > primary_seq.len() {
        return None;
    }
    let tsd = (-ref_gap).max(0) as usize;
    let ins_core_len = (b.q_start - a.q_end) as usize;
    if tsd + ins_core_len < 25 {
        return None;
    }
    let start_q = (a.q_end as usize).saturating_sub(tsd);
    let full_ins = primary_seq[start_q..b.q_start as usize].to_vec();
    let anchor = (a.ref_end - 1).min(b.ref_start.saturating_sub(1)).max(0);
    Some(SplitEv {
        tid1: a.tid,
        pos1: anchor,
        dir1: Dir::Plus,
        tid2: a.tid,
        pos2: anchor + 1,
        dir2: Dir::Minus,
        ins_seq: full_ins,
        mapq: a.mapq.min(b.mapq),
        is_rev: primary_is_rev,
        has_xa,
        qhash,
    })
}

impl ChunkEvidence {
    /// Add the evidence of the range that follows.
    pub fn append(&mut self, mut next: ChunkEvidence) {
        self.indels.append(&mut next.indels);
        self.intra_splits.append(&mut next.intra_splits);
        self.inter_splits.append(&mut next.inter_splits);
        self.clips.append(&mut next.clips);
        self.intra_pairs.append(&mut next.intra_pairs);
        self.inter_pairs.append(&mut next.inter_pairs);
        self.assembled_svs.append(&mut next.assembled_svs);
        self.deferred_repeats.append(&mut next.deferred_repeats);
        self.anchors.append(&mut next.anchors);
        self.supp_clips.append(&mut next.supp_clips);
        self.read_starts.append(&mut next.read_starts);
    }

    /// Mean depth over a few hundred bases around `pos`, from read starts.
    pub fn depth_near(&self, pos: i64, read_len: i64) -> f64 {
        let b = ((pos - self.depth_start) / DEPTH_BIN).max(0) as usize;
        let bins = &self.read_starts[b.saturating_sub(3).min(self.read_starts.len())
            ..(b + 3).min(self.read_starts.len())];
        let starts: u32 = bins.iter().sum();
        starts as f64 * read_len as f64 / (bins.len().max(1) as f64 * DEPTH_BIN as f64)
    }
}

/// Replace bases below Q10 by N.
pub fn mask_low_quality(seq: &mut [u8], qual: &[u8]) {
    for (b, &q) in seq.iter_mut().zip(qual) {
        if q < 10 {
            *b = b'N';
        }
    }
}

fn masked(seq: &[u8], qual: &[u8]) -> Vec<u8> {
    let mut out = seq.to_vec();
    mask_low_quality(&mut out, qual);
    out
}

fn push_supplementary_clips(pos: i64, cigar: &[u32], min_clip: usize, out: &mut Vec<(i64, bool)>) {
    let clipped = |c: Option<&u32>| {
        c.is_some_and(|&c| matches!(c & 0xF, CIGAR_S | CIGAR_H) && (c >> 4) as usize >= min_clip)
    };
    if clipped(cigar.first()) {
        out.push((pos, false));
    }
    if clipped(cigar.last()) {
        out.push((pos + ref_length(cigar), true));
    }
}

/// Copy the current record for local assembly, masking bases below Q10 as N.
/// Unmapped reads are kept (forward-strand, at their mate's position) if the mate is mapped.
pub fn local_read(reader: &BamReader, mut seq: Vec<u8>) -> Option<LocalRead> {
    let flag = reader.flag();
    let unmapped = (flag & BAM_FUNMAP) != 0;
    if reader.qlen() < 35 || (unmapped && ((flag & BAM_FPAIRED) == 0 || (flag & BAM_FMUNMAP) != 0)) {
        return None;
    }
    reader.seq_into(&mut seq);
    mask_low_quality(&mut seq, reader.qual());
    let mut qual = reader.qual().to_vec();
    // In FR pairs, the unmapped mate comes from the opposite strand of its mapped mate.
    // BWA-MEM copies the mate's BAM_FREVERSE flag onto the unmapped read (so both flags match),
    // whereas other aligners leave BAM_FREVERSE=0; reverse-complement whenever the stored
    // orientation matches the mapped mate's strand.
    if unmapped && ((flag & BAM_FREVERSE) != 0) == ((flag & BAM_FMREVERSE) != 0) {
        seq = revcomp(&seq);
        qual.reverse();
    }
    let ref_len = ref_length(reader.cigar());
    let pos = reader.pos();
    Some(LocalRead {
        pos,
        ref_end: pos + if unmapped { 1 } else { ref_len },
        isize: if unmapped { 0 } else { reader.isize().clamp(i32::MIN as i64, i32::MAX as i64) as i32 },
        mtid: if unmapped { -1 } else { reader.mtid() },
        mpos: if unmapped { -1 } else { reader.mpos() },
        mapq: if unmapped { 0 } else { reader.mapq() },
        flag,
        qhash: reader.qname_hash(),
        seq,
        qual,
    })
}

fn push_active_signal(
    loci: &mut VecDeque<ActiveLocus>,
    pos: i64,
    mapq: u8,
    qhash: u64,
    is_right_clip: bool,
    is_left_clip: bool,
) {
    if let Some(last) = loci.back_mut() {
        let gap = pos - last.end;
        let span = pos.max(last.end) - pos.min(last.start);
        // Group nearby abnormal signals within 250bp, or bridge right-clips to left-clips up to 850bp for DELs
        let merge = (gap <= 250 && span <= 1000)
            || (last.has_right_clip && is_left_clip && gap <= 850 && span <= 1000);
        if merge {
            last.add_signal(pos, mapq, qhash, is_right_clip, is_left_clip);
            return;
        }
    }
    loci.push_back(ActiveLocus::new(pos, mapq, qhash, is_right_clip, is_left_clip));
}

fn flush_ready_loci(
    loci: &mut VecDeque<ActiveLocus>,
    read_buf: &VecDeque<LocalRead>,
    current_pos: i64,
    flush_all: bool,
    owned: &Range<i64>,
    tid: i32,
    chrom: &str,
    fasta: &FastaReader,
    profile: &SampleProfile,
    out: &mut Vec<AssembledSv>,
    deferred: &mut Vec<DeferredRepeat>,
    repeats: &mut Vec<(i64, i64)>,
) {
    let flank = profile.repeat_flank();
    let gather = |s: i64, e: i64| -> Vec<&LocalRead> {
        read_buf.iter().take_while(|r| r.pos <= e).filter(|r| r.ref_end >= s).collect()
    };
    while let Some(front) = loci.front_mut() {
        if !flush_all && current_pos <= front.ready_at.max(front.end + 900) {
            break;
        }
        if !front.is_active(profile) || repeats.last().is_some_and(|r| front.start >= r.0 && front.end <= r.1) {
            loci.pop_front();
            continue;
        }
        let (start, end) = (front.start, front.end);
        let margin = MAX_CORE as i64 + flank;
        let big_s = (start - margin).max(0);
        let big = fasta.fetch(chrom, big_s, end + margin).unwrap_or_default();
        let (cs, ce) = if big.is_empty() {
            (0, 0)
        } else {
            repeat_interval(&big, (start - big_s) as usize, (end - big_s) as usize, 100, MAX_PERIOD)
        };
        let window = (cs - (flank as usize).min(cs), (ce + flank as usize).min(big.len()));
        if ce > 0 && ce - cs <= MAX_CORE && cs as i64 >= flank && !big[window.0..window.1].contains(&b'N') {
            let (ws, we) = window;
            front.ready_at = big_s + we as i64;
            if !flush_all && current_pos <= front.ready_at {
                break; // wait for the reads of the right flank
            }
            loci.pop_front();
            // Neighbouring loci can share part of a repeat: report each site once
            let reported_to = repeats.last().map_or(i64::MIN, |r| r.1);
            repeats.push((big_s + cs as i64, big_s + ce as i64));
            if !owned.contains(&start) {
                continue;
            }
            let ref_win = &big[ws..we];
            let win_start = big_s + ws as i64;
            let win_end = big_s + we as i64;
            let reads = gather(win_start, win_end);
            // Collapsed paralogs are not diploid; in tumor-normal mode fall back to local assembly
            // so amplified tumor regions are not dropped silently.
            let max_reads = 2.0 * profile.mean_depth * ref_win.len() as f64 / profile.read_len as f64;
            if reads.len() as f64 > max_reads {
                if !profile.germline {
                    let window = ((start - ASM_FLANK).max(0), end + ASM_FLANK);
                    if let Some(ref_win) = fasta.fetch(chrom, window.0, window.1 - 1) {
                        out.append(&mut assemble_locus_with_ref(tid, window.0, &ref_win, gather(window.0, window.1), profile));
                    }
                }
                continue;
            }
            let loc = RepeatLocus { win_start, ref_win, core: (cs - ws, ce - ws) };
            let wanted = if profile.germline { wanted_mates(tid, &loc, &reads, profile) } else { Vec::new() };
            if wanted.len() >= profile.min_combined_support() {
                deferred.push(DeferredRepeat { tid, win_start, win_end, core: loc.core, reported_to, wanted });
                continue;
            }
            out.extend(call_repeat_locus(tid, &loc, &reads, profile).into_iter().filter(|c| c.pos > reported_to));
            continue;
        }
        loci.pop_front();
        if !owned.contains(&start) {
            continue;
        }
        let window = ((start - ASM_FLANK).max(0), end + ASM_FLANK);
        if let Some(ref_win) = fasta.fetch(chrom, window.0, window.1 - 1) {
            out.append(&mut assemble_locus_with_ref(tid, window.0, &ref_win, gather(window.0, window.1), profile));
        }
    }
}

/// Emit a discordant pair from `(tid, pos)` if it is the canonical first read, or if its mate
/// `(mtid, mpos)` lies outside `scanned_regions` (a mate inside a chunk's scan margin may cause
/// both ends to be emitted, which `cluster_pairs_and_merge` deduplicates by `qhash`).
fn should_emit_pair(
    tid: i32,
    pos: i64,
    mtid: i32,
    mpos: i64,
    is_read1: bool,
    scanned_regions: &[(i32, i64, i64)],
) -> bool {
    ((tid, pos) < (mtid, mpos) || (tid == mtid && pos == mpos && is_read1))
        || !scanned_regions
            .iter()
            .any(|&(rt, rs, re)| rt == mtid && mpos >= rs && mpos < re)
}

/// Evidence from the reads that start in `range`, which starts on a depth bin and is part of a chunk with
/// its margins. Calls and active loci belong to it if they start in `range` within `chunk` itself.
pub fn extract_evidence(
    reader: &mut BamReader,
    tid: i32,
    chrom: &str,
    range: Range<i64>,
    chunk: Range<i64>,
    fasta: &FastaReader,
    profile: &SampleProfile,
    name_to_tid: &HashMap<String, i32>,
    valid_tids: &[bool],
    scanned_regions: &[(i32, i64, i64)],
) -> Result<ChunkEvidence, String> {
    let buf_span = read_margin(profile);
    let owned = range.start.max(chunk.start)..range.end.min(chunk.end);
    // The lead-in finds the same active loci and repeats before `range` as the scan of the range before
    let seek_beg = (range.start - 2 * buf_span).max(0);
    let seek_end = range.end + buf_span;
    reader.seek_coords(tid, seek_beg, seek_end)?;

    let mut ev = ChunkEvidence {
        read_starts: vec![0; ((range.end - range.start + DEPTH_BIN - 1) / DEPTH_BIN) as usize],
        depth_start: range.start,
        ..Default::default()
    };
    let mut seq_buf: Vec<u8> = Vec::with_capacity(256);
    let mut cigar_ops: Vec<(u8, i64)> = Vec::with_capacity(16);
    let mut read_buf: VecDeque<LocalRead> = VecDeque::with_capacity(512);
    let mut free_seqs: Vec<Vec<u8>> = Vec::with_capacity(64);
    let mut repeats: Vec<(i64, i64)> = Vec::new(); // intervals already assembled
    let mut pending_loci: VecDeque<ActiveLocus> = VecDeque::with_capacity(32);

    let non_primary_flags = BAM_FSECONDARY | BAM_FQCFAIL | BAM_FDUP | BAM_FSUPPLEMENTARY;
    let min_indel = 25i64;
    let min_clip = 12usize;
    let max_buf_reads =
        ((profile.max_local_depth() * buf_span as f64 / profile.read_len.max(70) as f64) as usize).clamp(600, 12000);

    // Mapped reads with an unmapped mate: fragment hash -> alignment end
    let mut unmapped_mate_ends: HashMap<u64, i64> = HashMap::new();

    while reader.next_record()? {
        let flag = reader.flag();
        if (flag & non_primary_flags) != 0 {
            let other = non_primary_flags & !BAM_FSUPPLEMENTARY;
            if (flag & other) == 0 && reader.mapq() >= 15 && owned.contains(&reader.pos()) {
                push_supplementary_clips(reader.pos(), reader.cigar(), min_clip, &mut ev.supp_clips);
            }
            continue;
        }
        let pos = reader.pos();
        if pos < seek_beg || pos >= seek_end {
            continue;
        }

        let in_range = range.contains(&pos);
        if in_range {
            ev.read_starts[((pos - range.start) / DEPTH_BIN) as usize] += 1;
        }

        // Flush ready active loci and evict reads too old for the longest assembly window
        if !pending_loci.is_empty() && pos > pending_loci.front().unwrap().end + 900 {
            flush_ready_loci(
                &mut pending_loci,
                &read_buf,
                pos,
                false,
                &owned,
                tid,
                chrom,
                fasta,
                profile,
                &mut ev.assembled_svs,
                &mut ev.deferred_repeats,
                &mut repeats,
            );
        }
        let evict_before = pos - buf_span;
        while let Some(front) = read_buf.front() {
            if front.pos < evict_before {
                let old = read_buf.pop_front().unwrap();
                if free_seqs.len() < 512 {
                    free_seqs.push(old.seq);
                }
            } else {
                break;
            }
        }

        // Buffer the read for local assembly (reusing sequence allocations)
        if read_buf.len() < max_buf_reads {
            if let Some(r) = local_read(reader, free_seqs.pop().unwrap_or_default()) {
                if r.is_unmapped() && in_range {
                    ev.anchors.push(Anchor {
                        pos,
                        end: pos,
                        is_rev: (flag & BAM_FMREVERSE) != 0,
                        is_read1: (flag & BAM_FREAD1) == 0,
                        mtid: -1,
                        mpos: -1,
                        mate_rev: false,
                        qhash: r.qhash,
                        mate_seq: r.seq.clone(),
                    });
                }
                read_buf.push_back(r);
            }
        }
        if (flag & BAM_FUNMAP) != 0 {
            continue;
        }

        let mapq = reader.mapq();
        let is_rev = (flag & BAM_FREVERSE) != 0;
        let cigar = reader.cigar();
        if cigar.is_empty() {
            continue;
        }

        let mut seq_loaded = false;
        let mut qhash_cache: Option<u64> = None;
        let mut rpos = pos;
        let mut qpos = 0usize;
        let mut ref_len = 0i64;
        let mut left_clip = 0usize;
        let mut right_clip = 0usize;
        let mut active_indel_pos: Option<i64> = None;
        let n_cigar = cigar.len();
        let in_chunk = owned.contains(&pos);

        for (idx, &c) in cigar.iter().enumerate() {
            let op = c & 0xF;
            let len = (c >> 4) as i64;
            match op {
                CIGAR_M | CIGAR_EQ | CIGAR_X => {
                    rpos += len;
                    qpos += len as usize;
                    ref_len += len;
                }
                CIGAR_D => {
                    if len >= 15 && mapq >= 5 && active_indel_pos.is_none() {
                        active_indel_pos = Some((rpos - 1).max(0));
                    }
                    if in_chunk && len >= min_indel && mapq >= 10 {
                        let qh = *qhash_cache.get_or_insert_with(|| reader.qname_hash());
                        ev.indels.push(IndelEv {
                            tid,
                            pos: (rpos - 1).max(0),
                            is_ins: false,
                            len,
                            seq: Vec::new(),
                            mapq,
                            qhash: qh,
                        });
                    }
                    rpos += len;
                    ref_len += len;
                }
                CIGAR_I => {
                    if len >= 15 && mapq >= 5 && active_indel_pos.is_none() {
                        active_indel_pos = Some((rpos - 1).max(0));
                    }
                    if in_chunk && len >= min_indel && mapq >= 10 {
                        if !seq_loaded {
                            reader.seq_into(&mut seq_buf);
                            seq_loaded = true;
                        }
                        let end_q = (qpos + len as usize).min(seq_buf.len());
                        if end_q > qpos {
                            let qh = *qhash_cache.get_or_insert_with(|| reader.qname_hash());
                            ev.indels.push(IndelEv {
                                tid,
                                pos: (rpos - 1).max(0),
                                is_ins: true,
                                len,
                                seq: seq_buf[qpos..end_q].to_vec(),
                                mapq,
                                qhash: qh,
                            });
                        }
                    }
                    qpos += len as usize;
                }
                CIGAR_N => {
                    rpos += len;
                    ref_len += len;
                }
                CIGAR_S => {
                    if idx == 0 {
                        left_clip = len as usize;
                    } else if idx + 1 == n_cigar {
                        right_clip = len as usize;
                    }
                    qpos += len as usize;
                }
                CIGAR_H => {}
                _ => {}
            }
        }

        if in_range && (flag & BAM_FPAIRED) != 0 && mapq >= 15 {
            if (flag & BAM_FMUNMAP) != 0 {
                let qh = *qhash_cache.get_or_insert_with(|| reader.qname_hash());
                unmapped_mate_ends.insert(qh, pos + ref_len);
            } else if reader.mtid() != tid || (reader.mpos() - pos).abs() > profile.isize_max {
                ev.anchors.push(Anchor {
                    pos,
                    end: pos + ref_len,
                    is_rev,
                    is_read1: (flag & BAM_FREAD1) != 0,
                    mtid: reader.mtid(),
                    mpos: reader.mpos(),
                    mate_rev: (flag & BAM_FMREVERSE) != 0,
                    qhash: *qhash_cache.get_or_insert_with(|| reader.qname_hash()),
                    mate_seq: Vec::new(),
                });
            }
        }

        // Track active assembly signals (soft-clips >= 10bp, CIGAR indels >= 15bp, unmapped mates)
        if let Some(ipos) = active_indel_pos {
            let qh = *qhash_cache.get_or_insert_with(|| reader.qname_hash());
            push_active_signal(&mut pending_loci, ipos, mapq, qh, false, false);
        }
        if (flag & BAM_FPAIRED) != 0 && (flag & BAM_FMUNMAP) != 0 && mapq >= 15 {
            let qh = *qhash_cache.get_or_insert_with(|| reader.qname_hash());
            let sig_pos = if is_rev { pos } else { pos + ref_len };
            push_active_signal(&mut pending_loci, sig_pos, mapq, qh, !is_rev, is_rev);
        }
        if left_clip >= 10 || right_clip >= 10 {
            let qual = reader.qual();
            let mate_ok = (flag & BAM_FPAIRED) != 0 && (flag & BAM_FMUNMAP) == 0;
            if mapq >= 15 || (mate_ok && (mapq >= 1 || left_clip >= 15 || right_clip >= 15)) {
                if left_clip >= 10 && left_clip <= qual.len() {
                    let qsum: usize = qual[..left_clip].iter().map(|&q| q as usize).sum();
                    if qsum / left_clip >= 15 {
                        let qh = *qhash_cache.get_or_insert_with(|| reader.qname_hash());
                        push_active_signal(&mut pending_loci, pos, mapq, qh, false, true);
                    }
                }
                if right_clip >= 10 && right_clip <= qual.len() {
                    let start_q = qual.len() - right_clip;
                    let qsum: usize = qual[start_q..].iter().map(|&q| q as usize).sum();
                    if qsum / right_clip >= 15 {
                        let qh = *qhash_cache.get_or_insert_with(|| reader.qname_hash());
                        push_active_signal(&mut pending_loci, pos + ref_len, mapq, qh, true, false);
                    }
                }
            }
        }

        if !in_chunk {
            continue;
        }

        // 1. Soft-clip evidence
        if mapq >= 15 && (left_clip >= min_clip || right_clip >= min_clip) {
            let qual = reader.qual();
            if left_clip >= min_clip && left_clip <= qual.len() {
                let qsum: usize = qual[..left_clip].iter().map(|&q| q as usize).sum();
                if qsum / left_clip >= 15 {
                    if !seq_loaded {
                        reader.seq_into(&mut seq_buf);
                        seq_loaded = true;
                    }
                    if left_clip <= seq_buf.len() {
                        let qh = *qhash_cache.get_or_insert_with(|| reader.qname_hash());
                        ev.clips.push(ClipEv {
                            pos,
                            is_right: false,
                            seq: seq_buf[..left_clip].to_vec(),
                            masked: masked(&seq_buf[..left_clip], &qual[..left_clip]),
                            mapq,
                            qhash: qh,
                        });
                    }
                }
            }
            if right_clip >= min_clip && right_clip <= qual.len() {
                let start_q = qual.len() - right_clip;
                let qsum: usize = qual[start_q..].iter().map(|&q| q as usize).sum();
                if qsum / right_clip >= 15 {
                    if !seq_loaded {
                        reader.seq_into(&mut seq_buf);
                        seq_loaded = true;
                    }
                    if right_clip <= seq_buf.len() {
                        let s0 = seq_buf.len() - right_clip;
                        let qh = *qhash_cache.get_or_insert_with(|| reader.qname_hash());
                        ev.clips.push(ClipEv {
                            pos: pos + ref_len,
                            is_right: true,
                            seq: seq_buf[s0..].to_vec(),
                            masked: masked(&seq_buf[s0..], &qual[start_q..]),
                            mapq,
                            qhash: qh,
                        });
                    }
                }
            }
        }

        // 2. Split-read evidence from SA:Z: tag
        let mut xa_cache: Option<bool> = None;
        if let Some(sa_str) = reader.aux_str(b"SA") {
            let has_xa = *xa_cache.get_or_insert_with(|| reader.aux_str(b"XA").is_some());
            if !seq_loaded {
                reader.seq_into(&mut seq_buf);
            }
            cigar_ops.clear();
            for &c in cigar {
                let op_ch = match c & 0xF {
                    CIGAR_M => b'M',
                    CIGAR_I => b'I',
                    CIGAR_D => b'D',
                    CIGAR_N => b'N',
                    CIGAR_S => b'S',
                    CIGAR_H => b'H',
                    CIGAR_EQ => b'=',
                    CIGAR_X => b'X',
                    _ => b'M',
                };
                cigar_ops.push((op_ch, (c >> 4) as i64));
            }
            let primary_seg = seg_from_cigar_ops(tid, pos, is_rev, true, &cigar_ops, mapq);
            let mut segs = Vec::with_capacity(4);
            segs.push(primary_seg);

            for entry in sa_str.split(';') {
                if entry.is_empty() {
                    continue;
                }
                let mut parts = entry.split(',');
                let rname = match parts.next() {
                    Some(x) => x,
                    None => continue,
                };
                let sa_pos: i64 = match parts.next().and_then(|x| x.parse::<i64>().ok()) {
                    Some(x) => x - 1,
                    None => continue,
                };
                let sa_rev = match parts.next() {
                    Some("-") => true,
                    Some("+") => false,
                    _ => continue,
                };
                let sa_cigar = match parts.next() {
                    Some(x) => x,
                    None => continue,
                };
                let sa_mapq: u8 = match parts.next().and_then(|x| x.parse::<u8>().ok()) {
                    Some(x) => x,
                    None => continue,
                };
                let sa_tid = match name_to_tid.get(rname) {
                    Some(&t) if (t as usize) < valid_tids.len() && valid_tids[t as usize] => t,
                    _ => continue,
                };
                // Enforce two-sided mapping quality: strict for inter-chromosomal/inverted rearrangements,
                // moderate floor for intra-chromosomal same-strand indels/tandem dups.
                let is_rearr = sa_tid != tid || sa_rev != is_rev;
                if is_rearr {
                    if mapq.min(sa_mapq) < 15 || mapq.max(sa_mapq) < 25 {
                        continue;
                    }
                } else if mapq.min(sa_mapq) < 5 || mapq.max(sa_mapq) < 15 {
                    continue;
                }
                let ops = parse_cigar_str(sa_cigar);
                segs.push(seg_from_cigar_ops(
                    sa_tid,
                    sa_pos,
                    sa_rev,
                    sa_rev == is_rev,
                    &ops,
                    sa_mapq,
                ));
            }

            if segs.len() >= 2 {
                let qh = *qhash_cache.get_or_insert_with(|| reader.qname_hash());
                segs.sort_by_key(|s| (s.q_start, s.q_end));
                // First check for 3-segment spanning templated insertions [a, mid, b]
                let mut consumed_edge = vec![false; segs.len() - 1];
                if segs.len() >= 3 {
                    for i in 0..segs.len() - 2 {
                        if let Some(ins_ev) = spanning_templated_ins(
                            &segs[i],
                            &segs[i + 2],
                            &seq_buf,
                            is_rev,
                            has_xa,
                            qh,
                        ) {
                            if ins_ev.tid1 == tid {
                                ev.intra_splits.push(ins_ev);
                                consumed_edge[i] = true;
                                consumed_edge[i + 1] = true;
                            }
                        }
                    }
                }
                for (i, w) in segs.windows(2).enumerate() {
                    if consumed_edge[i] {
                        continue;
                    }
                    if let Some(sev) =
                        junction_from_segments(&w[0], &w[1], &seq_buf, is_rev, has_xa, qh)
                    {
                        if sev.tid1 == sev.tid2 {
                            if sev.tid1 == tid {
                                ev.intra_splits.push(sev);
                            }
                        } else {
                            ev.inter_splits.push(sev);
                        }
                    }
                }
            }
        }

        // 3. Discordant read-pair evidence
        if (flag & BAM_FPAIRED) != 0 && (flag & BAM_FMUNMAP) == 0 && mapq >= 15 {
            let mtid = reader.mtid();
            let mpos = reader.mpos();
            if mtid < 0 || (mtid as usize) >= valid_tids.len() || !valid_tids[mtid as usize] {
                continue;
            }
            if !should_emit_pair(tid, pos, mtid, mpos, (flag & BAM_FREAD1) != 0, scanned_regions) {
                continue;
            }
            let mate_rev = (flag & BAM_FMREVERSE) != 0;
            let dir1 = if !is_rev { Dir::Plus } else { Dir::Minus };
            let dir2 = if !mate_rev { Dir::Plus } else { Dir::Minus };
            let p1 = if dir1 == Dir::Plus { pos + ref_len } else { pos };
            let p2 = if dir2 == Dir::Plus {
                mpos + profile.read_len
            } else {
                mpos
            };

            if tid == mtid {
                let (lp, ld, rp, rd) = if pos <= mpos {
                    (pos, dir1, mpos, dir2)
                } else {
                    (mpos, dir2, pos, dir1)
                };
                let span = (rp - lp) + profile.read_len;
                let is_del = ld == Dir::Plus && rd == Dir::Minus && span > profile.isize_max;
                let is_dup =
                    ld == Dir::Minus && rd == Dir::Plus && (rp - lp) > profile.read_len;
                let is_inv = ld == rd && (rp - lp) > 50;
                if is_del || is_dup || is_inv {
                    let has_xa = *xa_cache.get_or_insert_with(|| reader.aux_str(b"XA").is_some());
                    let qh = *qhash_cache.get_or_insert_with(|| reader.qname_hash());
                    let (ct1, cp1, cd1, ct2, cp2, cd2, _) =
                        canonicalize_pair(tid, p1, dir1, mtid, p2, dir2);
                    ev.intra_pairs.push(DiscPair {
                        tid1: ct1,
                        pos1: cp1,
                        dir1: cd1,
                        tid2: ct2,
                        pos2: cp2,
                        dir2: cd2,
                        mapq,
                        has_xa,
                        qhash: qh,
                    });
                }
            } else if mapq >= 25 {
                let has_xa = *xa_cache.get_or_insert_with(|| reader.aux_str(b"XA").is_some());
                let qh = *qhash_cache.get_or_insert_with(|| reader.qname_hash());
                let (ct1, cp1, cd1, ct2, cp2, cd2, _) =
                    canonicalize_pair(tid, p1, dir1, mtid, p2, dir2);
                ev.inter_pairs.push(DiscPair {
                    tid1: ct1,
                    pos1: cp1,
                    dir1: cd1,
                    tid2: ct2,
                    pos2: cp2,
                    dir2: cd2,
                    mapq,
                    has_xa,
                    qhash: qh,
                });
            }
        }
    }

    ev.anchors.retain_mut(|a| {
        if a.mate_seq.is_empty() {
            return true;
        }
        match unmapped_mate_ends.get(&a.qhash) {
            Some(&e) => {
                a.end = e;
                true
            }
            None => false,
        }
    });

    // Flush remaining active loci at the end of the scan
    if !pending_loci.is_empty() {
        flush_ready_loci(
            &mut pending_loci,
            &read_buf,
            seek_end,
            true,
            &owned,
            tid,
            chrom,
            fasta,
            profile,
            &mut ev.assembled_svs,
            &mut ev.deferred_repeats,
            &mut repeats,
        );
    }

    Ok(ev)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_junction_del_dup_inv() {
        let seq = vec![b'A'; 150];
        let a = AlnSeg { tid: 0, ref_start: 1000, ref_end: 1080, q_start: 0, q_end: 80, is_rev: false, mapq: 60 };
        let b = AlnSeg { tid: 0, ref_start: 2000, ref_end: 2070, q_start: 80, q_end: 150, is_rev: false, mapq: 60 };
        let del = junction_from_segments(&a, &b, &seq, false, false, 1).unwrap();
        assert_eq!((del.pos1, del.dir1, del.pos2, del.dir2), (1079, Dir::Plus, 2000, Dir::Minus));

        let da = AlnSeg { tid: 0, ref_start: 2000, ref_end: 2080, q_start: 0, q_end: 80, is_rev: false, mapq: 60 };
        let db = AlnSeg { tid: 0, ref_start: 1000, ref_end: 1070, q_start: 80, q_end: 150, is_rev: false, mapq: 60 };
        let dup = junction_from_segments(&da, &db, &seq, false, false, 2).unwrap();
        assert_eq!((dup.pos1, dup.dir1, dup.pos2, dup.dir2), (1000, Dir::Minus, 2079, Dir::Plus));

        let ia = AlnSeg { tid: 0, ref_start: 1000, ref_end: 1080, q_start: 0, q_end: 80, is_rev: false, mapq: 60 };
        let ib = AlnSeg { tid: 0, ref_start: 2000, ref_end: 2070, q_start: 80, q_end: 150, is_rev: true, mapq: 60 };
        let inv = junction_from_segments(&ia, &ib, &seq, false, false, 3).unwrap();
        assert_eq!((inv.pos1, inv.dir1, inv.pos2, inv.dir2), (1079, Dir::Plus, 2069, Dir::Plus));

        let ja = AlnSeg { tid: 0, ref_start: 1000, ref_end: 1080, q_start: 0, q_end: 80, is_rev: true, mapq: 60 };
        let jb = AlnSeg { tid: 0, ref_start: 2000, ref_end: 2070, q_start: 80, q_end: 150, is_rev: false, mapq: 60 };
        let inv2 = junction_from_segments(&ja, &jb, &seq, false, false, 4).unwrap();
        assert_eq!((inv2.pos1, inv2.dir1, inv2.pos2, inv2.dir2), (1000, Dir::Minus, 2000, Dir::Minus));
    }

    #[test]
    fn test_split_ins_with_tsd_and_swapped_ins_revcomp() {
        // Split-read insertion with 10bp TSD: seg a ends at 1050, seg b starts at 1040, 35bp unaligned ins
        let mut seq = vec![b'C'; 40];
        seq.extend_from_slice(b"GCTAGCTAGC"); // 10bp TSD at q[40..50]
        seq.extend_from_slice(b"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"); // 35bp ins at q[50..85]
        seq.extend_from_slice(&vec![b'T'; 50]); // q[85..135]
        let a = AlnSeg { tid: 0, ref_start: 1000, ref_end: 1050, q_start: 0, q_end: 50, is_rev: false, mapq: 60 };
        let b = AlnSeg { tid: 0, ref_start: 1040, ref_end: 1090, q_start: 85, q_end: 135, is_rev: false, mapq: 60 };
        let ins = junction_from_segments(&a, &b, &seq, false, false, 5).unwrap();
        assert_eq!(ins.dir1, Dir::Plus);
        assert_eq!(ins.dir2, Dir::Minus);
        assert_eq!(ins.ins_seq.len(), 45); // 10bp TSD + 35bp novel ins

        // Swapped ++ junction (tid1=1 -> tid2=0) MUST reverse-complement ins_seq
        let mut seq2 = vec![b'A'; 50];
        seq2.extend_from_slice(b"AAACCC"); // 6bp junction insertion
        seq2.extend_from_slice(&vec![b'G'; 50]);
        let s1 = AlnSeg { tid: 1, ref_start: 2000, ref_end: 2050, q_start: 0, q_end: 50, is_rev: false, mapq: 60 };
        let s2 = AlnSeg { tid: 0, ref_start: 1000, ref_end: 1050, q_start: 56, q_end: 106, is_rev: true, mapq: 60 };
        let bnd = junction_from_segments(&s1, &s2, &seq2, false, false, 6).unwrap();
        assert_eq!((bnd.tid1, bnd.dir1, bnd.tid2, bnd.dir2), (0, Dir::Plus, 1, Dir::Plus));
        assert_eq!(bnd.ins_seq, b"GGGTTT");
    }

    #[test]
    fn test_spanning_templated_ins_3_segments() {
        let mut seq = vec![b'C'; 48];
        seq.extend_from_slice(b"GT"); // 2bp TSD at q[48..50]
        seq.extend_from_slice(b"TTTTTACTTTTTTAATGTGGCTACTAGAAAACTTGAAATTCCGTATGTGGCTTGCATTGCATTT"); // 64bp donor+novel
        seq.extend_from_slice(&vec![b'G'; 45]);
        let a = AlnSeg { tid: 0, ref_start: 1000, ref_end: 1050, q_start: 0, q_end: 50, is_rev: false, mapq: 60 };
        let b = AlnSeg { tid: 0, ref_start: 1048, ref_end: 1093, q_start: 114, q_end: 159, is_rev: false, mapq: 60 };
        let ins = spanning_templated_ins(&a, &b, &seq, false, false, 7).unwrap();
        assert_eq!(ins.pos1, 1047);
        assert_eq!(ins.ins_seq.len(), 66);
        assert!(ins.ins_seq.starts_with(b"GTTTTTTAC"));
    }

    #[test]
    fn test_should_emit_pair_handles_unscanned_mate_regions() {
        // Scanning only contig 19 (e.g. --region 20): mates on contig 14 MUST still be emitted
        let only_chr20 = [(19, 0, 60_000_000)];
        assert!(should_emit_pair(19, 37_000_000, 14, 23_000_000, false, &only_chr20));
        // Intra-contig mates inside the same scanned region still emit only once (first mate)
        assert!(should_emit_pair(19, 10_000, 19, 50_000, false, &only_chr20));
        assert!(!should_emit_pair(19, 50_000, 19, 10_000, false, &only_chr20));
        // Whole-genome (both contigs scanned): inter-chromosomal pair emits only from lower tid
        let both = [(14, 0, 100_000_000), (19, 0, 60_000_000)];
        assert!(should_emit_pair(14, 23_000_000, 19, 37_000_000, false, &both));
        assert!(!should_emit_pair(19, 37_000_000, 14, 23_000_000, false, &both));
    }
}
