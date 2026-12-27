//! Dispersed and novel insertions: breakpoint pairs from opposing clips, recruitment of the mates of
//! anchored reads wherever they map, consensus extension from both flanks, and a reference donor copy
//! to close whatever gap remains.
use crate::cluster::{SvCandidate, SvType};
use crate::evidence::{mask_low_quality, ChunkEvidence};
use crate::hts::{
    revcomp, BamReader, FastaReader, BAM_FDUP, BAM_FQCFAIL, BAM_FREAD1, BAM_FSECONDARY,
    BAM_FSUPPLEMENTARY, BAM_FUNMAP, CIGAR_D, CIGAR_EQ, CIGAR_M, CIGAR_N, CIGAR_S, CIGAR_X,
};
use crate::local_asm::FxHashMap;
use crate::stats::SampleProfile;
use std::cmp::Reverse;
use std::collections::HashSet;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;
use std::thread;

const SEED: usize = 12;
/// Reference flank that starts each contig; it must reach past any duplicated target site.
const FLANK: usize = MAX_SITE as usize + 20;
/// Distinct 3-mers an overlap must contain; poly-A and short-period repeats never reach it.
const MIN_COMPLEXITY: usize = 14;
const MIN_INS: usize = 50;
const MAX_HOMOPOLYMER: usize = 15;
/// Largest target-site duplication or deletion considered; the assembled allele has to confirm it.
const MAX_SITE: i64 = 130;
const MAX_CONTIG: usize = 8000;
/// Bounds the work on satellite-like unmapped reads; well above the pairs a contig this long needs.
const MAX_CONTIG_ORPHANS: usize = 4000;
const MAX_ORPHANS: usize = 4_000_000;

/// Confidently mapped read whose mate is unmapped, on another contig, or far away.
#[derive(Debug, Clone)]
pub struct Anchor {
    pub pos: i64,
    pub end: i64,
    pub is_rev: bool,
    pub is_read1: bool,
    pub mtid: i32,
    pub mpos: i64,
    pub mate_rev: bool,
    pub qhash: u64,
    /// Mate sequence in the anchor's forward frame, known up front only for unmapped mates.
    pub mate_seq: Vec<u8>,
}

/// Insertion site: `rp` is the first base missing from right-clipped reads and `lp` the first aligned
/// base of left-clipped reads, so `rp - lp` is the target-site duplication (negative for a deletion).
#[derive(Debug, Clone, PartialEq)]
struct Site {
    rp: i64,
    lp: i64,
}

/// Recruited mate in the site's forward frame. `outer` is how far its anchor reaches from the
/// breakpoint into the flank, so the fragment length follows from the mate's place on the allele.
struct Mate {
    qhash: u64,
    from_left: bool,
    outer: i64,
    seq: Vec<u8>,
}

/// Mapped mate to fetch: where it lies, how to recognise and orient it, and the locus it belongs to.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct Wanted {
    tid: i32,
    pos: i64,
    qhash: u64,
    is_read1: bool,
    flip: bool,
    locus: usize,
    mate: usize, // index into the locus's mates
}

/// Candidate insertion with everything its assembly needs apart from the sequences of mapped mates.
pub struct Locus {
    tid: i32,
    site: Site,
    clips_l: Vec<(i64, Vec<u8>)>, // clipped tails entering from the left, offset from rp
    clips_r: Vec<(i64, Vec<u8>)>, // clipped heads entering from the right, offset from lp
    mates: Vec<Mate>,
    wanted: Vec<Wanted>, // also the donor copies for closing a gap
}

/// Positions where at least two clips agree within 2 bp, with that support. Of neighbouring positions
/// only the one with most clips exactly there (then the leftmost) is kept; `pos` need not be sorted.
fn clip_peaks(mut pos: Vec<i64>) -> Vec<(i64, usize)> {
    pos.sort_unstable();
    let count = |from: i64, to: i64| pos.partition_point(|&p| p <= to) - pos.partition_point(|&p| p < from);
    let mut peaks = pos.clone();
    peaks.dedup();
    peaks.retain(|&p| {
        let exact = count(p, p);
        (1..=2).all(|d| count(p - d, p - d) < exact && count(p + d, p + d) <= exact)
    });
    peaks.into_iter().map(|p| (p, count(p - 2, p + 2))).filter(|x| x.1 >= 2).collect()
}

/// Pair right- and left-clip peaks within target-site-duplication distance; best-supported pairs first
/// and at most one site per read length.
fn find_sites(clips: &[(i64, bool)], profile: &SampleProfile) -> Vec<Site> {
    let side = |right: bool| clip_peaks(clips.iter().filter(|c| c.1 == right).map(|c| c.0).collect());
    let left = side(false);
    let min_total = ((profile.mean_depth * 0.16).round() as usize).max(4);
    let mut pairs: Vec<(usize, Site)> = Vec::new();
    for (rp, nr) in side(true) {
        let s = left.partition_point(|x| x.0 < rp - MAX_SITE);
        for &(lp, nl) in left[s..].iter().take_while(|x| x.0 <= rp + MAX_SITE) {
            if nr + nl >= min_total {
                // Typical target-site duplications are short, so wider pairs need better support
                let wide = (rp - lp).abs() as usize / 25;
                pairs.push(((nr.min(nl) * 1000 + nr + nl) / (1 + wide), Site { rp, lp }));
            }
        }
    }
    pairs.sort_by(|a, b| b.0.cmp(&a.0).then(a.1.lp.cmp(&b.1.lp)));
    let mut sites: Vec<Site> = Vec::new();
    for (_, s) in pairs {
        if sites.iter().all(|t| (t.lp - s.lp).abs() > profile.read_len) {
            sites.push(s);
        }
    }
    sites.sort_by_key(|s| s.lp);
    sites
}

/// First homopolymer of at least `min` bases, as a half-open range.
fn homopolymer(seq: &[u8], min: usize) -> Option<(usize, usize)> {
    let mut s = 0;
    for i in 1..=seq.len() {
        if i == seq.len() || seq[i] != seq[s] {
            if i - s >= min && seq[s] != b'N' {
                return Some((s, i));
            }
            s = i;
        }
    }
    None
}

/// Cut a clipped sequence (read outwards from the breakpoint) at the end of its first long
/// homopolymer: polymerase slippage puts reads out of phase beyond it.
fn trim_after_homopolymer(seq: &[u8]) -> &[u8] {
    homopolymer(seq, MAX_HOMOPOLYMER).map_or(seq, |(_, e)| &seq[..e])
}

/// Reads that continue past the homopolymer of `base` on which a contig stalled, with the end of their
/// own homopolymer: the largest group agreeing on the sequence beyond it, at least two reads.
fn past_homopolymer(pool: &[Vec<u8>], base: u8) -> Vec<(usize, usize)> {
    let ends: Vec<(usize, usize)> = pool
        .iter()
        .enumerate()
        .filter_map(|(i, r)| {
            let (s, e) = homopolymer(r, MAX_HOMOPOLYMER * 2 / 3)?;
            (r[s] == base && complexity(&r[e..]) >= MIN_COMPLEXITY).then_some((i, e))
        })
        .collect();
    let agree = |a: &(usize, usize), b: &(usize, usize)| {
        let (x, y) = (&pool[a.0][a.1..], &pool[b.0][b.1..]);
        let diff = x.iter().zip(y).filter(|(p, q)| p != q && **p != b'N' && **q != b'N').count();
        diff * 10 <= x.len().min(y.len())
    };
    ends.iter()
        .map(|a| ends.iter().filter(|b| agree(a, b)).copied().collect::<Vec<_>>())
        .max_by_key(|g| g.len())
        .filter(|g| g.len() >= 2)
        .unwrap_or_default()
}

fn complexity(seq: &[u8]) -> usize {
    let mut seen = [false; 64];
    for w in seq.windows(3) {
        if let Some(i) = seed_code(w) {
            seen[i as usize] = true;
        }
    }
    seen.iter().filter(|&&x| x).count()
}

fn seed_code(w: &[u8]) -> Option<u32> {
    w.iter().try_fold(0u32, |a, b| {
        let v = match b {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => return None,
        };
        Some(a << 2 | v)
    })
}

/// Pairs with neither read mapped, searchable by sequence: the interior of long novel insertions.
pub struct Orphans {
    reads: Vec<Vec<u8>>,
    kmers: Vec<(u32, u32)>, // sampled strand-neutral k-mer hash, read index
}

impl Orphans {
    const K: usize = 21;

    pub fn load(reader: &mut BamReader) -> Result<Self, String> {
        let mut o = Orphans { reads: Vec::new(), kmers: Vec::new() };
        if reader.seek_unplaced().is_err() {
            return Ok(o);
        }
        let mut seq = Vec::new();
        while reader.next_record()? && o.reads.len() < MAX_ORPHANS {
            if reader.flag() & (BAM_FQCFAIL | BAM_FDUP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY) != 0 {
                continue;
            }
            reader.seq_into(&mut seq);
            let masked = mask_low_quality(&seq, reader.qual());
            if complexity(&masked) >= MIN_COMPLEXITY {
                let id = o.reads.len() as u32;
                o.kmers.extend(Self::sample(&masked).map(|h| (h, id)));
                o.reads.push(masked);
            }
        }
        o.kmers.sort_unstable();
        o.kmers.dedup();
        Ok(o)
    }

    /// Hashes of about one in eight k-mers, identical for a sequence and its reverse complement.
    fn sample(seq: &[u8]) -> impl Iterator<Item = u32> + '_ {
        let mask = (1u64 << (2 * Self::K)) - 1;
        let (mut fwd, mut rev, mut n) = (0u64, 0u64, 0usize);
        seq.iter().filter_map(move |b| {
            let Some(c) = seed_code(&[*b]) else {
                n = 0;
                return None;
            };
            fwd = (fwd << 2 | c as u64) & mask;
            rev = rev >> 2 | (3 - c as u64) << (2 * (Self::K - 1));
            n += 1;
            let h = fwd.min(rev).wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 32;
            (n >= Self::K && h & 7 == 0).then_some(h as u32)
        })
    }

    /// Reads sharing at least two sampled k-mers with `seq`.
    fn overlapping(&self, seq: &[u8]) -> Vec<u32> {
        let mut ids: Vec<u32> = Vec::new();
        let mut hashes: Vec<u32> = Self::sample(seq).collect();
        hashes.sort_unstable();
        hashes.dedup();
        for h in hashes {
            let hits = &self.kmers[self.kmers.partition_point(|x| x.0 < h)..];
            ids.extend(hits.iter().take_while(|x| x.0 == h).take(200).map(|x| x.1));
        }
        ids.sort_unstable();
        ids.chunk_by(|a, b| a == b).filter(|g| g.len() >= 2).map(|g| g[0]).collect()
    }
}

type SeedIndex = FxHashMap<u32, Vec<u32>>;

fn index(seq: &[u8]) -> SeedIndex {
    let mut m = SeedIndex::default();
    for (i, w) in seq.windows(SEED).enumerate() {
        if let Some(c) = seed_code(w) {
            m.entry(c).or_default().push(i as u32);
        }
    }
    m
}

#[derive(Debug, Clone, Copy)]
struct Placement {
    diag: i64, // position of the query's first base on the target
    matches: usize,
    mismatches: usize,
}

impl Placement {
    fn score(&self) -> i64 {
        self.matches as i64 - 4 * self.mismatches as i64
    }
}

/// Offsets of `query` on an indexed target that share the most seeds, best first.
fn offsets(query: &[u8], idx: &SeedIndex) -> Vec<i64> {
    const MAX_OFFSETS: usize = 16;
    let mut all: Vec<i64> = Vec::new();
    for (i, w) in query.windows(SEED).enumerate() {
        if let Some(hits) = seed_code(w).and_then(|c| idx.get(&c)) {
            if hits.len() <= 64 {
                all.extend(hits.iter().map(|&t| t as i64 - i as i64));
            }
        }
    }
    all.sort_unstable();
    let mut runs: Vec<(usize, i64)> = all.chunk_by(|a, b| a == b).map(|g| (g.len(), g[0])).collect();
    runs.sort_unstable_by(|a, b| b.cmp(a));
    runs.truncate(MAX_OFFSETS);
    runs.into_iter().map(|r| r.1).collect()
}

/// Best ungapped placement of `query` on an indexed target, tolerating `max_mm` mismatch fraction.
/// The overlap must hold `min_complexity` distinct 3-mers or, in low-complexity sequence, be long and
/// clearly better than at every other offset.
fn place(
    query: &[u8],
    target: &[u8],
    idx: &SeedIndex,
    max_mm: f64,
    min_complexity: usize,
) -> Option<Placement> {
    let mut best: Option<Placement> = None;
    let mut second = 0;
    for d in offsets(query, idx) {
        let (s, e) = overlap(query, target, d);
        if e < s + SEED {
            continue;
        }
        let (mut m, mut x) = (0, 0);
        for (a, b) in query[s..e].iter().zip(&target[(s as i64 + d) as usize..]) {
            if *a != b'N' && *b != b'N' {
                if a == b { m += 1 } else { x += 1 }
            }
        }
        let p = Placement { diag: d, matches: m, mismatches: x };
        match best {
            Some(b) if b.score() >= p.score() => second = second.max(p.score()),
            _ => second = second.max(best.replace(p).map_or(0, |b| b.score())),
        }
    }
    let p = best?;
    let (s, e) = overlap(query, target, p.diag);
    let unique = p.matches >= 50 && p.score() - second >= 15;
    // Sequencing noise at a read's or contig's end may spoil the rest of an otherwise perfect overlap
    let solid = || {
        let (from, to, score) = best_segment(query, target, p.diag);
        score >= 50 && (to - from) * 2 >= e - s
    };
    ((p.mismatches as f64 <= max_mm * (p.matches + p.mismatches) as f64 || solid())
        && (unique || complexity(&query[s..e]) >= min_complexity))
        .then_some(p)
}

/// Range of `query` that overlaps `target` when its first base sits at `diag`.
fn overlap(query: &[u8], target: &[u8], diag: i64) -> (usize, usize) {
    let s = (-diag).max(0) as usize;
    let e = (query.len() as i64).min(target.len() as i64 - diag).max(0) as usize;
    (s.min(e), e)
}

/// Best-scoring stretch of an overlap (+1 match, -4 mismatch), as a range of `query`.
fn best_segment(query: &[u8], target: &[u8], diag: i64) -> (usize, usize, i64) {
    let (s, e) = overlap(query, target, diag);
    let (mut best, mut from, mut sum) = ((s, s, 0i64), s, 0i64);
    for i in s..e {
        let (a, b) = (query[i], target[(i as i64 + diag) as usize]);
        if a != b'N' && b != b'N' {
            sum += if a == b { 1 } else { -4 };
        }
        if sum <= 0 {
            sum = 0;
            from = i + 1;
        } else if sum > best.2 {
            best = (from, i + 1, sum);
        }
    }
    best
}

fn consensus(counts: &[[u32; 4]]) -> Vec<u8> {
    counts
        .iter()
        .map(|c| match (0..4).max_by_key(|&i| c[i]) {
            Some(i) if c[i] > 0 => b"ACGT"[i],
            _ => b'N',
        })
        .collect()
}

/// Extend rightwards from a reference flank through clipped tails and any overlapping recruited read,
/// then through unmapped pairs. Returns the consensus, flank included.
fn extend(
    flank: &[u8],
    clips: &[(i64, Vec<u8>)],
    recruited: &[Vec<u8>],
    orphans: &Orphans,
) -> Vec<u8> {
    let mut pool = recruited.to_vec();
    let mut orphans_seen: HashSet<u32> = HashSet::new();
    let mut counts: Vec<[u32; 4]> = Vec::new();
    let add = |counts: &mut Vec<[u32; 4]>, seq: &[u8], at: i64, w: u32| {
        for (i, b) in seq.iter().enumerate() {
            let p = at + i as i64;
            if p < 0 {
                continue;
            }
            if counts.len() <= p as usize {
                counts.resize(p as usize + 1, [0; 4]);
            }
            if let Some(c) = seed_code(&[*b]) {
                counts[p as usize][c as usize] += w;
            }
        }
    };
    add(&mut counts, flank, 0, 3);
    for (off, seq) in clips {
        add(&mut counts, trim_after_homopolymer(seq), flank.len() as i64 + off, 1);
    }
    let mut used = Vec::new();
    let start = consensus(&counts);
    if let Some((s, e)) = homopolymer(&start[flank.len()..], MAX_HOMOPOLYMER) {
        let end = flank.len() + e;
        let across = past_homopolymer(&pool, start[flank.len() + s]);
        if !across.is_empty() {
            counts.truncate(end);
        }
        for (i, run_end) in across {
            add(&mut counts, &pool[i][run_end..], end as i64, 1);
            used.push(i);
        }
    }
    let mut free: Vec<usize> = (0..pool.len()).filter(|i| !used.contains(i)).collect();
    loop {
        let cons = consensus(&counts);
        let idx = index(&cons);
        let mut placed: Vec<(usize, Placement)> = free
            .iter()
            .filter_map(|&i| place(&pool[i], &cons, &idx, 0.08, MIN_COMPLEXITY).map(|p| (i, p)))
            .collect();
        if placed.is_empty() {
            // Recruited reads are exhausted: look for unmapped pairs that overlap the contig's end
            let tail = &cons[cons.len().saturating_sub(250)..];
            let before = pool.len();
            if cons.len() < MAX_CONTIG && orphans_seen.len() < MAX_CONTIG_ORPHANS {
                for id in orphans.overlapping(tail) {
                    if orphans_seen.insert(id) {
                        let read = &orphans.reads[id as usize];
                        pool.extend([read.clone(), revcomp(read)]);
                    }
                }
            }
            if pool.len() == before {
                return cons;
            }
            free.extend(before..pool.len());
            continue;
        }
        // Only the best half joins in each round so weak overlaps are re-examined on a longer consensus
        placed.sort_by_key(|(i, p)| (-p.score(), *i));
        placed.truncate(placed.len().div_ceil(2));
        for (i, p) in placed {
            add(&mut counts, &pool[i], p.diag, 1);
            free.retain(|&j| j != i);
        }
    }
}

/// Join a left contig (starting with its flank) and a right contig (ending with its flank) through
/// their best matching stretch; whatever either contig holds beyond that stretch is noise and dropped.
/// The flag tells that a second offset fits nearly as well, so the repeat copy number is uncertain.
fn join(left: &[u8], right: &[u8]) -> Option<(Vec<u8>, bool)> {
    let (s, e, score, d, second) = best_stretch(right, left, &index(left));
    let unique = score >= 50 && score - second >= 15;
    if !unique && (score < 18 || complexity(&right[s..e]) < MIN_COMPLEXITY) {
        return None;
    }
    let mid = (s + e) / 2;
    let mut out = left[..(mid as i64 + d) as usize].to_vec();
    out.extend_from_slice(&right[mid..]);
    Some((out, second >= 25 && second * 3 >= score * 2))
}

/// Join contigs that meet in the same homopolymer (a poly-A tail neither can phase through).
fn join_at_homopolymer(left: &[u8], right: &[u8]) -> Option<Vec<u8>> {
    let (ls, le) = homopolymer(&left[FLANK..], MAX_HOMOPOLYMER)?;
    let (rs_rev, re_rev) = {
        let r: Vec<u8> = right[..right.len() - FLANK].iter().rev().copied().collect();
        homopolymer(&r, MAX_HOMOPOLYMER)?
    };
    let (rs, re) = (right.len() - FLANK - re_rev, right.len() - FLANK - rs_rev);
    if left[FLANK + ls] != right[rs] {
        return None;
    }
    let run = (le - ls).max(re - rs);
    let mut out = left[..FLANK + ls].to_vec();
    out.resize(out.len() + run, right[rs]);
    out.extend_from_slice(&right[re..]);
    Some(out)
}

/// Best-matching stretch of `query` on an indexed target over all offsets: its range on `query`, score
/// and offset, plus the best score at any other offset.
fn best_stretch(query: &[u8], target: &[u8], idx: &SeedIndex) -> (usize, usize, i64, i64, i64) {
    let (mut best, mut second) = ((0, 0, 0i64, 0i64), 0);
    for d in offsets(query, idx) {
        let (s, e, score) = best_segment(query, target, d);
        if score > best.2 {
            second = best.2;
            best = (s, e, score, d);
        } else {
            second = second.max(score);
        }
    }
    (best.0, best.1, best.2, best.3, second)
}

/// Close the gap from a donor copy: the best-matching stretch of each contig must lie on it in order.
fn bridge(left: &[u8], right: &[u8], donor: &[u8], didx: &SeedIndex) -> Option<(i64, Vec<u8>)> {
    const MIN_SCORE: i64 = 25;
    const MAX_OVERLAP: i64 = 100;
    let (l_ins, r_ins) = (&left[FLANK..], &right[..right.len() - FLANK]);
    let (ls, le, l_score, l_diag, _) = best_stretch(l_ins, donor, didx);
    let (rs, re, r_score, r_diag, _) = best_stretch(r_ins, donor, didx);
    // One end may be low complexity (a hexamer repeat, a tail), as recruited mates chose the donor
    let complex = complexity(&l_ins[ls..le]).max(complexity(&r_ins[rs..re]));
    if l_score < MIN_SCORE || r_score < MIN_SCORE || complex < MIN_COMPLEXITY {
        return None;
    }
    let (from, to) = (l_diag + le as i64, r_diag + rs as i64);
    if to < from - MAX_OVERLAP {
        return None;
    }
    // A donor that shares only one element with a longer insertion leaves most of the contigs unmatched
    if (l_score + r_score) * 10 < (l_ins.len() + r_ins.len()) as i64 * 3 {
        return None;
    }
    let mut out = left[..FLANK + le].to_vec();
    if to >= from {
        out.extend_from_slice(&donor[from as usize..to as usize]);
    }
    out.extend_from_slice(&right[(rs + (from - to).max(0) as usize).min(r_ins.len())..]);
    Some((l_score + r_score, out))
}

/// Read the primary records of one run of nearby wanted mates, appending (locus, mate index, sequence).
fn fetch_group(
    reader: &mut BamReader,
    group: &[Wanted],
    found: &mut Vec<(usize, usize, Vec<u8>)>,
) -> Result<(), String> {
    reader.seek_coords(group[0].tid, group[0].pos, group[group.len() - 1].pos + 1)?;
    let mut seq = Vec::new();
    while reader.next_record()? {
        let flag = reader.flag();
        let pos = reader.pos();
        let here = &group[group.partition_point(|w| w.pos < pos)..];
        if flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY) != 0 || here.first().map_or(true, |w| w.pos != pos) {
            continue;
        }
        let qhash = reader.qname_hash();
        let is_read1 = flag & BAM_FREAD1 != 0;
        for w in here.iter().take_while(|w| w.pos == pos) {
            if w.qhash == qhash && w.is_read1 == is_read1 {
                reader.seq_into(&mut seq);
                let masked = mask_low_quality(&seq, reader.qual());
                found.push((w.locus, w.mate, if w.flip { revcomp(&masked) } else { masked }));
            }
        }
    }
    Ok(())
}

struct Genotype {
    reference: usize,
    mean_mapq: f32,
    max_mapq: u8,
    gt: &'static str,
}

/// Count reads clipped at either junction that continue into the allele, and reads that cross the
/// whole duplicated target site unclipped.
fn genotype(
    reader: &mut BamReader,
    tid: i32,
    site: &Site,
    left: &[u8],
    right: &[u8],
    frags: &mut Vec<u64>,
) -> Result<Genotype, String> {
    let (lo, hi) = (site.lp.min(site.rp), site.lp.max(site.rp));
    let agrees = |a: &[u8], b: &[u8]| {
        let n = a.len().min(b.len());
        n >= 4 && a.iter().zip(b).filter(|(x, y)| x != y).count() * 10 <= n
    };
    reader.seek_coords(tid, (lo - 1).max(0), hi + 1)?;
    let (mut nl, mut nr, mut reference, mut dp, mut mq) = (0usize, 0usize, 0usize, 0usize, 0u64);
    let mut max_mapq = 0;
    let mut seq = Vec::new();
    while reader.next_record()? {
        if reader.flag() & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FQCFAIL | BAM_FDUP) != 0 {
            continue;
        }
        let start = reader.pos();
        let cigar = reader.cigar();
        let end = start
            + cigar
                .iter()
                .filter(|&&c| matches!(c & 0xF, CIGAR_M | CIGAR_EQ | CIGAR_X | CIGAR_D | CIGAR_N))
                .map(|&c| (c >> 4) as i64)
                .sum::<i64>();
        let clip = |c: Option<&u32>| c.filter(|&&c| c & 0xF == CIGAR_S).map_or(0, |&c| (c >> 4) as usize);
        let (cl, cr) = (clip(cigar.first()), clip(cigar.last()));
        dp += 1;
        mq += reader.mapq() as u64;
        max_mapq = max_mapq.max(reader.mapq());
        reader.seq_into(&mut seq);
        let mut alt = false;
        if cr > 0 && (end - site.rp).abs() <= 5 {
            let at = FLANK as i64 + end - site.rp;
            alt = agrees(&seq[seq.len() - cr..], &left[(at as usize).min(left.len())..]);
            nl += alt as usize;
        }
        if cl > 0 && !alt && (start - site.lp).abs() <= 5 {
            let at = right.len() as i64 - FLANK as i64 + start - site.lp;
            let head: Vec<u8> = seq[..cl].iter().rev().copied().collect();
            let tail: Vec<u8> = right[..at.clamp(0, right.len() as i64) as usize].iter().rev().copied().collect();
            alt = agrees(&head, &tail);
            nr += alt as usize;
        }
        if alt {
            frags.push(reader.qname_hash());
        } else if start <= lo - 8 && end >= hi + 8 && cl < 10 && cr < 10 {
            reference += 1;
        }
    }
    // Two junctions against one empty site; reads at a junction are lost to the donor copy as well
    let half = ((nl + nr) as f64 / 2.0).max(nl.max(nr) as f64 * 0.75);
    let hom = half * 0.95f64.ln() + reference as f64 * 0.05f64.ln();
    let het = (half + reference as f64) * 0.5f64.ln();
    Ok(Genotype {
        reference,
        mean_mapq: mq as f32 / dp.max(1) as f32,
        max_mapq,
        gt: if hom > het { "1/1" } else { "0/1" },
    })
}

/// Collect candidate loci of one chunk: opposing clips flanked by enough anchored reads whose mates are
/// missing from the neighbourhood, at normal depth.
pub fn find_loci(tid: i32, ev: &ChunkEvidence, profile: &SampleProfile) -> Vec<Locus> {
    let min_side = ((profile.mean_depth * 0.06).round() as usize).max(2);
    let min_anchors = ((profile.mean_depth * 0.3).round() as usize).max(5);
    // A homozygous insertion yields about depth * (insert size / read length - 1) anchored mates
    let max_anchors = (2.0 * profile.mean_depth
        * (profile.isize_median / profile.read_len as f64 - 1.0).max(1.0)) as usize;
    let mut clip_pos: Vec<(i64, bool)> = ev.clips.iter().map(|c| (c.pos, c.is_right)).collect();
    clip_pos.extend_from_slice(&ev.supp_clips);
    let mut loci = Vec::new();
    for site in find_sites(&clip_pos, profile) {
        // Collapsed repeats
        if ev.depth_near(site.lp, profile.read_len) > 2.0 * profile.mean_depth {
            continue;
        }
        let (lo, hi) = (site.lp.min(site.rp) - profile.isize_max, site.lp.max(site.rp) + profile.isize_max);
        let anchors: Vec<&Anchor> = ev.anchors[ev.anchors.partition_point(|a| a.pos < lo)..]
            .iter()
            .take_while(|a| a.pos <= hi)
            .filter(|a| if a.is_rev { a.pos >= site.lp - 5 } else { a.end <= site.rp + 5 })
            // A mate that maps nearby spans the site: a deletion or a long fragment
            .filter(|a| a.mtid != tid || !(lo..=hi).contains(&a.mpos))
            .collect();
        let from_right = anchors.iter().filter(|a| a.is_rev).count();
        if from_right.min(anchors.len() - from_right) < min_side
            || !(min_anchors..=max_anchors).contains(&anchors.len())
        {
            continue;
        }
        let mates = anchors
            .iter()
            .map(|a| Mate {
                qhash: a.qhash,
                from_left: !a.is_rev,
                outer: if a.is_rev { a.end - site.lp } else { site.rp - a.pos },
                seq: a.mate_seq.clone(), // empty until fetched for a mapped mate
            })
            .collect();
        let wanted = anchors
            .iter()
            .enumerate()
            .filter(|(_, a)| a.mate_seq.is_empty())
            .map(|(mate, a)| Wanted {
                tid: a.mtid,
                pos: a.mpos,
                qhash: a.qhash,
                is_read1: !a.is_read1,
                flip: a.is_rev == a.mate_rev,
                locus: 0,
                mate,
            })
            .collect();
        let (mut clips_l, mut clips_r) = (Vec::new(), Vec::new());
        for c in &ev.clips {
            if c.is_right && (c.pos - site.rp).abs() <= 5 {
                clips_l.push((c.pos - site.rp, c.masked.clone()));
            } else if !c.is_right && (c.pos - site.lp).abs() <= 5 {
                clips_r.push((site.lp - c.pos, revcomp(&c.masked)));
            }
        }
        loci.push(Locus { tid, site, clips_l, clips_r, mates, wanted });
    }
    loci
}

/// Assemble, check and genotype one locus.
fn resolve(
    locus: &Locus,
    reader: &mut BamReader,
    fasta: &FastaReader,
    contigs: &[(String, i64)],
    orphans: &Orphans,
    profile: &SampleProfile,
) -> Result<Option<SvCandidate>, String> {
    const DONOR_REACH: i64 = 7000; // a full-length L1 on either side of the mate
    let site = &locus.site;
    let chrom = &contigs[locus.tid as usize].0;
    let f = FLANK as i64;
    let (Some(fl), Some(fr)) = (
        fasta.fetch(chrom, site.rp - f, site.rp - 1),
        fasta.fetch(chrom, site.lp, site.lp + f - 1),
    ) else {
        return Ok(None);
    };
    if fl.len() != FLANK || fr.len() != FLANK {
        return Ok(None);
    }
    let pool: Vec<Vec<u8>> = locus.mates.iter().map(|m| m.seq.clone()).collect();
    let left = extend(&fl, &locus.clips_l, &pool, orphans);
    let rc_pool: Vec<Vec<u8>> = pool.iter().map(|m| revcomp(m)).collect();
    let right = revcomp(&extend(&revcomp(&fr), &locus.clips_r, &rc_pool, orphans));
    // A contig may cross the whole insertion while the other stalls in a poly-A tail, so each is also
    // tried against the bare opposite flank
    let joined = [(&left, &right), (&fl, &right), (&left, &fr)]
        .iter()
        .find_map(|(l, r)| join(l, r).filter(|(h, _)| h.len() >= 2 * FLANK + MIN_INS / 2));
    // With an uncertain copy number, only a fragment that spans the insertion could tell its length
    let spannable = (profile.isize_median - profile.read_len as f64).max(0.0) as usize;
    if joined.as_ref().is_some_and(|(h, ambiguous)| *ambiguous && h.len() > 2 * FLANK + spannable) {
        return Ok(None);
    }
    let hap = joined
        .map(|j| j.0)
        .or_else(|| {
            join_at_homopolymer(&left, &right)
                .filter(|h| complexity(&h[FLANK..h.len() - FLANK]) >= 2 * MIN_COMPLEXITY)
        })
        .or_else(|| {
            let mut fills: Vec<(i64, Vec<u8>)> = locus
                .wanted
                .iter()
                .filter_map(|w| {
                    let (from, to) = ((w.pos - DONOR_REACH).max(0), w.pos + DONOR_REACH);
                    let d = fasta.fetch(&contigs.get(w.tid as usize)?.0, from, to)?;
                    let d = if w.flip { revcomp(&d) } else { d };
                    bridge(&left, &right, &d, &index(&d))
                })
                .collect();
            // Copies of one element differ in length, and the source need not be the closest match, so
            // take the median length among the copies that match nearly as well as the best
            let best = fills.iter().map(|x| x.0).max()?;
            fills.retain(|x| x.0 * 10 >= best * 9);
            fills.sort_by_key(|x| (x.1.len(), x.0));
            Some(fills.swap_remove(fills.len() / 2).1)
        });
    let Some(hap) = hap else { return Ok(None) };
    // hap = ref[..rp] + inserted + ref[lp..]; anchor on the base before the duplicated target site
    let anchor = site.lp.min(site.rp) - 1;
    let lost = (site.lp - site.rp).max(0); // reference bases deleted at the site
    let alt_seq = hap[(f - (site.rp - anchor)) as usize..hap.len() - FLANK].to_vec();
    let Some(ref_seq) = fasta.fetch(chrom, anchor, anchor + lost) else { return Ok(None) };
    let svlen = alt_seq.len() as i64 - ref_seq.len() as i64;
    if svlen < MIN_INS as i64 {
        return Ok(None);
    }
    // A collapsed or wrong allele leaves many recruited mates without a place on it, or places them at
    // impossible fragment lengths
    let hidx = index(&hap);
    let usable = locus.mates.iter().filter(|m| complexity(&m.seq) >= MIN_COMPLEXITY / 2);
    let n_usable = usable.clone().count();
    let mut frags = Vec::new();
    let mut outliers = 0;
    for m in usable {
        if let Some(p) = place(&m.seq, &hap, &hidx, 0.15, MIN_COMPLEXITY) {
            let size = if m.from_left {
                p.diag + m.seq.len() as i64 - f + m.outer
            } else {
                hap.len() as i64 - f + m.outer - p.diag
            };
            outliers += ((size as f64 - profile.isize_median).abs() > 3.0 * profile.isize_sd) as usize;
            frags.push(m.qhash);
        }
    }
    let explained = frags.len();
    if explained * 10 < n_usable * 4 || outliers * 3 > explained {
        return Ok(None);
    }
    let g = genotype(reader, locus.tid, site, &left, &right, &mut frags)?;
    frags.sort_unstable();
    frags.dedup();
    Ok(Some(SvCandidate {
        tid1: locus.tid,
        pos1: anchor,
        tid2: locus.tid,
        pos2: anchor + 1,
        svtype: SvType::Ins,
        svlen,
        ref_seq,
        alt_seq,
        asm_count: frags.len(),
        asm_ref_count: g.reference,
        asm_validated: true,
        recruited_gt: Some(g.gt),
        frags,
        max_mapq: g.max_mapq,
        mean_mapq: g.mean_mapq,
        ..Default::default()
    }))
}

/// Run `work` on items `0..n` from several threads, each with its own readers.
fn parallel(
    n: usize,
    threads: usize,
    bam: &str,
    ref_fa: &str,
    work: impl Fn(usize, &mut BamReader, &FastaReader) -> Result<(), String> + Sync,
) -> Result<(), String> {
    let next = AtomicUsize::new(0);
    thread::scope(|scope| {
        let run = || {
            let mut reader = BamReader::open(bam, ref_fa, 1)?;
            reader.skip_aux();
            let fasta = FastaReader::open(ref_fa)?;
            loop {
                let i = next.fetch_add(1, Ordering::Relaxed);
                if i >= n {
                    return Ok(());
                }
                work(i, &mut reader, &fasta)?;
            }
        };
        let handles: Vec<_> = (0..threads.min(n)).map(|_| scope.spawn(run)).collect();
        handles.into_iter().try_for_each(|h| h.join().expect("insertion worker panicked"))
    })
}

/// Resolve all candidate loci of the run. Mates are fetched in one pass over the alignment file in
/// coordinate order, so that each part of it is decoded at most once however many loci point there.
pub fn call_insertions(
    mut loci: Vec<Locus>,
    bam: &str,
    ref_fa: &str,
    contigs: &[(String, i64)],
    profile: &SampleProfile,
    threads: usize,
) -> Result<Vec<SvCandidate>, String> {
    if loci.is_empty() {
        return Ok(Vec::new());
    }
    let mut wanted: Vec<Wanted> = loci
        .iter()
        .enumerate()
        .flat_map(|(i, l)| l.wanted.iter().map(move |w| Wanted { locus: i, ..*w }))
        .collect();
    wanted.sort_unstable();
    // Reading on is cheaper than a new seek within about half a CRAM slice (10,000 reads by default)
    let max_gap = (5000.0 * profile.read_len as f64 / profile.mean_depth) as i64;
    let groups: Vec<&[Wanted]> =
        wanted.chunk_by(|a, b| a.tid == b.tid && b.pos - a.pos <= max_gap).collect();
    let found = Mutex::new(Vec::new());
    parallel(groups.len(), threads, bam, ref_fa, |i, reader, _| {
        let mut local = Vec::new();
        fetch_group(reader, groups[i], &mut local)?;
        found.lock().unwrap().append(&mut local);
        Ok(())
    })?;
    for (locus, mate, seq) in found.into_inner().unwrap() {
        loci[locus].mates[mate].seq = seq;
    }

    let mut reader = BamReader::open(bam, ref_fa, threads)?;
    reader.skip_aux();
    let orphans = Orphans::load(&mut reader)?;
    let out = Mutex::new(Vec::new());
    parallel(loci.len(), threads, bam, ref_fa, |i, reader, fasta| {
        if let Some(c) = resolve(&loci[i], reader, fasta, contigs, &orphans, profile)? {
            out.lock().unwrap().push(c);
        }
        Ok(())
    })?;
    let mut out = out.into_inner().unwrap();
    // A site on a chunk boundary can be found from both chunks
    out.sort_by_key(|c| (c.tid1, c.pos1, Reverse(c.asm_count)));
    out.dedup_by(|b, a| a.tid1 == b.tid1 && b.pos1 - a.pos1 <= 5);
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn random_seq(n: usize, mut x: u64) -> Vec<u8> {
        (0..n)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                b"ACGT"[(x >> 33) as usize & 3]
            })
            .collect()
    }

    fn no_orphans() -> Orphans {
        Orphans { reads: Vec::new(), kmers: Vec::new() }
    }

    fn tile(seq: &[u8], len: usize, step: usize) -> Vec<Vec<u8>> {
        seq.windows(len).step_by(step).map(|w| w.to_vec()).collect()
    }

    /// Both contigs of a site whose haplotype is `fl + ins + fr`.
    fn contigs(fl: &[u8], ins: &[u8], fr: &[u8], pool: &[Vec<u8>], orphans: &Orphans) -> (Vec<u8>, Vec<u8>) {
        let l = extend(fl, &[(0, ins[..80].to_vec())], pool, orphans);
        let rc: Vec<Vec<u8>> = pool.iter().map(|r| revcomp(r)).collect();
        let clip = (0, revcomp(&ins[ins.len() - 80..]));
        let r = revcomp(&extend(&revcomp(fr), &[clip], &rc, orphans));
        (l, r)
    }

    #[test]
    fn mobile_element_with_poly_a_is_closed_from_mates() {
        let (fl, fr) = (random_seq(FLANK, 1), random_seq(FLANK, 2));
        let mut ins = random_seq(300, 3);
        ins.extend(vec![b'A'; 30]);
        let hap = [fl.as_slice(), &ins, &fr].concat();
        let (l, r) = contigs(&fl, &ins, &fr, &tile(&hap[60..], 150, 17), &no_orphans());
        assert_eq!(join(&l, &r).unwrap().0, hap);
    }

    #[test]
    fn contigs_stalled_in_the_same_tail_meet_there() {
        let (fl, fr, body) = (random_seq(FLANK, 4), random_seq(FLANK, 5), random_seq(90, 6));
        let tail = vec![b'A'; 25];
        let left = [fl.as_slice(), &body, &tail].concat();
        let right = [b"CCGCC".as_slice(), &tail, &fr].concat();
        assert!(join(&left, &right).is_none());
        assert_eq!(join_at_homopolymer(&left, &right).unwrap(), [fl, body, tail, fr].concat());
    }

    #[test]
    fn unmapped_pairs_extend_a_long_novel_insertion() {
        let (fl, fr, ins) = (random_seq(FLANK, 7), random_seq(FLANK, 8), random_seq(1500, 9));
        // Interior reads in alternating orientation, known only as unmapped pairs
        let reads: Vec<Vec<u8>> = tile(&ins, 150, 13)
            .into_iter()
            .enumerate()
            .map(|(i, r)| if i % 2 == 0 { r } else { revcomp(&r) })
            .collect();
        let mut kmers: Vec<(u32, u32)> = reads
            .iter()
            .enumerate()
            .flat_map(|(i, r)| Orphans::sample(r).map(move |h| (h, i as u32)))
            .collect();
        kmers.sort_unstable();
        let (l, r) = contigs(&fl, &ins, &fr, &[], &Orphans { reads, kmers });
        assert_eq!(join(&l, &r).unwrap().0, [fl, ins, fr].concat());
    }

    #[test]
    fn donor_copy_fills_the_gap_only_when_the_contigs_come_from_it() {
        let (fl, fr) = (random_seq(FLANK, 10), random_seq(FLANK, 11));
        let element = random_seq(3000, 12);
        let left = [fl.as_slice(), &element[..300]].concat();
        let right = [&element[2700..], fr.as_slice()].concat();
        let donor = [random_seq(500, 13), element.clone(), random_seq(500, 14)].concat();
        let (_, hap) = bridge(&left, &right, &donor, &index(&donor)).unwrap();
        assert_eq!(hap, [fl.as_slice(), &element, &fr].concat());

        // Only the inner ends match: the donor shares one element with a larger insertion
        let left = [fl.as_slice(), &random_seq(400, 15), &element[..90]].concat();
        let right = [&element[2910..], &random_seq(400, 16), fr.as_slice()].concat();
        assert!(bridge(&left, &right, &donor, &index(&donor)).is_none());
    }

    #[test]
    fn joins_through_a_repeat_are_flagged() {
        // Both contigs end inside a tandem repeat: its copy number is unknown
        let unit = random_seq(40, 18);
        let (fl, fr, a, b) = (random_seq(FLANK, 19), random_seq(FLANK, 20), random_seq(120, 21), random_seq(120, 22));
        let left = [fl.as_slice(), &a, &unit, &unit, &unit].concat();
        let right = [unit.as_slice(), &unit, &unit, &b, &fr].concat();
        let hap = [fl.as_slice(), &a, &unit, &unit, &unit, &b, &fr].concat();
        assert_eq!(join(&left, &right).unwrap(), (hap, true));
    }

    #[test]
    fn low_complexity_overlaps_need_a_unique_offset() {
        let periodic: Vec<u8> = b"GGAA".iter().copied().cycle().take(200).collect();
        assert!(place(&periodic[..100], &periodic, &index(&periodic), 0.08, MIN_COMPLEXITY).is_none());
        let purines: Vec<u8> = random_seq(300, 17)
            .iter()
            .map(|b| if matches!(b, b'A' | b'C') { b'A' } else { b'G' })
            .collect();
        let p = place(&purines[120..220], &purines, &index(&purines), 0.08, MIN_COMPLEXITY).unwrap();
        assert_eq!(p.diag, 120);
    }

    #[test]
    fn sites_pair_opposing_clip_peaks_and_prefer_short_duplications() {
        let profile = SampleProfile::default();
        let mut clips = vec![(1014, true); 6];
        clips.extend([(1000, false); 5]);
        clips.extend([(920, false); 5]); // a second peak, further away than a typical duplication
        clips.extend([(5000, true); 9]); // no partner
        assert_eq!(find_sites(&clips, &profile), vec![Site { rp: 1014, lp: 1000 }]);
    }
}
