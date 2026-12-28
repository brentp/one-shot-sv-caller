//! Dispersed and novel insertions: breakpoints from opposing clips or clips on one flank, recruitment of
//! the mates of anchored reads wherever they map, and consensus extension from both flanks. Where the
//! contigs do not meet, more reads are recruited around those at their ends, in a few rounds; a donor
//! copy of the reference closes a gap that remains.
use crate::cluster::{SvCandidate, SvType};
use crate::evidence::{mask_low_quality, ChunkEvidence};
use crate::hts::{
    parallel, revcomp, BamReader, FastaReader, BAM_FDUP, BAM_FMREVERSE, BAM_FMUNMAP, BAM_FQCFAIL, BAM_FREAD1,
    BAM_FREVERSE, BAM_FSECONDARY, BAM_FSUPPLEMENTARY, BAM_FUNMAP, CIGAR_D, CIGAR_EQ, CIGAR_I, CIGAR_M,
    CIGAR_N, CIGAR_S, CIGAR_X,
};
use crate::local_asm::{base_to_2bit, FxHashMap};
use crate::stats::SampleProfile;
use std::cmp::Reverse;
use std::collections::HashSet;
use std::sync::Mutex;

const SEED: usize = 12;
/// Reference flank that starts each contig; it must reach past any duplicated target site.
const FLANK: usize = MAX_SITE as usize + 20;
/// Distinct 3-mers an overlap must contain; poly-A and short-period repeats never reach it.
const MIN_COMPLEXITY: usize = 14;
const MIN_INS: usize = 50;
/// Mismatch fraction between reads of one allele, after masking low-quality bases; repeat copies that
/// differ by less cannot be told apart.
const MAX_MISMATCH: f64 = 0.04;
const MAX_HOMOPOLYMER: usize = 15;
/// Largest target-site duplication or deletion considered; the assembled allele has to confirm it.
const MAX_SITE: i64 = 130;
const MAX_CONTIG: usize = 8000;
/// Bounds the work on satellite-like unmapped reads; well above the pairs a contig this long needs.
const MAX_CONTIG_ORPHANS: usize = 4000;
const MAX_ORPHANS: usize = 4_000_000;
/// Each round adds about one fragment length to either contig.
const MAX_ROUNDS: usize = 6;
/// Contigs grow as well at this depth, so of deeper samples only a share of the fragments is recruited.
const MAX_RECRUIT_DEPTH: f64 = 60.0;
/// Places searched per locus and round; reads of a common element scatter over hundreds of copies.
const MAX_WINDOWS: usize = 64;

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
}

/// Mapped mate to fetch: where it lies, how to recognise and orient it, and the locus it belongs to.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct Wanted {
    pub tid: i32,
    pub pos: i64,
    pub qhash: u64,
    pub is_read1: bool,
    pub flip: bool,
    pub locus: usize,
    pub slot: usize, // index into the locus's pool
}

/// Candidate insertion with everything its assembly needs apart from the sequences of mapped mates.
pub struct Locus {
    tid: i32,
    site: Site,
    clips_l: Vec<(i64, Vec<u8>)>, // clipped tails entering from the left, offset from rp
    clips_r: Vec<(i64, Vec<u8>)>, // clipped heads entering from the right, offset from lp
    mates: Vec<Mate>,
    wanted: Vec<Wanted>, // also the donor copies for closing a gap
    pool: Vec<Vec<u8>>,  // recruited reads in the site's forward frame, the mates first
    spots: Vec<(i32, i64)>, // where each read of the pool is mapped, or a negative contig
    seen: HashSet<(u64, bool)>, // fragment and read number of the pool
    visited: HashSet<(i32, i64)>, // contig and position in read lengths
}

/// Place to search for more reads of a locus: around a recruited read near the end of a contig.
type Window = (i32, i64, usize);

/// Ends of a locus's two contigs, separated by Ns.
struct Tips {
    seq: Vec<u8>,
    seeds: SeedIndex,
}

/// Read found in a window, and where to look for its mate.
struct Recruit {
    window: Window,
    qhash: u64,
    is_read1: bool,
    seq: Vec<u8>,
    mate: Wanted,
}

/// What one round makes of a locus: a call, and unless both contigs met in it, where to look for more.
struct Step {
    call: Option<SvCandidate>,
    more: Option<(Tips, Vec<(i32, i64)>)>,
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

/// Clip peaks as sites of their own, at least a read length from any of the `taken` ones. A junction
/// inside a repeat can leave clips on one flank only; the far end is then unknown, and the contig has
/// to find its own way back into the reference.
fn one_sided_sites(clips: &[(i64, bool)], taken: &[i64], profile: &SampleProfile) -> Vec<Site> {
    let min_clips = ((profile.mean_depth * 0.1).round() as usize).max(3);
    let mut peaks: Vec<(i64, usize)> = [true, false]
        .iter()
        .flat_map(|&right| clip_peaks(clips.iter().filter(|c| c.1 == right).map(|c| c.0).collect()))
        .filter(|p| p.1 >= min_clips)
        .collect();
    peaks.sort_by_key(|p| (Reverse(p.1), p.0));
    let mut kept: Vec<i64> = Vec::new();
    for (p, _) in peaks {
        if taken.iter().chain(&kept).all(|t| (t - p).abs() > profile.read_len) {
            kept.push(p);
        }
    }
    kept.into_iter().map(|p| Site { rp: p, lp: p }).collect()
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
    kmer_codes(seq, 3).fold(0u64, |seen, (_, c)| seen | 1 << c).count_ones() as usize
}

/// Codes of the k-mers (`k < 16`) of `seq` with their positions, skipping any with another letter than ACGT.
fn kmer_codes(seq: &[u8], k: usize) -> impl Iterator<Item = (usize, u32)> + '_ {
    let (mut code, mut run) = (0u32, 0usize);
    seq.iter().enumerate().filter_map(move |(i, &b)| {
        match base_to_2bit(b) {
            Some(c) => (code, run) = ((code << 2 | c as u32) & ((1 << (2 * k)) - 1), run + 1),
            None => run = 0,
        }
        (run >= k).then(|| (i + 1 - k, code))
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
            mask_low_quality(&mut seq, reader.qual());
            if complexity(&seq) >= MIN_COMPLEXITY {
                let id = o.reads.len() as u32;
                o.kmers.extend(Self::sample(&seq).map(|h| (h, id)));
                o.reads.push(seq.clone());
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
            let Some(c) = base_to_2bit(*b) else {
                n = 0;
                return None;
            };
            fwd = (fwd << 2 | c) & mask;
            rev = rev >> 2 | (3 - c) << (2 * (Self::K - 1));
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

/// Positions of every seed of a sequence, chained from the last one back so that nothing is allocated
/// per seed.
#[derive(Default)]
struct SeedIndex {
    last: FxHashMap<u32, u32>,
    previous: Vec<u32>,
}

impl SeedIndex {
    const NONE: u32 = u32::MAX;

    /// Add a sequence behind those already indexed.
    fn append(&mut self, seq: &[u8]) {
        let start = self.previous.len();
        self.previous.resize(start + seq.len(), Self::NONE);
        for (i, c) in kmer_codes(seq, SEED) {
            self.previous[start + i] = self.last.insert(c, (start + i) as u32).unwrap_or(Self::NONE);
        }
    }

    fn hits(&self, seed: u32) -> impl Iterator<Item = u32> + '_ {
        let at = |p: u32| (p != Self::NONE).then_some(p);
        std::iter::successors(self.last.get(&seed).copied(), move |&p| at(self.previous[p as usize]))
    }
}

fn index(seq: &[u8]) -> SeedIndex {
    let mut m = SeedIndex::default();
    m.last.reserve(seq.len());
    m.append(seq);
    m
}

/// Seeds of all reads of a pool.
#[derive(Default)]
struct PoolSeeds {
    seeds: SeedIndex,
    owner: Vec<u32>, // read of every indexed position
    reads: usize,
}

impl PoolSeeds {
    fn push(&mut self, read: &[u8]) {
        self.seeds.append(read);
        self.owner.resize(self.seeds.previous.len(), self.reads as u32);
        self.reads += 1;
    }

    /// Reads that share a seed with `seq`, in order.
    fn sharing(&self, seq: &[u8]) -> Vec<usize> {
        let mut hit = vec![false; self.reads];
        let mut codes: Vec<u32> = kmer_codes(seq, SEED).map(|x| x.1).collect();
        codes.sort_unstable();
        codes.dedup();
        for c in codes {
            self.seeds.hits(c).for_each(|p| hit[self.owner[p as usize] as usize] = true);
        }
        (0..self.reads).filter(|&i| hit[i]).collect()
    }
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
    const MAX_HITS: usize = 64;
    // Seeds shared by offset, counted from the one that puts the query's end at the target's start
    let mut shared = vec![0u16; idx.previous.len() + query.len()];
    let mut found: Vec<usize> = Vec::new();
    for (i, c) in kmer_codes(query, SEED) {
        if idx.hits(c).nth(MAX_HITS).is_some() {
            continue;
        }
        for t in idx.hits(c) {
            let offset = t as usize + query.len() - i;
            if shared[offset] == 0 {
                found.push(offset);
            }
            shared[offset] += 1;
        }
    }
    let order = |&o: &usize| Reverse((shared[o], o));
    if found.len() > MAX_OFFSETS {
        found.select_nth_unstable_by_key(MAX_OFFSETS, order);
        found.truncate(MAX_OFFSETS);
    }
    found.sort_unstable_by_key(order);
    found.into_iter().map(|o| o as i64 - query.len() as i64).collect()
}

/// Matches and mismatches between two sequences, leaving out Ns.
fn compare(a: &[u8], b: &[u8]) -> (usize, usize) {
    // Counting short blocks in bytes lets the compiler use whole vector registers
    a.chunks(128).zip(b.chunks(128)).fold((0, 0), |(m, x), (a, b)| {
        let (same, both) = a.iter().zip(b).fold((0u8, 0u8), |(same, both), (&p, &q)| {
            let known = (p != b'N') & (q != b'N');
            (same + (known & (p == q)) as u8, both + known as u8)
        });
        (m + same as usize, x + (both - same) as usize)
    })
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
        let (matches, mismatches) = compare(&query[s..e], &target[(s as i64 + d) as usize..]);
        let p = Placement { diag: d, matches, mismatches };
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
/// then through unmapped pairs. Returns the consensus, flank included, and the recruited reads on it
/// with their offsets.
fn extend(
    flank: &[u8],
    clips: &[(i64, Vec<u8>)],
    recruited: &[Vec<u8>],
    orphans: &Orphans,
) -> (Vec<u8>, Vec<(usize, i64)>) {
    let mut on_contig = Vec::new();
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
            if let Some(c) = base_to_2bit(*b) {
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
            on_contig.push((i, end as i64 - run_end as i64));
            used.push(i);
        }
    }
    let mut seeds = PoolSeeds::default();
    pool.iter().for_each(|r| seeds.push(r));
    let mut free: Vec<bool> = (0..pool.len()).map(|i| !used.contains(&i)).collect();
    let mut from = 0; // the free reads have been tried on what lies before it
    let mut cons = consensus(&counts);
    loop {
        let idx = index(&cons[from..]);
        let mut placed: Vec<(usize, Placement)> = seeds
            .sharing(&cons[from..])
            .into_iter()
            .filter(|&i| free[i])
            .filter_map(|i| {
                let p = place(&pool[i], &cons[from..], &idx, MAX_MISMATCH, MIN_COMPLEXITY)?;
                Some((i, Placement { diag: p.diag + from as i64, ..p }))
            })
            .collect();
        // Reads that agree over the whole overlap go first: one that agrees in part may be from another
        // copy of a repeat
        let clean = |p: &Placement| p.mismatches as f64 <= MAX_MISMATCH * (p.matches + p.mismatches) as f64;
        if placed.iter().any(|x| clean(&x.1)) {
            placed.retain(|x| clean(&x.1));
        } else if from > 0 {
            from = 0;
            continue;
        }
        if placed.is_empty() {
            // Recruited reads are exhausted: look for unmapped pairs that overlap the contig's end
            from = cons.len().saturating_sub(250);
            let before = pool.len();
            if cons.len() < MAX_CONTIG && orphans_seen.len() < MAX_CONTIG_ORPHANS {
                for id in orphans.overlapping(&cons[from..]) {
                    if orphans_seen.insert(id) {
                        let read = &orphans.reads[id as usize];
                        pool.extend([read.clone(), revcomp(read)]);
                    }
                }
            }
            if pool.len() == before {
                return (cons, on_contig);
            }
            pool[before..].iter().for_each(|r| seeds.push(r));
            free.resize(pool.len(), true);
            continue;
        }
        // Only the best half joins in each round so weak overlaps are tried again on a longer consensus
        placed.sort_by_key(|(i, p)| (-p.score(), *i));
        let later = placed.split_off(placed.len().div_ceil(2));
        let longest = placed.iter().map(|(i, _)| pool[*i].len()).max().unwrap_or(0);
        let new_end = cons.len() as i64 - 2 * longest as i64;
        from = later.iter().map(|(_, p)| p.diag).fold(new_end, i64::min).max(0) as usize;
        let changed = placed.iter().map(|(_, p)| p.diag.max(0) as usize).min().unwrap_or(0);
        for (i, p) in placed {
            add(&mut counts, &pool[i], p.diag, 1);
            if i < recruited.len() {
                on_contig.push((i, p.diag));
            }
            free[i] = false;
        }
        cons.truncate(changed);
        cons.extend(consensus(&counts[changed..]));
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
/// `seeds` are those of the inserted parts of both contigs.
fn bridge(left: &[u8], right: &[u8], donor: &[u8], seeds: &[SeedIndex; 2]) -> Option<(i64, Vec<u8>)> {
    const MIN_SCORE: i64 = 25;
    const MAX_OVERLAP: i64 = 100;
    let (l_ins, r_ins) = (&left[FLANK..], &right[..right.len() - FLANK]);
    let (l_from, from, l_score, l_diag, _) = best_stretch(donor, l_ins, &seeds[0]);
    let (to, r_to, r_score, r_diag, _) = best_stretch(donor, r_ins, &seeds[1]);
    // One end may be low complexity (a hexamer repeat, a tail), as recruited mates chose the donor
    let complex = complexity(&donor[l_from..from]).max(complexity(&donor[to..r_to]));
    if l_score < MIN_SCORE || r_score < MIN_SCORE || complex < MIN_COMPLEXITY {
        return None;
    }
    let (le, rs) = ((from as i64 + l_diag) as usize, (to as i64 + r_diag) as usize);
    let (from, to) = (from as i64, to as i64);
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

/// Reads of a range in order, jumping over places where they pile up far beyond the sample's depth:
/// satellites attract millions of reads that say nothing about a single locus.
struct Walk {
    tid: i32,
    from: i64,
    end: i64,
    bin: i64,
    n: usize,
    max: usize,
    /// Distance between the places a seek can decode from, and the reads passed since the last one.
    window: i64,
    passed: usize,
    max_passed: usize,
}

impl Walk {
    const BIN: i64 = 1000;

    fn new(
        reader: &mut BamReader,
        tid: i32,
        from: i64,
        end: i64,
        profile: &SampleProfile,
    ) -> Result<Self, String> {
        let reads = |span: i64| profile.mean_depth.max(10.0) * span as f64 / profile.read_len as f64;
        let window = reader.seek_window();
        let mut walk = Walk {
            tid,
            from: from.max(0),
            end,
            bin: -1,
            n: 0,
            max: (10.0 * reads(Self::BIN)) as usize,
            window,
            passed: 0,
            max_passed: if window > 1 { (10.0 * reads(window)) as usize } else { usize::MAX },
        };
        walk.seek(reader)?;
        Ok(walk)
    }

    /// Start over from the window of `from`, so that all reads that have to be decoded are seen.
    fn seek(&mut self, reader: &mut BamReader) -> Result<(), String> {
        self.passed = 0;
        reader.seek_coords(self.tid, self.from / self.window * self.window, self.end)
    }

    /// Step to the next primary record and return its position.
    fn next(&mut self, reader: &mut BamReader) -> Result<Option<i64>, String> {
        while reader.next_record()? {
            let pos = reader.pos();
            if pos < self.from {
                self.passed += 1;
                if self.passed > self.max_passed {
                    // Too deep to be worth finding the way through
                    self.from = (self.from / self.window + 1) * self.window;
                    if self.from >= self.end {
                        break;
                    }
                    self.seek(reader)?;
                }
                continue;
            }
            if reader.flag() & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY) != 0 {
                continue;
            }
            if pos / Self::BIN != self.bin {
                (self.bin, self.n) = (pos / Self::BIN, 0);
            }
            self.n += 1;
            if self.n <= self.max {
                return Ok(Some(pos));
            }
            self.from = (self.bin + 1) * Self::BIN;
            if self.from >= self.end {
                break;
            }
            if self.from / self.window > pos / self.window {
                self.seek(reader)?;
            }
        }
        Ok(None)
    }
}

/// Fetched mate: locus, slot, sequence and base qualities.
pub type Fetched = (usize, usize, Vec<u8>, Vec<u8>);

/// Read the primary records of one run of nearby wanted mates, appending (locus, pool slot, sequence).
fn fetch_group(
    reader: &mut BamReader,
    group: &[Wanted],
    profile: &SampleProfile,
    found: &mut Vec<Fetched>,
) -> Result<(), String> {
    let mut walk = Walk::new(reader, group[0].tid, group[0].pos, group[group.len() - 1].pos + 1, profile)?;
    let mut seq = Vec::new();
    while let Some(pos) = walk.next(reader)? {
        let flag = reader.flag();
        let here = &group[group.partition_point(|w| w.pos < pos)..];
        if here.first().map_or(true, |w| w.pos != pos) {
            continue;
        }
        let qhash = reader.qname_hash();
        let is_read1 = flag & BAM_FREAD1 != 0;
        for w in here.iter().take_while(|w| w.pos == pos) {
            if w.qhash == qhash && w.is_read1 == is_read1 {
                reader.seq_into(&mut seq);
                mask_low_quality(&mut seq, reader.qual());
                let (mut mate, mut qual) = (seq.clone(), reader.qual().to_vec());
                if w.flip {
                    mate = revcomp(&mate);
                    qual.reverse();
                }
                found.push((w.locus, w.slot, mate, qual));
            }
        }
    }
    Ok(())
}

fn recruit_depth(profile: &SampleProfile) -> f64 {
    profile.mean_depth.min(MAX_RECRUIT_DEPTH)
}

/// Search one run of nearby windows for reads that overlap a contig's end and do not belong where they
/// are mapped: those with a poor alignment there, or whose mate is missing from the neighbourhood.
fn search_group(
    reader: &mut BamReader,
    fasta: &FastaReader,
    chrom: &str,
    group: &[Window],
    tips: &FxHashMap<usize, Tips>,
    profile: &SampleProfile,
    found: &mut Vec<Recruit>,
) -> Result<(), String> {
    let reach = 2 * profile.read_len;
    let end = group[group.len() - 1].1 + reach;
    let mut walk = Walk::new(reader, group[0].0, group[0].1 - reach, end, profile)?;
    let share = recruit_depth(profile) / profile.mean_depth;
    let mut seq = Vec::new();
    while let Some(pos) = walk.next(reader)? {
        let flag = reader.flag();
        if flag & (BAM_FQCFAIL | BAM_FDUP) != 0 || (reader.qname_hash() >> 32) as f64 >= share * (1u64 << 32) as f64 {
            continue;
        }
        let here = &group[group.partition_point(|w| w.1 < pos - reach)..];
        let mut here = here.iter().take_while(|w| w.1 <= pos + reach).peekable();
        if here.peek().is_none() {
            continue;
        }
        let paired_here = flag & (BAM_FUNMAP | BAM_FMUNMAP) == 0
            && reader.mtid() == group[0].0
            && (reader.mpos() - pos).abs() <= profile.isize_max;
        reader.seq_into(&mut seq);
        if paired_here {
            let reference = fasta.fetch(chrom, pos, pos + reach).unwrap_or_default();
            if fits(&seq, &reference, reader.cigar()) {
                continue;
            }
        }
        mask_low_quality(&mut seq, reader.qual());
        let rc = revcomp(&seq);
        let mut last = usize::MAX;
        for &window in here {
            if window.2 == last {
                continue;
            }
            last = window.2;
            let t = &tips[&window.2];
            let fit = |s: &[u8]| {
                let p = place(s, &t.seq, &t.seeds, 0.05, MIN_COMPLEXITY);
                p.filter(|p| p.matches >= 2 * SEED).map_or(0, |p| p.score())
            };
            let (f, r) = (fit(&seq), fit(&rc));
            if f.max(r) <= 0 {
                continue;
            }
            let flip = r > f;
            let is_read1 = flag & BAM_FREAD1 != 0;
            found.push(Recruit {
                window: (group[0].0, pos, window.2),
                qhash: reader.qname_hash(),
                is_read1,
                seq: if flip { rc.clone() } else { seq.clone() },
                mate: Wanted {
                    tid: reader.mtid(),
                    pos: reader.mpos(),
                    qhash: reader.qname_hash(),
                    is_read1: !is_read1,
                    flip: flip ^ ((flag & BAM_FREVERSE != 0) == (flag & BAM_FMREVERSE != 0)),
                    locus: window.2,
                    slot: 0,
                },
            });
        }
    }
    Ok(())
}

/// Whether a read aligns over its whole length with at most 2% of its bases different or clipped.
fn fits(seq: &[u8], reference: &[u8], cigar: &[u32]) -> bool {
    let (mut q, mut r, mut diff) = (0usize, 0usize, 0usize);
    for &c in cigar {
        let n = (c >> 4) as usize;
        match c & 0xF {
            CIGAR_M | CIGAR_EQ | CIGAR_X => {
                let pairs = seq[q.min(seq.len())..].iter().zip(&reference[r.min(reference.len())..]);
                diff += pairs.take(n).filter(|(a, b)| a != b).count();
                q += n;
                r += n;
            }
            CIGAR_D | CIGAR_N => {
                r += n;
                diff += 1;
            }
            CIGAR_S => {
                q += n;
                diff += n;
            }
            CIGAR_I => {
                q += n;
                diff += 1;
            }
            _ => {}
        }
    }
    diff * 50 <= seq.len()
}

struct Genotype {
    reference: usize,
    /// Share of the junction reads that carry the insertion.
    share: f64,
    mean_mapq: f32,
    max_mapq: u8,
    gt: &'static str,
}

/// Compare every read at the site between the insertion allele and the reference: `flanks` holds
/// `flank` bases of reference on either side, already part of `allele`. Reads that fit both equally,
/// as in a duplicated target site, count for neither.
fn genotype(
    reader: &mut BamReader,
    tid: i32,
    site: &Site,
    allele: &[u8],
    reference: &[u8],
    flank: usize,
    frags: &mut Vec<u64>,
) -> Result<Genotype, String> {
    let (allele_seeds, reference_seeds) = (index(allele), index(reference));
    let score = |seq: &[u8], target: &[u8], seeds: &SeedIndex| {
        place(seq, target, seeds, 0.15, MIN_COMPLEXITY).map_or((0, 0), |p| (p.score().max(0), p.diag))
    };
    reader.seek_coords(tid, (site.lp.min(site.rp) - 1).max(0), site.lp.max(site.rp) + 1)?;
    let (mut nl, mut nr, mut empty, mut dp, mut mq) = (0usize, 0usize, 0usize, 0usize, 0u64);
    let mut max_mapq = 0;
    let mut seq = Vec::new();
    while reader.next_record()? {
        if reader.flag() & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FQCFAIL | BAM_FDUP) != 0 {
            continue;
        }
        dp += 1;
        mq += reader.mapq() as u64;
        max_mapq = max_mapq.max(reader.mapq());
        reader.seq_into(&mut seq);
        mask_low_quality(&mut seq, reader.qual());
        let (with, at) = score(&seq, allele, &allele_seeds);
        let (without, start) = score(&seq, reference, &reference_seeds);
        if with >= without + 10 {
            let crosses = |junction: usize| at < junction as i64 && at + seq.len() as i64 > junction as i64;
            nl += crosses(flank) as usize;
            nr += crosses(allele.len() - flank) as usize;
            frags.push(reader.qname_hash());
        } else if without >= with + 10
            && start + 8 <= flank as i64
            && start + seq.len() as i64 >= (reference.len() - flank) as i64 + 8
        {
            empty += 1;
        }
    }
    // Two junctions against one empty site; reads at a junction are lost to the donor copy as well
    let half = ((nl + nr) as f64 / 2.0).max(nl.max(nr) as f64 * 0.75);
    let hom = half * 0.95f64.ln() + empty as f64 * 0.05f64.ln();
    let het = (half + empty as f64) * 0.5f64.ln();
    Ok(Genotype {
        reference: empty,
        share: half / (half + empty as f64).max(1.0),
        mean_mapq: mq as f32 / dp.max(1) as f32,
        max_mapq,
        gt: if hom > het { "1/1" } else { "0/1" },
    })
}

/// Collect candidate loci of one chunk: opposing clips flanked by enough anchored reads whose mates are
/// missing from the neighbourhood, at normal depth.
pub fn find_loci(tid: i32, ev: &ChunkEvidence, profile: &SampleProfile) -> Vec<Locus> {
    let min_anchors = ((profile.mean_depth * 0.3).round() as usize).max(5);
    // A homozygous insertion yields about depth * (insert size / read length - 1) anchored mates
    let max_anchors = (2.0 * profile.mean_depth
        * (profile.isize_median / profile.read_len as f64 - 1.0).max(1.0)) as usize;
    let mut clip_pos: Vec<(i64, bool)> = ev.clips.iter().map(|c| (c.pos, c.is_right)).collect();
    clip_pos.extend_from_slice(&ev.supp_clips);
    let build = |site: Site, min_side: usize| -> Option<Locus> {
        // Collapsed repeats
        if ev.depth_near(site.lp, profile.read_len) > 2.0 * profile.mean_depth {
            return None;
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
            return None;
        }
        let mates = anchors
            .iter()
            .map(|a| Mate {
                qhash: a.qhash,
                from_left: !a.is_rev,
                outer: if a.is_rev { a.end - site.lp } else { site.rp - a.pos },
            })
            .collect();
        let wanted = anchors
            .iter()
            .enumerate()
            .filter(|(_, a)| a.mate_seq.is_empty())
            .map(|(slot, a)| Wanted {
                tid: a.mtid,
                pos: a.mpos,
                qhash: a.qhash,
                is_read1: !a.is_read1,
                flip: a.is_rev == a.mate_rev,
                locus: 0,
                slot,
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
        Some(Locus {
            tid,
            site,
            clips_l,
            clips_r,
            mates,
            wanted,
            pool: anchors.iter().map(|a| a.mate_seq.clone()).collect(), // empty until a mapped mate is fetched
            spots: anchors.iter().map(|a| (a.mtid, a.mpos)).collect(),
            seen: anchors.iter().map(|a| (a.qhash, !a.is_read1)).collect(),
            visited: HashSet::new(),
        })
    };
    let mut loci: Vec<Locus> = find_sites(&clip_pos, profile)
        .into_iter()
        .filter_map(|s| build(s, ((profile.mean_depth * 0.06).round() as usize).max(2)))
        .collect();
    // Peaks further apart than most duplications may not belong together, so each is also tried alone
    let near = |s: &Site| (s.rp - s.lp).abs() <= MAX_SITE / 2;
    let taken: Vec<i64> = loci.iter().map(|l| &l.site).filter(|s| near(s)).map(|s| s.lp).collect();
    // With clips on one flank only, the other has to show the insertion by its anchors
    let single = one_sided_sites(&clip_pos, &taken, profile);
    loci.extend(single.into_iter().filter_map(|s| build(s, min_anchors / 2)));
    loci
}

/// Assemble one locus from the reads recruited so far. Without a call whose contigs met, also tell where
/// reads that would extend them may be.
fn resolve(
    locus: &Locus,
    reader: &mut BamReader,
    fasta: &FastaReader,
    contigs: &[(String, i64)],
    orphans: &Orphans,
    profile: &SampleProfile,
) -> Result<Step, String> {
    const DONOR_REACH: i64 = 7000; // a full-length L1 on either side of the mate
    let nothing = Step { call: None, more: None };
    let site = &locus.site;
    let chrom = &contigs[locus.tid as usize].0;
    let f = FLANK as i64;
    let (Some(fl), Some(fr)) = (
        fasta.fetch(chrom, site.rp - f, site.rp - 1),
        fasta.fetch(chrom, site.lp, site.lp + f - 1),
    ) else {
        return Ok(nothing);
    };
    if fl.len() != FLANK || fr.len() != FLANK {
        return Ok(nothing);
    }
    // Clips that no recruited read agrees with are noise, usually from beyond a homopolymer
    let extend = |flank: &[u8], clips: &[(i64, Vec<u8>)], pool: &[Vec<u8>]| {
        let clipped = extend(flank, clips, pool, orphans);
        if !clipped.1.is_empty() || clips.is_empty() {
            return clipped;
        }
        let bare = extend(flank, &[], pool, orphans);
        if bare.1.is_empty() { clipped } else { bare }
    };
    let (left, on_left) = extend(&fl, &locus.clips_l, &locus.pool);
    let rc_pool: Vec<Vec<u8>> = locus.pool.iter().map(|m| revcomp(m)).collect();
    let (rc_right, on_right) = extend(&revcomp(&fr), &locus.clips_r, &rc_pool);
    let right = revcomp(&rc_right);
    // A contig may cross the whole insertion while the other stalls in a poly-A tail, so each is also
    // tried against the bare opposite flank
    let joined = [(&left, &right), (&fl, &right), (&left, &fr)]
        .iter()
        .find_map(|(l, r)| join(l, r).filter(|(h, _)| h.len() >= 2 * FLANK + MIN_INS / 2));
    // With an uncertain copy number, only a fragment that spans the insertion could tell its length
    let spannable = (profile.isize_median - profile.read_len as f64).max(0.0) as usize;
    let ambiguous = joined.as_ref().is_some_and(|(h, a)| *a && h.len() > 2 * FLANK + spannable);
    let met = joined.filter(|_| !ambiguous).map(|j| j.0).or_else(|| {
        if ambiguous {
            return None;
        }
        join_at_homopolymer(&left, &right)
            .filter(|h| complexity(&h[FLANK..h.len() - FLANK]) >= 2 * MIN_COMPLEXITY)
    });
    let on_contigs: HashSet<usize> = on_left.iter().chain(&on_right).map(|x| x.0).collect();
    // A donor copy only stands in until the contigs meet
    let closed = met.is_some();
    let hap = met.or_else(|| {
        if ambiguous || !locus.visited.is_empty() {
            return None;
        }
        let seeds = [index(&left[FLANK..]), index(&right[..right.len() - FLANK])];
        let mut fills: Vec<(i64, Vec<u8>)> = locus
            .wanted
            .iter()
            .filter_map(|w| {
                let (from, to) = ((w.pos - DONOR_REACH).max(0), w.pos + DONOR_REACH);
                let d = fasta.fetch(&contigs.get(w.tid as usize)?.0, from, to)?;
                let d = if w.flip { revcomp(&d) } else { d };
                bridge(&left, &right, &d, &seeds)
            })
            .collect();
        // Copies of one element differ in length, and the source need not be the closest match, so
        // take the median length among the copies that match nearly as well as the best
        let best = fills.iter().map(|x| x.0).max()?;
        fills.retain(|x| x.0 * 10 >= best * 9);
        fills.sort_by_key(|x| (x.1.len(), x.0));
        Some(fills.swap_remove(fills.len() / 2).1)
    });
    let call = match hap {
        Some(hap) => check(locus, &hap, &on_contigs, reader, fasta, chrom, profile)?,
        None => None,
    };
    let assembled = left.len() + right.len() - 2 * FLANK;
    // Satellites recruit far more reads than the contigs and the fragments beyond them can hold
    let span = (assembled as i64 + 2 * profile.isize_max) as f64;
    let room = 2.0 * recruit_depth(profile) * span / profile.read_len as f64;
    if closed && call.is_some()
        || !(profile.read_len as usize..MAX_CONTIG).contains(&assembled)
        || locus.pool.len() as f64 > room
    {
        return Ok(Step { call, more: None });
    }
    let tip = 2 * profile.read_len as usize;
    let mut spots = Vec::new();
    for (contig, reads) in [(&left, &on_left), (&rc_right, &on_right)] {
        let near_end = |&&(i, at): &&(usize, i64)| at + (locus.pool[i].len() + tip) as i64 > contig.len() as i64;
        spots.extend(reads.iter().filter(near_end).map(|x| locus.spots[x.0]).filter(|s| s.0 >= 0));
    }
    let mut seq = left[left.len().saturating_sub(tip)..].to_vec();
    seq.resize(seq.len() + profile.read_len as usize, b'N');
    seq.extend_from_slice(&right[..tip.min(right.len())]);
    Ok(Step { call, more: Some((Tips { seeds: index(&seq), seq }, spots)) })
}

/// Test an assembled haplotype (flank, insertion, flank) against the reads and genotype it.
fn check(
    locus: &Locus,
    hap: &[u8],
    on_contigs: &HashSet<usize>,
    reader: &mut BamReader,
    fasta: &FastaReader,
    chrom: &str,
    profile: &SampleProfile,
) -> Result<Option<SvCandidate>, String> {
    let site = &locus.site;
    let f = FLANK as i64;
    // hap = ref[..rp] + inserted + ref[lp..]; anchor on the base before the duplicated target site
    let anchor = site.lp.min(site.rp) - 1;
    let lost = (site.lp - site.rp).max(0); // reference bases deleted at the site
    let alt_seq = hap[(f - (site.rp - anchor)) as usize..hap.len() - FLANK].to_vec();
    let Some(ref_seq) = fasta.fetch(chrom, anchor, anchor + lost) else { return Ok(None) };
    let svlen = alt_seq.len() as i64 - ref_seq.len() as i64;
    if svlen < MIN_INS as i64 {
        return Ok(None);
    }
    // The allele and the empty site with enough flank for whole reads
    let wide = 3 * profile.read_len as usize;
    let (lo, hi) = (site.lp.min(site.rp), site.lp.max(site.rp));
    let Some(empty_site) = fasta.fetch(chrom, lo - wide as i64, hi + wide as i64 - 1) else {
        return Ok(None);
    };
    if empty_site.len() != (hi - lo) as usize + 2 * wide {
        return Ok(None);
    }
    let (rp, lp) = ((site.rp - lo) as usize + wide, (site.lp - lo) as usize + wide);
    let allele =
        [&empty_site[rp - wide..rp - FLANK], hap, &empty_site[lp + FLANK..lp + wide]].concat();
    let seeds = index(&allele);
    let fits = |&&i: &&usize| place(&locus.pool[i], &allele, &seeds, 0.08, MIN_COMPLEXITY).is_some();
    let fitting = on_contigs.iter().filter(fits).count();
    if fitting * 3 < on_contigs.len() * 2 {
        return Ok(None);
    }
    // A collapsed or wrong allele leaves many recruited mates without a place on it, or places them at
    // impossible fragment lengths
    let hidx = index(hap);
    let usable = locus.mates.iter().zip(&locus.pool).filter(|(_, seq)| complexity(seq) >= MIN_COMPLEXITY / 2);
    let n_usable = usable.clone().count();
    let mut frags = Vec::new();
    let mut outliers = 0;
    for (m, seq) in usable {
        if let Some(p) = place(seq, hap, &hidx, 0.15, MIN_COMPLEXITY) {
            let size = if m.from_left {
                p.diag + seq.len() as i64 - f + m.outer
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
    let g = genotype(reader, locus.tid, site, &allele, &empty_site, wide, &mut frags)?;
    // Mates mapped elsewhere say nothing about the other allele, so the site itself has to show this one
    if g.share < if profile.germline { 0.1 } else { 0.05 } {
        return Ok(None);
    }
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

/// Fetch mapped mates in one pass in coordinate order.
pub fn fetch_wanted(
    mut wanted: Vec<Wanted>,
    bam: &str,
    ref_fa: &str,
    profile: &SampleProfile,
    threads: usize,
) -> Result<Vec<Fetched>, String> {
    wanted.sort_unstable();
    let groups: Vec<&[Wanted]> =
        wanted.chunk_by(|a, b| profile.read_on((a.tid, a.pos), (b.tid, b.pos))).collect();
    let found = Mutex::new(Vec::new());
    parallel(groups.len(), threads, bam, ref_fa, true, |i, reader, _| {
        let mut local = Vec::new();
        fetch_group(reader, groups[i], profile, &mut local)?;
        found.lock().unwrap().append(&mut local);
        Ok(())
    })?;
    Ok(found.into_inner().unwrap())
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
    let wanted = loci
        .iter()
        .enumerate()
        .flat_map(|(i, l)| l.wanted.iter().map(move |w| Wanted { locus: i, ..*w }))
        .collect();
    let fetch = |wanted: Vec<Wanted>, loci: &mut [Locus]| -> Result<(), String> {
        for (locus, slot, seq, _) in fetch_wanted(wanted, bam, ref_fa, profile, threads)? {
            loci[locus].pool[slot] = seq;
        }
        Ok(())
    };
    fetch(wanted, &mut loci)?;

    let mut reader = BamReader::open(bam, ref_fa, threads)?;
    reader.fast_seeks();
    let orphans = Orphans::load(&mut reader)?;
    let mut calls: Vec<Option<SvCandidate>> = vec![None; loci.len()];
    let mut pending: Vec<usize> = (0..loci.len()).collect();
    // Twice what the longest contig can hold
    let max_pool = (2.0 * MAX_CONTIG as f64 * recruit_depth(profile) / profile.read_len as f64) as usize;
    // A round adds about one fragment length to either contig; allow twice the fragments that cover both.
    // Mates in more places, each a seek, are those of a repeat whose copies the contigs do not tell apart
    let max_places = (2.0 * profile.isize_median * recruit_depth(profile) / profile.read_len as f64) as usize;
    for round in 0..=MAX_ROUNDS {
        let steps = Mutex::new(Vec::new());
        parallel(pending.len(), threads, bam, ref_fa, true, |i, reader, fasta| {
            let step = resolve(&loci[pending[i]], reader, fasta, contigs, &orphans, profile)?;
            steps.lock().unwrap().push((pending[i], step));
            Ok(())
        })?;
        let mut tips: FxHashMap<usize, Tips> = FxHashMap::default();
        let mut windows: Vec<Window> = Vec::new();
        for (i, step) in steps.into_inner().unwrap() {
            if step.call.is_some() {
                calls[i] = step.call;
            }
            let Some((ends, spots)) = step.more else { continue };
            tips.insert(i, ends);
            let locus = &mut loci[i];
            // Reads across the far junction are clipped at the site itself, and a new end of the contig
            // may match them in any round
            windows.push((locus.tid, locus.site.lp, i));
            locus.visited.insert((locus.tid, locus.site.lp / profile.read_len));
            // Windows reach two read lengths, so one per read length covers all reads around
            // Places with the most reads first
            let mut bins: Vec<(i32, i64)> = spots.into_iter().map(|(tid, pos)| (tid, pos / profile.read_len)).collect();
            bins.sort_unstable();
            let mut bins: Vec<_> = bins.chunk_by(|a, b| a == b).map(|g| (Reverse(g.len()), g[0])).collect();
            bins.sort_unstable();
            let mut left = MAX_WINDOWS;
            for (_, (tid, bin)) in bins {
                if left > 0 && (bin - 1..=bin + 1).all(|b| !locus.visited.contains(&(tid, b))) {
                    locus.visited.insert((tid, bin));
                    windows.push((tid, bin * profile.read_len + profile.read_len / 2, i));
                    left -= 1;
                }
            }
        }
        windows.sort_unstable();
        windows.dedup();
        if round == MAX_ROUNDS || windows.is_empty() {
            break;
        }
        let groups: Vec<&[Window]> = windows.chunk_by(|a, b| profile.read_on((a.0, a.1), (b.0, b.1))).collect();
        let found = Mutex::new(Vec::new());
        parallel(groups.len(), threads, bam, ref_fa, true, |i, reader, fasta| {
            let mut local = Vec::new();
            let chrom = &contigs[groups[i][0].0 as usize].0;
            search_group(reader, fasta, chrom, groups[i], &tips, profile, &mut local)?;
            found.lock().unwrap().append(&mut local);
            Ok(())
        })?;
        let mut found = found.into_inner().unwrap();
        found.sort_by_key(|r| (r.window, r.qhash, r.is_read1));
        let mut mates = Vec::new();
        let mut places: FxHashMap<usize, HashSet<(i32, i64)>> = FxHashMap::default();
        let active = std::mem::take(&mut pending);
        for r in found {
            let locus = &mut loci[r.window.2];
            if locus.pool.len() > max_pool {
                continue;
            }
            if locus.seen.insert((r.qhash, r.is_read1)) {
                pending.push(r.window.2);
                locus.pool.push(r.seq);
                locus.spots.push((r.window.0, r.window.1));
            }
            if r.mate.tid >= 0 && locus.seen.insert((r.qhash, !r.is_read1)) {
                mates.push(Wanted { slot: locus.pool.len(), ..r.mate });
                places.entry(r.window.2).or_default().insert((r.mate.tid, r.mate.pos / profile.max_seek_gap()));
                locus.pool.push(Vec::new());
                locus.spots.push((r.mate.tid, r.mate.pos));
            }
        }
        let scattered = |i: &usize| places.get(i).is_some_and(|p| p.len() > max_places);
        pending.sort_unstable();
        pending.dedup();
        pending.retain(|i| loci[*i].pool.len() <= max_pool && !scattered(i));
        // The others are done
        for i in active.into_iter().filter(|i| pending.binary_search(i).is_err()) {
            let locus = &mut loci[i];
            (locus.pool, locus.spots, locus.seen, locus.visited) = Default::default();
        }
        mates.retain(|m: &Wanted| !loci[m.locus].pool.is_empty());
        fetch(mates, &mut loci)?;
    }
    let mut out: Vec<SvCandidate> = calls.into_iter().flatten().collect();
    // A site can be found from two chunks, or both as a pair of peaks and from one of them
    out.sort_by_key(|c| (Reverse(c.asm_count), c.tid1, c.pos1));
    let mut kept: Vec<(i32, i64)> = Vec::new();
    out.retain(|c| {
        let alone = kept.iter().all(|k| k.0 != c.tid1 || (k.1 - c.pos1).abs() > profile.read_len);
        if alone {
            kept.push((c.tid1, c.pos1));
        }
        alone
    });
    out.sort_by_key(|c| (c.tid1, c.pos1));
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
        let l = extend(fl, &[(0, ins[..80].to_vec())], pool, orphans).0;
        let rc: Vec<Vec<u8>> = pool.iter().map(|r| revcomp(r)).collect();
        let clip = (0, revcomp(&ins[ins.len() - 80..]));
        let r = revcomp(&extend(&revcomp(fr), &[clip], &rc, orphans).0);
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

    fn bridge_all(left: &[u8], right: &[u8], donor: &[u8]) -> Option<(i64, Vec<u8>)> {
        bridge(left, right, donor, &[index(&left[FLANK..]), index(&right[..right.len() - FLANK])])
    }

    #[test]
    fn donor_copy_fills_the_gap_only_when_the_contigs_come_from_it() {
        let (fl, fr) = (random_seq(FLANK, 10), random_seq(FLANK, 11));
        let element = random_seq(3000, 12);
        let left = [fl.as_slice(), &element[..300]].concat();
        let right = [&element[2700..], fr.as_slice()].concat();
        let donor = [random_seq(500, 13), element.clone(), random_seq(500, 14)].concat();
        let (_, hap) = bridge_all(&left, &right, &donor).unwrap();
        assert_eq!(hap, [fl.as_slice(), &element, &fr].concat());

        // Only the inner ends match: the donor shares one element with a larger insertion
        let left = [fl.as_slice(), &random_seq(400, 15), &element[..90]].concat();
        let right = [&element[2910..], &random_seq(400, 16), fr.as_slice()].concat();
        assert!(bridge_all(&left, &right, &donor).is_none());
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

    #[test]
    fn unpaired_clip_peaks_become_one_sided_sites_away_from_the_paired() {
        let profile = SampleProfile::default();
        let mut clips = vec![(1000, true); 6];
        clips.extend([(1100, false); 5]); // within a read length of a better supported peak
        clips.extend([(3000, false); 5]);
        clips.extend([(5000, true); 9]); // a paired site is there already
        clips.extend([(7000, true); 1]);
        assert_eq!(
            one_sided_sites(&clips, &[5010], &profile),
            vec![Site { rp: 1000, lp: 1000 }, Site { rp: 3000, lp: 3000 }]
        );
    }

    #[test]
    fn a_contig_finds_the_far_end_of_a_one_sided_site() {
        // The far junction lies inside the guessed flank, where no read is clipped
        let (fl, fr, ins) = (random_seq(FLANK, 23), random_seq(FLANK, 24), random_seq(600, 25));
        let hap = [fl.as_slice(), &ins, &fr].concat();
        let l = extend(&fl, &[(0, ins[..80].to_vec())], &tile(&hap, 150, 17), &no_orphans()).0;
        assert_eq!(join(&l, &fr).unwrap(), (hap, false));
    }

    #[test]
    fn reads_fit_where_they_align_in_full_with_few_differences() {
        let reference = random_seq(300, 26);
        let mut read = reference[..150].to_vec();
        assert!(fits(&read, &reference, &[150 << 4 | CIGAR_M]));
        assert!(!fits(&read, &reference, &[30 << 4 | CIGAR_S, 120 << 4 | CIGAR_M]));
        let deleted = [&reference[..75], &reference[100..175]].concat();
        assert!(fits(&deleted, &reference, &[75 << 4 | CIGAR_M, 25 << 4 | CIGAR_D, 75 << 4 | CIGAR_M]));
        for i in (0..150).step_by(15) {
            read[i] = if read[i] == b'A' { b'C' } else { b'A' };
        }
        assert!(!fits(&read, &reference, &[150 << 4 | CIGAR_M]));
    }
}
