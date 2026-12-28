//! Diploid assembly of active loci, built for tandem repeats: the locus is widened to the whole
//! repeat around it (or left as it is in unique sequence).
//!
//! A pair of haplotypes spanning the whole repeat plus unique flanks starts as reference/reference
//! and is grown greedily. Moves come from the read k-mer graph: "ears" (graph routes through k-mers
//! the pair does not explain) and gain/loss of sequence between two occurrences of the same k-mer.
//! Moves are ranked by k-mer counts and accepted by `FragModel`, a likelihood of all local
//! fragments (read placement, insert size and depth) given both haplotypes.

use crate::evidence::local_read;
use crate::hts::{
    parallel, BamReader, BAM_FDUP, BAM_FMREVERSE, BAM_FMUNMAP, BAM_FPAIRED, BAM_FQCFAIL, BAM_FREAD1, BAM_FREVERSE,
    BAM_FSECONDARY, BAM_FSUPPLEMENTARY, BAM_FUNMAP,
};
use crate::insertion::{fetch_wanted, Fetched, Wanted};
use crate::local_asm::{
    base_to_2bit, extract_svs_from_haplotype, kmers_with_pos, AssembledSv, FxHashMap, FxHashSet, HapSv, Kmer, KmerSpec,
    LocalRead, MIN_SV_LEN,
};
use crate::stats::SampleProfile;
use std::cell::OnceCell;
use std::ops::Range;
use std::rc::Rc;
use std::sync::Mutex;

// ---------------------------------------------------------------------------
// Repeat interval from reference self-similarity
// ---------------------------------------------------------------------------

/// Extend `[s, e)` over all sequence in `seq` that recurs nearby, until `gap` bases without any
/// recurring 13-mer are found on each side.
pub fn repeat_interval(seq: &[u8], s: usize, e: usize, gap: usize, max_dist: usize) -> (usize, usize) {
    const K: usize = 13;
    let spec = KmerSpec::new(K);
    let mut last: FxHashMap<Kmer, usize> = FxHashMap::default();
    let mut marked = vec![false; seq.len()];
    for (p, km) in kmers_with_pos(seq, &spec) {
        if let Some(q) = last.insert(km, p) {
            if p - q <= max_dist {
                marked[q..q + K].fill(true);
                marked[p..p + K].fill(true);
            }
        }
    }
    let (mut lo, mut hi) = (s, e.min(seq.len()));
    let mut run = 0;
    for i in (0..s).rev() {
        run += 1;
        if marked[i] {
            lo = i;
            run = 0;
        } else if run >= gap {
            break;
        }
    }
    run = 0;
    for i in hi..seq.len() {
        run += 1;
        if marked[i] {
            hi = i + 1;
            run = 0;
        } else if run >= gap {
            break;
        }
    }
    (lo, hi)
}

// ---------------------------------------------------------------------------
// Fragment likelihood
// ---------------------------------------------------------------------------

const SEED: usize = 16;
const SEED_STRIDE: usize = 10;
/// Log-likelihood cost of a mismatch by base quality: this at a weak base (Illumina bins of Q11-Q15 are wrong 7-20% of
/// the time within repeats) and twice as much at a solid one.
const LN_WEAK_MISMATCH: f64 = -3.0;
const SOLID_QUAL: u8 = 20;
/// Log-likelihood of a read that comes from elsewhere or carries indel errors: three solid mismatches. Much lower values
/// let a handful of outliers pay for a wrong allele.
const LN_STRAY: f64 = 6.0 * LN_WEAK_MISMATCH;
/// Highest mismatch cost of a placement, in units of a weak mismatch: below a stray read's likelihood.
const MAX_COST: u32 = 8;

struct PackedRead {
    words: Vec<u64>,
    /// Known bases, and those of high quality among them.
    mask: Vec<u64>,
    solid: Vec<u64>,
    len: usize,
    seeds: Vec<(u16, u32)>,
    max_cost: u32,
}

fn pack(seq: &[u8]) -> (Vec<u64>, Vec<u64>) {
    let n = seq.len().div_ceil(32);
    let (mut w, mut m) = (vec![0u64; n], vec![0u64; n]);
    for (i, &b) in seq.iter().enumerate() {
        if let Some(c) = base_to_2bit(b) {
            w[i / 32] |= c << (2 * (i % 32));
            m[i / 32] |= 1 << (2 * (i % 32));
        }
    }
    (w, m)
}

/// Rolling 16-mers of `seq` as `(position, code)`, skipping any that contain a non-ACGT base.
fn seeds(seq: &[u8]) -> impl Iterator<Item = (usize, u32)> + '_ {
    let (mut km, mut run) = (0u32, 0usize);
    seq.iter().enumerate().filter_map(move |(i, &b)| {
        match base_to_2bit(b) {
            Some(c) => {
                km = (km << 2) | c as u32;
                run += 1;
            }
            None => run = 0,
        }
        (run >= SEED).then(|| (i + 1 - SEED, km))
    })
}

impl PackedRead {
    fn new(seq: &[u8], qual: &[u8]) -> Self {
        let (words, mask) = pack(seq);
        let mut solid = mask.clone();
        for i in (0..seq.len()).filter(|&i| qual[i] < SOLID_QUAL) {
            solid[i / 32] &= !(1 << (2 * (i % 32)));
        }
        let seeds = seeds(seq)
            .filter(|(p, _)| p % SEED_STRIDE == 0)
            .map(|(p, k)| (p as u16, k))
            .collect();
        let max_cost = (seq.len() as u32 * MAX_COST / 140).clamp(2, MAX_COST);
        Self { words, mask, solid, len: seq.len(), seeds, max_cost }
    }
}

struct PackedHap {
    words: Vec<u64>,
    len: usize,
    head: Vec<i32>,
    /// Seed at each position, and the previous position in the same slot of `head`.
    chain: Vec<(u32, i32)>,
}

impl PackedHap {
    fn new(seq: &[u8]) -> Self {
        let (mut words, _) = pack(seq);
        words.push(0);
        let size = (seq.len() * 2).next_power_of_two();
        let mut h = Self {
            words,
            len: seq.len(),
            head: vec![-1; size],
            chain: vec![(0, -1); seq.len()],
        };
        for (p, km) in seeds(seq) {
            let s = h.slot(km);
            h.chain[p] = (km, h.head[s]);
            h.head[s] = p as i32;
        }
        h
    }

    #[inline]
    fn slot(&self, km: u32) -> usize {
        (km.wrapping_mul(0x9E37_79B1) >> 7) as usize & (self.head.len() - 1)
    }

    fn mismatches(&self, r: &PackedRead, pos: usize) -> u32 {
        let (w0, sh) = (pos / 32, 2 * (pos % 32));
        let mut mm = 0;
        for (i, ((&rw, &rm), &rs)) in r.words.iter().zip(&r.mask).zip(&r.solid).enumerate() {
            let mut hw = self.words[w0 + i] >> sh;
            if sh > 0 && w0 + i + 1 < self.words.len() {
                hw |= self.words[w0 + i + 1] << (64 - sh);
            }
            let x = rw ^ hw;
            let x = x | (x >> 1);
            mm += (x & rm).count_ones() + (x & rs).count_ones();
            if mm > r.max_cost {
                break;
            }
        }
        mm
    }

    /// Append ungapped full-length placements of `r` in order, as `(position + offset, likelihood
    /// relative to a perfect match)`, which `lik` holds by mismatch cost. `diags` is an empty bitmap of positions on the haplotype.
    fn placements(&self, r: &PackedRead, offset: i32, lik: &[f64], diags: &mut [u64], out: &mut Vec<(i32, f64)>) {
        let Some(last) = self.len.checked_sub(r.len) else { return };
        let (mut lo, mut hi) = (usize::MAX, 0);
        for &(rp, km) in &r.seeds {
            let mut p = self.head[self.slot(km)];
            while p >= 0 {
                let (seed, before) = self.chain[p as usize];
                let d = (p - rp as i32) as usize; // wraps beyond `last` if negative
                if seed == km && d <= last {
                    diags[d / 64] |= 1 << (d % 64);
                    (lo, hi) = (lo.min(d / 64), hi.max(d / 64));
                }
                p = before;
            }
        }
        for w in lo..=hi {
            let mut bits = std::mem::take(&mut diags[w]);
            while bits != 0 {
                let d = 64 * w + bits.trailing_zeros() as usize;
                bits &= bits - 1;
                let mm = self.mismatches(r, d);
                if mm <= r.max_cost {
                    out.push((d as i32 + offset, lik[mm as usize]));
                }
            }
        }
    }
}

/// Where a read can lie on a haplotype.
enum Site {
    /// Mapped in the left or right flank, with the same likelihood on every haplotype: distance
    /// of its start to the start or end of the haplotype.
    Left(i32),
    Right(i32),
    /// Anywhere in the edited region.
    Free(PackedRead),
}

/// Reads of one fragment with their lengths; `fwd` precedes `rev` on the haplotype.
#[derive(Default)]
struct Frag {
    fwd: Option<(Site, i32)>,
    rev: Option<(Site, i32)>,
}

/// Poisson process model: fragments start at a constant rate along each haplotype and their reads
/// match the haplotype up to sequencing errors.
pub struct FragModel {
    frags: Vec<Frag>,
    insert_pdf: Vec<f64>,
    /// Likelihood of a placement by its mismatch cost.
    mismatch_lik: Vec<f64>,
    /// Fragment starts per base of one haplotype.
    rate: f64,
    /// Read depth of one haplotype without the outer bases of the reads.
    read_depth: f64,
    /// Likelihood of a read that comes from elsewhere or carries indel errors.
    stray: f64,
    /// Flank lengths left and right of the repeat.
    flanks: (usize, usize),
    /// Lengths left and right that are identical on all haplotypes.
    margins: [usize; 2],
}

/// Likelihood of each fragment on one haplotype, as `[anchored, internal]` placements, and the
/// expected number of fragments of each kind. Internal fragments lie within the repeat: the read
/// mapper may have sent them elsewhere, so only a fraction of them is seen.
pub struct HapScore {
    frag_l: Vec<[f64; 2]>,
    expect: [f64; 2],
}

impl HapScore {
    fn total(&self, frag: usize) -> f64 {
        self.frag_l[frag][0] + self.frag_l[frag][1]
    }

    /// Does the fragment fit this haplotype far better than others with likelihood `rest`?
    fn prefers(&self, frag: usize, rest: f64) -> bool {
        self.total(frag) > 20.0 * rest
    }
}

/// Bases at the ends of a read that do not show that it continues.
const READ_END: i32 = 10;
/// Flank bases a read needs to be mapped to this locus.
const ANCHOR: i32 = 25;
/// Gamma prior (shape, rate) of the fraction of internal fragments seen.
const SEEN_PRIOR: (f64, f64) = (3.0, 3.5);

impl FragModel {
    /// Call `visit(fragment, spans of its reads on the haplotype, likelihood)` for each placement of each fragment.
    /// The second span is empty if only one read is placed.
    fn for_placements(&self, hap: &[u8], mut visit: impl FnMut(usize, [(i32, i32); 2], f64)) {
        let off = self.margins[0] as i32;
        let h = PackedHap::new(&hap[self.margins[0]..hap.len() - self.margins[1]]);
        let (mut diags, mut pf, mut pr) = (vec![0; h.len / 64 + 1], Vec::new(), Vec::new());
        for (i, f) in self.frags.iter().enumerate() {
            pf.clear();
            pr.clear();
            let lone = if f.fwd.is_some() && f.rev.is_some() { self.stray } else { 1.0 };
            for (r, out) in [(&f.fwd, &mut pf), (&f.rev, &mut pr)] {
                if let Some((site, len)) = r {
                    match site {
                        Site::Left(d) => out.push((*d, 1.0)),
                        Site::Right(d) => out.push((hap.len() as i32 - d, 1.0)),
                        Site::Free(r) => h.placements(r, off, &self.mismatch_lik, &mut diags, out),
                    }
                    for &(p, l) in out.iter() {
                        visit(i, [(p, p + len), (p + len, p + len)], l * lone);
                    }
                }
            }
            let [fwd_len, rev_len] = [&f.fwd, &f.rev].map(|r| r.as_ref().map_or(0, |r| r.1));
            // Placements are sorted by position: visit only pairs within the longest insert
            for &(p, lp) in &pf {
                let from = pr.partition_point(|x| x.0 + rev_len <= p);
                for &(q, lq) in &pr[from..] {
                    let end = q + rev_len;
                    let Some(density) = self.insert_pdf.get((end - p) as usize) else { break };
                    visit(i, [(p, p + fwd_len), (q, end)], lp * lq * density);
                }
            }
        }
    }

    pub fn score_hap(&self, hap: &[u8]) -> HapScore {
        let (lo, hi) = (self.flanks.0 as i32 - ANCHOR, (hap.len() - self.flanks.1) as i32 + ANCHOR);
        let mut frag_l = vec![[0.0; 2]; self.frags.len()];
        self.for_placements(hap, |i, [(start, _), (_, end)], l| frag_l[i][(start > lo && end < hi) as usize] += l);
        let inside: f64 = (0..self.insert_pdf.len().min((hi - lo).max(0) as usize))
            .map(|x| self.insert_pdf[x] * ((hi - lo) as usize - x) as f64)
            .sum();
        HapScore { frag_l, expect: [self.rate * (hap.len() as f64 - inside), self.rate * inside] }
    }

    /// Lowest and mean read depth in `range` of a haplotype, relative to one copy. A fragment is shared between its
    /// placements by their likelihood, on the `other` haplotype too, and covers no more than what its reads hold
    /// without their outer `READ_END` bases.
    fn coverage(&self, hap: &[u8], score: &HapScore, other: Option<&HapScore>, range: Range<usize>) -> [f64; 2] {
        let mut steps = vec![0.0; hap.len() + 1];
        self.for_placements(hap, |i, spans, l| {
            let own = score.total(i);
            if own < self.stray {
                return;
            }
            let share = l / (own + other.map_or(0.0, |o| o.total(i)));
            for (s, e) in spans.into_iter().filter(|(s, e)| e - s > 2 * READ_END) {
                steps[(s + READ_END) as usize] += share;
                steps[((e - READ_END) as usize).min(hap.len())] -= share; // soft-clipped reads may reach beyond it
            }
        });
        let (mut depth, mut min, mut sum) = (0.0, f64::MAX, 0.0);
        for (p, step) in steps.iter().enumerate().take(range.end) {
            depth += step;
            if p >= range.start {
                min = min.min(depth);
                sum += depth;
            }
        }
        [min.max(0.0), sum / range.len() as f64].map(|d| d / self.read_depth)
    }

    /// Number of fragments that match neither haplotype.
    fn unexplained(&self, a: &HapScore, b: &HapScore) -> usize {
        (0..self.frags.len()).filter(|&i| a.total(i) + b.total(i) < self.stray).count()
    }

    /// Log-likelihood of all fragments given two haplotypes (up to a constant).
    pub fn pair_loglik(&self, a: &HapScore, b: &HapScore) -> f64 {
        let expect = [a.expect[0] + b.expect[0], a.expect[1] + b.expect[1]];
        let ls: Vec<(f64, f64)> = self
            .frags
            .iter()
            .zip(a.frag_l.iter().zip(&b.frag_l))
            .map(|(f, (x, y))| {
                let bg = if f.fwd.is_some() && f.rev.is_some() { self.stray * self.stray } else { self.stray };
                (x[0] + y[0] + bg, x[1] + y[1])
            })
            .collect();
        // Fit the seen fraction of internal fragments by expectation maximisation
        let (shape, rate) = SEEN_PRIOR;
        let mut seen = (shape - 1.0) / rate;
        let inner: Vec<(f64, f64)> = ls.iter().copied().filter(|l| l.1 > 0.0).collect();
        for _ in 0..6 {
            let n: f64 = inner.iter().map(|l| seen * l.1 / (l.0 + seen * l.1)).sum();
            seen = (shape - 1.0 + n) / (rate + expect[1]);
        }
        ls.iter().map(|l| (l.0 + seen * l.1).ln()).sum::<f64>() - expect[0] - seen * expect[1]
            + (shape - 1.0) * seen.ln()
            - rate * seen
    }
}

// ---------------------------------------------------------------------------
// Diploid assembly
// ---------------------------------------------------------------------------

/// A repeat locus: `ref_win[core.0..core.1]` is the repeat, the rest is flank.
pub struct RepeatLocus<'a> {
    pub win_start: i64,
    pub ref_win: &'a [u8],
    pub core: (usize, usize),
}

impl RepeatLocus<'_> {
    /// Edits are confined to the repeat and one read length around it.
    fn margins(&self, profile: &SampleProfile) -> [usize; 2] {
        [self.core.0, self.ref_win.len() - self.core.1].map(|f| f.saturating_sub(profile.read_len as usize))
    }
}

const NONE: u32 = u32::MAX;

struct Node {
    kmer: Kmer,
    count: u16,
    next: [u32; 4],
    prev: [u32; 4],
}

/// De Bruijn graph of the reads: nodes are k-mers, edges join k-mers adjacent in a read.
struct KmerGraph {
    spec: KmerSpec,
    /// Open-addressing table of the nodes by k-mer, with room for every k-mer of the reads.
    table: Vec<u32>,
    nodes: Vec<Node>,
    /// Nodes seen often enough to start an ear, most frequent first.
    seeds: Vec<u32>,
    /// Expected count of a k-mer present once on one haplotype.
    unit: f64,
}

/// Working memory of a breadth-first search.
#[derive(Default)]
struct Walk {
    from: Vec<u32>,
    touched: Vec<u32>,
}

impl KmerGraph {
    fn new(reads: &[&LocalRead], k: usize, hap_depth: f64, rlen: usize) -> Self {
        let unit = hap_depth * (rlen - k + 1) as f64 / rlen as f64 * 0.997f64.powi(k as i32);
        let spec = KmerSpec::new(k);
        let n: usize = reads.iter().map(|r| (r.seq.len() + 1).saturating_sub(k)).sum();
        let mut g = Self {
            spec: spec.clone(),
            table: vec![NONE; (n + 1).next_power_of_two()],
            nodes: Vec::with_capacity(n / 4),
            seeds: Vec::new(),
            unit,
        };
        for r in reads {
            let mut last = (0usize, NONE);
            for (p, km) in kmers_with_pos(&r.seq, &spec) {
                let from = if last.0 + 1 == p { last.1 } else { NONE };
                let code = KmerSpec::last_code(km);
                // An edge seen before saves the lookup
                let mut id = if from == NONE { NONE } else { g.nodes[from as usize].next[code] };
                if id == NONE {
                    let slot = g.slot(km);
                    id = g.table[slot];
                    if id == NONE {
                        id = g.nodes.len() as u32;
                        g.table[slot] = id;
                        g.nodes.push(Node { kmer: km, count: 0, next: [NONE; 4], prev: [NONE; 4] });
                    }
                    if from != NONE {
                        g.nodes[from as usize].next[code] = id;
                        let first = g.spec.first_code(g.nodes[from as usize].kmer);
                        g.nodes[id as usize].prev[first] = from;
                    }
                }
                let count = &mut g.nodes[id as usize].count;
                *count = count.saturating_add(1);
                last = (p, id);
            }
        }
        g.seeds = (0..g.nodes.len() as u32).filter(|&i| g.nodes[i as usize].count >= MIN_SEED_COUNT).collect();
        g.seeds.sort_by_key(|&i| std::cmp::Reverse(g.nodes[i as usize].count)); // stable: read order breaks ties
        g
    }

    /// Slot of the table that holds the node of `km`, or is free for it.
    fn slot(&self, km: Kmer) -> usize {
        let mut s = km.mix() as usize & (self.table.len() - 1);
        while self.table[s] != NONE && self.nodes[self.table[s] as usize].kmer != km {
            s = (s + 1) & (self.table.len() - 1);
        }
        s
    }

    /// Node of each k-mer of `seq` (`NONE` if absent from the reads).
    fn path(&self, seq: &[u8]) -> Vec<u32> {
        let k = self.spec.k;
        let mut out: Vec<u32> = Vec::with_capacity(seq.len());
        let mut km = Kmer::default();
        for (i, &b) in seq.iter().enumerate() {
            let code = base_to_2bit(b).unwrap_or(0);
            km = self.spec.push_right(km, code);
            if i + 1 >= k {
                let linked = out.last().map_or(NONE, |&p| if p == NONE { NONE } else { self.nodes[p as usize].next[code as usize] });
                out.push(if linked != NONE { linked } else { self.table[self.slot(km)] });
            }
        }
        out
    }

    /// Poisson log-likelihood gain of changing the copy number of a k-mer from `n` to `m`, as a factor
    /// of its count and a constant to subtract.
    fn gain(&self, n: u16, m: u16) -> (f64, f64) {
        let (a, b) = (self.unit * n as f64 + 0.3, self.unit * m as f64 + 0.3);
        ((b / a).ln(), b - a)
    }

    #[inline]
    fn base(&self, id: u32, right: bool) -> u8 {
        let km = self.nodes[id as usize].kmer;
        b"ACGT"[if right { KmerSpec::last_code(km) } else { self.spec.first_code(km) }]
    }

    /// Breadth-first search from `from` to the first node in `stop`, returning it and the bases walked.
    fn walk(&self, w: &mut Walk, from: u32, right: bool, stop: impl Fn(u32) -> bool) -> Option<(u32, Vec<u8>)> {
        for t in w.touched.drain(..) {
            w.from[t as usize] = NONE;
        }
        w.from.resize(w.from.len().max(self.nodes.len()), NONE);
        w.touched.push(from);
        w.from[from as usize] = from;
        let mut i = 0;
        while i < w.touched.len() && i < MAX_WALK_NODES {
            let u = w.touched[i];
            i += 1;
            if stop(u) {
                let mut bases = Vec::new();
                let mut cur = u;
                while cur != from {
                    bases.push(self.base(cur, right));
                    cur = w.from[cur as usize];
                }
                if right {
                    bases.reverse();
                }
                return Some((u, bases));
            }
            let node = &self.nodes[u as usize];
            for &v in if right { &node.next } else { &node.prev } {
                if v != NONE && w.from[v as usize] == NONE {
                    w.from[v as usize] = u;
                    w.touched.push(v);
                }
            }
        }
        None
    }
}

/// Copies' worth of k-mers a threaded haplotype may use beyond those seen before it is given up.
const MAX_DEFICIT: f64 = 200.0;

/// Xorshift generator with a fixed seed, so that results are reproducible.
struct Rng(u64);
impl Rng {
    fn unit(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// Replace `hap[start..end]` by `seq`; `start > end` duplicates `hap[end..start]`.
struct Edit {
    gain: f64,
    start: usize,
    end: usize,
    seq: Vec<u8>,
}

impl Edit {
    fn apply(&self, hap: &[u8]) -> Vec<u8> {
        [&hap[..self.start], &self.seq, &hap[self.end..]].concat()
    }
}

const MAX_EARS: usize = 8;
/// Occurrences considered for each end of an ear, and placements tried out of their pairs.
const MAX_EAR_ENDS: usize = 64;
const MAX_EAR_SITES: usize = 4;
const MAX_UNIT_EDITS: usize = 12;
const MAX_WALK_NODES: usize = 2000;
const MIN_SEED_COUNT: u16 = 3;

/// Propose edits of `hap` (the other haplotype being `other`), ranked by k-mer count fit. `hn` and `on`
/// are the paths of both in the graph.
fn propose(g: &KmerGraph, w: &mut Walk, [hap, other]: [&[u8]; 2], [hn, on]: [&[u32]; 2]) -> Vec<Edit> {
    let k = g.spec.k;
    let n_nodes = g.nodes.len();
    let mut copies = vec![0u16; n_nodes];
    for &id in hn.iter().chain(on).filter(|&&id| id != NONE) {
        copies[id as usize] += 1;
    }
    // Occurrences of each node in `hap` as linked lists, and prefix sums of the fit gained by
    // adding / removing one copy of each k-mer
    let mut first = vec![NONE; n_nodes];
    let mut following = vec![NONE; hn.len()];
    for (i, &id) in hn.iter().enumerate().rev() {
        if id != NONE {
            following[i] = first[id as usize];
            first[id as usize] = i as u32;
        }
    }
    let occurrences = |id: u32| std::iter::successors(Some(first[id as usize]).filter(|&i| i != NONE), |&i| Some(following[i as usize]).filter(|&i| i != NONE));
    let (mut add, mut rem) = (vec![0.0; hn.len() + 1], vec![0.0; hn.len() + 1]);
    let max_copies = copies.iter().copied().max().unwrap_or(0).max(1);
    let gains: Vec<_> = (0..=max_copies).map(|n| (g.gain(n, n + 1), g.gain(n, n.saturating_sub(1)))).collect();
    let fit = |count: u16, by: (f64, f64)| count as f64 * by.0 - by.1;
    for (i, &id) in hn.iter().enumerate() {
        let (c, n) = if id == NONE { (0, 1) } else { (g.nodes[id as usize].count, copies[id as usize]) };
        add[i + 1] = add[i] + fit(c, gains[n as usize].0);
        rem[i + 1] = rem[i] + fit(c, gains[n as usize].1);
    }

    // Gain or loss of the sequence between two occurrences of a k-mer; best site per length
    let max_loss = hn.len().min(MAX_CORE);
    let mut best = vec![(f64::MIN, 0u32, 0u32, 0u32); max_loss + MAX_CORE + 1];
    for i in 0..hn.len() {
        for j in std::iter::successors(Some(following[i]).filter(|&j| j != NONE), |&j| Some(following[j as usize]).filter(|&j| j != NONE)).take(12) {
            let j = j as usize;
            let d = j - i;
            if d > MAX_CORE {
                break;
            }
            let mut consider = |slot: usize, gain: f64, copies: u32| {
                let e = &mut best[slot];
                if gain > e.0 {
                    *e = (gain, i as u32, j as u32, copies);
                }
            };
            consider(max_loss - d, rem[j] - rem[i], 0);
            for m in [1usize, 3, 8] {
                if m * d <= MAX_CORE {
                    consider(max_loss + d * m, (add[j] - add[i]) * m as f64, m as u32);
                }
            }
        }
    }
    let mut units: Vec<_> = best.into_iter().filter(|u| u.0 > f64::MIN).collect();
    units.sort_unstable_by(|a, b| b.0.total_cmp(&a.0).then_with(|| (a.1, a.2, a.3).cmp(&(b.1, b.2, b.3))));
    let mut edits: Vec<Edit> = units
        .into_iter()
        .take(MAX_UNIT_EDITS)
        .map(|(gain, i, j, m)| (gain, i as usize, j as usize, m as usize))
        .map(|(gain, i, j, m)| Edit { gain, start: i, end: if m == 0 { j } else { i }, seq: hap[i..j].repeat(m) })
        .collect();

    // Switch to the other haplotype at a shared k-mer, once per collinear stretch
    let mut last_shift = None;
    let mut cross: Vec<Edit> = Vec::new();
    for (j, &id) in on.iter().enumerate() {
        if id == NONE || first[id as usize] == NONE || following[first[id as usize] as usize] != NONE {
            continue;
        }
        let i = first[id as usize] as usize;
        if last_shift != Some(i as i64 - j as i64) {
            last_shift = Some(i as i64 - j as i64);
            cross.push(Edit { gain: 0.0, start: i, end: hap.len(), seq: other[j..].to_vec() });
            cross.push(Edit { gain: 0.0, start: 0, end: i, seq: other[..j].to_vec() });
        }
    }
    cross.truncate(12);
    edits.append(&mut cross);

    // Ears: chains of k-mers absent from `hap` that the reads want (another copy of)
    let gain_of = |id: u32| fit(g.nodes[id as usize].count, gains[copies[id as usize] as usize].0);
    let mut wanted: Vec<bool> = vec![false; n_nodes];
    for &id in &g.seeds {
        wanted[id as usize] = first[id as usize] == NONE && gain_of(id) > 0.0;
    }
    let mut chains: Vec<(f64, u32, u32, Vec<u8>)> = Vec::new();
    for &seed in &g.seeds {
        if !std::mem::replace(&mut wanted[seed as usize], false) {
            continue;
        }
        let mut gain = gain_of(seed);
        let mut ends = [seed, seed];
        let mut bases = [Vec::new(), Vec::new()];
        for (right, end, bases) in ends.iter_mut().zip(&mut bases).enumerate().map(|(d, (e, b))| (d == 1, e, b)) {
            loop {
                let node = &g.nodes[*end as usize];
                let adj = if right { &node.next } else { &node.prev };
                let Some(&v) = adj.iter().filter(|&&v| v != NONE && wanted[v as usize]).max_by_key(|&&v| g.nodes[v as usize].count) else { break };
                wanted[v as usize] = false;
                gain += gain_of(v);
                bases.push(g.base(v, right));
                *end = v;
            }
        }
        let [mut seq, tail] = bases;
        seq.reverse();
        seq.extend(g.spec.decode(g.nodes[seed as usize].kmer));
        seq.extend(tail);
        chains.push((gain, ends[0], ends[1], seq));
    }
    chains.sort_by(|a, b| b.0.total_cmp(&a.0)); // stable: seed order breaks ties
    for (gain, left, right, mid) in chains.into_iter().take(MAX_EARS) {
        let in_hap = |id: u32| first[id as usize] != NONE;
        let Some((ln, mut seq)) = g.walk(w, left, false, in_hap) else { continue };
        let Some((rn, tail)) = g.walk(w, right, true, in_hap) else { continue };
        seq.extend(mid);
        seq.extend(tail);
        // `seq` runs from the start of k-mer `ln` to the end of k-mer `rn`
        let mut sites: Vec<Edit> = Vec::new();
        for i in occurrences(ln).take(MAX_EAR_ENDS).map(|i| i as usize) {
            for j in occurrences(rn).take(MAX_EAR_ENDS).map(|j| j as usize) {
                let shift = if j > i { rem[j] - rem[i + 1] } else { add[i + 1] - add[j] };
                if (i + seq.len()).abs_diff(j + k) <= MAX_CORE {
                    sites.push(Edit { gain: gain + shift, start: i, end: j + k, seq: Vec::new() });
                }
            }
        }
        sites.sort_by(|a, b| b.gain.total_cmp(&a.gain));
        sites.truncate(MAX_EAR_SITES);
        edits.extend(sites.into_iter().map(|e| Edit { seq: seq.clone(), ..e }));

    }
    edits
}

/// Stands for the sequence itself when haplotypes are compared: 64 bits make a collision within a locus negligible.
fn hash_seq(s: &[u8]) -> u64 {
    s.chunks(8).fold(s.len() as u64, |h, c| {
        let word = c.iter().fold(0, |w, &b| w << 8 | b as u64);
        let h = (h ^ word).wrapping_mul(0x9e37_79b9_7f4a_7c15);
        h ^ h >> 32
    })
}

/// A scored haplotype.
pub struct Hap {
    seq: Vec<u8>,
    key: u64,
    score: HapScore,
    /// Log-likelihood of the homozygous pair.
    hom: f64,
}

impl Hap {
    fn new(seq: Vec<u8>, key: u64, model: &FragModel) -> Rc<Self> {
        let score = model.score_hap(&seq);
        let hom = model.pair_loglik(&score, &score);
        Rc::new(Self { seq, key, score, hom })
    }
}

pub struct Assembly {
    pub haps: [Rc<Hap>; 2],
    pub loglik: f64,
    /// Length changes and log-likelihood of every pair explored, starting with the reference.
    pub explored: Vec<([i64; 2], f64)>,
}

/// Collect the fragments that can discriminate between haplotypes of `loc`.
pub fn build_model(loc: &RepeatLocus, reads: &[&LocalRead], hap_depth: f64, profile: &SampleProfile) -> FragModel {
    let win_end = loc.win_start + loc.ref_win.len() as i64;
    let (cs, ce) = (loc.win_start + loc.core.0 as i64, loc.win_start + loc.core.1 as i64);
    // Side of the repeat a read lies on: -1 left flank, 1 right flank, 0 informative
    let side = |r: &LocalRead| {
        if r.is_unmapped() || r.ref_end - r.pos + 10 < r.seq.len() as i64 {
            0
        } else if r.ref_end <= cs {
            -1
        } else if r.pos >= ce {
            1
        } else {
            0
        }
    };
    let mut order: Vec<u64> = Vec::new();
    let mut by_frag: FxHashMap<u64, Vec<&LocalRead>> = FxHashMap::default();
    for &r in reads {
        if r.pos < loc.win_start || r.ref_end > win_end {
            continue;
        }
        let e = by_frag.entry(r.qhash).or_default();
        if e.is_empty() {
            order.push(r.qhash);
        }
        e.push(r);
    }
    let mut frags = Vec::new();
    for qh in order {
        let rs = &by_frag[&qh];
        let s0 = side(rs[0]);
        if s0 != 0 && rs.iter().all(|r| side(r) == s0) {
            continue; // same likelihood on every haplotype
        }
        let mut f = Frag::default();
        for r in rs {
            let is_rev = if r.is_unmapped() { r.flag & BAM_FMREVERSE == 0 } else { r.flag & BAM_FREVERSE != 0 };
            let slot = if is_rev { &mut f.rev } else { &mut f.fwd };
            if slot.is_none() {
                let site = match side(r) {
                    -1 => Site::Left((r.pos - loc.win_start) as i32),
                    1 => Site::Right((win_end - r.pos) as i32),
                    _ => Site::Free(PackedRead::new(&r.seq, &r.qual)),
                };
                *slot = Some((site, r.seq.len() as i32));
            }
        }
        frags.push(f);
    }
    FragModel {
        frags,
        insert_pdf: profile.insert_pdf.clone(),
        mismatch_lik: (0..=MAX_COST).map(|c| (LN_WEAK_MISMATCH * c as f64).exp()).collect(),
        rate: hap_depth / (2.0 * profile.read_len as f64),
        read_depth: hap_depth * (1.0 - (2 * READ_END) as f64 / profile.read_len as f64),
        stray: LN_STRAY.exp(),
        flanks: (loc.core.0, loc.ref_win.len() - loc.core.1),
        margins: loc.margins(profile),
    }
}

/// Haploid depth in the flanks of `loc`, shrunk towards the sample mean.
pub fn flank_hap_depth(loc: &RepeatLocus, reads: &[&LocalRead], profile: &SampleProfile) -> f64 {
    let w = loc.win_start;
    let spans = [(w, w + loc.core.0 as i64), (w + loc.core.1 as i64, w + loc.ref_win.len() as i64)];
    let mut bases = profile.mean_depth * 600.0;
    let mut len = 600.0;
    for (s, e) in spans {
        len += (e - s) as f64;
        bases += reads.iter().filter(|r| !r.is_unmapped()).map(|r| (r.ref_end.min(e) - r.pos.max(s)).max(0)).sum::<i64>() as f64;
    }
    bases / len / 2.0
}

/// Minimum log-likelihood gain for accepting a move.
const MIN_GAIN: f64 = 4.0;
const MAX_EVALS: usize = 1500;
/// Whole haplotypes proposed by `Search::threads`.
const THREADS: usize = 9;
/// Log-likelihood that each haplotype other than the reference, and a difference between both, have to gain.
const CHANGE_COST: f64 = 8.0;
const HET_COST: f64 = 16.0;
/// Stop after this many haplotypes scored without improvement.
const MAX_STALL: usize = 200;
/// Pairs this much less likely than the best are not explored.
const MAX_DROP: f64 = 30.0;

/// A haplotype pair in the search with its untried edits.
struct State {
    haps: [Rc<Hap>; 2],
    loglik: f64,
    edits: Vec<(usize, Edit)>,
    first_k: usize,
    done_k: usize,
}

impl State {
    fn new(haps: [Rc<Hap>; 2], loglik: f64, first_k: usize) -> Self {
        Self { haps, loglik, edits: Vec::new(), first_k, done_k: 0 }
    }

    fn open(&self, n_k: usize) -> bool {
        !self.edits.is_empty() || self.done_k < n_k
    }
}

/// Search for the most likely haplotype pair of a locus.
struct Search<'a> {
    loc: &'a RepeatLocus<'a>,
    model: &'a FragModel,
    near: Vec<&'a LocalRead>,
    hap_depth: f64,
    rlen: usize,
    margins: [usize; 2],
    ks: Vec<usize>,
    graphs: Vec<OnceCell<KmerGraph>>,
    /// The same haplotype is often proposed again with another partner.
    scored: FxHashMap<u64, Rc<Hap>>,
    walk: Walk,
}

impl<'a> Search<'a> {
    fn new(loc: &'a RepeatLocus<'a>, reads: &[&'a LocalRead], model: &'a FragModel, hap_depth: f64, profile: &SampleProfile) -> Self {
        let rlen = profile.read_len as usize;
        let mut ks: Vec<usize> = [60, 45, 30, 20].iter().map(|p| (rlen * p / 100).min(95) | 1).collect();
        ks.dedup();
        let margins = loc.margins(profile);
        let (s, e) = (loc.win_start + margins[0] as i64, loc.win_start + (loc.ref_win.len() - margins[1]) as i64);
        let near = reads.iter().copied().filter(|r| r.is_unmapped() || r.ref_end > s && r.pos < e).collect();
        let graphs = ks.iter().map(|_| OnceCell::new()).collect();
        Self { loc, model, near, hap_depth, rlen, margins, ks, graphs, scored: FxHashMap::default(), walk: Walk::default() }
    }

    fn hap(&mut self, seq: Vec<u8>) -> Rc<Hap> {
        let key = hash_seq(&seq);
        self.scored.entry(key).or_insert_with(|| Hap::new(seq, key, self.model)).clone()
    }

    fn graph(&self, i: usize) -> &KmerGraph {
        self.graphs[i].get_or_init(|| KmerGraph::new(&self.near, self.ks[i], self.hap_depth, self.rlen))
    }

    fn pair(&self, a: &Rc<Hap>, b: &Rc<Hap>) -> State {
        State::new([a.clone(), b.clone()], if a.key == b.key { a.hom } else { self.model.pair_loglik(&a.score, &b.score) }, 0)
    }

    /// Assemble a whole haplotype from the left to the right flank through the graphs of all k-mer sizes, given that the
    /// `other` haplotype accounts for its share of the k-mers (`None`: both are the same). At each base the longest context
    /// with k-mers left over decides, taking the continuation with most of them or, with `rng`, drawing one by their number.
    /// `alive` marks the nodes that lead to the right flank.
    fn thread(&self, alive: &[Vec<bool>], other: Option<&[u8]>, mut rng: Option<&mut Rng>) -> Option<Vec<u8>> {
        let (refw, [left, right]) = (self.loc.ref_win, self.margins);
        let graphs: Vec<&KmerGraph> = (0..self.ks.len()).map(|i| self.graph(i)).collect();
        let start = left.checked_sub(self.ks[0])?;
        let ref_end = refw.len() - right;
        let mut load: Vec<Vec<u16>> = graphs.iter().map(|g| vec![0; g.nodes.len()]).collect();
        if let Some(o) = other {
            for (g, l) in graphs.iter().zip(&mut load) {
                g.path(&o[left..o.len() - right]).into_iter().filter(|&id| id != NONE).for_each(|id| l[id as usize] += 1);
            }
        }
        let share = if other.is_some() { 1.0 } else { 2.0 };
        // Ends: k-mers of the right flank that occur once in the reference window
        let ei = self.ks.len() / 2;
        let k = self.ks[ei];
        let path = graphs[ei].path(refw);
        let mut seen: FxHashMap<u32, usize> = FxHashMap::default();
        path.iter().for_each(|&id| *seen.entry(id).or_default() += 1);
        let ends: FxHashMap<u32, usize> =
            (self.loc.core.1..=ref_end - k).filter(|&p| path[p] != NONE && seen[&path[p]] == 1).map(|p| (path[p], p + k)).collect();

        let mut seq = refw[start..left].to_vec();
        let mut ids: Vec<u32> = graphs.iter().map(|g| *g.path(&seq).last().unwrap()).collect();
        let mut end: Option<(usize, usize)> = None; // on `seq` and on the reference
        let mut deficit = 0.0;
        while seq.len() < MAX_CORE + ref_end - start && end.is_none_or(|e| e.1 < ref_end) {
            let mut pick: Option<(f64, usize)> = None;
            for (gi, g) in graphs.iter().enumerate().filter(|&(gi, _)| ids[gi] != NONE) {
                let next = g.nodes[ids[gi] as usize].next;
                let options = || (0..4).filter(|&c| next[c] != NONE && alive[gi][next[c] as usize]);
                let spare = |c: usize| g.nodes[next[c] as usize].count as f64 / (g.unit * share) - load[gi][next[c] as usize] as f64;
                let Some(mut c) = options().max_by(|&a, &b| spare(a).total_cmp(&spare(b))) else { continue };
                if let Some(r) = rng.as_deref_mut().filter(|_| spare(c) > 0.0) {
                    let weight = |c: usize| spare(c).max(0.02).powi(2);
                    let mut x = r.unit() * options().map(weight).sum::<f64>();
                    c = options().find(|&c| { x -= weight(c); x <= 0.0 }).unwrap_or(c);
                }
                if pick.is_none_or(|p| spare(c) > p.0) {
                    pick = Some((spare(c), c));
                }
                if spare(c) > -0.5 {
                    break;
                }
            }
            let Some((score, c)) = pick else { break };
            deficit = (deficit - score.min(0.5)).max(0.0);
            if deficit > MAX_DEFICIT {
                break;
            }
            seq.push(b"ACGT"[c]);
            for ((g, id), load) in graphs.iter().zip(&mut ids).zip(&mut load) {
                let linked = if *id == NONE { NONE } else { g.nodes[*id as usize].next[c] };
                *id = if linked != NONE { linked } else { g.path(&seq[seq.len() - g.spec.k..])[0] };
                if *id != NONE {
                    load[*id as usize] += 1;
                }
            }
            if let Some(&p) = ends.get(&ids[ei]) {
                end = Some((seq.len(), p));
            }
        }
        let (n, p) = end?;
        Some([&refw[..start], &seq[..n], &refw[p..]].concat())
    }

    /// Whole haplotypes threaded through the graphs, each given one of the pair, as states with the best partner.
    fn threads(&mut self, pair: &[Rc<Hap>; 2]) -> Vec<State> {
        let refw = self.loc.ref_win;
        let end = refw.len() - self.margins[1];
        // Nodes that lead to the right flank
        let alive: Vec<Vec<bool>> = (0..self.ks.len()).map(|i| {
            let g = self.graph(i);
            let mut stack: Vec<u32> = g.path(&refw[self.loc.core.1..end]).into_iter().filter(|&id| id != NONE).collect();
            let mut alive = vec![false; g.nodes.len()];
            while let Some(id) = stack.pop() {
                if !std::mem::replace(&mut alive[id as usize], true) {
                    stack.extend(g.nodes[id as usize].prev.iter().filter(|&&p| p != NONE && !alive[p as usize]));
                }
            }
            alive
        }).collect();
        let mut rng = Rng(0x9e37_79b9_7f4a_7c15);
        let mut out: Vec<State> = Vec::new();
        let mut best = self.pair(&pair[0], &pair[1]).loglik;
        let mut pool: [Option<Rc<Hap>>; 3] = [None, Some(pair[0].clone()), Some(pair[1].clone())];
        for r in 0..THREADS {
            let other = pool[r % 3].clone();
            let seq = self.thread(&alive, other.as_ref().map(|h| &h.seq[..]), (r >= 3).then_some(&mut rng));
            let Some(seq) = seq.filter(|s| s.len() >= 2 * self.rlen) else { continue };
            let hap = self.hap(seq);
            let mut s = self.pair(&hap, &hap);
            for o in [&other, &pool[1], &pool[2]].into_iter().flatten() {
                let t = self.pair(&hap, o);
                if t.loglik > s.loglik { s = t; }
            }
            if s.loglik > best {
                best = s.loglik;
                pool[1..].iter_mut().zip(&s.haps).for_each(|(p, h)| *p = Some(h.clone()));
            }
            out.push(s);
        }
        out
    }

    /// Best-first search from `states`: always work on the most likely pair that still has untried edits. Returns the best.
    fn climb(&mut self, states: &mut Vec<State>, max_stall: usize) -> usize {
        let n_k = self.ks.len();
        let (mut evals, mut best_at) = (0usize, 0usize);
        let mut best = (0..states.len()).max_by(|&a, &b| states[a].loglik.total_cmp(&states[b].loglik)).unwrap();
        let mut tried: FxHashSet<u64> = FxHashSet::default();
        let patience = |s: &State, m: &FragModel| if m.unexplained(&s.haps[0].score, &s.haps[1].score) < 3 { max_stall / 5 } else { max_stall };
        let mut stall = patience(&states[best], self.model);
        while evals < MAX_EVALS && evals - best_at < stall {
            let Some(si) = (0..states.len())
                .filter(|&i| states[i].open(n_k) && states[i].loglik > states[best].loglik - MAX_DROP)
                .max_by(|&a, &b| states[a].loglik.total_cmp(&states[b].loglik))
            else {
                break;
            };
            if states[si].edits.is_empty() {
                let st = &mut states[si];
                let ki = (st.first_k + st.done_k) % n_k;
                self.graph(ki);
                let g = self.graphs[ki].get().unwrap();
                st.done_k += 1;
                let m = self.margins;
                let seqs = st.haps.each_ref().map(|h| &h.seq[m[0]..h.seq.len() - m[1]]);
                let paths = seqs.map(|s| g.path(s));
                for side in 0..if st.haps[0].key == st.haps[1].key { 1 } else { 2 } {
                    let sides = [side, 1 - side];
                    let mut e = propose(g, &mut self.walk, sides.map(|h| seqs[h]), sides.map(|h| &paths[h][..]));
                    e.iter_mut().for_each(|e| (e.start, e.end) = (e.start + m[0], e.end + m[0]));
                    st.edits.extend(e.into_iter().map(|e| (side, e)));
                }
                st.edits.sort_by(|a, b| a.1.gain.total_cmp(&b.1.gain)); // best last
            }
            for _ in 0..6 {
                let Some((side, e)) = states[si].edits.pop() else { break };
                let st = &states[si];
                let other = st.haps[1 - side].clone();
                let seq = e.apply(&st.haps[side].seq);
                if seq.len() < 2 * self.rlen || !tried.insert(hash_seq(&seq).wrapping_add(other.key)) {
                    continue;
                }
                let first_k = (st.first_k + st.done_k - 1) % n_k;
                let hap = self.hap(seq);
                evals += 1;
                let het = self.model.pair_loglik(&hap.score, &other.score);
                let v = het.max(hap.hom);
                if v < states[best].loglik - MAX_DROP {
                    continue;
                }
                let partner = if hap.hom >= het { hap.clone() } else { other };
                states.push(State::new([hap, partner], v, first_k));
                if v > states[best].loglik + MIN_GAIN {
                    best = states.len() - 1;
                    best_at = evals;
                    stall = patience(&states[best], self.model);
                }
            }
        }
        best
    }
}

/// Search for the most likely haplotype pair of a locus, from the reference and from haplotypes threaded through the reads.
pub fn assemble(loc: &RepeatLocus, reads: &[&LocalRead], model: &FragModel, hap_depth: f64, profile: &SampleProfile) -> Assembly {
    let mut search = Search::new(loc, reads, model, hap_depth, profile);
    let ref_hap = search.hap(loc.ref_win.to_vec());
    let mut states = vec![search.pair(&ref_hap, &ref_hap)];
    let first = search.climb(&mut states, MAX_STALL);
    let first = states[first].haps.clone();
    if first.iter().any(|h| 2 * h.seq.len().abs_diff(loc.ref_win.len()) >= MIN_SV_LEN) {
        // A second search from whole haplotypes, then a third from the best combination of both results
        let mut threaded = search.threads(&first);
        if !threaded.is_empty() {
            let second = search.climb(&mut threaded, MAX_STALL / 2);
            let second = &threaded[second].haps;
            let all = [&first[0], &first[1], &second[0], &second[1]];
            states.extend((0..4).flat_map(|i| (i..4).map(move |j| (i, j))).map(|(i, j)| search.pair(all[i], all[j])));
            states.append(&mut threaded);
            search.climb(&mut states, MAX_STALL / 2);
        }
    }
    // The best of many haplotypes fits better than the truth by chance
    let value = |s: &State| {
        let [a, b] = s.haps.each_ref().map(|h| h.key);
        let changed = (a != ref_hap.key) as u8 + (b != ref_hap.key && b != a) as u8;
        s.loglik - CHANGE_COST * changed as f64 - HET_COST * (a != b) as u8 as f64
    };
    let best = (0..states.len()).max_by(|&a, &b| value(&states[a]).total_cmp(&value(&states[b]))).unwrap();
    let net = |h: &Rc<Hap>| h.seq.len() as i64 - loc.ref_win.len() as i64;
    let explored = states.iter().map(|s| (s.haps.each_ref().map(net), s.loglik)).collect();
    let State { haps, loglik, .. } = states.swap_remove(best);
    Assembly { haps, loglik, explored }
}

// ---------------------------------------------------------------------------
// Variant calls
// ---------------------------------------------------------------------------

/// Diploid genotype of an SV with the evidence for its size.
#[derive(Debug, Clone, Default)]
pub struct RepeatCall {
    pub gt: &'static str,
    /// Fragments that need this allele.
    pub support: usize,
    /// Haploid flank depth at the locus.
    pub hap_depth: f64,
    /// Local fragments explained by neither assembled haplotype.
    pub unexplained: usize,
    /// Repeat core interval (0-based, half-open) assembled as one locus.
    pub core: (i64, i64),
    /// Log-likelihood ratio over the best alternative with another allele length.
    pub margin: f64,
    /// Log-likelihood lost if one copy of the allele reverts to the reference.
    pub gain: f64,
    /// Fragments that fit the reference with this allele alone far better than the reference, and the reverse. The
    /// first show a change of this kind, even if they fit the other haplotype best.
    pub alone: [usize; 2],
    /// Lowest and mean read depth along the allele, relative to one copy. The lowest far below the mean is a gap,
    /// as in an insertion that was joined from its ends without the sequence between them. A low mean by itself says
    /// little: the reads fit the other haplotype as well.
    pub coverage: [f64; 2],
    /// Probability that the allele is right.
    pub prob: f64,
}

/// Calls below this probability are filtered.
pub const MIN_CALL_PROB: f64 = 0.45;

fn signed_ln1p(x: f64) -> f64 {
    x.abs().ln_1p().copysign(x)
}

impl RepeatCall {
    /// Logistic model of the probability that a repeat allele is right. Fitted on HG002 chr19 and chr20.
    fn probability(&self, svlen: i64, read_len: i64) -> f64 {
        let hd = self.hap_depth.max(1.0);
        // Counts and log-likelihood ratios are sums over fragments, so they grow with depth
        let ln_depth15 = |x: f64| signed_ln1p(x * 15.0 / hd);
        let [lowest, mean] = self.coverage;
        let z = -5.09
            + 0.51 * ln_depth15(self.gain.max(0.0))
            + 0.19 * ln_depth15(self.margin)
            + 0.42 * ln_depth15(self.alone[0] as f64)
            - 0.86 * self.alone[1] as f64 / hd
            + 4.35 * lowest.min(2.0).sqrt()
            - 0.89 * (mean + 0.05).ln()
            - 0.33 * (self.unexplained as f64 / hd).ln_1p()
            - 0.31 * (svlen.abs().max(1) as f64 / read_len.max(1) as f64).ln()
            + 1.85 * (self.gt == "1/1") as u8 as f64;
        1.0 / (1.0 + (-z).exp())
    }
}

/// Longest repeat assembled as one locus.
pub const MAX_CORE: usize = 4000;
/// Longest distance between similar copies that are seen as one repeat.
pub const MAX_PERIOD: usize = 2500;

// ---------------------------------------------------------------------------
// Loci whose mates lie elsewhere
// ---------------------------------------------------------------------------

/// Repeat locus to assemble once the mates that were mapped elsewhere have been fetched.
pub struct DeferredRepeat {
    pub tid: i32,
    pub win_start: i64,
    pub win_end: i64,
    pub core: (usize, usize),
    pub reported_to: i64,
    pub wanted: Vec<Wanted>,
}

/// Mates mapped outside the window `loc` of well-aligned `reads` that point into its repeat.
/// Empty unless there are some in both directions: a breakend has them on one side only.
pub fn wanted_mates(tid: i32, loc: &RepeatLocus, reads: &[&LocalRead], profile: &SampleProfile) -> Vec<Wanted> {
    const SLOP: i64 = 15;
    let (cs, ce) = (loc.win_start + loc.core.0 as i64, loc.win_start + loc.core.1 as i64);
    let window = loc.win_start..loc.win_start + loc.ref_win.len() as i64;
    let reach = (profile.isize_median + 3.0 * profile.isize_sd) as i64;
    let mut sides = [false; 2];
    let mut wanted = Vec::new();
    for r in reads {
        let away = r.mtid != tid || !window.contains(&r.mpos);
        let clipped = r.ref_end - r.pos + 10 < r.seq.len() as i64;
        if r.is_unmapped() || r.flag & BAM_FPAIRED == 0 || r.flag & BAM_FMUNMAP != 0 || r.mapq < 20 || !away || clipped {
            continue;
        }
        let is_rev = r.flag & BAM_FREVERSE != 0;
        let faces = if is_rev {
            r.pos >= cs - SLOP && r.pos <= ce + reach
        } else {
            r.ref_end <= ce + SLOP && r.ref_end >= cs - reach
        };
        if faces {
            sides[is_rev as usize] = true;
            wanted.push(Wanted {
                tid: r.mtid,
                pos: r.mpos,
                qhash: r.qhash,
                is_read1: r.flag & BAM_FREAD1 == 0,
                flip: is_rev == (r.flag & BAM_FMREVERSE != 0),
                locus: 0,
                slot: wanted.len(),
            });
        }
    }
    if sides != [true; 2] {
        wanted.clear();
    }
    wanted
}

/// Reads of the window of `dr`.
fn local_reads(dr: &DeferredRepeat, reader: &mut BamReader) -> Result<Vec<LocalRead>, String> {
    let mut reads = Vec::new();
    reader.seek_coords(dr.tid, dr.win_start, dr.win_end)?;
    while reader.next_record()? {
        if reader.flag() & (BAM_FSECONDARY | BAM_FQCFAIL | BAM_FDUP | BAM_FSUPPLEMENTARY) == 0 {
            reads.extend(local_read(reader, Vec::new()).filter(|r| r.ref_end >= dr.win_start && r.pos <= dr.win_end));
        }
    }
    Ok(reads)
}

/// Add fetched mates to `reads` as if they were unmapped next to their anchors.
fn add_mates(wanted: &[Wanted], fetched: &[Fetched], reads: &mut Vec<LocalRead>) {
    let anchors: FxHashMap<u64, (i64, u16)> = reads.iter().map(|r| (r.qhash, (r.pos, r.flag))).collect();
    for (_, slot, seq, qual) in fetched {
        let qhash = wanted[*slot].qhash;
        let Some(&(pos, flag)) = anchors.get(&qhash) else { continue };
        let mate_rev = if flag & BAM_FREVERSE != 0 { BAM_FMREVERSE } else { 0 };
        reads.push(LocalRead {
            pos,
            ref_end: pos + 1,
            isize: 0,
            mtid: -1,
            mpos: -1,
            mapq: 0,
            flag: BAM_FPAIRED | BAM_FUNMAP | mate_rev,
            qhash,
            seq: seq.clone(),
            qual: qual.clone(),
        });
    }
}

/// Loci of one batch. Their mates take about 100 MB.
const MATE_BATCH: usize = 50_000;

/// Fetch the mates of deferred loci in coordinate order, then assemble the loci with them.
pub fn call_deferred_repeats(
    loci: &[DeferredRepeat],
    bam: &str,
    ref_fa: &str,
    contigs: &[(String, i64)],
    profile: &SampleProfile,
    threads: usize,
) -> Result<Vec<AssembledSv>, String> {
    let mut out = Vec::new();
    for loci in loci.chunks(MATE_BATCH) {
        let wanted = loci
            .iter()
            .enumerate()
            .flat_map(|(i, l)| l.wanted.iter().map(move |w| Wanted { locus: i, ..*w }))
            .collect();
        let mut mates = fetch_wanted(wanted, bam, ref_fa, profile, threads)?;
        mates.sort_unstable(); // whichever thread was first
        let calls = Mutex::new(Vec::new());
        parallel(loci.len(), threads, bam, ref_fa, false, |i, reader, fasta| {
            let dr = &loci[i];
            let chrom = &contigs[dr.tid as usize].0;
            let Some(ref_win) = fasta.fetch(chrom, dr.win_start, dr.win_end - 1) else { return Ok(()) };
            let mut reads = local_reads(dr, reader)?;
            let own = mates.partition_point(|m| m.0 < i)..mates.partition_point(|m| m.0 <= i);
            add_mates(&dr.wanted, &mates[own], &mut reads);
            let loc = RepeatLocus { win_start: dr.win_start, ref_win: &ref_win, core: dr.core };
            let found = call_repeat_locus(dr.tid, &loc, &reads.iter().collect::<Vec<_>>(), profile);
            calls.lock().unwrap().push((i, found));
            Ok(())
        })?;
        let mut calls = calls.into_inner().unwrap();
        calls.sort_by_key(|c| c.0);
        out.extend(calls.into_iter().flat_map(|(i, c)| c.into_iter().filter(move |c| c.pos > loci[i].reported_to)));
    }
    Ok(out)
}

/// SV-sized differences between the best haplotype pair and the reference.
pub fn call_repeat_locus(
    tid: i32,
    loc: &RepeatLocus,
    reads: &[&LocalRead],
    profile: &SampleProfile,
) -> Vec<AssembledSv> {
    let hap_depth = flank_hap_depth(loc, reads, profile);
    let model = build_model(loc, reads, hap_depth, profile);
    let asm = assemble(loc, reads, &model, hap_depth, profile);
    let n = loc.ref_win.len();
    let extract = |h: &Rc<Hap>| Rc::new(extract_svs_from_haplotype(loc.ref_win, 0, n, &h.seq));
    let first = extract(&asm.haps[0]);
    let second = if asm.haps[0].key == asm.haps[1].key { first.clone() } else { extract(&asm.haps[1]) };
    let svs = [first, second];
    if svs.iter().all(|s| s.is_empty()) {
        return Vec::new();
    }
    let net = |v: &HapSv| v.alt_a.len() as i64 - v.ref_a.len() as i64;
    let same_allele = |a: &HapSv, b: &HapSv| {
        let (x, y) = (net(a), net(b));
        x.signum() == y.signum() && (x - y).abs() * 10 <= x.abs().max(y.abs()) && a.off.abs_diff(b.off) <= loc.core.1 - loc.core.0 + 50
    };
    let ref_score = model.score_hap(loc.ref_win);
    let unexplained = model.unexplained(&asm.haps[0].score, &asm.haps[1].score);
    let core = (loc.win_start + loc.core.0 as i64, loc.win_start + loc.core.1 as i64);
    let mut out: Vec<AssembledSv> = Vec::new();
    for side in 0..2 {
        let (hap, score, other) = (&asm.haps[side].seq, &asm.haps[side].score, &asm.haps[1 - side].score);
        for sv in svs[side].iter() {
            let hom = svs[1 - side].iter().any(|o| same_allele(sv, o));
            if hom && side == 1 {
                continue; // reported with the first haplotype
            }
            // Fragments that fit this allele far better than its reversion to the reference or,
            // if heterozygous, the other haplotype
            let reverted = [&hap[..sv.hap_range.start], &loc.ref_win[sv.ref_range.clone()], &hap[sv.hap_range.end..]].concat();
            let reverted = model.score_hap(&reverted);
            let support = (0..model.frags.len())
                .filter(|&i| score.prefers(i, reverted.total(i) + if hom { 0.0 } else { other.total(i) }))
                .count();
            // Best explored pair without an allele of similar length
            let len_change = hap.len() as i64 - n as i64;
            let sv_net = net(sv);
            let rival = asm
                .explored
                .iter()
                .filter(|(d, _)| !d.iter().any(|x| (x - len_change).abs() as f64 <= 0.3 * sv_net.abs() as f64))
                .map(|x| x.1)
                .fold(asm.explored[0].1, f64::max);
            let margin = asm.loglik - rival;
            let alone = [&loc.ref_win[..sv.ref_range.start], &hap[sv.hap_range.clone()], &loc.ref_win[sv.ref_range.end..]].concat();
            let alone = model.score_hap(&alone);
            let count = |a: &HapScore, b: &HapScore| (0..model.frags.len()).filter(|&i| a.prefers(i, b.total(i))).count();
            // With enough sequence on both sides to show the joins
            let range = sv.hap_range.start.saturating_sub(15)..(sv.hap_range.end + 15).min(hap.len());
            let gain = asm.loglik - model.pair_loglik(&reverted, other);
            let mut call = RepeatCall {
                gt: if hom { "1/1" } else { "0/1" },
                support,
                hap_depth,
                unexplained,
                core,
                margin,
                gain,
                alone: [count(&alone, &ref_score), count(&ref_score, &alone)],
                coverage: model.coverage(hap, score, (!hom).then_some(other), range),
                prob: 0.0,
            };
            call.prob = call.probability(sv_net, profile.read_len);
            out.push(AssembledSv {
                tid,
                pos: loc.win_start + sv.off as i64,
                ref_seq: sv.ref_a.clone(),
                alt_seq: sv.alt_a.clone(),
                alt_frags: Vec::new(),
                ref_frags: 0,
                max_mapq: 60,
                mean_mapq: 60.0,
                score_gain: 0,
                is_long_local_repeat_ins: false,
                repeat: Some(call),
            });
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dna(len: usize, seed: u64) -> Vec<u8> {
        let mut x = seed;
        (0..len)
            .map(|_| {
                x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                b"ACGT"[((x >> 33) & 3) as usize]
            })
            .collect()
    }

    const FLANK: usize = 850;

    /// Error-free read pairs tiled over `haps`; reads touching the repeat are left unaligned.
    fn simulate(haps: [&[u8]; 2], ref_len: usize, step: usize) -> Vec<LocalRead> {
        let mut out = Vec::new();
        for (h, hap) in haps.iter().enumerate() {
            for (n, s) in (0..hap.len() - 520).step_by(step).enumerate() {
                let ins = 350 + (n * 37) % 150;
                for (rev, p) in [(false, s), (true, s + ins - 150)] {
                    let (pos, ref_end) = if p + 150 <= FLANK {
                        (p, p + 150)
                    } else if p >= hap.len() - FLANK {
                        (p + ref_len - hap.len(), p + 150 + ref_len - hap.len())
                    } else {
                        (FLANK, FLANK + 1)
                    };
                    out.push(LocalRead {
                        pos: pos as i64,
                        ref_end: ref_end as i64,
                        isize: 0,
                        mtid: -1,
                        mpos: -1,
                        mapq: 60,
                        flag: if rev { BAM_FREVERSE } else { 0 },
                        qhash: (h * 100_000 + n) as u64,
                        seq: hap[p..p + 150].to_vec(),
                        qual: vec![37; 150],
                    });
                }
            }
        }
        out
    }

    #[test]
    fn test_repeat_interval_covers_diverged_repeat_only() {
        let mut unit = dna(40, 5);
        let mut seq = dna(500, 1);
        for i in 0..6 {
            seq.extend(&unit);
            unit[i * 5] = b"CGTA"[base_to_2bit(unit[i * 5]).unwrap() as usize];
        }
        seq.extend(dna(500, 2));
        let (s, e) = repeat_interval(&seq, 600, 610, 100, 1000);
        assert!(s.abs_diff(500) <= 40 && e.abs_diff(740) <= 40, "{s}-{e}");
        assert_eq!(repeat_interval(&seq, 200, 210, 100, 1000), (200, 210));
    }

    #[test]
    fn test_diploid_repeat_gain_and_exact_loss() {
        let (left, right, unit) = (dna(FLANK, 11), dna(FLANK, 12), dna(60, 13));
        let hap = |n: usize| [&left[..], &unit.repeat(n), &right].concat();
        let (refw, gain, loss) = (hap(4), hap(6), hap(2));
        let reads = simulate([&gain, &loss], refw.len(), 20);
        let refs: Vec<&LocalRead> = reads.iter().collect();
        let loc = RepeatLocus { win_start: 0, ref_win: &refw, core: (FLANK, FLANK + 240) };
        let mut lens: Vec<i64> = call_repeat_locus(0, &loc, &refs, &SampleProfile::default())
            .iter()
            .map(|c| c.alt_seq.len() as i64 - c.ref_seq.len() as i64)
            .collect();
        lens.sort();
        // The gained repeat is longer than a read, so its size is only known to within a unit
        assert!(lens.len() == 2 && lens[0] == -120 && (lens[1] - 120).abs() <= 60, "{lens:?}");
    }

    /// A pair whose first read faces the repeat and whose mate is mapped to another contig.
    fn split_pair(pos: usize, rev: bool, seq: &[u8], qhash: u64) -> LocalRead {
        LocalRead {
            pos: pos as i64,
            ref_end: pos as i64 + seq.len() as i64,
            isize: 0,
            mtid: 5,
            mpos: 1000,
            mapq: 60,
            flag: BAM_FPAIRED | BAM_FREAD1 | if rev { BAM_FREVERSE } else { 0 },
            qhash,
            seq: seq.to_vec(),
            qual: vec![37; seq.len()],
        }
    }

    #[test]
    fn test_mates_are_wanted_only_if_both_flanks_miss_them() {
        let refw = dna(2 * FLANK, 41);
        let loc = RepeatLocus { win_start: 0, ref_win: &refw, core: (FLANK, FLANK + 1) };
        let left = split_pair(FLANK - 200, false, &refw[..150], 1);
        let right = split_pair(FLANK + 50, true, &refw[..150], 2);
        let near = LocalRead { mtid: 0, qhash: 3, ..split_pair(FLANK - 300, false, &refw[..150], 3) };
        let wanted = |reads: &[&LocalRead]| wanted_mates(0, &loc, reads, &SampleProfile::default());
        let w = wanted(&[&left, &right, &near]);
        // Both mates are on the forward strand: that of the right anchor already lies on the locus's strand
        let got: Vec<_> = w.iter().map(|w| (w.qhash, w.tid, w.is_read1, w.flip, w.slot)).collect();
        assert_eq!(got, [(1, 5, false, true, 0), (2, 5, false, false, 1)]);
        assert!(wanted(&[&left, &near]).is_empty());
    }

    #[test]
    fn test_fetched_mates_recover_an_insertion_mapped_elsewhere() {
        let (left, right, ins) = (dna(FLANK, 51), dna(FLANK, 52), dna(300, 53));
        let refw = [&left[..], &right].concat();
        let alt = [&left[..], &ins, &right].concat();
        let (inner, outer): (Vec<_>, Vec<_>) =
            simulate([&alt, &alt], refw.len(), 15).into_iter().partition(|r| r.ref_end - r.pos == 1);
        let mut reads: Vec<LocalRead> =
            outer.into_iter().map(|r| LocalRead { flag: r.flag | BAM_FPAIRED, ..r }).collect();
        let loc = RepeatLocus { win_start: 0, ref_win: &refw, core: (FLANK, FLANK + 1) };
        let lens = |reads: &[LocalRead]| -> Vec<i64> {
            call_repeat_locus(0, &loc, &reads.iter().collect::<Vec<_>>(), &SampleProfile::default())
                .iter()
                .map(|c| c.alt_seq.len() as i64 - c.ref_seq.len() as i64)
                .collect()
        };
        assert!(lens(&reads).is_empty());
        let wanted: Vec<Wanted> = inner
            .iter()
            .enumerate()
            .map(|(slot, r)| Wanted { tid: 5, pos: 0, qhash: r.qhash, is_read1: false, flip: false, locus: 0, slot })
            .collect();
        let fetched: Vec<_> = inner.into_iter().enumerate().map(|(slot, r)| (0, slot, r.seq, r.qual)).collect();
        add_mates(&wanted, &fetched, &mut reads);
        assert_eq!(lens(&reads), [300]);
    }

    #[test]
    fn test_mismatch_costs_less_at_a_weak_base() {
        let hap = dna(300, 31);
        let mut read = hap[50..200].to_vec();
        read[70] = b"CGTA"[base_to_2bit(read[70]).unwrap() as usize];
        let mut qual = vec![37; 150];
        let cost = |qual: &[u8]| PackedHap::new(&hap).mismatches(&PackedRead::new(&read, qual), 50);
        assert_eq!(cost(&qual), 2);
        qual[70] = 11;
        assert_eq!(cost(&qual), 1);
    }

    #[test]
    fn test_threads_build_a_long_allele_of_diverged_units_at_once() {
        let (left, right, unit) = (dna(FLANK, 41), dna(FLANK, 42), dna(60, 43));
        let diverged = |i: usize| {
            let mut u = unit.clone();
            (0..4).for_each(|j| u[(i * 7 + j * 13) % 60] = b"ACGT"[(i + j) % 4]);
            u
        };
        let hap = |units: &[usize]| [&left[..], &units.iter().flat_map(|&i| diverged(i)).collect::<Vec<u8>>(), &right].concat();
        let (refw, alt) = (hap(&[0, 1, 11]), hap(&(0..12).collect::<Vec<_>>()));
        let reads = simulate([&alt, &alt], refw.len(), 20);
        let near: Vec<&LocalRead> = reads.iter().collect();
        let loc = RepeatLocus { win_start: 0, ref_win: &refw, core: (FLANK, FLANK + 180) };
        let profile = SampleProfile::default();
        let hap_depth = flank_hap_depth(&loc, &near, &profile);
        let model = build_model(&loc, &near, hap_depth, &profile);
        let mut search = Search::new(&loc, &near, &model, hap_depth, &profile);
        let ref_hap = search.hap(refw.clone());
        let found = search.threads(&[ref_hap.clone(), ref_hap]);
        assert!(found.iter().any(|s| s.haps.iter().all(|h| h.seq == alt)));
    }

    #[test]
    fn test_reference_sample_has_no_calls() {
        let refw = [dna(FLANK, 21), dna(35, 22).repeat(9), dna(FLANK, 23)].concat();
        let reads = simulate([&refw, &refw], refw.len(), 20);
        let refs: Vec<&LocalRead> = reads.iter().collect();
        let loc = RepeatLocus { win_start: 0, ref_win: &refw, core: (FLANK, FLANK + 315) };
        assert!(call_repeat_locus(0, &loc, &refs, &SampleProfile::default()).is_empty());
    }

    #[test]
    fn test_call_probability_follows_its_evidence() {
        let call = RepeatCall {
            gt: "0/1",
            hap_depth: 15.0,
            unexplained: 10,
            margin: 5.0,
            gain: 40.0,
            alone: [10, 0],
            coverage: [0.6, 0.8],
            ..Default::default()
        };
        let p = |c: RepeatCall| c.probability(100, 150);
        let base = p(call.clone());
        assert!(p(RepeatCall { margin: -3.0, ..call.clone() }) < base);
        assert!(p(RepeatCall { unexplained: 60, ..call.clone() }) < base);
        assert!(p(RepeatCall { alone: [10, 30], ..call.clone() }) < base);
        assert!(p(RepeatCall { alone: [30, 0], ..call.clone() }) > base);
        assert!(p(RepeatCall { coverage: [0.0, 0.8], ..call.clone() }) < base);
        // Twice the depth with twice the evidence says the same
        let deep = RepeatCall { hap_depth: 30.0, unexplained: 20, margin: 10.0, gain: 80.0, alone: [20, 0], ..call };
        assert!((p(deep) - base).abs() < 1e-9);
    }

    #[test]
    fn test_coverage_shows_a_gap_in_a_joined_insertion() {
        let (left, right, ins) = (dna(FLANK, 61), dna(FLANK, 62), dna(400, 63));
        let refw = [&left[..], &right].concat();
        let alt = [&left[..], &ins, &right].concat();
        let reads = simulate([&alt, &alt], refw.len(), 20);
        let refs: Vec<&LocalRead> = reads.iter().collect();
        let loc = RepeatLocus { win_start: 0, ref_win: &refw, core: (FLANK, FLANK + 1) };
        let model = build_model(&loc, &refs, 15.0, &SampleProfile::default());
        // Coverage of an inserted sequence of which the middle 200 bases are missing or not
        let cov = |ins: &[u8]| {
            let hap = [&left[..], ins, &right].concat();
            model.coverage(&hap, &model.score_hap(&hap), None, FLANK..FLANK + ins.len())
        };
        let ([whole, _], [gap, mean]) = (cov(&ins), cov(&[&ins[..100], &ins[300..]].concat()));
        assert!(whole > 0.5 && gap < 0.1 && mean > 0.3, "{whole} {gap} {mean}");
    }
}
