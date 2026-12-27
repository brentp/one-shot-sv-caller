//! Diploid assembly of active loci, built for tandem repeats: the locus is widened to the whole
//! repeat around it (or left as it is in unique sequence).
//!
//! A pair of haplotypes spanning the whole repeat plus unique flanks starts as reference/reference
//! and is grown greedily. Moves come from the read k-mer graph: "ears" (graph routes through k-mers
//! the pair does not explain) and gain/loss of sequence between two occurrences of the same k-mer.
//! Moves are ranked by k-mer counts and accepted by `FragModel`, a likelihood of all local
//! fragments (read placement, insert size and depth) given both haplotypes.

use crate::hts::{BAM_FMREVERSE, BAM_FREVERSE};
use crate::local_asm::{
    base_to_2bit, extract_svs_from_haplotype, kmers_with_pos, AssembledSv, FxHashMap, FxHashSet, HapSv, Kmer, KmerSpec,
    LocalRead, MIN_SV_LEN,
};
use crate::stats::SampleProfile;
use std::cell::OnceCell;
use std::rc::Rc;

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
/// Log-likelihood cost of one mismatching base (error rate about 0.7%).
const LN_MISMATCH: f64 = -6.0;
/// Well below a stray read's likelihood.
const MAX_MISMATCHES: u32 = 20;

struct PackedRead {
    words: Vec<u64>,
    mask: Vec<u64>,
    len: usize,
    seeds: Vec<(u16, u32)>,
    max_mm: u32,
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
    fn new(seq: &[u8]) -> Self {
        let (words, mask) = pack(seq);
        let seeds = seeds(seq)
            .filter(|(p, _)| p % SEED_STRIDE == 0)
            .map(|(p, k)| (p as u16, k))
            .collect();
        // A full-length read with this many mismatches still holds an intact sampled seed.
        let max_mm = (seq.len() as u32 / 35).clamp(1, MAX_MISMATCHES);
        Self { words, mask, len: seq.len(), seeds, max_mm }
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
        for (i, (&rw, &rm)) in r.words.iter().zip(&r.mask).enumerate() {
            let mut hw = self.words[w0 + i] >> sh;
            if sh > 0 && w0 + i + 1 < self.words.len() {
                hw |= self.words[w0 + i + 1] << (64 - sh);
            }
            let x = rw ^ hw;
            mm += ((x | (x >> 1)) & rm).count_ones();
            if mm > r.max_mm {
                break;
            }
        }
        mm
    }

    /// Append ungapped full-length placements of `r` in order, as `(position + offset, likelihood
    /// relative to a perfect match)`, which `lik` holds by mismatches. `diags` is an empty bitmap of positions on the haplotype.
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
                if mm <= r.max_mm {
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
    /// Likelihood of a placement by its number of mismatches.
    mismatch_lik: Vec<f64>,
    /// Fragment starts per base of one haplotype.
    rate: f64,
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

/// Flank bases a read needs to be mapped to this locus.
const ANCHOR: i32 = 25;
/// Gamma prior (shape, rate) of the fraction of internal fragments seen.
const SEEN_PRIOR: (f64, f64) = (3.0, 3.5);

impl FragModel {
    pub fn score_hap(&self, hap: &[u8]) -> HapScore {
        let off = self.margins[0] as i32;
        let h = PackedHap::new(&hap[self.margins[0]..hap.len() - self.margins[1]]);
        let (lo, hi) = (self.flanks.0 as i32 - ANCHOR, (hap.len() - self.flanks.1) as i32 + ANCHOR);
        let internal = |start: i32, end: i32| (start > lo && end < hi) as usize;
        let (mut diags, mut pf, mut pr) = (vec![0; h.len / 64 + 1], Vec::new(), Vec::new());
        let frag_l = self
            .frags
            .iter()
            .map(|f| {
                pf.clear();
                pr.clear();
                let mut sum = [0.0; 2];
                let lone = if f.fwd.is_some() && f.rev.is_some() { self.stray } else { 1.0 };
                for (r, out) in [(&f.fwd, &mut pf), (&f.rev, &mut pr)] {
                    if let Some((site, len)) = r {
                        match site {
                            Site::Left(d) => out.push((*d, 1.0)),
                            Site::Right(d) => out.push((hap.len() as i32 - d, 1.0)),
                            Site::Free(r) => h.placements(r, off, &self.mismatch_lik, &mut diags, out),
                        }
                        for &(p, l) in out.iter() {
                            sum[internal(p, p + len)] += l * lone;
                        }
                    }
                }
                let rev_len = f.rev.as_ref().map_or(0, |r| r.1);
                // Placements are sorted by position: visit only pairs within the longest insert
                for &(p, lp) in &pf {
                    let from = pr.partition_point(|x| x.0 + rev_len <= p);
                    for &(q, lq) in &pr[from..] {
                        let end = q + rev_len;
                        let Some(density) = self.insert_pdf.get((end - p) as usize) else { break };
                        sum[internal(p, end)] += lp * lq * density;
                    }
                }
                sum
            })
            .collect();
        let inside: f64 = (0..self.insert_pdf.len().min((hi - lo).max(0) as usize))
            .map(|x| self.insert_pdf[x] * ((hi - lo) as usize - x) as f64)
            .sum();
        HapScore { frag_l, expect: [self.rate * (hap.len() as f64 - inside), self.rate * inside] }
    }

    /// Number of fragments that match neither haplotype.
    fn unexplained(&self, a: &HapScore, b: &HapScore) -> usize {
        a.frag_l.iter().zip(&b.frag_l).filter(|(x, y)| x[0] + x[1] + y[0] + y[1] < self.stray).count()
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
                    _ => Site::Free(PackedRead::new(&r.seq)),
                };
                *slot = Some((site, r.seq.len() as i32));
            }
        }
        frags.push(f);
    }
    FragModel {
        frags,
        insert_pdf: profile.insert_pdf.clone(),
        mismatch_lik: (0..=MAX_MISMATCHES).map(|mm| (LN_MISMATCH * mm as f64).exp()).collect(),
        rate: hap_depth / (2.0 * profile.read_len as f64),
        stray: (LN_MISMATCH * 5.0).exp(),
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

/// Search for the most likely haplotype pair of a locus, starting from the reference.
pub fn assemble(loc: &RepeatLocus, reads: &[&LocalRead], model: &FragModel, hap_depth: f64, profile: &SampleProfile) -> Assembly {
    let rlen = profile.read_len as usize;

    let mut ks: Vec<usize> = [60, 45, 30, 20].iter().map(|p| (rlen * p / 100).min(95) | 1).collect();
    ks.dedup();
    let margins = loc.margins(profile);
    let (s, e) = (loc.win_start + margins[0] as i64, loc.win_start + (loc.ref_win.len() - margins[1]) as i64);
    let near: Vec<&LocalRead> = reads.iter().copied().filter(|r| r.ref_end > s && r.pos < e).collect();
    let graphs: Vec<OnceCell<KmerGraph>> = ks.iter().map(|_| OnceCell::new()).collect();
    let ref_hap = Hap::new(loc.ref_win.to_vec(), hash_seq(loc.ref_win), model);
    // The same haplotype is often proposed again with another partner
    let mut scored: FxHashMap<u64, Rc<Hap>> = FxHashMap::default();
    scored.insert(ref_hap.key, ref_hap.clone());
    let mut states = vec![State::new([ref_hap.clone(), ref_hap.clone()], ref_hap.hom, 0)];
    let (mut best, mut evals, mut best_at) = (0usize, 0usize, 0usize);
    let mut tried: FxHashSet<u64> = FxHashSet::default();
    let mut walk = Walk::default();

    // Best-first search: always work on the most likely pair that still has untried edits
    let mut stall = if model.unexplained(&ref_hap.score, &ref_hap.score) < 3 { MAX_STALL / 5 } else { MAX_STALL };
    while evals < MAX_EVALS && evals - best_at < stall {
        let Some(si) = (0..states.len())
            .filter(|&i| states[i].open(graphs.len()))
            .max_by(|&a, &b| states[a].loglik.total_cmp(&states[b].loglik))
        else {
            break;
        };
        if states[si].edits.is_empty() {
            let st = &mut states[si];
            let ki = (st.first_k + st.done_k) % ks.len();
            let g = graphs[ki].get_or_init(|| KmerGraph::new(&near, ks[ki], hap_depth, rlen));
            st.done_k += 1;
            let seqs = st.haps.each_ref().map(|h| &h.seq[margins[0]..h.seq.len() - margins[1]]);
            let paths = seqs.map(|s| g.path(s));
            for side in 0..if st.haps[0].key == st.haps[1].key { 1 } else { 2 } {
                let sides = [side, 1 - side];
                let mut e = propose(g, &mut walk, sides.map(|h| seqs[h]), sides.map(|h| &paths[h][..]));
                e.iter_mut().for_each(|e| (e.start, e.end) = (e.start + margins[0], e.end + margins[0]));
                st.edits.extend(e.into_iter().map(|e| (side, e)));
            }
            st.edits.sort_by(|a, b| a.1.gain.total_cmp(&b.1.gain)); // best last
        }
        for _ in 0..6 {
            let Some((side, e)) = states[si].edits.pop() else { break };
            let st = &states[si];
            let other = &st.haps[1 - side];
            let seq = e.apply(&st.haps[side].seq);
            let key = hash_seq(&seq);
            if seq.len() < 2 * rlen || !tried.insert(key.wrapping_add(other.key)) {
                continue;
            }
            let hap = scored.entry(key).or_insert_with(|| Hap::new(seq, key, model)).clone();
            evals += 1;
            let het = model.pair_loglik(&hap.score, &other.score);
            let v = het.max(hap.hom);
            if v < states[best].loglik - MAX_DROP {
                continue;
            }
            let first_k = (st.first_k + st.done_k - 1) % graphs.len();
            let partner = if hap.hom >= het { hap.clone() } else { other.clone() };
            states.push(State::new([hap, partner], v, first_k));
            if v > states[best].loglik + MIN_GAIN {
                best = states.len() - 1;
                best_at = evals;
                let [a, b] = &states[best].haps;
                stall = if model.unexplained(&a.score, &b.score) < 3 { MAX_STALL / 5 } else { MAX_STALL };
            }
        }
    }
    let net = |h: &Rc<Hap>| h.seq.len() as i64 - loc.ref_win.len() as i64;
    let explored = states.iter().map(|s| (s.haps.each_ref().map(net), s.loglik)).collect();
    let State { haps, loglik, .. } = states.swap_remove(best);
    Assembly { haps, loglik, explored }
}

// ---------------------------------------------------------------------------
// Variant calls
// ---------------------------------------------------------------------------

/// Diploid genotype of an SV with the evidence for its size.
#[derive(Debug, Clone)]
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
    /// Next to a gain or loss of similar length on the same haplotype: diverged sequence rather than an SV.
    pub balanced: bool,
    /// Probability that the allele is right.
    pub prob: f64,
}

/// Calls below this probability are filtered.
pub const MIN_CALL_PROB: f64 = 0.45;
/// Pre-junction probability below which junction confirmation cannot realistically reach `MIN_CALL_PROB`.
pub const MIN_JUNCTION_TEST_PROB: f64 = 0.03;

fn signed_ln1p(x: f64) -> f64 {
    x.abs().ln_1p().copysign(x)
}

/// Depth-normalized binomial log-likelihood ratio of uniquely mapped alternate vs reference
/// junction fragments (H1: 0.45 alt fraction vs H0: 0.05 error). Zero when both counts are zero.
fn junction_llr(unique_alt: usize, reference: usize, hap_depth: f64) -> f64 {
    const LN_ALT: f64 = 2.197_224_577; // ln(0.45 / 0.05)
    const LN_REF: f64 = -0.546_543_706; // ln(0.55 / 0.95)
    let raw = unique_alt as f64 * LN_ALT + reference as f64 * LN_REF;
    signed_ln1p(raw / (hap_depth / 15.0).max(0.5))
}

impl RepeatCall {
    /// Logistic model of the probability that a repeat allele is right, from its fragments and likelihood
    /// ratios, its length in reads, and, once it is tested, the counts at its junction. Fitted on HG002 chr19
    /// and chr20.
    pub fn probability(&self, svlen: i64, read_len: i64, junction: Option<&JunctionEvidence>) -> f64 {
        let hd = self.hap_depth.max(1.0);
        // Log-likelihood ratios are sums over fragments, so they grow with depth
        let llr = |x: f64| signed_ln1p(x * 15.0 / hd);
        let is_del = (svlen < 0) as u8 as f64;
        let ln_sup = (15.0 * self.support as f64 / hd).ln_1p();
        let ln_len = (svlen.abs().max(1) as f64 / read_len.max(1) as f64).ln();
        let unexp_dp = (self.unexplained as f64 / hd).ln_1p();
        let at_junction = junction.map_or(0.0, |j| {
            0.19 * junction_llr(j.unique_alt, j.reference, hd) - 0.54 * j.reference as f64 / hd
                + 0.95 * is_del * llr(j.length_llr)
        });
        let z = -2.32
            + (0.26 + 0.59 * is_del) * ln_sup
            + 0.13 * llr(self.margin)
            + 0.37 * llr(self.gain.max(0.0))
            - 0.53 * ln_len
            - 0.40 * unexp_dp
            + at_junction
            - 0.19 * is_del
            - 1.31 * self.balanced as u8 as f64
            + 1.82 * (self.gt == "1/1") as u8 as f64;
        1.0 / (1.0 + (-z).exp())
    }
}

/// Fragments at the junction of a repeat allele.
pub struct JunctionEvidence {
    /// Uniquely mapped fragments that prefer the alternate allele.
    pub unique_alt: usize,
    pub reference: usize,
    /// Log-likelihood ratio of a deletion from the lengths of the fragments across it.
    pub length_llr: f64,
}

/// Longest repeat assembled as one locus.
pub const MAX_CORE: usize = 4000;
/// Longest distance between similar copies that are seen as one repeat.
pub const MAX_PERIOD: usize = 2500;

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
    let net = |v: &HapSv| v.alt_a.len() as i64 - v.ref_a.len() as i64;
    let same_allele = |a: &HapSv, b: &HapSv| {
        let (x, y) = (net(a), net(b));
        x.signum() == y.signum() && (x - y).abs() * 10 <= x.abs().max(y.abs()) && a.off.abs_diff(b.off) <= loc.core.1 - loc.core.0 + 50
    };
    let total = |h: &HapScore, i: usize| h.frag_l[i][0] + h.frag_l[i][1];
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
                .filter(|&i| {
                    let rest = total(&reverted, i) + if hom { 0.0 } else { total(other, i) };
                    total(score, i) > 20.0 * rest
                })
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
            let balanced = svs[side].iter().any(|o| {
                let near = net(o);
                let gap = o.ref_range.start.max(sv.ref_range.start) as i64 - o.ref_range.end.min(sv.ref_range.end) as i64;
                near * sv_net < 0 && (near + sv_net).abs() < MIN_SV_LEN as i64 && gap < near.abs().min(sv_net.abs())
            });
            let gain = asm.loglik - model.pair_loglik(&reverted, other);
            let mut call = RepeatCall {
                gt: if hom { "1/1" } else { "0/1" },
                support,
                hap_depth,
                unexplained,
                core,
                margin,
                gain,
                balanced,
                prob: 0.0,
            };
            call.prob = call.probability(sv_net, profile.read_len, None);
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
                        mapq: 60,
                        flag: if rev { BAM_FREVERSE } else { 0 },
                        qhash: (h * 100_000 + n) as u64,
                        seq: hap[p..p + 150].to_vec(),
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

    #[test]
    fn test_reference_sample_has_no_calls() {
        let refw = [dna(FLANK, 21), dna(35, 22).repeat(9), dna(FLANK, 23)].concat();
        let reads = simulate([&refw, &refw], refw.len(), 20);
        let refs: Vec<&LocalRead> = reads.iter().collect();
        let loc = RepeatLocus { win_start: 0, ref_win: &refw, core: (FLANK, FLANK + 315) };
        assert!(call_repeat_locus(0, &loc, &refs, &SampleProfile::default()).is_empty());
    }

    #[test]
    fn test_call_probability_respects_signed_margin_unexplained_and_junction() {
        let p = |margin, unexplained, junction: Option<(usize, usize)>| {
            let r = RepeatCall {
                gt: "0/1",
                support: 10,
                hap_depth: 15.0,
                unexplained,
                core: (0, 100),
                margin,
                gain: 0.0,
                balanced: false,
                prob: 0.0,
            };
            let junction = junction.map(|(unique_alt, reference)| JunctionEvidence { unique_alt, reference, length_llr: 0.0 });
            r.probability(100, 150, junction.as_ref())
        };
        assert!(p(-3.0, 10, None) < p(0.0, 10, None));
        assert!(p(0.0, 10, None) < p(10.0, 10, None));
        assert!(p(5.0, 60, None) < p(5.0, 5, None));
        assert!((p(5.0, 10, Some((0, 0))) - p(5.0, 10, None)).abs() < 1e-12);
        assert!(p(5.0, 10, Some((0, 30))) < p(5.0, 10, Some((0, 0))));
        assert!(p(5.0, 10, Some((12, 12))) > p(5.0, 10, Some((0, 0))));
    }

    #[test]
    fn test_fragment_lengths_and_diverged_neighbour_change_deletion_probability() {
        let p = |svlen, length_llr, balanced| {
            let r = RepeatCall {
                gt: "0/1",
                support: 5,
                hap_depth: 15.0,
                unexplained: 10,
                core: (0, 1000),
                margin: 5.0,
                gain: 50.0,
                balanced,
                prob: 0.0,
            };
            r.probability(svlen, 150, Some(&JunctionEvidence { unique_alt: 5, reference: 10, length_llr }))
        };
        assert!(p(-300, 8.0, false) > p(-300, 0.0, false));
        assert!(p(-300, -8.0, false) < p(-300, 0.0, false));
        assert_eq!(p(300, 8.0, false), p(300, 0.0, false)); // lengths are only measured for deletions
        assert!(p(-300, 0.0, true) < p(-300, 0.0, false));
    }
}
