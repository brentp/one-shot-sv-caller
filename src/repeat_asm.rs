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
    base_to_2bit, extract_kmers_with_pos, extract_svs_from_haplotype, AssembledSv, FxHashMap, HapSv, FxHashSet, Kmer, KmerSpec, LocalRead,
};
use crate::stats::SampleProfile;
use std::cell::OnceCell;
use std::hash::{Hash, Hasher};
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
    for (p, km) in extract_kmers_with_pos(seq, &spec) {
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
        let max_mm = (seq.len() / 35).max(1) as u32;
        Self { words, mask, len: seq.len(), seeds, max_mm }
    }
}

struct PackedHap {
    words: Vec<u64>,
    len: usize,
    kmers: Vec<u32>,
    head: Vec<i32>,
    next: Vec<i32>,
}

impl PackedHap {
    fn new(seq: &[u8]) -> Self {
        let (mut words, _) = pack(seq);
        words.push(0);
        let size = (seq.len() * 2).next_power_of_two();
        let mut h = Self {
            words,
            len: seq.len(),
            kmers: vec![0; seq.len()],
            head: vec![-1; size],
            next: vec![-1; seq.len()],
        };
        for (p, km) in seeds(seq) {
            let s = h.slot(km);
            h.kmers[p] = km;
            h.next[p] = h.head[s];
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

    /// Append ungapped full-length placements of `r`, as `(position + offset, likelihood relative to
    /// a perfect match)`.
    fn placements(&self, r: &PackedRead, offset: i32, diags: &mut Vec<i32>, out: &mut Vec<(i32, f64)>) {
        diags.clear();
        for &(rp, km) in &r.seeds {
            let mut p = self.head[self.slot(km)];
            while p >= 0 {
                if self.kmers[p as usize] == km {
                    diags.push(p - rp as i32);
                }
                p = self.next[p as usize];
            }
        }
        diags.sort_unstable();
        diags.dedup();
        for &d in diags.iter() {
            if d >= 0 && d as usize + r.len <= self.len {
                let mm = self.mismatches(r, d as usize);
                if mm <= r.max_mm {
                    out.push((d + offset, (LN_MISMATCH * mm as f64).exp()));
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
        let (mut diags, mut pf, mut pr) = (Vec::new(), Vec::new(), Vec::new());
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
                            Site::Free(r) => h.placements(r, off, &mut diags, out),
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
        for _ in 0..6 {
            let n: f64 = ls.iter().filter(|l| l.1 > 0.0).map(|l| seen * l.1 / (l.0 + seen * l.1)).sum();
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

/// De Bruijn graph of the reads: nodes are k-mers, edges join k-mers adjacent in a read.
struct KmerGraph {
    spec: KmerSpec,
    ids: FxHashMap<Kmer, u32>,
    kmers: Vec<Kmer>,
    count: Vec<u16>,
    next: Vec<[u32; 4]>,
    prev: Vec<[u32; 4]>,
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
        let mut g = Self {
            spec: KmerSpec::new(k),
            ids: FxHashMap::default(),
            kmers: Vec::new(),
            count: Vec::new(),
            next: Vec::new(),
            prev: Vec::new(),
            seeds: Vec::new(),
            unit,
        };
        g.ids.reserve(reads.len() * 32);
        for r in reads {
            let mut last = (0usize, NONE);
            for (p, km) in extract_kmers_with_pos(&r.seq, &g.spec) {
                let id = *g.ids.entry(km).or_insert(g.kmers.len() as u32);
                if id as usize == g.kmers.len() {
                    g.kmers.push(km);
                    g.count.push(0);
                    g.next.push([NONE; 4]);
                    g.prev.push([NONE; 4]);
                }
                g.count[id as usize] = g.count[id as usize].saturating_add(1);
                if last.1 != NONE && last.0 + 1 == p {
                    let first = g.kmers[last.1 as usize];
                    g.next[last.1 as usize][KmerSpec::last_code(km)] = id;
                    g.prev[id as usize][g.spec.first_code(first)] = last.1;
                }
                last = (p, id);
            }
        }
        g.seeds = (0..g.kmers.len() as u32).filter(|&i| g.count[i as usize] >= MIN_SEED_COUNT).collect();
        g.seeds.sort_by_key(|&i| std::cmp::Reverse(g.count[i as usize])); // stable: read order breaks ties
        g
    }

    /// Node of each k-mer of `seq` (`NONE` if absent from the reads).
    fn nodes(&self, seq: &[u8]) -> Vec<u32> {
        let k = self.spec.k;
        let mut out: Vec<u32> = Vec::with_capacity(seq.len());
        let mut km = Kmer::default();
        for (i, &b) in seq.iter().enumerate() {
            let code = base_to_2bit(b).unwrap_or(0);
            km = self.spec.push_right(km, code);
            if i + 1 >= k {
                let linked = out.last().map_or(NONE, |&p| if p == NONE { NONE } else { self.next[p as usize][code as usize] });
                out.push(if linked != NONE { linked } else { self.ids.get(&km).copied().unwrap_or(NONE) });
            }
        }
        out
    }

    /// Poisson log-likelihood gain of changing the copy number of a k-mer from `n` to `m`.
    #[inline]
    fn gain(&self, count: u16, n: u16, m: u16) -> f64 {
        let (a, b) = (self.unit * n as f64 + 0.3, self.unit * m as f64 + 0.3);
        count as f64 * (b / a).ln() - (b - a)
    }

    #[inline]
    fn base(&self, id: u32, right: bool) -> u8 {
        let km = self.kmers[id as usize];
        b"ACGT"[if right { KmerSpec::last_code(km) } else { self.spec.first_code(km) }]
    }

    /// Breadth-first search from `from` to the first node in `stop`, returning it and the bases walked.
    fn walk(&self, w: &mut Walk, from: u32, right: bool, stop: impl Fn(u32) -> bool) -> Option<(u32, Vec<u8>)> {
        for t in w.touched.drain(..) {
            w.from[t as usize] = NONE;
        }
        w.from.resize(w.from.len().max(self.kmers.len()), NONE);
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
            for &v in if right { &self.next[u as usize] } else { &self.prev[u as usize] } {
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

/// Propose edits of `hap` (the other haplotype being `other`), ranked by k-mer count fit.
fn propose(g: &KmerGraph, w: &mut Walk, hap: &[u8], other: &[u8]) -> Vec<Edit> {
    let k = g.spec.k;
    let (hn, on) = (g.nodes(hap), g.nodes(other));
    let n_nodes = g.kmers.len();
    let mut copies = vec![0u16; n_nodes];
    for &id in hn.iter().chain(&on).filter(|&&id| id != NONE) {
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
    for (i, &id) in hn.iter().enumerate() {
        let (c, n) = if id == NONE { (0, 1) } else { (g.count[id as usize], copies[id as usize]) };
        add[i + 1] = add[i] + g.gain(c, n, n + 1);
        rem[i + 1] = rem[i] + g.gain(c, n, n - 1);
    }

    // Gain or loss of the sequence between two occurrences of a k-mer; best site per length
    let mut best: FxHashMap<i64, (f64, usize, usize, usize)> = FxHashMap::default();
    for i in 0..hn.len() {
        for j in std::iter::successors(Some(following[i]).filter(|&j| j != NONE), |&j| Some(following[j as usize]).filter(|&j| j != NONE)).take(12) {
            let j = j as usize;
            let d = j - i;
            if d > MAX_CORE {
                break;
            }
            let mut consider = |delta: i64, gain: f64, copies: usize| {
                let e = best.entry(delta).or_insert((f64::MIN, 0, 0, 0));
                if gain > e.0 {
                    *e = (gain, i, j, copies);
                }
            };
            consider(-(d as i64), rem[j] - rem[i], 0);
            for m in [1usize, 3, 8] {
                if m * d <= MAX_CORE {
                    consider((d * m) as i64, (add[j] - add[i]) * m as f64, m);
                }
            }
        }
    }
    let mut units: Vec<(f64, usize, usize, usize)> = best.into_values().collect();
    units.sort_unstable_by(|a, b| b.0.total_cmp(&a.0).then_with(|| (a.1, a.2, a.3).cmp(&(b.1, b.2, b.3))));
    let mut edits: Vec<Edit> = units
        .into_iter()
        .take(MAX_UNIT_EDITS)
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
    let gain_of = |id: u32| g.gain(g.count[id as usize], copies[id as usize], copies[id as usize] + 1);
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
                let adj = if right { &g.next[*end as usize] } else { &g.prev[*end as usize] };
                let Some(&v) = adj.iter().filter(|&&v| v != NONE && wanted[v as usize]).max_by_key(|&&v| g.count[v as usize]) else { break };
                wanted[v as usize] = false;
                gain += gain_of(v);
                bases.push(g.base(v, right));
                *end = v;
            }
        }
        let [mut seq, tail] = bases;
        seq.reverse();
        seq.extend(g.spec.decode(g.kmers[seed as usize]));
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

fn hash_seq(s: &[u8]) -> u64 {
    let mut h = std::collections::hash_map::DefaultHasher::new();
    s.hash(&mut h);
    h.finish()
}

pub struct Assembly {
    pub haps: [Rc<Vec<u8>>; 2],
    pub scores: [Rc<HapScore>; 2],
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
    let (mu, sd) = (profile.isize_median, profile.isize_sd.max(1.0));
    let n = profile.isize_max as usize + 1;
    let insert_pdf = (0..n)
        .map(|x| {
            let z = (x as f64 - mu) / sd;
            0.98 * (-0.5 * z * z).exp() / (sd * 2.506628) + 0.02 / n as f64
        })
        .collect();
    FragModel {
        frags,
        insert_pdf,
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
    haps: [Rc<Vec<u8>>; 2],
    scores: [Rc<HapScore>; 2],
    loglik: f64,
    edits: Vec<(usize, Edit)>,
    first_k: usize,
    done_k: usize,
}

impl State {
    fn new(haps: [Rc<Vec<u8>>; 2], scores: [Rc<HapScore>; 2], loglik: f64, first_k: usize) -> Self {
        Self { haps, scores, loglik, edits: Vec::new(), first_k, done_k: 0 }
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
    let ref_score = Rc::new(model.score_hap(loc.ref_win));
    let loglik = model.pair_loglik(&ref_score, &ref_score);
    let ref_hap = Rc::new(loc.ref_win.to_vec());
    let mut states = vec![State::new([ref_hap.clone(), ref_hap], [ref_score.clone(), ref_score], loglik, 0)];
    let (mut best, mut evals, mut best_at) = (0usize, 0usize, 0usize);
    let mut tried: FxHashSet<u64> = FxHashSet::default();
    let mut walk = Walk::default();

    // Best-first search: always work on the most likely pair that still has untried edits
    let mut stall = if model.unexplained(&states[0].scores[0], &states[0].scores[1]) < 3 { MAX_STALL / 5 } else { MAX_STALL };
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
            for side in 0..if st.haps[0] == st.haps[1] { 1 } else { 2 } {
                let [hap, other] = [side, 1 - side].map(|h| &st.haps[h][margins[0]..st.haps[h].len() - margins[1]]);
                let mut e = propose(g, &mut walk, hap, other);
                e.iter_mut().for_each(|e| (e.start, e.end) = (e.start + margins[0], e.end + margins[0]));
                st.edits.extend(e.into_iter().map(|e| (side, e)));
            }
            st.edits.sort_by(|a, b| a.1.gain.total_cmp(&b.1.gain)); // best last
        }
        for _ in 0..6 {
            let Some((side, e)) = states[si].edits.pop() else { break };
            let st = &states[si];
            let hap = e.apply(&st.haps[side]);
            if hap.len() < 2 * rlen || !tried.insert(hash_seq(&hap).wrapping_add(hash_seq(&st.haps[1 - side]))) {
                continue;
            }
            let s = Rc::new(model.score_hap(&hap));
            evals += 1;
            let het = model.pair_loglik(&s, &st.scores[1 - side]);
            let hom = model.pair_loglik(&s, &s);
            let v = het.max(hom);
            if v < states[best].loglik - MAX_DROP {
                continue;
            }
            let hap = Rc::new(hap);
            let first_k = (st.first_k + st.done_k - 1) % graphs.len();
            let new = if hom >= het {
                State::new([hap.clone(), hap], [s.clone(), s], v, first_k)
            } else {
                State::new([hap, st.haps[1 - side].clone()], [s, st.scores[1 - side].clone()], v, first_k)
            };
            states.push(new);
            if v > states[best].loglik + MIN_GAIN {
                best = states.len() - 1;
                best_at = evals;
                let [a, b] = &states[best].scores;
                stall = if model.unexplained(a, b) < 3 { MAX_STALL / 5 } else { MAX_STALL };
            }
        }
    }
    let net = |h: &Rc<Vec<u8>>| h.len() as i64 - loc.ref_win.len() as i64;
    let explored = states.iter().map(|s| (s.haps.each_ref().map(net), s.loglik)).collect();
    let State { haps, scores, loglik, .. } = states.swap_remove(best);
    Assembly { haps, scores, loglik, explored }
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
    /// Log-likelihood ratio over the best alternative with another allele length.
    pub margin: f64,
    /// Probability that the allele is right.
    pub prob: f64,
}

/// Calls below this probability are filtered.
pub const MIN_CALL_PROB: f64 = 0.4;

/// Logistic model of the probability that an allele is right, from its supporting fragments per
/// haploid depth, its log-likelihood margin over alleles of other lengths, and its length in reads.
/// Fitted on HG002 chr19 and chr20.
fn call_probability(support: f64, margin: f64, len: f64) -> f64 {
    let z = -3.51 + 1.54 * (15.0 * support).ln_1p() + 0.28 * margin.max(0.0).ln_1p() - 1.21 * len.ln();
    1.0 / (1.0 + (-z).exp())
}

/// Longest repeat assembled as one locus.
pub const MAX_CORE: usize = 4000;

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
    let scores = &asm.scores;
    let n = loc.ref_win.len();
    let svs = asm.haps.each_ref().map(|h| extract_svs_from_haplotype(loc.ref_win, 0, n, h));
    let net = |v: &HapSv| v.alt_a.len() as i64 - v.ref_a.len() as i64;
    let same_allele = |a: &HapSv, b: &HapSv| {
        let (x, y) = (net(a), net(b));
        x.signum() == y.signum() && (x - y).abs() * 10 <= x.abs().max(y.abs()) && a.off.abs_diff(b.off) <= loc.core.1 - loc.core.0 + 50
    };
    let total = |h: &HapScore, i: usize| h.frag_l[i][0] + h.frag_l[i][1];
    let mut out: Vec<AssembledSv> = Vec::new();
    for side in 0..2 {
        let hap = &asm.haps[side];
        for sv in &svs[side] {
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
                    let rest = total(&reverted, i) + if hom { 0.0 } else { total(&scores[1 - side], i) };
                    total(&scores[side], i) > 20.0 * rest
                })
                .count();
            // Best explored pair without an allele of similar length
            let len_change = hap.len() as i64 - n as i64;
            let rival = asm
                .explored
                .iter()
                .filter(|(d, _)| !d.iter().any(|x| (x - len_change).abs() as f64 <= 0.3 * net(sv).abs() as f64))
                .map(|x| x.1)
                .fold(asm.explored[0].1, f64::max);
            let margin = asm.loglik - rival;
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
                repeat: Some(RepeatCall {
                    gt: if hom { "1/1" } else { "0/1" },
                    support,
                    margin,
                    prob: call_probability(support as f64 / hap_depth, margin, net(sv).abs() as f64 / profile.read_len as f64),
                }),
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
}
