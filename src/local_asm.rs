use crate::hts::{FastaReader, BAM_FMREVERSE, BAM_FREVERSE, BAM_FUNMAP};
use crate::repeat_asm::RepeatCall;
use crate::stats::SampleProfile;
use std::cmp::Ordering;
use std::collections::{BinaryHeap, HashMap, HashSet, VecDeque};
use std::hash::{BuildHasherDefault, Hash, Hasher};
use std::ops::Range;

// Fast non-cryptographic FxHasher (zero external dependencies)
#[derive(Default)]
pub(crate) struct FxHasher(u64);

impl Hasher for FxHasher {
    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.0 = (self.0.rotate_left(5) ^ (b as u64)).wrapping_mul(0x517cc1b727220a95);
        }
    }
    #[inline]
    fn write_u64(&mut self, i: u64) {
        self.0 = (self.0.rotate_left(5) ^ i).wrapping_mul(0x517cc1b727220a95);
    }
    #[inline]
    fn write_u32(&mut self, i: u32) {
        self.write_u64(i as u64);
    }
    #[inline]
    fn write_usize(&mut self, i: usize) {
        self.write_u64(i as u64);
    }
    #[inline]
    fn finish(&self) -> u64 {
        self.0
    }
}

pub(crate) type FxHashMap<K, V> = HashMap<K, V, BuildHasherDefault<FxHasher>>;
pub(crate) type FxHashSet<K> = HashSet<K, BuildHasherDefault<FxHasher>>;

/// Compact primary read buffered in the sliding window during sequential chunk scanning.
#[derive(Debug, Clone)]
pub struct LocalRead {
    pub pos: i64,
    pub ref_end: i64,
    pub isize: i32,
    pub mapq: u8,
    pub flag: u16,
    pub qhash: u64,
    /// Forward-strand sequence with low-quality bases masked to b'N'.
    pub seq: Vec<u8>,
}

impl LocalRead {
    #[inline]
    pub fn is_unmapped(&self) -> bool {
        (self.flag & BAM_FUNMAP) != 0
    }
}

/// Active assembly locus detected from soft-clips, CIGAR indels, split reads, or unmapped mates.
#[derive(Debug, Clone)]
pub struct ActiveLocus {
    pub start: i64,
    pub end: i64,
    pub has_right_clip: bool,
    pub has_left_clip: bool,
    pub max_mapq: u8,
    pub hq_frags: Vec<u64>,
    pub all_frags: Vec<u64>,
    /// Position the scan must pass before all reads of the assembly window are buffered.
    pub ready_at: i64,
}

impl ActiveLocus {
    pub fn new(pos: i64, mapq: u8, qhash: u64, is_right_clip: bool, is_left_clip: bool) -> Self {
        let mut hq = Vec::new();
        if mapq >= 15 {
            hq.push(qhash);
        }
        Self {
            start: pos,
            end: pos,
            has_right_clip: is_right_clip,
            has_left_clip: is_left_clip,
            max_mapq: mapq,
            hq_frags: hq,
            all_frags: vec![qhash],
            ready_at: 0,
        }
    }

    pub fn add_signal(
        &mut self,
        pos: i64,
        mapq: u8,
        qhash: u64,
        is_right_clip: bool,
        is_left_clip: bool,
    ) {
        if pos < self.start {
            self.start = pos;
        }
        if pos > self.end {
            self.end = pos;
        }
        self.has_right_clip |= is_right_clip;
        self.has_left_clip |= is_left_clip;
        if mapq > self.max_mapq {
            self.max_mapq = mapq;
        }
        if self.all_frags.len() < 128 && !self.all_frags.contains(&qhash) {
            self.all_frags.push(qhash);
        }
        if mapq >= 15 && self.hq_frags.len() < 128 && !self.hq_frags.contains(&qhash) {
            self.hq_frags.push(qhash);
        }
    }

    pub fn is_active(&self, profile: &SampleProfile) -> bool {
        let min_abn = ((profile.mean_depth * 0.12).round() as usize).clamp(3, 10);
        if self.max_mapq < 15 || self.all_frags.len() < min_abn {
            return false;
        }
        self.hq_frags.len() >= 2 || (self.hq_frags.len() >= 1 && self.all_frags.len() >= min_abn + 2)
    }
}

/// Sequence-resolved SV call assembled and haplotype-validated by the local DBG assembler.
#[derive(Debug, Clone)]
pub struct AssembledSv {
    pub tid: i32,
    pub pos: i64, // 0-based VCF anchor position (left-normalized)
    pub ref_seq: Vec<u8>,
    pub alt_seq: Vec<u8>,
    pub alt_frags: Vec<u64>,
    pub ref_frags: usize,
    pub max_mapq: u8,
    pub mean_mapq: f32,
    pub score_gain: i64,
    pub is_long_local_repeat_ins: bool,
    pub repeat: Option<RepeatCall>,
}

// ============================================================================
// 192-bit 2-bit K-mer (supports up to k = 95)
// ============================================================================

#[derive(Clone, Copy, PartialEq, Eq, Default)]
pub(crate) struct Kmer {
    w0: u64,
    w1: u64,
    w2: u64,
}

impl Kmer {
    #[inline]
    pub fn mix(&self) -> u64 {
        const K: u64 = 0x9e37_79b9_7f4a_7c15;
        ((self.w0.wrapping_mul(K) ^ self.w1).wrapping_mul(K) ^ self.w2).wrapping_mul(K) >> 32
    }
}

impl Hash for Kmer {
    #[inline]
    fn hash<H: Hasher>(&self, state: &mut H) {
        state.write_u64(self.w0);
        state.write_u64(self.w1);
        state.write_u64(self.w2);
    }
}

#[derive(Clone)]
pub(crate) struct KmerSpec {
    pub k: usize,
    m0: u64,
    m1: u64,
    m2: u64,
    top_word: u8,
    top_shift: u32,
}

impl KmerSpec {
    pub fn new(k: usize) -> Self {
        debug_assert!((1..=95).contains(&k));
        let bits = k * 2;
        let m0 = if bits >= 64 { u64::MAX } else { (1u64 << bits) - 1 };
        let m1 = if bits >= 128 {
            u64::MAX
        } else if bits > 64 {
            (1u64 << (bits - 64)) - 1
        } else {
            0
        };
        let m2 = if bits > 128 {
            (1u64 << (bits - 128)) - 1
        } else {
            0
        };
        let top_bit = (k - 1) * 2;
        let top_word = (top_bit / 64) as u8;
        let top_shift = (top_bit % 64) as u32;
        Self {
            k,
            m0,
            m1,
            m2,
            top_word,
            top_shift,
        }
    }

    #[inline(always)]
    pub fn push_right(&self, km: Kmer, base: u64) -> Kmer {
        let w2 = ((km.w2 << 2) | (km.w1 >> 62)) & self.m2;
        let w1 = ((km.w1 << 2) | (km.w0 >> 62)) & self.m1;
        let w0 = ((km.w0 << 2) | base) & self.m0;
        Kmer { w0, w1, w2 }
    }

    #[inline(always)]
    pub fn push_left(&self, km: Kmer, base: u64) -> Kmer {
        let mut w0 = (km.w0 >> 2) | ((km.w1 & 3) << 62);
        let mut w1 = (km.w1 >> 2) | ((km.w2 & 3) << 62);
        let mut w2 = km.w2 >> 2;
        match self.top_word {
            0 => w0 |= base << self.top_shift,
            1 => w1 |= base << self.top_shift,
            _ => w2 |= base << self.top_shift,
        }
        Kmer {
            w0: w0 & self.m0,
            w1: w1 & self.m1,
            w2: w2 & self.m2,
        }
    }

    #[inline(always)]
    pub fn last_base(km: Kmer) -> u8 {
        b"ACGT"[(km.w0 & 3) as usize]
    }

    #[inline(always)]
    pub fn first_code(&self, km: Kmer) -> usize {
        let w = [km.w0, km.w1, km.w2][self.top_word as usize];
        ((w >> self.top_shift) & 3) as usize
    }

    #[inline(always)]
    pub fn last_code(km: Kmer) -> usize {
        (km.w0 & 3) as usize
    }

    pub fn decode(&self, km: Kmer) -> Vec<u8> {
        (0..self.k)
            .rev()
            .map(|i| b"ACGT"[(([km.w0, km.w1, km.w2][i / 32] >> (2 * (i % 32))) & 3) as usize])
            .collect()
    }
}

#[inline(always)]
pub(crate) fn base_to_2bit(b: u8) -> Option<u64> {
    const CODES: [u8; 256] = {
        let mut codes = [4; 256];
        let mut i = 0;
        while i < 4 {
            codes[b"ACGT"[i] as usize] = i as u8;
            codes[b"acgt"[i] as usize] = i as u8;
            i += 1;
        }
        codes
    };
    let code = CODES[b as usize];
    (code < 4).then_some(code as u64)
}

/// K-mers of `seq` with their positions, skipping any that contain a non-ACGT base.
pub(crate) fn kmers_with_pos<'a>(seq: &'a [u8], spec: &'a KmerSpec) -> impl Iterator<Item = (usize, Kmer)> + 'a {
    let (mut km, mut run) = (Kmer::default(), 0usize);
    seq.iter().enumerate().filter_map(move |(i, &b)| {
        match base_to_2bit(b) {
            Some(code) => {
                km = spec.push_right(km, code);
                run += 1;
            }
            None => run = 0,
        }
        (run >= spec.k).then(|| (i + 1 - spec.k, km))
    })
}

// ============================================================================
// Compacted Unitig Graph & Best-First Non-Reference Path Search
// ============================================================================

struct Unitig {
    /// Bases added when traversing this unitig (for non-start unitigs: one base per k-mer).
    seq: Vec<u8>,
    min_cov: u16,
    sum_cov: u32,
    kmer_len: usize,
    is_ref: bool,
    edges: Vec<usize>,
}

impl Unitig {
    #[inline]
    fn mean_cov(&self) -> f32 {
        self.sum_cov as f32 / self.kmer_len.max(1) as f32
    }
}

#[derive(Clone, Eq, PartialEq)]
struct SearchState {
    min_cov: u16,
    mean_cov_q: i32,
    revisits: u8,
    has_novel: bool,
    uid: usize,
    seq_len: usize,
    path: Vec<usize>,
}

impl Ord for SearchState {
    fn cmp(&self, other: &Self) -> Ordering {
        self.min_cov
            .cmp(&other.min_cov)
            .then_with(|| other.revisits.cmp(&self.revisits))
            .then_with(|| self.mean_cov_q.cmp(&other.mean_cov_q))
            .then_with(|| other.seq_len.cmp(&self.seq_len))
    }
}

impl PartialOrd for SearchState {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

/// Result of DBG assembly at a single k-mer size.
struct KmerAsmResult {
    ref_start: usize,
    ref_end: usize,
    /// Alternative haplotype paths differing from `ref_span` by `>= 25bp` and containing
    /// at least one novel non-reference k-mer.
    alt_paths: Vec<Vec<u8>>,
    /// Highest-coverage non-SV paths (`|diff| < 25bp`) capturing SNPs and small indels.
    null_paths: Vec<Vec<u8>>,
    /// True if the anchored core graph is a simple linear reference path with no branches.
    is_trivial_ref: bool,
}

/// Try assembling alternative haplotype contigs spanning `ref_win` at k-mer size `k`.
fn assemble_paths_at_k(
    ref_win: &[u8],
    reads: &[&LocalRead],
    k: usize,
    min_kmer_cov: u16,
) -> Option<KmerAsmResult> {
    if ref_win.len() < k + 60 {
        return None;
    }
    let spec = KmerSpec::new(k);

    // 1. Count read k-mers
    let mut raw_counts: FxHashMap<Kmer, u16> = FxHashMap::default();
    raw_counts.reserve(reads.len() * 64);
    for r in reads {
        let mut km = Kmer::default();
        let mut run = 0usize;
        for &b in &r.seq {
            if let Some(code) = base_to_2bit(b) {
                km = spec.push_right(km, code);
                run += 1;
                if run >= k {
                    let e = raw_counts.entry(km).or_insert(0);
                    *e = e.saturating_add(1);
                }
            } else {
                km = Kmer::default();
                run = 0;
            }
        }
    }

    // Prune low-coverage k-mers
    let mut kmer_counts: FxHashMap<Kmer, u16> = FxHashMap::default();
    kmer_counts.reserve(raw_counts.len() / 2 + 16);
    for (km, cnt) in raw_counts {
        if cnt >= min_kmer_cov {
            kmer_counts.insert(km, cnt);
        }
    }
    if kmer_counts.len() < k {
        return None;
    }

    // 2. Find unique reference k-mers and pick highest-coverage left & right flank anchors
    let ref_kmers: Vec<(usize, Kmer)> = kmers_with_pos(ref_win, &spec).collect();
    let mut ref_freq: FxHashMap<Kmer, u16> = FxHashMap::default();
    for &(_, km) in &ref_kmers {
        *ref_freq.entry(km).or_insert(0) += 1;
    }

    let left_limit = (ref_win.len() / 3).min(180);
    let right_limit = ref_win.len().saturating_sub((ref_win.len() / 3).min(180) + k);
    if left_limit >= right_limit {
        return None;
    }

    let mut left_anchor: Option<(usize, Kmer, u16)> = None;
    for &(pos, km) in &ref_kmers {
        if pos > left_limit {
            break;
        }
        if ref_freq.get(&km).copied().unwrap_or(0) != 1 {
            continue;
        }
        if let Some(&cnt) = kmer_counts.get(&km) {
            let better = match left_anchor {
                None => true,
                Some((_, _, best_c)) => cnt > best_c,
            };
            if better {
                left_anchor = Some((pos, km, cnt));
            }
        }
    }

    let mut right_anchor: Option<(usize, Kmer, u16)> = None;
    for &(pos, km) in ref_kmers.iter().rev() {
        if pos < right_limit {
            break;
        }
        if ref_freq.get(&km).copied().unwrap_or(0) != 1 {
            continue;
        }
        if let Some(&cnt) = kmer_counts.get(&km) {
            let better = match right_anchor {
                None => true,
                Some((_, _, best_c)) => cnt > best_c,
            };
            if better {
                right_anchor = Some((pos, km, cnt));
            }
        }
    }

    let (start_pos, start_km, _) = left_anchor?;
    let (end_pos, end_km, _) = right_anchor?;
    if end_pos <= start_pos + k {
        return None;
    }
    let ref_end_idx = end_pos + k;
    let ref_span = ref_end_idx - start_pos;

    // 3. Forward BFS from start_km and backward BFS from end_km to prune dead ends & off-target reads
    const MAX_GRAPH_NODES: usize = 8000;
    let mut fwd_reach: FxHashSet<Kmer> = FxHashSet::default();
    let mut queue: VecDeque<Kmer> = VecDeque::new();
    fwd_reach.insert(start_km);
    queue.push_back(start_km);
    while let Some(u) = queue.pop_front() {
        if fwd_reach.len() > MAX_GRAPH_NODES {
            return None;
        }
        for b in 0..4u64 {
            let v = spec.push_right(u, b);
            if kmer_counts.contains_key(&v) && fwd_reach.insert(v) {
                queue.push_back(v);
            }
        }
    }
    if !fwd_reach.contains(&end_km) {
        return None;
    }

    let mut core: FxHashSet<Kmer> = FxHashSet::default();
    queue.clear();
    core.insert(end_km);
    queue.push_back(end_km);
    while let Some(v) = queue.pop_front() {
        for b in 0..4u64 {
            let u = spec.push_left(v, b);
            if fwd_reach.contains(&u) && core.insert(u) {
                queue.push_back(u);
            }
        }
    }
    if !core.contains(&start_km) {
        return None;
    }

    // 4. Compact maximal non-branching chains in `core` into unitigs
    // A k-mer starts a unitig if it is start_km, end_km, has in_deg != 1, or its sole predecessor
    // has out_deg != 1 or is end_km or start_km.
    let mut in_deg: FxHashMap<Kmer, u8> = FxHashMap::default();
    let mut out_deg: FxHashMap<Kmer, u8> = FxHashMap::default();
    in_deg.reserve(core.len());
    out_deg.reserve(core.len());
    for &u in &core {
        let mut od = 0u8;
        for b in 0..4u64 {
            let v = spec.push_right(u, b);
            if core.contains(&v) {
                od += 1;
                *in_deg.entry(v).or_insert(0) += 1;
            }
        }
        out_deg.insert(u, od);
    }

    let mut unitigs: Vec<Unitig> = Vec::new();
    let mut head_to_uid: FxHashMap<Kmer, usize> = FxHashMap::default();
    let mut tail_kmers: Vec<Kmer> = Vec::new();
    let mut visited_km: FxHashSet<Kmer> = FxHashSet::default();

    let is_unitig_start = |km: Kmer, in_d: &FxHashMap<Kmer, u8>, out_d: &FxHashMap<Kmer, u8>| -> bool {
        if km == start_km || km == end_km {
            return true;
        }
        if in_d.get(&km).copied().unwrap_or(0) != 1 {
            return true;
        }
        // Find its single predecessor in `core`
        for b in 0..4u64 {
            let p = spec.push_left(km, b);
            if core.contains(&p) {
                if p == start_km || p == end_km || out_d.get(&p).copied().unwrap_or(0) != 1 {
                    return true;
                }
                return false;
            }
        }
        true
    };

    // Build unitigs starting from every head node in deterministic k-mer order
    let mut heads: Vec<Kmer> = core
        .iter()
        .copied()
        .filter(|&km| is_unitig_start(km, &in_deg, &out_deg))
        .collect();
    heads.sort_by_key(|km| (km.w2, km.w1, km.w0));

    for head in heads {
        if visited_km.contains(&head) {
            continue;
        }
        let uid = unitigs.len();
        head_to_uid.insert(head, uid);

        let mut seq = Vec::new();
        let mut cur = head;
        let mut min_cov = u16::MAX;
        let mut sum_cov = 0u32;
        let mut kmer_len = 0usize;
        let mut all_ref = true;

        loop {
            visited_km.insert(cur);
            let c = kmer_counts.get(&cur).copied().unwrap_or(1);
            min_cov = min_cov.min(c);
            sum_cov += c as u32;
            kmer_len += 1;
            if !ref_freq.contains_key(&cur) {
                all_ref = false;
            }
            if cur == start_km {
                seq.extend_from_slice(&ref_win[start_pos..start_pos + k]);
            } else {
                seq.push(KmerSpec::last_base(cur));
            }
            // Stop after start_km or end_km (make them single-kmer sentinel unitigs)
            if cur == start_km || cur == end_km {
                break;
            }
            if out_deg.get(&cur).copied().unwrap_or(0) != 1 {
                break;
            }
            let mut nxt = None;
            for b in 0..4u64 {
                let v = spec.push_right(cur, b);
                if core.contains(&v) {
                    nxt = Some(v);
                    break;
                }
            }
            let v = match nxt {
                Some(x) => x,
                None => break,
            };
            if v == start_km
                || v == end_km
                || in_deg.get(&v).copied().unwrap_or(0) != 1
                || visited_km.contains(&v)
            {
                break;
            }
            cur = v;
        }

        tail_kmers.push(cur);
        unitigs.push(Unitig {
            seq,
            min_cov,
            sum_cov,
            kmer_len,
            is_ref: all_ref,
            edges: Vec::new(),
        });
    }

    // Wire unitig edges
    for (uid, &tail) in tail_kmers.iter().enumerate() {
        if tail == end_km {
            continue;
        }
        let mut edges = Vec::new();
        for b in 0..4u64 {
            let v = spec.push_right(tail, b);
            if let Some(&vid) = head_to_uid.get(&v) {
                edges.push(vid);
            }
        }
        edges.sort_by(|&a, &b| {
            unitigs[b]
                .min_cov
                .cmp(&unitigs[a].min_cov)
                .then_with(|| unitigs[b].sum_cov.cmp(&unitigs[a].sum_cov))
        });
        unitigs[uid].edges = edges;
    }

    let start_uid = *head_to_uid.get(&start_km)?;
    let end_uid = *head_to_uid.get(&end_km)?;

    // Fast-path: pure linear graph with no branches (start -> mid -> end)
    if unitigs.len() <= 3 && unitigs.iter().all(|u| u.edges.len() <= 1) {
        let mut cur = start_uid;
        let mut seq = Vec::with_capacity(ref_span);
        let mut has_novel = false;
        let mut steps = 0usize;
        loop {
            seq.extend_from_slice(&unitigs[cur].seq);
            has_novel |= !unitigs[cur].is_ref;
            if cur == end_uid || steps > 4 {
                break;
            }
            if let Some(&nxt) = unitigs[cur].edges.first() {
                cur = nxt;
                steps += 1;
            } else {
                break;
            }
        }
        if cur == end_uid {
            let diff = (seq.len() as isize - ref_span as isize).abs();
            if diff < 25 {
                return Some(KmerAsmResult {
                    ref_start: start_pos,
                    ref_end: ref_end_idx,
                    alt_paths: Vec::new(),
                    null_paths: vec![seq],
                    is_trivial_ref: true,
                });
            }
            return Some(KmerAsmResult {
                ref_start: start_pos,
                ref_end: ref_end_idx,
                alt_paths: if has_novel { vec![seq] } else { Vec::new() },
                null_paths: Vec::new(),
                is_trivial_ref: false,
            });
        }
    }

    // 5. Best-First K-paths search with (uid, seq_len) state pruning
    let min_path_len = ref_span.saturating_sub(1100).max(k + 10);
    let max_path_len = ref_span + 1100;
    const MAX_STATES: usize = 1800;
    const MAX_ALT_PATHS: usize = 10;
    const MAX_NULL_PATHS: usize = 6;

    let mut heap: BinaryHeap<SearchState> = BinaryHeap::new();
    let mut state_visits: FxHashMap<(usize, usize), u8> = FxHashMap::default();

    heap.push(SearchState {
        min_cov: unitigs[start_uid].min_cov,
        mean_cov_q: (unitigs[start_uid].mean_cov() * 100.0) as i32,
        revisits: 0,
        has_novel: !unitigs[start_uid].is_ref,
        uid: start_uid,
        seq_len: unitigs[start_uid].seq.len(),
        path: vec![start_uid],
    });

    let mut found_alt_lens: FxHashSet<usize> = FxHashSet::default();
    let mut found_alt_paths: Vec<Vec<u8>> = Vec::new();
    let mut found_null_lens: FxHashSet<usize> = FxHashSet::default();
    let mut found_null_paths: Vec<Vec<u8>> = Vec::new();
    let mut expanded = 0usize;

    while let Some(st) = heap.pop() {
        expanded += 1;
        if expanded > MAX_STATES || found_alt_paths.len() >= MAX_ALT_PATHS {
            break;
        }

        if st.uid == end_uid {
            if st.seq_len >= min_path_len && st.seq_len <= max_path_len {
                let diff = (st.seq_len as isize - ref_span as isize).abs();
                if diff >= 25 {
                    if st.has_novel && found_alt_lens.insert(st.seq_len) {
                        let mut seq = Vec::with_capacity(st.seq_len);
                        for &u in &st.path {
                            seq.extend_from_slice(&unitigs[u].seq);
                        }
                        found_alt_paths.push(seq);
                    }
                } else if found_null_paths.len() < MAX_NULL_PATHS
                    && st.revisits == 0
                    && found_null_lens.insert(st.seq_len)
                {
                    let mut seq = Vec::with_capacity(st.seq_len);
                    for &u in &st.path {
                        seq.extend_from_slice(&unitigs[u].seq);
                    }
                    found_null_paths.push(seq);
                }
            }
            continue;
        }

        let sv = state_visits.entry((st.uid, st.seq_len)).or_insert(0);
        if *sv >= 2 {
            continue;
        }
        *sv += 1;

        for &nxt in &unitigs[st.uid].edges {
            if nxt == start_uid {
                continue;
            }
            let nxt_u = &unitigs[nxt];
            let new_len = st.seq_len + nxt_u.seq.len();
            if new_len > max_path_len {
                continue;
            }
            let prev_visits = st.path.iter().filter(|&&x| x == nxt).count();
            if prev_visits > 0 {
                // Allow a single tandem-duplication cycle closed by a novel junction unitig (!is_ref)
                // with cycle_len >= 30bp.
                if prev_visits >= 2 || st.revisits >= 1 || unitigs[st.uid].is_ref {
                    continue;
                }
                let last_idx = st.path.iter().rposition(|&x| x == nxt).unwrap();
                let cycle_len: usize = st.path[last_idx..]
                    .iter()
                    .map(|&u| unitigs[u].seq.len())
                    .sum();
                if cycle_len < 30 {
                    continue;
                }
            }
            let new_revisits = st.revisits + if prev_visits > 0 { 1 } else { 0 };
            let new_min_cov = st.min_cov.min(nxt_u.min_cov);
            let mut new_path = st.path.clone();
            new_path.push(nxt);
            let nxt_mean_q = (nxt_u.mean_cov() * 100.0) as i32;
            let new_mean_q = (st.mean_cov_q + nxt_mean_q) / 2;
            heap.push(SearchState {
                min_cov: new_min_cov,
                mean_cov_q: new_mean_q,
                revisits: new_revisits,
                has_novel: st.has_novel || !nxt_u.is_ref,
                uid: nxt,
                seq_len: new_len,
                path: new_path,
            });
        }
    }

    Some(KmerAsmResult {
        ref_start: start_pos,
        ref_end: ref_end_idx,
        alt_paths: found_alt_paths,
        null_paths: found_null_paths,
        is_trivial_ref: false,
    })
}

// ============================================================================
// Two-Piece Convex Affine-Gap Global Alignment (Gotoh) + Left-Normalization
// ============================================================================

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum CigarOp {
    Match(usize),
    Ins(usize),
    Del(usize),
}

// Scaled integer scores (x4)
const MATCH: i32 = 8;
const MISMATCH: i32 = -20;
const Q1: i32 = 32; // short gap open
const E1: i32 = 8; // short gap ext
const Q2: i32 = 120; // long gap open
const E2: i32 = 1; // long gap ext

/// Whether the best alignment can gain or lose `MIN_SV_LEN` bases at one place: false if one with a
/// single gap of the length difference already scores more than any that does.
fn may_hold_sv_gap(a: &[u8], b: &[u8]) -> bool {
    let (long, short) = if a.len() > b.len() { (a, b) } else { (b, a) };
    let diff = long.len() - short.len();
    if diff >= MIN_SV_LEN {
        return true;
    }
    let gap = |len: usize| if len == 0 { 0 } else { (Q1 + E1 * len as i32).min(Q2 + E2 * len as i32) };
    // At least that much of `long` is then unmatched, and all but `diff` of it made up for by a gap in `long`
    let bound = MATCH * (long.len() as i32 - MIN_SV_LEN as i32) - gap(MIN_SV_LEN) - gap(MIN_SV_LEN - diff);
    // Mismatches with the gap at the end, then with it moved to the left base by base
    let mut mm = short.iter().zip(long).filter(|(x, y)| x != y).count() as i32;
    let mut fewest = mm;
    for i in (0..short.len()).rev() {
        mm += (short[i] != long[i + diff]) as i32 - (short[i] != long[i]) as i32;
        fewest = fewest.min(mm);
    }
    MATCH * short.len() as i32 + (MISMATCH - MATCH) * fewest - gap(diff) <= bound
}

/// Banded two-piece affine-gap global alignment of `ref_seq` (n) and `alt_seq` (m).
/// Uses a steep short-gap penalty and shallow long-gap penalty so 30–1000bp SV indels
/// remain consolidated as single clean indels rather than fracturing around random matches.
fn align_two_piece_gotoh(ref_seq: &[u8], alt_seq: &[u8]) -> Option<Vec<CigarOp>> {
    let n = ref_seq.len();
    let m = alt_seq.len();
    if n == 0 && m == 0 {
        return Some(Vec::new());
    }
    if n == 0 {
        return Some(vec![CigarOp::Ins(m)]);
    }
    if m == 0 {
        return Some(vec![CigarOp::Del(n)]);
    }
    if (n + 1) * (m.abs_diff(n) + 193) > 40_000_000 {
        return None;
    }

    const NEG_INF: i32 = i32::MIN / 4;
    const M: usize = 0;
    const I1: usize = 1;
    const D1: usize = 2;
    const I2: usize = 3;
    const D2: usize = 4;

    // Band around diagonals spanning 0..(m - n)
    let diff = m as isize - n as isize;
    let pad = 96isize;
    let d_lo = diff.min(0) - pad;
    let d_hi = diff.max(0) + pad;
    let band_w = (d_hi - d_lo + 1) as usize;

    let rows = n + 1;
    let cols = band_w;
    // Traceback: 5 states per cell packed into u8:
    // low 3 bits = source state for M (0=M,1=I1,2=D1,3=I2,4=D2)
    // bit 3 = I1 came from I1 (else M)
    // bit 4 = D1 came from D1 (else M)
    // bit 5 = I2 came from I2 (else M)
    // bit 6 = D2 came from D2 (else M)
    let mut tb = vec![0u8; rows * cols];

    // Scores of M, I1, D1, I2, D2 in the previous and the current row, with an unreachable cell at the end
    let mut prev = [(); 5].map(|_| vec![NEG_INF; cols + 1]);
    let mut cur = prev.clone();
    let mut flags = vec![0i32; cols];

    let j_to_c = |i: usize, j: usize| -> Option<usize> {
        let d = j as isize - i as isize;
        if d < d_lo || d > d_hi {
            None
        } else {
            Some((d - d_lo) as usize)
        }
    };

    // Row 0
    if let Some(c0) = j_to_c(0, 0) {
        prev[M][c0] = 0;
    }
    let j_end0 = (d_hi.min(m as isize)).max(0) as usize;
    for j in 1..=j_end0 {
        if let Some(c) = j_to_c(0, j) {
            prev[I1][c] = -(Q1 + E1 * j as i32);
            prev[I2][c] = -(Q2 + E2 * j as i32);
            tb[c] = if j > 1 { (1 << 3) | (1 << 5) } else { 0 };
        }
    }

    for i in 1..=n {
        cur.iter_mut().for_each(|v| v.fill(NEG_INF));
        let j_min = (i as isize + d_lo).max(0) as usize;
        let j_max = (i as isize + d_hi).min(m as isize).max(-1);
        if j_max < 0 {
            return None;
        }
        let rb = ref_seq[i - 1];
        let col = |j: usize| (j as isize - i as isize - d_lo) as usize;
        let (lo, end) = (col(j_min), col(j_max as usize) + 1);

        // Deletions and matches depend on the previous row only, so these loops are vectorized.
        // A deletion comes from the same query position, which is one column further in that row.
        let [m_cur, i1_cur, d1_cur, i2_cur, d2_cur] = &mut cur;
        let del = |open: i32, ext: i32, opened: &[i32], extended: &[i32], out: &mut [i32], flags: &mut [i32], bit: i32| {
            for (((o, f), &m), &d) in out.iter_mut().zip(flags).zip(opened).zip(extended) {
                let (from_m, from_d) = (m - open - ext, d - ext);
                *o = from_m.max(from_d);
                *f |= if from_d >= from_m { bit } else { 0 };
            }
        };
        let flags = &mut flags[lo..end];
        flags.fill(0);
        del(Q1, E1, &prev[M][lo + 1..=end], &prev[D1][lo + 1..=end], &mut d1_cur[lo..end], flags, 1 << 4);
        del(Q2, E2, &prev[M][lo + 1..=end], &prev[D2][lo + 1..=end], &mut d2_cur[lo..end], flags, 1 << 6);

        let skip = (j_min == 0) as usize; // no query base to match
        let from = lo + skip;
        let prev_rows = [M, I1, D1, I2, D2].map(|s| &prev[s][from..end]);
        let bases = &alt_seq[j_min + skip - 1..];
        for (c, ((out, f), &b)) in m_cur[from..end].iter_mut().zip(&mut flags[skip..]).zip(bases).enumerate() {
            let (mut best, mut src) = (prev_rows[0][c], 0);
            for s in 1..5 {
                let v = prev_rows[s][c];
                src = if v > best { s as i32 } else { src };
                best = best.max(v);
            }
            *out = best + if rb == b { MATCH } else { MISMATCH };
            *f |= src;
        }

        // Insertions run along the row
        for c in from.max(1)..end {
            let (m, i1, i2) = (m_cur[c - 1], i1_cur[c - 1] - E1, i2_cur[c - 1] - E2);
            let (open1, open2) = (m - Q1 - E1, m - Q2 - E2);
            i1_cur[c] = i1.max(open1);
            i2_cur[c] = i2.max(open2);
            flags[c - lo] |= ((i1 >= open1) as i32) << 3 | ((i2 >= open2) as i32) << 5;
        }
        for (t, &f) in tb[i * cols + lo..].iter_mut().zip(flags.iter()) {
            *t = f as u8;
        }
        std::mem::swap(&mut prev, &mut cur);
    }

    // Backtrack from (n, m)
    let c_end = j_to_c(n, m)?;
    let mut state = 0u8;
    for s in 1..5 {
        if prev[s][c_end] > prev[state as usize][c_end] {
            state = s as u8;
        }
    }

    let mut ops_rev: Vec<CigarOp> = Vec::new();
    let mut i = n;
    let mut j = m;
    while i > 0 || j > 0 {
        let c = j_to_c(i, j)?;
        let flags = tb[i * cols + c];
        match state {
            0 => {
                if i == 0 || j == 0 {
                    return None;
                }
                state = flags & 7;
                i -= 1;
                j -= 1;
                if let Some(CigarOp::Match(len)) = ops_rev.last_mut() {
                    *len += 1;
                } else {
                    ops_rev.push(CigarOp::Match(1));
                }
            }
            1 | 3 => {
                if j == 0 {
                    return None;
                }
                let stay = if state == 1 {
                    (flags & (1 << 3)) != 0
                } else {
                    (flags & (1 << 5)) != 0
                };
                if !stay {
                    state = 0;
                }
                j -= 1;
                if let Some(CigarOp::Ins(len)) = ops_rev.last_mut() {
                    *len += 1;
                } else {
                    ops_rev.push(CigarOp::Ins(1));
                }
            }
            2 | 4 => {
                if i == 0 {
                    return None;
                }
                let stay = if state == 2 {
                    (flags & (1 << 4)) != 0
                } else {
                    (flags & (1 << 6)) != 0
                };
                if !stay {
                    state = 0;
                }
                i -= 1;
                if let Some(CigarOp::Del(len)) = ops_rev.last_mut() {
                    *len += 1;
                } else {
                    ops_rev.push(CigarOp::Del(1));
                }
            }
            _ => return None,
        }
    }
    ops_rev.reverse();
    Some(ops_rev)
}

/// Left-normalize a VCF allele `(pos_in_ref_win, ref_allele, alt_allele)` against `ref_win`.
fn left_normalize(
    ref_win: &[u8],
    mut pos: usize,
    mut ref_a: Vec<u8>,
    mut alt_a: Vec<u8>,
) -> (usize, Vec<u8>, Vec<u8>) {
    // Trim common suffix while both > 1
    while ref_a.len() > 1 && alt_a.len() > 1 && ref_a.last() == alt_a.last() {
        ref_a.pop();
        alt_a.pop();
    }
    // Shift left while one allele is 1bp and last bases match
    while (ref_a.len() == 1 || alt_a.len() == 1) && ref_a.last() == alt_a.last() && pos > 0 {
        pos -= 1;
        let prev_b = ref_win[pos];
        ref_a.pop();
        alt_a.pop();
        ref_a.insert(0, prev_b);
        alt_a.insert(0, prev_b);
    }
    // Trim common prefix while both > 1
    while ref_a.len() > 1 && alt_a.len() > 1 && ref_a[0] == alt_a[0] {
        ref_a.remove(0);
        alt_a.remove(0);
        pos += 1;
    }
    (pos, ref_a, alt_a)
}

const MIN_SV_LEN: usize = 30;

/// An SV-sized difference between a haplotype and the reference window.
pub(crate) struct HapSv {
    pub off: usize,
    pub ref_a: Vec<u8>,
    pub alt_a: Vec<u8>,
    pub ref_range: Range<usize>,
    pub hap_range: Range<usize>,
}

/// Extract SV-sized indels (`|net| >= MIN_SV_LEN`) by aligning `alt_hap` against `ref_win[ref_start..ref_end]`.
/// Alleles are left-normalized within `ref_win`; ranges are as aligned.
pub(crate) fn extract_svs_from_haplotype(
    ref_win: &[u8],
    ref_start: usize,
    ref_end: usize,
    alt_hap: &[u8],
) -> Vec<HapSv> {
    let ref_sub = &ref_win[ref_start..ref_end];
    // Fast-path: trim exact common prefix and suffix
    let min_l = ref_sub.len().min(alt_hap.len());
    let mut pref = 0usize;
    while pref < min_l && ref_sub[pref] == alt_hap[pref] {
        pref += 1;
    }
    let mut r_end = ref_sub.len();
    let mut a_end = alt_hap.len();
    while r_end > pref && a_end > pref && ref_sub[r_end - 1] == alt_hap[a_end - 1] {
        r_end -= 1;
        a_end -= 1;
    }

    let ref_mid = &ref_sub[pref..r_end];
    let alt_mid = &alt_hap[pref..a_end];
    let base_off = ref_start + pref;

    let mut out = Vec::new();
    // Ranges are relative to the aligned middle part
    let make = |r: Range<usize>, a: Range<usize>| {
        let anchor = base_off + r.start - 1;
        let with_anchor = |s: &[u8]| [&ref_win[anchor..=anchor], s].concat();
        let (off, ref_a, alt_a) =
            left_normalize(ref_win, anchor, with_anchor(&ref_mid[r.clone()]), with_anchor(&alt_mid[a.clone()]));
        HapSv {
            off,
            ref_a,
            alt_a,
            ref_range: base_off + r.start..base_off + r.end,
            hap_range: pref + a.start..pref + a.end,
        }
    };
    if !may_hold_sv_gap(ref_mid, alt_mid) {
        return out;
    }
    // Simple exact indel fast path
    if ref_mid.is_empty() || alt_mid.is_empty() {
        if ref_mid.len().max(alt_mid.len()) >= MIN_SV_LEN && base_off > 0 {
            out.push(make(0..ref_mid.len(), 0..alt_mid.len()));
        }
        return out;
    }

    let ops = match align_two_piece_gotoh(ref_mid, alt_mid) {
        Some(o) => o,
        None => return out,
    };

    // Walk CIGAR ops, merging adjacent Del+Ins (or Ins+Del) if separated by <= 4bp of match
    let mut r_pos = 0usize;
    let mut a_pos = 0usize;
    let mut idx = 0usize;
    while idx < ops.len() {
        match ops[idx] {
            CigarOp::Match(l) => {
                r_pos += l;
                a_pos += l;
                idx += 1;
            }
            CigarOp::Ins(_) | CigarOp::Del(_) => {
                let r0 = r_pos;
                let a0 = a_pos;
                let mut end_idx = idx;
                while end_idx < ops.len() {
                    match ops[end_idx] {
                        CigarOp::Ins(l) => {
                            a_pos += l;
                            end_idx += 1;
                        }
                        CigarOp::Del(l) => {
                            r_pos += l;
                            end_idx += 1;
                        }
                        CigarOp::Match(l) if l <= 4 && end_idx + 1 < ops.len() => {
                            if !matches!(ops[end_idx + 1], CigarOp::Match(_)) {
                                r_pos += l;
                                a_pos += l;
                                end_idx += 1;
                            } else {
                                break;
                            }
                        }
                        _ => break,
                    }
                }
                let r_len = r_pos - r0;
                let a_len = a_pos - a0;
                let net = a_len.abs_diff(r_len);
                // Require SV-sized net indel and reject messy complex replacements
                if net >= MIN_SV_LEN && r_len.min(a_len) <= 30 && base_off + r0 > 0 {
                    out.push(make(r0..r_pos, a0..a_pos));
                }
                idx = end_idx;
            }
        }
    }
    out
}

// ============================================================================
// Read-to-Haplotype Validation (Seed + Local/Semi-Global Ungapped Scoring)
// ============================================================================

const SEED_K: usize = 15;
const SEED_MASK: u32 = (1u32 << (SEED_K * 2)) - 1;

/// Invoke `f(start_pos, seed_15mer)` for every valid 15-mer in `seq`.
#[inline]
fn for_each_seed(seq: &[u8], mut f: impl FnMut(usize, u32)) {
    let mut km = 0u32;
    let mut run = 0usize;
    for (i, &b) in seq.iter().enumerate() {
        if let Some(c) = base_to_2bit(b) {
            km = ((km << 2) | (c as u32)) & SEED_MASK;
            run += 1;
            if run >= SEED_K {
                f(i + 1 - SEED_K, km);
            }
        } else {
            km = 0;
            run = 0;
        }
    }
}

struct HapIndex {
    seq: Vec<u8>,
    /// 15-mer -> list of positions in `seq` (high cap so VNTRs/tandem repeats never drop copies)
    seeds: FxHashMap<u32, Vec<u16>>,
}

impl HapIndex {
    fn new(seq: Vec<u8>) -> Self {
        let mut seeds: FxHashMap<u32, Vec<u16>> = FxHashMap::default();
        seeds.reserve(seq.len());
        for_each_seed(&seq, |pos, km| {
            let entry = seeds.entry(km).or_default();
            if entry.len() < 64 {
                entry.push(pos as u16);
            }
        });
        Self { seq, seeds }
    }

    /// Collect candidate diagonals sorted by descending 15-mer seed vote count.
    fn top_diagonals(&self, read: &[u8]) -> Vec<(i32, u16)> {
        let rlen = read.len();
        if rlen < SEED_K {
            return Vec::new();
        }
        let mut diag_votes: Vec<(i32, u16)> = Vec::with_capacity(48);
        for_each_seed(read, |rpos, km| {
            if rpos % 5 == 0 || rpos + SEED_K == rlen {
                if let Some(hits) = self.seeds.get(&km) {
                    for &hpos in hits {
                        let d = hpos as i32 - rpos as i32;
                        if let Some(slot) = diag_votes.iter_mut().find(|x| x.0 == d) {
                            slot.1 += 1;
                        } else if diag_votes.len() < 96 {
                            diag_votes.push((d, 1));
                        }
                    }
                }
            }
        });
        diag_votes.sort_by(|a, b| b.1.cmp(&a.1));
        diag_votes
    }

    /// Best ungapped local alignment score (Kadane along candidate diagonals) of `read` on `self.seq`.
    /// Returns `(best_score, hap_start, hap_end)` where `[hap_start, hap_end)` is the aligned span on haplotype.
    fn score_read(&self, read: &[u8]) -> (i32, usize, usize) {
        let diag_votes = self.top_diagonals(read);
        if diag_votes.is_empty() {
            return (0, 0, 0);
        }

        let rlen = read.len();
        let mut best_score = 0i32;
        let mut best_hs = 0usize;
        let mut best_he = 0usize;
        let hlen = self.seq.len() as i32;

        // Evaluate top 16 candidate diagonals with Kadane local alignment (+2 match, -4 mismatch, 0 for N)
        for &(d, _) in diag_votes.iter().take(16) {
            let r_start = (-d).max(0) as usize;
            let r_end = (hlen - d).min(rlen as i32).max(0) as usize;
            if r_end <= r_start + 15 {
                continue;
            }
            let mut cur = 0i32;
            let mut cur_start = r_start;
            let mut diag_best = 0i32;
            let mut diag_s = r_start;
            let mut diag_e = r_start;
            for r_i in r_start..r_end {
                let h_i = (r_i as i32 + d) as usize;
                let rb = read[r_i];
                let hb = self.seq[h_i];
                let delta = if rb == b'N' || hb == b'N' {
                    0
                } else if rb == hb {
                    2
                } else {
                    -4
                };
                if cur + delta > 0 {
                    if cur == 0 {
                        cur_start = r_i;
                    }
                    cur += delta;
                    if cur > diag_best {
                        diag_best = cur;
                        diag_s = cur_start;
                        diag_e = r_i + 1;
                    }
                } else {
                    cur = 0;
                }
            }
            if diag_best > best_score {
                best_score = diag_best;
                best_hs = (diag_s as i32 + d) as usize;
                best_he = (diag_e as i32 + d) as usize;
            }
        }

        (best_score, best_hs, best_he)
    }

    /// Banded local Smith-Waterman alignment of `read` against `self.seq` around the top candidate
    /// diagonals (band `+-12bp`, match +2, mismatch -4, gap open -4, gap ext -1).
    /// Allows reads with small 1–12bp indels to align cleanly to the reference haplotype so they
    /// cannot falsely vote for a >=30bp SV, while >=30bp SVs cannot fit inside the `+-12bp` band.
    fn score_read_banded_small_indel(&self, read: &[u8]) -> i32 {
        let diag_votes = self.top_diagonals(read);
        if diag_votes.is_empty() {
            return 0;
        }
        let rlen = read.len();

        const BAND: isize = 12;
        const W: usize = (BAND * 2 + 1) as usize;
        const GAP_OPEN: i32 = 4;
        const GAP_EXT: i32 = 1;
        let hlen = self.seq.len() as isize;
        let mut best_overall = 0i32;

        // Deduplicate nearby diagonals within BAND so we don't re-align the same band
        let mut tried_diags: Vec<i32> = Vec::with_capacity(4);
        let mut m_prev = [0i32; W];
        let mut d_prev = [0i32; W];
        let mut m_cur = [0i32; W];
        let mut d_cur = [0i32; W];
        let mut i_cur = [0i32; W];

        for &(center_d, _) in &diag_votes {
            if tried_diags.iter().any(|&td| (td - center_d).abs() <= BAND as i32) {
                continue;
            }
            tried_diags.push(center_d);
            if tried_diags.len() > 4 {
                break;
            }

            m_prev.fill(0);
            d_prev.fill(i32::MIN / 4);
            let cd = center_d as isize;

            for r_i in 0..rlen {
                let rb = read[r_i];
                m_cur.fill(0);
                d_cur.fill(i32::MIN / 4);
                i_cur.fill(i32::MIN / 4);

                for c in 0..W {
                    let h_i = r_i as isize + cd + (c as isize - BAND);
                    if h_i < 0 || h_i >= hlen {
                        continue;
                    }
                    let hb = self.seq[h_i as usize];
                    let sub = if rb == b'N' || hb == b'N' {
                        0
                    } else if rb == hb {
                        2
                    } else {
                        -4
                    };

                    // Gap in haplotype (advance r_i, keep h_i -> prev col c+1)
                    let del_s = if c + 1 < W {
                        (m_prev[c + 1] - GAP_OPEN - GAP_EXT).max(d_prev[c + 1] - GAP_EXT)
                    } else {
                        i32::MIN / 4
                    };
                    d_cur[c] = del_s;

                    // Gap in read (keep r_i, advance h_i -> cur col c-1)
                    let ins_s = if c > 0 {
                        (m_cur[c - 1] - GAP_OPEN - GAP_EXT).max(i_cur[c - 1] - GAP_EXT)
                    } else {
                        i32::MIN / 4
                    };
                    i_cur[c] = ins_s;

                    let m_s = (m_prev[c] + sub).max(del_s).max(ins_s).max(0);
                    m_cur[c] = m_s;
                    if m_s > best_overall {
                        best_overall = m_s;
                    }
                }
                m_prev = m_cur;
                d_prev = d_cur;
            }
        }
        best_overall
    }
}

/// Check local read-pair insert size and inner-vs-flank read depth consistency for large
/// assembled deletions (`del_len >= max(160, 1.8 * isize_sd)`). Rejects repeat-shortcut
/// deletions that show NEITHER enlarged spanning insert sizes NOR an internal depth drop.
fn passes_large_del_consistency(
    del_start: i64,
    del_end: i64,
    reads: &[&LocalRead],
    profile: &SampleProfile,
) -> bool {
    let del_len = del_end - del_start;
    let min_check = (profile.isize_sd * 1.8).round().max(160.0) as i64;
    if del_len < min_check {
        return true;
    }

    let flank_w = 180i64;
    let l_s = del_start - flank_w;
    let l_e = del_start - 15;
    let r_s = del_end + 15;
    let r_e = del_end + flank_w;
    let in_s = del_start + 20;
    let in_e = del_end - 20;
    if in_e <= in_s + 20 {
        return true;
    }

    let mut flank_bases = 0i64;
    let mut inner_bases = 0i64;
    let mut enlarged_pairs = 0usize;
    let isz_thresh = (profile.isize_median + (del_len as f64) * 0.60)
        .max(profile.isize_median + profile.isize_sd * 2.2) as i64;

    for r in reads {
        if r.is_unmapped() {
            continue;
        }
        let ov_l = (r.ref_end.min(l_e) - r.pos.max(l_s)).max(0);
        let ov_r = (r.ref_end.min(r_e) - r.pos.max(r_s)).max(0);
        let ov_in = (r.ref_end.min(in_e) - r.pos.max(in_s)).max(0);
        flank_bases += ov_l + ov_r;
        inner_bases += ov_in;

        if r.isize > 0 && r.mapq >= 10 {
            let frag_s = r.pos;
            let frag_e = r.pos + r.isize as i64;
            if frag_s <= del_start && frag_e >= del_end && r.isize as i64 >= isz_thresh {
                enlarged_pairs += 1;
            }
        }
    }

    let flank_dp = flank_bases as f64 / (2 * (flank_w - 15)).max(1) as f64;
    let inner_dp = inner_bases as f64 / (in_e - in_s).max(1) as f64;
    if flank_dp < 5.0 {
        return true;
    }
    let dp_ratio = inner_dp / flank_dp;
    // Reject when there is NEITHER an internal depth drop NOR enlarged spanning insert-size pairs
    if dp_ratio > 0.85 && enlarged_pairs < 2 {
        return false;
    }
    true
}

/// Validate a candidate SV `(sv_off, ref_a, alt_a)` against `ref_win`, precomputed null
/// haplotype scores (`base_scores`), banded small-indel-tolerant `ref_idx`, and `reads`.
fn validate_sv_against_reads(
    tid: i32,
    win_start: i64,
    ref_win: &[u8],
    ref_idx: &HapIndex,
    base_scores: &[(i32, usize, usize)],
    sv_off: usize,
    ref_a: Vec<u8>,
    alt_a: Vec<u8>,
    reads: &[&LocalRead],
    frag_mapq: &FxHashMap<u64, u8>,
    profile: &SampleProfile,
) -> Option<AssembledSv> {
    if sv_off + ref_a.len() > ref_win.len() {
        return None;
    }

    // Build clean alt haplotype with ONLY this SV applied
    let mut alt_hap = Vec::with_capacity(ref_win.len() + alt_a.len());
    alt_hap.extend_from_slice(&ref_win[..sv_off]);
    alt_hap.extend_from_slice(&alt_a);
    alt_hap.extend_from_slice(&ref_win[sv_off + ref_a.len()..]);

    let alt_idx = HapIndex::new(alt_hap);

    // SV boundaries on ref_hap and alt_hap (after the 1bp anchor)
    let sv_ref_l = sv_off + 1;
    let sv_ref_r = sv_off + ref_a.len();
    let sv_alt_l = sv_off + 1;
    let sv_alt_r = sv_off + alt_a.len();
    let is_ins = alt_a.len() > ref_a.len();

    // For deletions, compute exact right-flank microhomology length `del_mh`:
    // a read only genuinely spans the deletion junction if it bridges BOTH sides of `del_mh`.
    let del_mh = if !is_ins {
        let deleted = &ref_a[1..];
        let right_flank = &ref_win[sv_ref_r..];
        deleted
            .iter()
            .zip(right_flank.iter())
            .take_while(|(a, b)| a == b)
            .count()
    } else {
        0
    };

    // Margin required for a read to strictly prefer one haplotype over all null haplotypes
    const MARGIN: i32 = 22;
    const SPAN_FLANK: usize = 10;

    // Per-fragment ALT evidence: (best_gain, crosses_left, crosses_right, has_fwd, has_rev)
    let mut alt_frag_info: FxHashMap<u64, (i32, bool, bool, bool, bool)> = FxHashMap::default();
    let mut ref_left_frags: FxHashSet<u64> = FxHashSet::default();
    let mut ref_right_frags: FxHashSet<u64> = FxHashSet::default();

    // For insertions, measure fraction of inserted 15-mers already present in the local reference window
    let ins_ref_shared = if is_ins && alt_a.len() >= SEED_K + 1 {
        let mut tot = 0usize;
        let mut shared = 0usize;
        for_each_seed(&alt_a[1..], |_, km| {
            tot += 1;
            if ref_idx.seeds.contains_key(&km) {
                shared += 1;
            }
        });
        if tot > 0 {
            shared as f32 / tot as f32
        } else {
            0.0
        }
    } else {
        0.0
    };

    for (ri, r) in reads.iter().enumerate() {
        let non_n = r.seq.iter().filter(|&&b| b != b'N').count();
        if non_n < 40 {
            continue;
        }
        // Require >= 60% of max possible alignment score (2 * non_n) on winning haplotype
        let min_good_score = ((non_n as i32) * 6 / 5).max(70);

        let (s_null, nhs, nhe) = base_scores[ri];
        let (s_alt, ahs, ahe) = alt_idx.score_read(&r.seq);

        if s_alt >= s_null + MARGIN && s_alt >= min_good_score {
            // Geometrically verify that the read actually bridges the deletion junction
            // (including any repeat microhomology `del_mh`) or overlaps the inserted sequence.
            let crosses_l = ahs + SPAN_FLANK <= sv_alt_l && ahe >= sv_alt_l + del_mh + SPAN_FLANK;
            let crosses_r = ahs + SPAN_FLANK <= sv_alt_r && ahe >= sv_alt_r + SPAN_FLANK;
            let overlaps_sv = if is_ins {
                let ov = ahe.min(sv_alt_r).saturating_sub(ahs.max(sv_alt_l));
                ov >= SPAN_FLANK
            } else {
                crosses_l
            };
            if overlaps_sv {
                // Re-score candidate ALT read with banded (+-12bp) small-indel-tolerant alignment
                // on `ref_hap`: eliminates false support from 1-12bp indels near repeats.
                let s_ref_banded = ref_idx.score_read_banded_small_indel(&r.seq);
                let s_null_strict = s_null.max(s_ref_banded);
                if s_alt >= s_null_strict + MARGIN {
                    let gain = s_alt - s_null_strict;
                    let is_rev = if r.is_unmapped() {
                        (r.flag & BAM_FMREVERSE) == 0
                    } else {
                        (r.flag & BAM_FREVERSE) != 0
                    };
                    let e = alt_frag_info
                        .entry(r.qhash)
                        .or_insert((0, false, false, false, false));
                    if gain > e.0 {
                        e.0 = gain;
                    }
                    e.1 |= crosses_l;
                    e.2 |= crosses_r;
                    if is_rev {
                        e.4 = true;
                    } else {
                        e.3 = true;
                    }
                }
            }
        } else if s_null >= s_alt + MARGIN && s_null >= min_good_score {
            if nhs + SPAN_FLANK <= sv_ref_l && nhe >= sv_ref_l + SPAN_FLANK {
                ref_left_frags.insert(r.qhash);
            }
            if nhs + SPAN_FLANK <= sv_ref_r && nhe >= sv_ref_r + SPAN_FLANK {
                ref_right_frags.insert(r.qhash);
            }
        }
    }

    // Remove conflicted fragments only when the mate genuinely spans the SV breakpoint on REF/null
    // (avoiding dropping real ALT fragments whose mate covers a nearby homozygous small indel).
    for qh in ref_left_frags.iter().chain(&ref_right_frags) {
        alt_frag_info.remove(qh);
    }

    let min_supp = profile.min_sr_support();
    if alt_frag_info.len() < min_supp {
        return None;
    }

    // Count junction-spanning and strand-balanced support across surviving fragments only
    let mut alt_left_span = 0usize;
    let mut alt_right_span = 0usize;
    let mut alt_fwd = 0usize;
    let mut alt_rev = 0usize;
    let mut score_gain = 0i64;
    for &(gain, cl, cr, fwd, rev) in alt_frag_info.values() {
        score_gain += gain as i64;
        if cl {
            alt_left_span += 1;
        }
        if cr {
            alt_right_span += 1;
        }
        if fwd {
            alt_fwd += 1;
        }
        if rev {
            alt_rev += 1;
        }
    }

    // Require strand balance (both forward and reverse supporting fragments) to reject strand-biased
    // sequencing artifacts.
    if alt_fwd == 0 || alt_rev == 0 {
        return None;
    }

    if is_ins {
        if ins_ref_shared < 0.50 {
            // Novel insertion: BOTH left (L|INS) and right (INS|R) junctions must have direct fragment support
            if alt_left_span < 2 || alt_right_span < 2 {
                return None;
            }
        } else if (alt_left_span + alt_right_span) < min_supp
            || (alt_left_span < 2 && alt_right_span < 2)
        {
            return None;
        }
    } else {
        if alt_left_span < min_supp {
            return None;
        }
        let del_s = win_start + sv_ref_l as i64;
        let del_e = win_start + sv_ref_r as i64;
        if !passes_large_del_consistency(del_s, del_e, reads, profile) {
            return None;
        }
    }

    let is_long_local_repeat_ins = is_ins
        && (alt_a.len() as i64 - ref_a.len() as i64) > profile.read_len
        && ins_ref_shared >= 0.50;

    let mut alt_frags: Vec<u64> = alt_frag_info.into_keys().collect();
    alt_frags.sort_unstable();

    let ref_frags = if is_ins {
        ref_left_frags.len().max(ref_right_frags.len())
    } else {
        (ref_left_frags.len() + ref_right_frags.len() + 1) / 2
    };

    let mut max_mapq = 0u8;
    let mut sum_mapq = 0u32;
    let mut hq_frags = 0usize;
    for &qh in &alt_frags {
        let mq = frag_mapq.get(&qh).copied().unwrap_or(0);
        if mq > max_mapq {
            max_mapq = mq;
        }
        if mq >= 20 {
            hq_frags += 1;
        }
        sum_mapq += mq as u32;
    }
    let mean_mapq = sum_mapq as f32 / alt_frags.len() as f32;
    if max_mapq < 20 || mean_mapq < 15.0 || hq_frags < 2 {
        return None;
    }

    Some(AssembledSv {
        tid,
        pos: win_start + sv_off as i64,
        ref_seq: ref_a,
        alt_seq: alt_a,
        alt_frags,
        ref_frags,
        max_mapq,
        mean_mapq,
        score_gain,
        is_long_local_repeat_ins,
        repeat: None,
    })
}

// ============================================================================
// Public Entry Point
// ============================================================================

fn has_repeat_kmers(seq: &[u8], k: usize) -> bool {
    if seq.len() <= k {
        return false;
    }
    let spec = KmerSpec::new(k);
    let mut seen: FxHashSet<Kmer> = FxHashSet::default();
    seen.reserve(seq.len());
    for (_, km) in kmers_with_pos(seq, &spec) {
        if !seen.insert(km) {
            return true;
        }
    }
    false
}

/// Assemble an active locus `[loc_start, loc_end]` from a pre-fetched reference window and local reads.
pub fn assemble_locus_with_ref(
    tid: i32,
    win_start: i64,
    ref_win: &[u8],
    reads: &[&LocalRead],
    profile: &SampleProfile,
) -> Vec<AssembledSv> {
    if ref_win.len() < 120 || reads.len() < 6 {
        return Vec::new();
    }
    let n_count = ref_win.iter().filter(|&&b| b == b'N').count();
    if n_count * 5 > ref_win.len() {
        return Vec::new();
    }

    let rlen = profile.read_len.max(70) as usize;
    let local_dp = (reads.len() * rlen) / ref_win.len().max(1);
    if local_dp as f64 > profile.max_local_depth() {
        return Vec::new();
    }

    let min_kmer_cov = ((local_dp as f64 * 0.06).round() as u16).clamp(2, 5);

    // Choose adaptive k-mer schedule scaled to sample read length
    let max_k = (rlen * 55 / 100).min(85);
    let k_small = 31usize.min(max_k);
    let k_med = 45usize.min(max_k);
    let k_large = 63usize.min(max_k);
    let k_xl = 81usize.min(max_k);

    let has_rep = has_repeat_kmers(ref_win, k_med);
    let raw_ks = if has_rep {
        [k_large, k_xl, k_med, k_small]
    } else {
        [k_med, k_large, k_small, 0]
    };
    let mut k_list: Vec<usize> = Vec::with_capacity(4);
    for k in raw_ks {
        if k >= 25 && k <= rlen.saturating_sub(25) && !k_list.contains(&k) {
            k_list.push(k);
        }
    }

    // Build shared ref index, ref scores, and per-fragment MAPQ table lazily
    let mut ref_idx_cache: Option<HapIndex> = None;
    let mut ref_scores_cache: Option<Vec<(i32, usize, usize)>> = None;
    let mut frag_mapq_cache: Option<FxHashMap<u64, u8>> = None;
    let has_long_abn = reads
        .iter()
        .any(|r| r.is_unmapped() || (r.ref_end - r.pos) + 25 < r.seq.len() as i64);

    for (ki, &k) in k_list.iter().enumerate() {
        let asm = match assemble_paths_at_k(ref_win, reads, k, min_kmer_cov) {
            Some(x) => x,
            None => continue,
        };
        if asm.alt_paths.is_empty() {
            // Skip remaining k-mer sizes when k=first assembled clean null path(s) with no SV
            // paths AND there are no long clips (>=25bp) or unmapped mates suggesting a gapped INS.
            if ki == 0 && !has_rep && !has_long_abn && (asm.is_trivial_ref || !asm.null_paths.is_empty()) {
                break;
            }
            continue;
        }

        let mut extracted: Vec<(usize, Vec<u8>, Vec<u8>)> = Vec::new();
        for alt_hap in &asm.alt_paths {
            let svs = extract_svs_from_haplotype(ref_win, asm.ref_start, asm.ref_end, alt_hap);
            for HapSv { off: sv_off, ref_a, alt_a, .. } in svs {
                let net = (alt_a.len() as i64 - ref_a.len() as i64).abs();
                if net < 30 {
                    continue;
                }
                let dup = extracted.iter().any(|(eo, er, ea)| {
                    eo.abs_diff(sv_off) <= 15
                        && ((ea.len() as i64 - er.len() as i64)
                            - (alt_a.len() as i64 - ref_a.len() as i64))
                            .abs()
                            <= 6
                });
                if !dup {
                    extracted.push((sv_off, ref_a, alt_a));
                }
            }
        }
        if extracted.is_empty() {
            continue;
        }

        let ref_idx = ref_idx_cache.get_or_insert_with(|| HapIndex::new(ref_win.to_vec()));
        let ref_scores = ref_scores_cache.get_or_insert_with(|| {
            reads.iter().map(|r| ref_idx.score_read(&r.seq)).collect()
        });
        let frag_mapq = frag_mapq_cache.get_or_insert_with(|| {
            let mut m: FxHashMap<u64, u8> = FxHashMap::default();
            for r in reads {
                let e = m.entry(r.qhash).or_insert(0);
                if r.mapq > *e {
                    *e = r.mapq;
                }
            }
            m
        });

        // Precompute best null haplotype score per read ONCE for this k (ref + non-SV paths)
        let mut base_scores = ref_scores.clone();
        for np in &asm.null_paths {
            if np.as_slice() == &ref_win[asm.ref_start..asm.ref_end] {
                continue;
            }
            let mut full = Vec::with_capacity(ref_win.len() + 32);
            full.extend_from_slice(&ref_win[..asm.ref_start]);
            full.extend_from_slice(np);
            full.extend_from_slice(&ref_win[asm.ref_end..]);
            let ni = HapIndex::new(full);
            for (ri, r) in reads.iter().enumerate() {
                let (sn, hs, he) = ni.score_read(&r.seq);
                if sn > base_scores[ri].0 {
                    base_scores[ri] = (sn, hs, he);
                }
            }
        }

        let mut validated: Vec<AssembledSv> = Vec::new();
        for (sv_off, ref_a, alt_a) in extracted {
            if let Some(asv) = validate_sv_against_reads(
                tid,
                win_start,
                ref_win,
                ref_idx,
                &base_scores,
                sv_off,
                ref_a,
                alt_a,
                reads,
                frag_mapq,
                profile,
            ) {
                validated.push(asv);
            }
        }

        if !validated.is_empty() {
            // Deduplicate competing assemblies of the same allele (e.g. different cycle counts
            // at a tandem repeat): keep the one with highest score_gain, breaking ties by
            // alt_frags.len(), then shortest indel (parsimony).
            validated.sort_by(|a, b| {
                b.score_gain
                    .cmp(&a.score_gain)
                    .then_with(|| b.alt_frags.len().cmp(&a.alt_frags.len()))
                    .then_with(|| {
                        (a.alt_seq.len() as i64 - a.ref_seq.len() as i64)
                            .abs()
                            .cmp(&(b.alt_seq.len() as i64 - b.ref_seq.len() as i64).abs())
                    })
            });
            let mut kept: Vec<AssembledSv> = Vec::new();
            for cand in validated {
                let c_ins = cand.alt_seq.len() > cand.ref_seq.len();
                let competes = kept.iter().any(|k| {
                    let k_ins = k.alt_seq.len() > k.ref_seq.len();
                    if k_ins != c_ins || (k.pos - cand.pos).abs() > 80 {
                        return false;
                    }
                    let shared = cand
                        .alt_frags
                        .iter()
                        .filter(|qh| k.alt_frags.binary_search(qh).is_ok())
                        .count();
                    shared * 2 >= cand.alt_frags.len().min(k.alt_frags.len())
                });
                if !competes {
                    kept.push(cand);
                }
            }
            return kept;
        }
    }

    Vec::new()
}

/// Assemble an active locus by fetching the reference window via `FastaReader`.
pub fn assemble_active_locus(
    tid: i32,
    chrom: &str,
    loc_start: i64,
    loc_end: i64,
    reads: &[&LocalRead],
    fasta: &FastaReader,
    profile: &SampleProfile,
) -> Vec<AssembledSv> {
    let flank = 300i64;
    let win_start = (loc_start - flank).max(0);
    let win_end = loc_end + flank;
    let ref_win = match fasta.fetch(chrom, win_start, win_end - 1) {
        Some(s) if s.len() >= 120 => s,
        _ => return Vec::new(),
    };
    assemble_locus_with_ref(tid, win_start, &ref_win, reads, profile)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn pseudo_dna(len: usize, seed: u64) -> Vec<u8> {
        let mut x = seed;
        let mut out = Vec::with_capacity(len);
        for _ in 0..len {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            out.push(b"ACGT"[((x >> 33) & 3) as usize]);
        }
        out
    }

    fn simulate_het_reads(ref_hap: &[u8], alt_hap: &[u8], read_len: usize, depth: usize) -> Vec<LocalRead> {
        let mut reads = Vec::new();
        let mut qh = 1u64;
        // Half reads from ref, half from alt, tiled evenly with jitter
        for (hap_idx, hap) in [ref_hap, alt_hap].iter().enumerate() {
            let n_reads = (hap.len() * (depth / 2)) / read_len;
            for i in 0..n_reads {
                let start = (i * (hap.len() - read_len)) / n_reads.max(1);
                let seq = hap[start..start + read_len].to_vec();
                let is_unmap = hap_idx == 1 && start > 220 && start + read_len < hap.len() - 220;
                reads.push(LocalRead {
                    pos: 1000 + start as i64,
                    ref_end: 1000 + (start + read_len) as i64,
                    isize: 400,
                    mapq: if is_unmap { 60 } else { 60 },
                    flag: if i % 2 == 0 { 0 } else { BAM_FREVERSE },
                    qhash: qh,
                    seq,
                });
                qh += 1;
            }
        }
        reads
    }

    #[test]
    fn test_sv_gap_bound_agrees_with_alignment() {
        let mut skipped = 0;
        for seed in 0..300u64 {
            // A tandem repeat with a few substitutions, against itself with a small and maybe a large edit
            let mut a = [pseudo_dna(60, seed), pseudo_dna(17, seed + 1).repeat(12), pseudo_dna(60, seed + 2)].concat();
            let at = |n: u64, len: usize| (pseudo_dna(4, seed * 31 + n).iter().fold(0, |h, &b| h * 7 + b as usize)) % len;
            for n in 0..4 {
                let i = at(n, a.len());
                a[i] = b'A';
            }
            let mut b = a.clone();
            for n in 0..seed % 25 {
                let i = at(10 + n, b.len());
                b[i] = b'C';
            }
            let i = at(5, 200);
            b.drain(i..i + at(6, 20));
            if seed % 3 == 0 {
                let i = at(7, 200);
                b.splice(i..i, pseudo_dna(20 + at(8, 25), seed + 3));
            }
            for (x, y) in [(&a, &b), (&b, &a)] {
                if !may_hold_sv_gap(x, y) {
                    skipped += 1;
                    let ops = align_two_piece_gotoh(x, y).unwrap();
                    let ins: usize = ops.iter().map(|o| if let CigarOp::Ins(l) = o { *l } else { 0 }).sum();
                    let del: usize = ops.iter().map(|o| if let CigarOp::Del(l) = o { *l } else { 0 }).sum();
                    assert!(ins.max(del) < MIN_SV_LEN, "seed {seed}: {ins} {del}");
                }
            }
        }
        assert!((100..500).contains(&skipped), "{skipped}");
    }

    #[test]
    fn test_kmer_push_right_left_inverse() {
        let dna = pseudo_dna(200, 42);
        for k in [31usize, 45, 63, 75, 85] {
            let spec = KmerSpec::new(k);
            let kms: Vec<_> = kmers_with_pos(&dna, &spec).collect();
            assert_eq!(kms.len(), dna.len() - k + 1);
            for w in kms.windows(2) {
                let first_base = base_to_2bit(dna[w[0].0]).unwrap();
                let back = spec.push_left(w[1].1, first_base);
                assert_eq!(back == w[0].1, true, "push_left failed for k={}", k);
            }
        }
    }

    #[test]
    fn test_assemble_100bp_deletion() {
        let left = pseudo_dna(350, 101);
        let del_seq = pseudo_dna(100, 202);
        let right = pseudo_dna(350, 303);

        let mut ref_win = Vec::new();
        ref_win.extend_from_slice(&left);
        ref_win.extend_from_slice(&del_seq);
        ref_win.extend_from_slice(&right);

        let mut alt_hap = Vec::new();
        alt_hap.extend_from_slice(&left);
        alt_hap.extend_from_slice(&right);

        let reads = simulate_het_reads(&ref_win, &alt_hap, 150, 30);
        let read_refs: Vec<&LocalRead> = reads.iter().collect();
        let profile = SampleProfile::default();

        let svs = assemble_locus_with_ref(0, 1000, &ref_win, &read_refs, &profile);
        assert_eq!(svs.len(), 1, "expected 1 assembled DEL, got {:?}", svs.len());
        let sv = &svs[0];
        let net = sv.alt_seq.len() as i64 - sv.ref_seq.len() as i64;
        assert_eq!(net, -100);
        assert!(sv.pos >= 1345 && sv.pos <= 1351, "unexpected pos {}", sv.pos);
        assert!(sv.alt_frags.len() >= 5);
    }

    #[test]
    fn test_assemble_120bp_novel_insertion() {
        let left = pseudo_dna(350, 404);
        let ins_seq = pseudo_dna(120, 505);
        let right = pseudo_dna(350, 606);

        let mut ref_win = Vec::new();
        ref_win.extend_from_slice(&left);
        ref_win.extend_from_slice(&right);

        let mut alt_hap = Vec::new();
        alt_hap.extend_from_slice(&left);
        alt_hap.extend_from_slice(&ins_seq);
        alt_hap.extend_from_slice(&right);

        let reads = simulate_het_reads(&ref_win, &alt_hap, 150, 30);
        let read_refs: Vec<&LocalRead> = reads.iter().collect();
        let profile = SampleProfile::default();

        let svs = assemble_locus_with_ref(0, 2000, &ref_win, &read_refs, &profile);
        assert_eq!(svs.len(), 1, "expected 1 assembled INS, got {:?}", svs.len());
        let sv = &svs[0];
        let net = sv.alt_seq.len() as i64 - sv.ref_seq.len() as i64;
        assert_eq!(net, 120);
        assert_eq!(sv.ref_seq.len(), 1);
        assert_eq!(&sv.alt_seq[1..], ins_seq.as_slice());
        assert!(sv.alt_frags.len() >= 5);
    }

    #[test]
    fn test_assemble_150bp_tandem_repeat_insertion() {
        let left = pseudo_dna(350, 707);
        let unit = pseudo_dna(150, 808); // 150bp tandem repeat unit (e.g., VNTR / tandem dup)
        let right = pseudo_dna(350, 909);

        // Reference has 1 copy of the 150bp repeat; alt haplotype has 2 copies (+150bp tandem repeat INS)
        let mut ref_win = Vec::new();
        ref_win.extend_from_slice(&left);
        ref_win.extend_from_slice(&unit);
        ref_win.extend_from_slice(&right);

        let mut alt_hap = Vec::new();
        alt_hap.extend_from_slice(&left);
        alt_hap.extend_from_slice(&unit);
        alt_hap.extend_from_slice(&unit);
        alt_hap.extend_from_slice(&right);

        let reads = simulate_het_reads(&ref_win, &alt_hap, 150, 36);
        let read_refs: Vec<&LocalRead> = reads.iter().collect();
        let profile = SampleProfile::default();

        let svs = assemble_locus_with_ref(0, 3000, &ref_win, &read_refs, &profile);
        assert_eq!(svs.len(), 1, "expected 1 assembled tandem-repeat INS, got {}", svs.len());
        let sv = &svs[0];
        let net = sv.alt_seq.len() as i64 - sv.ref_seq.len() as i64;
        assert_eq!(net, 150, "expected +150bp tandem repeat INS, got {}", net);
        assert!(sv.alt_frags.len() >= 4);
    }

    #[test]
    fn test_small_indel_near_repeat_not_false_sv() {
        // Homozygous 3bp deletion right next to a 200bp duplicated block must NOT produce a fake SV!
        let left = pseudo_dna(250, 1111);
        let rep = pseudo_dna(80, 2222);
        let mid = pseudo_dna(150, 3333);
        let right = pseudo_dna(250, 4444);

        let mut ref_win = Vec::new();
        ref_win.extend_from_slice(&left);
        ref_win.extend_from_slice(&rep);
        ref_win.extend_from_slice(&mid);
        ref_win.extend_from_slice(&rep);
        ref_win.extend_from_slice(&right);

        // True sample has only a 3bp deletion in `mid`, NO SV
        let mut true_hap = Vec::new();
        true_hap.extend_from_slice(&left);
        true_hap.extend_from_slice(&rep);
        true_hap.extend_from_slice(&mid[..50]);
        true_hap.extend_from_slice(&mid[53..]);
        true_hap.extend_from_slice(&rep);
        true_hap.extend_from_slice(&right);

        let reads = simulate_het_reads(&true_hap, &true_hap, 150, 30);
        let read_refs: Vec<&LocalRead> = reads.iter().collect();
        let profile = SampleProfile::default();

        let svs = assemble_locus_with_ref(0, 5000, &ref_win, &read_refs, &profile);
        assert!(svs.is_empty(), "expected 0 SVs for a 3bp deletion near repeat, got {:?}", svs.len());
    }
}
