use crate::assemble::{assemble_opposing_clip_indels, build_ins_consensus};
use crate::evidence::{ChunkEvidence, Dir, DiscPair, IndelEv, SplitEv};
use crate::hts::{revcomp, FastaReader};
use crate::repeat_asm::{repeat_interval, RepeatCall, MAX_CORE};
use crate::stats::SampleProfile;
use std::cmp::Reverse;
use std::collections::BinaryHeap;

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Default)]
pub enum SvType {
    #[default]
    Del,
    Ins,
    Dup,
    Inv,
    Bnd,
}

impl SvType {
    pub fn as_str(&self) -> &'static str {
        match self {
            SvType::Del => "DEL",
            SvType::Ins => "INS",
            SvType::Dup => "DUP",
            SvType::Inv => "INV",
            SvType::Bnd => "BND",
        }
    }
}

#[derive(Debug, Clone)]
pub struct SvCandidate {
    pub tid1: i32,
    pub pos1: i64, // 0-based
    pub dir1: Dir,
    pub tid2: i32,
    pub pos2: i64, // 0-based
    pub dir2: Dir,
    pub svtype: SvType,
    pub svlen: i64,
    pub ref_seq: Vec<u8>,
    pub alt_seq: Vec<u8>,
    pub ins_seq: Vec<u8>, // junction-inserted sequence preserved on BND/DEL/DUP/INV splits
    pub sr_count: usize,
    pub pe_count: usize,
    pub cigar_count: usize,
    pub clip_count: usize,
    pub asm_count: usize,
    pub asm_ref_count: usize,
    pub asm_validated: bool,
    pub is_long_local_repeat_ins: bool,
    /// Genotype set by the mate-recruiting insertion caller, which sees both junctions.
    pub recruited_gt: Option<&'static str>,
    /// Set when the allele comes from diploid repeat assembly.
    pub repeat: Option<RepeatCall>,
    pub fwd_sr: usize,
    pub rev_sr: usize,
    pub both_hi_mapq_sr: usize, // splits with min(a.mapq, b.mapq) >= 25
    pub sr_xa_count: usize,
    pub pe_xa_count: usize,
    pub frags: Vec<u64>, // sorted deduplicated fragment qname hashes
    pub max_mapq: u8,
    pub mean_mapq: f32,
    pub imprecise: bool,
    // Filled during filtering/genotyping:
    pub local_dp: usize,
    pub ref_reads: usize,
    pub vaf: f32,
    pub gt: &'static str,
    pub filter: &'static str,
}

impl Default for SvCandidate {
    fn default() -> Self {
        Self {
            tid1: 0,
            pos1: 0,
            dir1: Dir::Plus,
            tid2: 0,
            pos2: 0,
            dir2: Dir::Minus,
            svtype: SvType::Del,
            svlen: 0,
            ref_seq: Vec::new(),
            alt_seq: Vec::new(),
            ins_seq: Vec::new(),
            sr_count: 0,
            pe_count: 0,
            cigar_count: 0,
            clip_count: 0,
            asm_count: 0,
            asm_ref_count: 0,
            asm_validated: false,
            is_long_local_repeat_ins: false,
            recruited_gt: None,
            repeat: None,
            fwd_sr: 0,
            rev_sr: 0,
            both_hi_mapq_sr: 0,
            sr_xa_count: 0,
            pe_xa_count: 0,
            frags: Vec::new(),
            max_mapq: 0,
            mean_mapq: 0.0,
            imprecise: false,
            local_dp: 0,
            ref_reads: 0,
            vaf: 0.0,
            gt: "0/1",
            filter: "PASS",
        }
    }
}

impl SvCandidate {
    pub fn total_support(&self) -> usize {
        if !self.frags.is_empty() {
            self.frags.len()
        } else {
            self.sr_count + self.cigar_count + self.pe_count + (self.clip_count / 2)
        }
    }

    pub fn exact_support(&self) -> usize {
        (self.sr_count + self.cigar_count + (self.clip_count / 2)).max(self.asm_count)
    }

    fn merge_frags(&mut self, other: &[u64]) {
        self.frags.extend_from_slice(other);
        self.frags.sort_unstable();
        self.frags.dedup();
    }
}

fn dedup_hashes(iter: impl Iterator<Item = u64>) -> Vec<u64> {
    let mut v: Vec<u64> = iter.collect();
    v.sort_unstable();
    v.dedup();
    v
}

fn median_i64(vals: &mut [i64]) -> i64 {
    vals.sort_unstable();
    vals[vals.len() / 2]
}

fn cluster_indels(indels: &mut [IndelEv]) -> Vec<SvCandidate> {
    if indels.is_empty() {
        return Vec::new();
    }
    indels.sort_by_key(|e| (e.is_ins, e.pos, e.len));
    let mut out = Vec::new();
    let mut used = vec![false; indels.len()];

    for i in 0..indels.len() {
        if used[i] {
            continue;
        }
        used[i] = true;
        let seed = &indels[i];
        let mut group = vec![i];
        let mut max_pos = seed.pos;

        for j in (i + 1)..indels.len() {
            if used[j] {
                continue;
            }
            let e = &indels[j];
            if e.is_ins != seed.is_ins || e.pos - max_pos > 40 {
                break;
            }
            let tol = (seed.len / 4).max(15);
            if (e.len - seed.len).abs() <= tol {
                used[j] = true;
                max_pos = max_pos.max(e.pos);
                group.push(j);
            }
        }

        let frags = dedup_hashes(group.iter().map(|&k| indels[k].qhash));
        if frags.len() < 2 {
            continue;
        }
        let mut poses: Vec<i64> = group.iter().map(|&k| indels[k].pos).collect();
        let mut lens: Vec<i64> = group.iter().map(|&k| indels[k].len).collect();
        let pos = median_i64(&mut poses);
        let len = median_i64(&mut lens);
        let max_mapq = group.iter().map(|&k| indels[k].mapq).max().unwrap_or(0);
        let mean_mapq =
            group.iter().map(|&k| indels[k].mapq as f32).sum::<f32>() / group.len() as f32;

        if seed.is_ins {
            let seqs: Vec<&[u8]> = group.iter().map(|&k| indels[k].seq.as_slice()).collect();
            let cons = build_ins_consensus(&seqs);
            if cons.len() < 25 {
                continue;
            }
            out.push(SvCandidate {
                tid1: seed.tid,
                pos1: pos,
                tid2: seed.tid,
                pos2: pos + 1,
                svtype: SvType::Ins,
                svlen: cons.len() as i64,
                alt_seq: cons,
                cigar_count: frags.len(),
                frags,
                max_mapq,
                mean_mapq,
                ..Default::default()
            });
        } else {
            out.push(SvCandidate {
                tid1: seed.tid,
                pos1: pos,
                tid2: seed.tid,
                pos2: pos + len + 1,
                svtype: SvType::Del,
                svlen: -len,
                cigar_count: frags.len(),
                frags,
                max_mapq,
                mean_mapq,
                ..Default::default()
            });
        }
    }
    out
}

pub fn cluster_splits(splits: &mut [SplitEv]) -> Vec<SvCandidate> {
    if splits.is_empty() {
        return Vec::new();
    }
    splits.sort_by_key(|s| (s.tid1, s.tid2, s.dir1, s.dir2, s.pos1, s.pos2));
    let mut out = Vec::new();
    let mut used = vec![false; splits.len()];
    let tol = 30i64;

    for i in 0..splits.len() {
        if used[i] {
            continue;
        }
        used[i] = true;
        let s0 = &splits[i];
        let mut group = vec![i];
        let mut max_p1 = s0.pos1;

        for j in (i + 1)..splits.len() {
            if used[j] {
                continue;
            }
            let s = &splits[j];
            if s.tid1 != s0.tid1 || s.tid2 != s0.tid2 || s.dir1 != s0.dir1 || s.dir2 != s0.dir2 {
                break;
            }
            if s.pos1 - max_p1 > tol {
                break;
            }
            if (s.pos2 - s0.pos2).abs() <= tol {
                used[j] = true;
                max_p1 = max_p1.max(s.pos1);
                group.push(j);
            }
        }

        let frags = dedup_hashes(group.iter().map(|&k| splits[k].qhash));
        let mut p1s: Vec<i64> = group.iter().map(|&k| splits[k].pos1).collect();
        let mut p2s: Vec<i64> = group.iter().map(|&k| splits[k].pos2).collect();
        let pos1 = median_i64(&mut p1s);
        let pos2 = median_i64(&mut p2s);
        let max_mapq = group.iter().map(|&k| splits[k].mapq).max().unwrap_or(0);
        let mean_mapq =
            group.iter().map(|&k| splits[k].mapq as f32).sum::<f32>() / group.len() as f32;
        let fwd_sr = group.iter().filter(|&&k| !splits[k].is_rev).count();
        let rev_sr = group.len() - fwd_sr;
        let both_hi_mapq_sr = dedup_hashes(
            group.iter().filter(|&&k| splits[k].mapq >= 25).map(|&k| splits[k].qhash),
        )
        .len();
        let sr_xa_count = dedup_hashes(
            group.iter().filter(|&&k| splits[k].has_xa).map(|&k| splits[k].qhash),
        )
        .len();

        let ins_seqs: Vec<&[u8]> = group
            .iter()
            .filter(|&&k| !splits[k].ins_seq.is_empty())
            .map(|&k| splits[k].ins_seq.as_slice())
            .collect();
        let ins_cons = if ins_seqs.len() * 2 >= group.len() && !ins_seqs.is_empty() {
            build_ins_consensus(&ins_seqs)
        } else {
            Vec::new()
        };

        let (svtype, svlen) = if s0.tid1 != s0.tid2 {
            (SvType::Bnd, 0)
        } else if s0.dir1 == Dir::Plus && s0.dir2 == Dir::Minus {
            let del_len = pos2 - pos1 - 1;
            if ins_cons.len() as i64 >= 25 && del_len.abs() < 25 {
                (SvType::Ins, ins_cons.len() as i64)
            } else if del_len >= 25 {
                (SvType::Del, -del_len)
            } else {
                continue;
            }
        } else if s0.dir1 == Dir::Minus && s0.dir2 == Dir::Plus {
            let dup_len = pos2 - pos1 + 1;
            if dup_len < 30 {
                continue;
            }
            (SvType::Dup, dup_len)
        } else {
            if (pos2 - pos1).abs() < 50 {
                continue;
            }
            (SvType::Inv, 0)
        };

        out.push(SvCandidate {
            tid1: s0.tid1,
            pos1,
            dir1: s0.dir1,
            tid2: s0.tid2,
            pos2,
            dir2: s0.dir2,
            svtype,
            svlen,
            alt_seq: if svtype == SvType::Ins { ins_cons.clone() } else { Vec::new() },
            ins_seq: if svtype != SvType::Ins { ins_cons } else { Vec::new() },
            sr_count: frags.len(),
            fwd_sr,
            rev_sr,
            both_hi_mapq_sr,
            sr_xa_count,
            frags,
            max_mapq,
            mean_mapq,
            ..Default::default()
        });
    }
    out
}

pub fn cluster_pairs_and_merge(
    pairs: &mut [DiscPair],
    sr_cands: &mut Vec<SvCandidate>,
    profile: &SampleProfile,
) {
    if pairs.is_empty() {
        return;
    }
    pairs.sort_by_key(|p| (p.tid1, p.tid2, p.dir1, p.dir2, p.pos1, p.pos2));
    // Sort sr_cands by (tid1, pos1) so we can binary-search matching candidates in O(log N)
    sr_cands.sort_by_key(|c| (c.tid1, c.pos1));
    let tol = profile.isize_max.max(600);
    let mut used = vec![false; pairs.len()];
    let mut new_pe_cands: Vec<SvCandidate> = Vec::new();

    for i in 0..pairs.len() {
        if used[i] {
            continue;
        }
        used[i] = true;
        let p0 = &pairs[i];
        let mut group = vec![i];
        let mut max_p1 = p0.pos1;

        for j in (i + 1)..pairs.len() {
            if used[j] {
                continue;
            }
            let p = &pairs[j];
            if p.tid1 != p0.tid1 || p.tid2 != p0.tid2 || p.dir1 != p0.dir1 || p.dir2 != p0.dir2 {
                break;
            }
            if p.pos1 - max_p1 > tol {
                break;
            }
            if (p.pos2 - p0.pos2).abs() <= tol {
                used[j] = true;
                max_p1 = max_p1.max(p.pos1);
                group.push(j);
            }
        }

        let frags = dedup_hashes(group.iter().map(|&k| pairs[k].qhash));
        if frags.len() < 2 {
            continue;
        }

        let est_p1 = if p0.dir1 == Dir::Plus {
            group.iter().map(|&k| pairs[k].pos1).max().unwrap()
        } else {
            group.iter().map(|&k| pairs[k].pos1).min().unwrap()
        };
        let est_p2 = if p0.dir2 == Dir::Plus {
            group.iter().map(|&k| pairs[k].pos2).max().unwrap()
        } else {
            group.iter().map(|&k| pairs[k].pos2).min().unwrap()
        };
        let max_mapq = group.iter().map(|&k| pairs[k].mapq).max().unwrap_or(0);
        let mean_mapq =
            group.iter().map(|&k| pairs[k].mapq as f32).sum::<f32>() / group.len() as f32;
        let pe_xa_count = dedup_hashes(
            group.iter().filter(|&&k| pairs[k].has_xa).map(|&k| pairs[k].qhash),
        )
        .len();

        // Expected SV type of this discordant pair cluster
        let pair_svtype = if p0.tid1 != p0.tid2 {
            SvType::Bnd
        } else if p0.dir1 == Dir::Plus && p0.dir2 == Dir::Minus {
            SvType::Del
        } else if p0.dir1 == Dir::Minus && p0.dir2 == Dir::Plus {
            SvType::Dup
        } else {
            SvType::Inv
        };

        // Binary-search sr_cands for the BEST compatible candidate (highest sr_count, then nearest)
        let lo = sr_cands.partition_point(|c| (c.tid1, c.pos1) < (p0.tid1, est_p1 - tol));
        let mut best_idx: Option<usize> = None;
        let mut best_key = (0usize, i64::MIN); // (sr_count, -dist)
        for idx in lo..sr_cands.len() {
            let c = &sr_cands[idx];
            if c.tid1 != p0.tid1 || c.pos1 > est_p1 + tol {
                break;
            }
            if c.tid2 != p0.tid2
                || c.dir1 != p0.dir1
                || c.dir2 != p0.dir2
                || c.svtype != pair_svtype
            {
                continue;
            }
            let d1 = (c.pos1 - est_p1).abs();
            let d2 = (c.pos2 - est_p2).abs();
            if d1 > tol || d2 > tol {
                continue;
            }
            // Don't attach large discordant DEL pairs to a tiny DEL (< isize_sd)
            if pair_svtype == SvType::Del && c.svlen.abs() < (profile.isize_sd * 1.5) as i64 {
                continue;
            }
            let key = (c.sr_count, -(d1 + d2));
            if best_idx.is_none() || key > best_key {
                best_idx = Some(idx);
                best_key = key;
            }
        }

        if let Some(idx) = best_idx {
            let c = &mut sr_cands[idx];
            c.pe_count += frags.len();
            c.pe_xa_count += pe_xa_count;
            c.merge_frags(&frags);
            c.max_mapq = c.max_mapq.max(max_mapq);
            continue;
        }

        // Retain inter-chromosomal PE clusters down to 3 frags so reciprocal BND->INS pairing
        // can catch a weaker second breakend; standalone BNDs still require full support in filter.rs.
        let min_keep = if pair_svtype == SvType::Bnd {
            3
        } else {
            profile.min_pe_only_support()
        };
        if frags.len() < min_keep {
            continue;
        }
        let svlen = match pair_svtype {
            SvType::Bnd | SvType::Inv => {
                if pair_svtype == SvType::Inv && (est_p2 - est_p1).abs() < profile.read_len {
                    continue;
                }
                0
            }
            SvType::Del => {
                let del_len = est_p2 - est_p1;
                if del_len < (profile.isize_sd * 2.5) as i64 {
                    continue;
                }
                -del_len
            }
            SvType::Dup => {
                let dup_len = est_p2 - est_p1;
                if dup_len < profile.read_len {
                    continue;
                }
                dup_len
            }
            SvType::Ins => continue,
        };

        new_pe_cands.push(SvCandidate {
            tid1: p0.tid1,
            pos1: est_p1,
            dir1: p0.dir1,
            tid2: p0.tid2,
            pos2: est_p2,
            dir2: p0.dir2,
            svtype: pair_svtype,
            svlen,
            pe_count: frags.len(),
            pe_xa_count,
            frags,
            max_mapq,
            mean_mapq,
            imprecise: true,
            ..Default::default()
        });
    }
    sr_cands.append(&mut new_pe_cands);
}

/// Process intra-contig evidence into deduplicated SvCandidates.
pub fn call_contig_candidates(
    mut ev: ChunkEvidence,
    tid: i32,
    chrom: &str,
    fasta: &FastaReader,
    profile: &SampleProfile,
) -> Vec<SvCandidate> {
    let mut cands = cluster_splits(&mut ev.intra_splits);
    cluster_pairs_and_merge(&mut ev.intra_pairs, &mut cands, profile);

    let cigar_cands = cluster_indels(&mut ev.indels);
    let clip_indels =
        assemble_opposing_clip_indels(&ev.clips, chrom, fasta, profile.min_clip_side());

    for cc in cigar_cands {
        let mut merged = false;
        for existing in cands.iter_mut() {
            if existing.svtype == cc.svtype
                && (existing.pos1 - cc.pos1).abs() <= 100
                && (existing.svlen - cc.svlen).abs() <= (existing.svlen.abs() / 3).max(30)
            {
                existing.cigar_count += cc.cigar_count;
                existing.merge_frags(&cc.frags);
                existing.max_mapq = existing.max_mapq.max(cc.max_mapq);
                if existing.svtype == SvType::Ins && existing.alt_seq.is_empty() {
                    existing.alt_seq = cc.alt_seq.clone();
                }
                merged = true;
                break;
            }
        }
        if !merged {
            cands.push(cc);
        }
    }

    for ci in clip_indels {
        let net = ci.alt_seq.len() as i64 - ci.ref_seq.len() as i64;
        let svtype = if net > 0 { SvType::Ins } else { SvType::Del };
        let clip_tot = ci.left_clips + ci.right_clips;
        let mut merged = false;
        for existing in cands.iter_mut() {
            if existing.svtype == svtype
                && (existing.pos1 - ci.pos).abs() <= 100
                && (existing.svlen - net).abs() <= (net.abs() / 2).max(40)
            {
                existing.clip_count += clip_tot;
                existing.merge_frags(&ci.qhashes);
                existing.max_mapq = existing.max_mapq.max(ci.mapq);
                if svtype == SvType::Ins
                    && (existing.alt_seq.is_empty() || ci.alt_seq.len() > existing.alt_seq.len())
                {
                    existing.pos1 = ci.pos;
                    existing.ref_seq = ci.ref_seq.clone();
                    existing.alt_seq = ci.alt_seq.clone();
                    existing.svlen = net;
                }
                merged = true;
                break;
            }
        }
        if !merged {
            cands.push(SvCandidate {
                tid1: tid,
                pos1: ci.pos,
                tid2: tid,
                pos2: if net < 0 { ci.pos + (-net) + 1 } else { ci.pos + 1 },
                svtype,
                svlen: net,
                ref_seq: ci.ref_seq,
                alt_seq: ci.alt_seq,
                clip_count: clip_tot,
                frags: ci.qhashes,
                max_mapq: ci.mapq,
                mean_mapq: ci.mapq as f32,
                ..Default::default()
            });
        }
    }

    // Integrate local DBG haplotype-assembled SVs (upgrading existing candidates with exact
    // sequence-resolved alleles and haplotype-validated support, or adding new calls).
    // Also upgrades redundant symbolic <DUP> calls when an assembled INS resolves the same tandem dup.
    let (repeat_svs, assembled): (Vec<_>, Vec<_>) = ev.assembled_svs.into_iter().partition(|a| a.repeat.is_some());
    for asv in assembled {
        let net = asv.alt_seq.len() as i64 - asv.ref_seq.len() as i64;
        let svtype = if net > 0 { SvType::Ins } else { SvType::Del };
        let pos2 = if net < 0 {
            asv.pos + (-net) + 1
        } else {
            asv.pos + 1
        };
        let mut best_idx: Option<usize> = None;
        let mut best_dist = i64::MAX;
        for (idx, existing) in cands.iter().enumerate() {
            let shares_frag = asv
                .alt_frags
                .iter()
                .any(|qh| existing.frags.binary_search(qh).is_ok());
            // Do not merge distinct assembled alleles unless they share supporting fragments
            if existing.asm_validated && !shares_frag {
                continue;
            }
            let pos_dist = (existing.pos1 - asv.pos).abs();
            let compatible_dup = svtype == SvType::Ins
                && existing.svtype == SvType::Dup
                && pos_dist <= 300
                && (existing.svlen - net).abs() <= (net.abs().max(existing.svlen.abs()) / 2).max(50);
            let max_pos_dist = if existing.imprecise || shares_frag { 200 } else { 50 };
            let compatible_same = existing.svtype == svtype
                && pos_dist <= max_pos_dist
                && (existing.svlen - net).abs() <= (net.abs().max(existing.svlen.abs()) / 3).max(35);
            if (compatible_same || compatible_dup) && pos_dist < best_dist {
                best_dist = pos_dist;
                best_idx = Some(idx);
            }
        }
        if let Some(idx) = best_idx {
            let existing = &mut cands[idx];
            let better_asm = !existing.asm_validated || asv.alt_frags.len() > existing.asm_count;
            if better_asm {
                existing.svtype = svtype;
                existing.dir1 = Dir::Plus;
                existing.dir2 = Dir::Minus;
                existing.pos1 = asv.pos;
                existing.pos2 = pos2;
                existing.svlen = net;
                existing.ref_seq = asv.ref_seq.clone();
                existing.alt_seq = asv.alt_seq.clone();
                existing.asm_count = asv.alt_frags.len();
                existing.asm_ref_count = asv.ref_frags;
                existing.asm_validated = true;
                existing.is_long_local_repeat_ins = asv.is_long_local_repeat_ins;
                existing.imprecise = false;
            }
            existing.merge_frags(&asv.alt_frags);
            existing.max_mapq = existing.max_mapq.max(asv.max_mapq);
            existing.mean_mapq = existing.mean_mapq.max(asv.mean_mapq);
        } else {
            cands.push(SvCandidate {
                tid1: asv.tid,
                pos1: asv.pos,
                tid2: asv.tid,
                pos2,
                svtype,
                svlen: net,
                ref_seq: asv.ref_seq,
                alt_seq: asv.alt_seq,
                asm_count: asv.alt_frags.len(),
                asm_ref_count: asv.ref_frags,
                asm_validated: true,
                is_long_local_repeat_ins: asv.is_long_local_repeat_ins,
                frags: asv.alt_frags,
                max_mapq: asv.max_mapq,
                mean_mapq: asv.mean_mapq,
                ..Default::default()
            });
        }
    }

    let mut out = dedup_candidates(cands);
    out.extend(repeat_svs.into_iter().map(|a| {
        let net = a.alt_seq.len() as i64 - a.ref_seq.len() as i64;
        SvCandidate {
            tid1: a.tid,
            pos1: a.pos,
            tid2: a.tid,
            pos2: a.pos + 1 + (-net).max(0),
            svtype: if net > 0 { SvType::Ins } else { SvType::Del },
            svlen: net,
            ref_seq: a.ref_seq,
            alt_seq: a.alt_seq,
            asm_count: a.repeat.as_ref().map_or(0, |r| r.support),
            repeat: a.repeat,
            ..Default::default()
        }
    }));
    out
}

/// Deduplicate passing repeat-assembly calls emitted for the same allele by distinct repeat cores
/// within 50 bp, greedily keeping higher-(prob, support) calls first (order-independent; distinct
/// diploid alleles within the same core are preserved).
fn dedup_overlapping_repeat_cores(cands: &mut Vec<SvCandidate>) {
    let mut order: Vec<usize> = cands
        .iter()
        .enumerate()
        .filter_map(|(i, c)| (c.filter == "PASS" && c.repeat.is_some()).then_some(i))
        .collect();
    order.sort_by(|&a, &b| {
        let ra = cands[a].repeat.as_ref().unwrap();
        let rb = cands[b].repeat.as_ref().unwrap();
        rb.prob
            .total_cmp(&ra.prob)
            .then_with(|| rb.support.cmp(&ra.support))
            .then_with(|| a.cmp(&b))
    });
    let mut kept: Vec<usize> = Vec::with_capacity(order.len());
    let mut drop_rep = vec![false; cands.len()];
    for i in order {
        let ci = &cands[i];
        let ri = ci.repeat.as_ref().unwrap();
        let conflict = kept.iter().any(|&k| {
            let ck = &cands[k];
            let rk = ck.repeat.as_ref().unwrap();
            ck.tid1 == ci.tid1
                && (ck.pos1 - ci.pos1).abs() <= 50
                && rk.core != ri.core
                && ck.svtype == ci.svtype
                && (ck.svlen - ci.svlen).abs() * 5 <= ck.svlen.abs().max(ci.svlen.abs())
        });
        if conflict {
            drop_rep[i] = true;
        } else {
            kept.push(i);
        }
    }
    let mut idx = 0;
    cands.retain(|_| {
        let keep = !drop_rep[idx];
        idx += 1;
        keep
    });
}

/// Arbitrate overlapping passing calls across callers after junction calibration:
/// 1. Passing recruited insertions supersede nearby/same-core INS and local DUP calls (always
///    within 50 bp or when homozygous 1/1, otherwise requiring compatible length to preserve
///    compound hets), homozygous 1/1 recruited insertions supersede conflicting repeat DELs, and
///    BND/INV breakends whose supporting fragments come from a recruited insertion are dropped.
/// 2. Identical/near-identical passing repeat alleles emitted by distinct repeat cores within 50 bp
///    keep only the higher-probability call (preserving distinct diploid alleles within one core).
/// 3. Passing repeat-assembly calls supersede non-repeat, non-recruited indel candidates around them.
/// `cands` must be sorted by `(tid1, pos1)`.
pub fn resolve_overlapping_calls(cands: &mut Vec<SvCandidate>) {
    // 1. Recruited insertions vs nearby INS/DUP, conflicting 1/1 repeat DEL, and shared-frag BND/INV
    let recruited: Vec<SvCandidate> = cands
        .iter()
        .filter(|c| c.recruited_gt.is_some() && c.filter == "PASS")
        .cloned()
        .collect();
    let matches_recruited = |tid: i32, lo: i64, hi: i64, pred: &dyn Fn(&SvCandidate) -> bool| {
        let idx = recruited.partition_point(|r| (r.tid1, r.pos1) < (tid, lo));
        recruited[idx..]
            .iter()
            .take_while(|r| r.tid1 == tid && r.pos1 <= hi)
            .any(pred)
    };
    cands.retain(|c| {
        if c.filter != "PASS" || c.recruited_gt.is_some() {
            return true;
        }
        let span = |r: Option<&RepeatCall>| match r {
            Some(r) => ((c.pos1 - 300).min(r.core.0 - 50), (c.pos1 + 300).max(r.core.1 + 50)),
            None => (c.pos1 - 300, c.pos1 + 300),
        };
        match c.svtype {
            SvType::Ins | SvType::Dup if c.svtype == SvType::Ins || c.svlen.abs() <= MAX_CORE as i64 => {
                let (lo, hi) = span(c.repeat.as_ref());
                let clen = c.svlen.abs();
                !matches_recruited(c.tid1, lo, hi, &|r| {
                    r.gt == "1/1"
                        || (r.pos1 - c.pos1).abs() <= 50
                        || clen.min(r.svlen.abs()) * 2 >= clen.max(r.svlen.abs())
                })
            }
            SvType::Del if c.repeat.is_some() => {
                let (lo, hi) = span(c.repeat.as_ref());
                !matches_recruited(c.tid1, lo, hi, &|r| r.gt == "1/1")
            }
            SvType::Bnd | SvType::Inv if !c.frags.is_empty() => {
                let explained_by = |r: &SvCandidate| {
                    let shared = c.frags.iter().filter(|q| r.frags.binary_search(q).is_ok()).count();
                    shared * 2 >= c.frags.len()
                };
                !matches_recruited(c.tid1, c.pos1 - 50, c.pos1 + 50, &explained_by)
                    && !matches_recruited(c.tid2, c.pos2 - 50, c.pos2 + 50, &explained_by)
            }
            _ => true,
        }
    });

    // 2. Deduplicate passing repeat calls emitted for the same allele by overlapping repeat cores
    dedup_overlapping_repeat_cores(cands);

    // 3. Passing repeat-assembly calls supersede non-repeat, non-recruited indels around them
    let repeats: Vec<(i32, i64, i64, i64)> = cands
        .iter()
        .filter_map(|c| {
            let r = c.repeat.as_ref().filter(|_| c.filter == "PASS")?;
            Some((c.tid1, c.pos1, r.core.0, r.core.1))
        })
        .collect();
    cands.retain(|c| {
        if c.filter != "PASS"
            || c.repeat.is_some()
            || c.recruited_gt.is_some()
            || !matches!(c.svtype, SvType::Ins | SvType::Del | SvType::Dup)
            || c.svlen.abs() > MAX_CORE as i64
        {
            return true;
        }
        let lo = repeats.partition_point(|&(t, p, _, _)| (t, p) < (c.tid1, c.pos1 - MAX_CORE as i64));
        !repeats[lo..]
            .iter()
            .take_while(|&&(t, p, _, _)| t == c.tid1 && p <= c.pos1 + MAX_CORE as i64)
            .any(|&(_, rp, cs, ce)| (rp - c.pos1).abs() < 500 || (c.pos1 >= cs && c.pos1 <= ce))
    });
}

/// A breakend: contig, position, direction.
type End = (i32, i64, Dir);

/// Is there a chain of junctions from breakend `from` to `to` that a fragment can span? The offsets at both ends and
/// the segments between junctions must add up to at most `max` bases. `links` has each junction in both directions.
/// Reads may reach `overrun` bases past a breakend: the ends of mates are estimates.
fn chained(from: End, to: End, max: i64, overrun: i64, links: &[[End; 2]]) -> bool {
    // Distance from the end of a read to a breakend that it faces
    let offset = |read: End, end: End| {
        let d = if end.2 == Dir::Plus { end.1 - read.1 } else { read.1 - end.1 };
        (read.0 == end.0 && read.2 == end.2 && d >= -overrun).then_some(d.max(0))
    };
    let mut seen = vec![false; links.len()];
    // Shortest first
    let mut todo: BinaryHeap<Reverse<(i64, usize)>> =
        links.iter().enumerate().filter_map(|(i, l)| Some(Reverse((offset(from, l[0])?, i)))).collect();
    while let Some(Reverse((length, i))) = todo.pop() {
        if length > max {
            return false;
        }
        if std::mem::replace(&mut seen[i], true) {
            continue;
        }
        let exit = links[i][1];
        if offset(to, exit).is_some_and(|d| length + d <= max) {
            return true;
        }
        // The derived sequence runs from `exit` away from the junction to another breakend
        todo.extend(links.iter().enumerate().filter_map(|(j, &[next, _])| {
            let segment = if exit.2 == Dir::Plus { exit.1 - next.1 } else { next.1 - exit.1 };
            (next.0 == exit.0 && next.2 != exit.2 && segment >= 0).then_some(Reverse((length + segment, j)))
        }));
    }
    false
}

/// Drop passing calls known only from read pairs if a chain of precise junctions, somatic or germline, joins their breakends:
/// a fragment across a short segment between two junctions looks like a direct junction of its outer ends.
pub fn drop_chained_pairs(cands: &mut Vec<SvCandidate>, profile: &SampleProfile) {
    let ends = |c: &SvCandidate| [(c.tid1, c.pos1, c.dir1), (c.tid2, c.pos2, c.dir2)];
    // Small deletions do not make pairs discordant
    let min_del = (profile.isize_sd * 1.5) as i64;
    let links: Vec<[End; 2]> = cands
        .iter()
        .filter(|c| ["PASS", "GERMLINE"].contains(&c.filter) && !c.imprecise && c.svtype != SvType::Ins)
        .filter(|c| c.svtype != SvType::Del || c.svlen.abs() >= min_del)
        .flat_map(|c| [ends(c), [ends(c)[1], ends(c)[0]]])
        .collect();
    // The breakends of these calls are the inner ends of the reads
    let max = profile.isize_max - 2 * profile.read_len;
    cands.retain(|c| {
        let [from, to] = ends(c);
        c.filter != "PASS" || !c.imprecise || c.svtype == SvType::Ins || !chained(from, to, max, profile.read_len, &links)
    });
}

/// Offset `k` of the interval whose tandem duplication equals inserting `ins` between `left` and `right`, the
/// reference sequences of the same length around the insertion: the copy is `right[..k]` after `left[k..]`.
/// The leftmost of the best offsets, if at most 5% of the bases differ.
fn tandem_offset(left: &[u8], ins: &[u8], right: &[u8]) -> Option<usize> {
    let n = ins.len();
    if n == 0 || left.len() != n || right.len() != n {
        return None;
    }
    let differs = |a: u8, b: u8| !a.eq_ignore_ascii_case(&b) as usize;
    let mut mismatches: usize = (0..n).map(|i| differs(ins[i], left[i])).sum();
    let mut best = (mismatches, 0);
    for i in 0..n {
        mismatches = mismatches + differs(ins[i], right[i]) - differs(ins[i], left[i]);
        best = best.min((mismatches, i + 1));
    }
    (best.0 * 20 <= n).then_some(best.1)
}

/// Turn passing insertions of a tandem copy of the adjacent reference into duplications, unless the same duplication
/// passes already. Alleles from repeat assembly stay insertions if the sequence around them repeats already in the
/// reference, because then they change the copy number of a repeat.
pub fn report_tandem_copies(cands: &mut [SvCandidate], contigs: &[(String, i64)], fasta: &FastaReader) {
    let is_dup = |c: &&SvCandidate| c.filter == "PASS" && c.svtype == SvType::Dup;
    let mut dups: Vec<_> = cands.iter().filter(is_dup).map(|c| (c.tid1, c.pos1, c.pos2)).collect();
    for c in cands.iter_mut().filter(|c| c.filter == "PASS" && c.svtype == SvType::Ins) {
        let ins = match c.ref_seq.len() {
            0 => &c.alt_seq[..],
            1 => &c.alt_seq[1..],
            _ => continue,
        };
        let (chrom, at, n) = (&contigs[c.tid1 as usize].0, c.pos1 + 1, ins.len() as i64);
        if at < n {
            continue;
        }
        let Some(around) = fasta.fetch(chrom, at - n, at + n - 1).filter(|s| s.len() == 2 * ins.len()) else { continue };
        let mid = ins.len();
        if c.repeat.is_some() && repeat_interval(&around, mid, mid, mid, 2 * mid) != (mid, mid) {
            continue;
        }
        let (left, right) = around.split_at(mid);
        if let Some(k) = tandem_offset(left, ins, right) {
            c.svtype = SvType::Dup;
            (c.dir1, c.dir2) = (Dir::Minus, Dir::Plus);
            c.pos1 = at - n + k as i64;
            c.pos2 = c.pos1 + n - 1;
            c.svlen = n;
            let near = |a: i64, b: i64| (a - b).abs() <= 50.min(n / 2);
            if dups.iter().any(|d| d.0 == c.tid1 && near(d.1, c.pos1) && near(d.2, c.pos2)) {
                c.filter = "DUPLICATE";
            } else {
                dups.push((c.tid1, c.pos1, c.pos2));
            }
        }
    }
}

fn dedup_candidates(mut cands: Vec<SvCandidate>) -> Vec<SvCandidate> {
    cands.sort_by(|a, b| {
        b.total_support()
            .cmp(&a.total_support())
            .then_with(|| b.asm_validated.cmp(&a.asm_validated))
            .then_with(|| a.imprecise.cmp(&b.imprecise))
    });
    let mut kept: Vec<SvCandidate> = Vec::with_capacity(cands.len());
    for c in cands {
        let dup = kept.iter().any(|k| {
            let len_compat = match c.svtype {
                SvType::Del | SvType::Ins | SvType::Dup => {
                    (k.svlen - c.svlen).abs() <= (k.svlen.abs().max(c.svlen.abs()) / 2).max(40)
                }
                SvType::Inv | SvType::Bnd => true,
            };
            let same_sv = k.tid1 == c.tid1
                && k.tid2 == c.tid2
                && k.svtype == c.svtype
                && k.dir1 == c.dir1
                && k.dir2 == c.dir2
                && (k.pos1 - c.pos1).abs() <= 150
                && (k.pos2 - c.pos2).abs() <= 150
                && len_compat;
            let dup_covered_by_ins = c.svtype == SvType::Dup
                && k.svtype == SvType::Ins
                && k.asm_validated
                && k.tid1 == c.tid1
                && (k.pos1 - c.pos1).abs() <= 300
                && (k.svlen - c.svlen).abs() <= (k.svlen.abs().max(c.svlen.abs()) / 2).max(50);
            same_sv || dup_covered_by_ins
        });
        if !dup {
            kept.push(c);
        }
    }
    kept.sort_by_key(|c| (c.tid1, c.pos1, c.tid2, c.pos2));
    kept
}

fn oriented_ins_seq(cand: &SvCandidate, ins_is_first: bool) -> Vec<u8> {
    if cand.ins_seq.is_empty() {
        return Vec::new();
    }
    if cand.dir1 == cand.dir2 && !ins_is_first {
        revcomp(&cand.ins_seq)
    } else {
        cand.ins_seq.clone()
    }
}

/// Build trimmed VCF `(pos0, ref_allele, alt_allele)` for a templated insertion at
/// `[p_left (Plus), p_right (Minus)]` with inserted sequence `inserted`.
fn build_templated_ins_allele(
    win_start: i64,
    ref_win: &[u8],
    p_left: i64,
    p_right: i64,
    inserted: &[u8],
) -> Option<(i64, Vec<u8>, Vec<u8>)> {
    let win_end = win_start + ref_win.len() as i64; // exclusive
    if p_left < win_start || p_left >= win_end || p_right <= win_start || p_right >= win_end {
        return None;
    }
    let l_end = (p_left - win_start + 1) as usize;
    let r_start = (p_right - win_start) as usize;
    let mut alt_full = Vec::with_capacity(l_end + inserted.len() + (ref_win.len() - r_start));
    alt_full.extend_from_slice(&ref_win[..l_end]);
    alt_full.extend_from_slice(inserted);
    alt_full.extend_from_slice(&ref_win[r_start..]);

    let mut pref = 0usize;
    let min_len = ref_win.len().min(alt_full.len());
    while pref < min_len && ref_win[pref] == alt_full[pref] {
        pref += 1;
    }
    let mut r_end = ref_win.len();
    let mut a_end = alt_full.len();
    while r_end > pref && a_end > pref && ref_win[r_end - 1] == alt_full[a_end - 1] {
        r_end -= 1;
        a_end -= 1;
    }
    let anchor = pref.saturating_sub(1);
    let final_pos = win_start + anchor as i64;
    let final_ref = ref_win[anchor..r_end].to_vec();
    let final_alt = alt_full[anchor..a_end].to_vec();
    if final_ref.is_empty() || final_alt.len() <= final_ref.len() {
        return None;
    }
    Some((final_pos, final_ref, final_alt))
}

#[derive(Clone, Copy)]
struct BndEndpoint {
    cand_idx: usize,
    ins_tid: i32,
    ins_pos: i64,
    donor_tid: i32,
    donor_pos: i64,
    donor_dir: Dir,
    ins_is_first: bool,
}

/// Pair reciprocal breakend candidates (inter-chromosomal BND+BND, or intra-chromosomal
/// DEL+DUP / INV+INV) that share an insertion site (`Plus` + `Minus` within a short gap)
/// and bound a `<= 5000bp` donor segment on a partner contig, reconstructing them into
/// sequence-resolved `SvType::Ins` candidates instead of emitting two false BND/DEL/DUP calls.
/// Balanced reciprocal translocations (where `d_b <= d_a` and no insertion sequence) are preserved.
pub fn reconstruct_templated_insertions(
    cands: &mut Vec<SvCandidate>,
    contigs: &[(String, i64)],
    fasta: &FastaReader,
) {
    reconstruct_templated_insertions_with(cands, contigs, |chrom, beg, end| {
        fasta.fetch(chrom, beg, end)
    });
}

fn reconstruct_templated_insertions_with<F>(
    cands: &mut Vec<SvCandidate>,
    contigs: &[(String, i64)],
    fetch: F,
) where
    F: Fn(&str, i64, i64) -> Option<Vec<u8>>,
{
    let n = cands.len();
    let mut plus_ends: Vec<BndEndpoint> = Vec::new();
    let mut minus_ends: Vec<BndEndpoint> = Vec::new();

    for (idx, c) in cands.iter().enumerate() {
        if !matches!(c.svtype, SvType::Bnd | SvType::Del | SvType::Dup | SvType::Inv) {
            continue;
        }
        if c.sr_count + c.pe_count < 2 {
            continue;
        }
        let sides = [
            (c.tid1, c.pos1, c.dir1, c.tid2, c.pos2, c.dir2, true),
            (c.tid2, c.pos2, c.dir2, c.tid1, c.pos1, c.dir1, false),
        ];
        for (it, ip, idir, dt, dp, ddir, is_first) in sides {
            let ep = BndEndpoint {
                cand_idx: idx,
                ins_tid: it,
                ins_pos: ip,
                donor_tid: dt,
                donor_pos: dp,
                donor_dir: ddir,
                ins_is_first: is_first,
            };
            if idir == Dir::Plus {
                plus_ends.push(ep);
            } else {
                minus_ends.push(ep);
            }
        }
    }

    plus_ends.sort_by_key(|e| (e.ins_tid, e.ins_pos));
    minus_ends.sort_by_key(|e| (e.ins_tid, e.ins_pos));

    let mut consumed = vec![false; n];
    let mut new_ins: Vec<SvCandidate> = Vec::new();

    for pe in &plus_ends {
        if consumed[pe.cand_idx] {
            continue;
        }
        let a = &cands[pe.cand_idx];
        let lo = minus_ends.partition_point(|m| (m.ins_tid, m.ins_pos) < (pe.ins_tid, pe.ins_pos - 250));
        let mut best_match: Option<(usize, BndEndpoint, bool, i64)> = None; // (support_score, me, is_inverted, donor_span)

        for me in &minus_ends[lo..] {
            if me.ins_tid != pe.ins_tid || me.ins_pos > pe.ins_pos + 250 {
                break;
            }
            if me.cand_idx == pe.cand_idx || consumed[me.cand_idx] {
                continue;
            }
            if me.donor_tid != pe.donor_tid {
                continue;
            }
            let b = &cands[me.cand_idx];
            let max_gap = if !a.imprecise && !b.imprecise { 60 } else { 250 };
            if (me.ins_pos - pe.ins_pos).abs() > max_gap {
                continue;
            }
            // Intra-chromosomal templated insertion must come from a distinct donor locus (>= 200bp away)
            // and have clean split-read anchoring on BOTH sides (prevents pairing imprecise PE segdups).
            if pe.donor_tid == pe.ins_tid {
                if (pe.donor_pos - pe.ins_pos).abs() < 200 || (me.donor_pos - me.ins_pos).abs() < 200
                {
                    continue;
                }
                if a.sr_count < 2 || b.sr_count < 2 {
                    continue;
                }
            }

            let ins_a = oriented_ins_seq(a, pe.ins_is_first);
            let ins_b = oriented_ins_seq(b, me.ins_is_first);
            let junc_ins_len = (ins_a.len() + ins_b.len()) as i64;

            let (is_inv, donor_span) = if pe.donor_dir == Dir::Minus && me.donor_dir == Dir::Plus {
                let span = me.donor_pos - pe.donor_pos + 1;
                if me.donor_pos < pe.donor_pos - 15 || span > 5000 {
                    continue;
                }
                // Guard against balanced reciprocal translocations (d_b <= d_a and no inserted seq)
                if span.max(0) + junc_ins_len < 25 || (me.donor_pos < pe.donor_pos + 15 && junc_ins_len < 25) {
                    continue;
                }
                (false, span)
            } else if pe.donor_dir == Dir::Plus && me.donor_dir == Dir::Minus {
                let span = pe.donor_pos - me.donor_pos + 1;
                if pe.donor_pos < me.donor_pos - 15 || span > 5000 {
                    continue;
                }
                if span.max(0) + junc_ins_len < 25 || (pe.donor_pos < me.donor_pos + 15 && junc_ins_len < 25) {
                    continue;
                }
                (true, span)
            } else {
                continue;
            };

            let score = a.total_support() + b.total_support();
            if best_match.is_none() || score > best_match.unwrap().0 {
                best_match = Some((score, *me, is_inv, donor_span));
            }
        }

        let Some((_, me, is_inv, donor_span)) = best_match else {
            continue;
        };

        let a = &cands[pe.cand_idx];
        let b = &cands[me.cand_idx];
        let ins_chrom = &contigs[pe.ins_tid as usize].0;
        let donor_chrom = &contigs[pe.donor_tid as usize].0;

        // Require balanced support between the two sides so a stray weak cluster can never
        // erase or hijack a strong somatic translocation.
        let supp_a = a.total_support();
        let supp_b = b.total_support();
        let min_supp = supp_a.min(supp_b);
        let max_supp = supp_a.max(supp_b);
        if min_supp < 3 || min_supp * 4 < max_supp {
            continue;
        }

        let both_sr_clean = a.sr_count >= 2
            && b.sr_count >= 2
            && a.mean_mapq >= 20.0
            && b.mean_mapq >= 20.0
            && a.sr_xa_count * 2 <= a.sr_count
            && b.sr_xa_count * 2 <= b.sr_count;
        let one_sr_long_clean = pe.donor_tid != pe.ins_tid
            && (a.sr_count >= 2 || b.sr_count >= 2)
            && donor_span >= 400
            && a.mean_mapq >= 30.0
            && b.mean_mapq >= 30.0
            && a.pe_xa_count * 3 <= a.pe_count.max(1)
            && b.pe_xa_count * 3 <= b.pe_count.max(1);

        if !both_sr_clean && !one_sr_long_clean {
            continue;
        }

        let donor_seq = if !is_inv {
            if me.donor_pos >= pe.donor_pos {
                match fetch(donor_chrom, pe.donor_pos, me.donor_pos) {
                    Some(s) => s,
                    None => continue,
                }
            } else {
                Vec::new()
            }
        } else if pe.donor_pos >= me.donor_pos {
            match fetch(donor_chrom, me.donor_pos, pe.donor_pos) {
                Some(s) => revcomp(&s),
                None => continue,
            }
        } else {
            Vec::new()
        };

        let ins_a = oriented_ins_seq(a, pe.ins_is_first);
        let ins_b = oriented_ins_seq(b, me.ins_is_first);
        let mut inserted = Vec::with_capacity(ins_a.len() + donor_seq.len() + ins_b.len());
        inserted.extend_from_slice(&ins_a);
        inserted.extend_from_slice(&donor_seq);
        inserted.extend_from_slice(&ins_b);

        // Snap an imprecise PE-only coordinate to the precise SR coordinate so PE slop doesn't
        // create a spurious reference deletion.
        let (p_left, p_right) = match (a.imprecise, b.imprecise) {
            (true, false) => ((me.ins_pos - 1).max(0), me.ins_pos),
            (false, true) => (pe.ins_pos, pe.ins_pos + 1),
            _ => (pe.ins_pos, me.ins_pos),
        };

        let pad = 20i64;
        let win_s = (p_left.min(p_right) - pad).max(0);
        let win_e = p_left.max(p_right) + pad;
        let Some(ref_win) = fetch(ins_chrom, win_s, win_e) else {
            continue;
        };
        let Some((final_pos, final_ref, final_alt)) =
            build_templated_ins_allele(win_s, &ref_win, p_left, p_right, &inserted)
        else {
            continue;
        };

        let net_len = final_alt.len() as i64 - final_ref.len() as i64;
        if net_len < 25 {
            continue;
        }
        consumed[pe.cand_idx] = true;
        consumed[me.cand_idx] = true;

        let mut frags = a.frags.clone();
        frags.extend_from_slice(&b.frags);
        frags.sort_unstable();
        frags.dedup();

        new_ins.push(SvCandidate {
            tid1: pe.ins_tid,
            pos1: final_pos,
            dir1: Dir::Plus,
            tid2: pe.ins_tid,
            pos2: final_pos + 1,
            dir2: Dir::Minus,
            svtype: SvType::Ins,
            svlen: net_len,
            ref_seq: final_ref,
            alt_seq: final_alt,
            sr_count: a.sr_count + b.sr_count,
            pe_count: a.pe_count + b.pe_count,
            fwd_sr: a.fwd_sr + b.fwd_sr,
            rev_sr: a.rev_sr + b.rev_sr,
            both_hi_mapq_sr: a.both_hi_mapq_sr + b.both_hi_mapq_sr,
            frags,
            max_mapq: a.max_mapq.max(b.max_mapq),
            mean_mapq: a.mean_mapq.max(b.mean_mapq),
            imprecise: a.imprecise || b.imprecise,
            ..Default::default()
        });
    }

    // Remove consumed breakends
    let mut keep_idx = 0usize;
    cands.retain(|_| {
        let keep = !consumed[keep_idx];
        keep_idx += 1;
        keep
    });

    // Merge newly reconstructed templated insertions into any existing INS of similar length
    // at the same locus (e.g. from a 3-segment spanning read), otherwise append.
    for ins in new_ins {
        let mut merged = false;
        for existing in cands.iter_mut() {
            let len_tol = (existing.svlen.abs().max(ins.svlen.abs()) / 3).max(30);
            if existing.svtype == SvType::Ins
                && existing.tid1 == ins.tid1
                && (existing.pos1 - ins.pos1).abs() <= 100
                && (existing.svlen - ins.svlen).abs() <= len_tol
            {
                let ins_better = !existing.asm_validated
                    && (existing.alt_seq.is_empty()
                        || ins.total_support() > existing.total_support());
                existing.sr_count += ins.sr_count;
                existing.pe_count += ins.pe_count;
                existing.merge_frags(&ins.frags);
                existing.max_mapq = existing.max_mapq.max(ins.max_mapq);
                existing.mean_mapq = existing.mean_mapq.max(ins.mean_mapq);
                if ins_better {
                    existing.pos1 = ins.pos1;
                    existing.ref_seq = ins.ref_seq.clone();
                    existing.alt_seq = ins.alt_seq.clone();
                    existing.svlen = ins.svlen;
                }
                merged = true;
                break;
            }
        }
        if !merged {
            cands.push(ins);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pairs_across_a_short_segment_are_explained_by_its_junctions() {
        let (plus, minus) = (Dir::Plus, Dir::Minus);
        // Contig 0 joins contig 2 through a 200 bp segment of contig 1
        let call = |a: End, b: End, imprecise| SvCandidate {
            tid1: a.0, pos1: a.1, dir1: a.2, tid2: b.0, pos2: b.1, dir2: b.2, svtype: SvType::Bnd, imprecise, ..Default::default()
        };
        let pairs = call((0, 990, plus), (2, 3005, minus), true);
        let run = |segment_end| {
            let mut cands = vec![
                call((0, 1000, plus), (1, 5000, minus), false),
                call((1, segment_end, plus), (2, 3000, minus), false),
                pairs.clone(),
                call((0, 990, plus), (2, 3005, plus), true), // other orientation
                SvCandidate { svtype: SvType::Ins, ..pairs.clone() },
            ];
            drop_chained_pairs(&mut cands, &SampleProfile::default()); // inserts up to 950
            cands.len()
        };
        assert_eq!(run(5200), 4);
        assert_eq!(run(5640), 5); // more bases than between two reads, with the offsets
        assert_eq!(run(4800), 5); // the second junction lies behind the first
        // A small deletion does not explain pairs across a larger one, but one of about the same size does
        let del = |from, to, imprecise| SvCandidate {
            svtype: SvType::Del, svlen: from + 1 - to, ..call((0, from, plus), (0, to, minus), imprecise)
        };
        for (to, left) in [(1300, 2), (2000, 1)] {
            let mut cands = vec![del(1000, 2100, true), del(1200, to, false)];
            drop_chained_pairs(&mut cands, &SampleProfile::default());
            assert_eq!(cands.len(), left);
        }
    }

    #[test]
    fn tandem_copies_are_found_wherever_the_insertion_was_placed() {
        let reference = b"GATTACAGGCTTACCGATCGTTAGCAACTGGTCCATGCAA";
        let (a, b) = (13, 22); // duplicated half-open interval, without homology at its ends
        let n = b - a;
        let allele = [&reference[..b], &reference[a..]].concat();
        for at in a..=b {
            let found = tandem_offset(&reference[at - n..at], &allele[at..at + n], &reference[at..at + n]);
            assert_eq!(found.map(|k| at - n + k), Some(a));
        }
        assert_eq!(tandem_offset(&reference[4..13], b"TTGCATTCA", &reference[13..22]), None);
    }

    #[test]
    fn test_dedup_keeps_strong_and_distinct_length_alleles() {
        let weak_short = SvCandidate {
            tid1: 0, pos1: 1000, tid2: 0, pos2: 1001,
            svtype: SvType::Ins, svlen: 40, asm_validated: true,
            asm_count: 3, frags: vec![1, 2, 3], ..Default::default()
        };
        let strong_long = SvCandidate {
            tid1: 0, pos1: 1100, tid2: 0, pos2: 1101,
            svtype: SvType::Ins, svlen: 120, cigar_count: 12,
            frags: (10..22).collect(), ..Default::default()
        };
        let kept = dedup_candidates(vec![weak_short, strong_long]);
        assert_eq!(kept.len(), 2);

        // Two distinct assembled alleles (60bp vs 300bp) at same position must both survive
        let a60 = SvCandidate {
            tid1: 0, pos1: 2000, tid2: 0, pos2: 2001,
            svtype: SvType::Ins, svlen: 60, asm_validated: true,
            asm_count: 8, frags: (1..9).collect(), ..Default::default()
        };
        let a300 = SvCandidate {
            tid1: 0, pos1: 2000, tid2: 0, pos2: 2001,
            svtype: SvType::Ins, svlen: 300, asm_validated: true,
            asm_count: 7, frags: (20..27).collect(), ..Default::default()
        };
        let kept2 = dedup_candidates(vec![a60, a300]);
        assert_eq!(kept2.len(), 2);
    }

    #[test]
    fn test_reciprocal_bnd_to_templated_ins_forward_and_inverted() {
        let contigs = vec![("chr1".to_string(), 10000), ("chr2".to_string(), 10000)];
        let chr1_seq = vec![b'A'; 500];
        // Donor sequence on chr2[100..150] (50bp non-palindromic)
        let mut chr2_seq = vec![b'G'; 500];
        let donor = b"CAGTGGTCATAGCTTGAACCGGTTATCCGGAATGCTAGCATCGATCGATC"; // 50bp
        chr2_seq[100..150].copy_from_slice(donor);

        let fetch = |chrom: &str, beg: i64, end: i64| -> Option<Vec<u8>> {
            let s = if chrom == "chr1" { &chr1_seq } else { &chr2_seq };
            Some(s[beg as usize..=end as usize].to_vec())
        };

        // Case 1: Forward inter-chromosomal templated insertion on chr1:200 from chr2:100..=149
        let c1 = SvCandidate {
            tid1: 0, pos1: 200, dir1: Dir::Plus,
            tid2: 1, pos2: 100, dir2: Dir::Minus,
            svtype: SvType::Bnd, sr_count: 5, frags: vec![1, 2, 3, 4, 5], max_mapq: 60, mean_mapq: 55.0,
            ..Default::default()
        };
        let c2 = SvCandidate {
            tid1: 0, pos1: 201, dir1: Dir::Minus,
            tid2: 1, pos2: 149, dir2: Dir::Plus,
            svtype: SvType::Bnd, sr_count: 4, frags: vec![6, 7, 8, 9], max_mapq: 60, mean_mapq: 55.0,
            ..Default::default()
        };
        let mut cands = vec![c1, c2];
        reconstruct_templated_insertions_with(&mut cands, &contigs, fetch);
        assert_eq!(cands.len(), 1);
        assert_eq!(cands[0].svtype, SvType::Ins);
        assert_eq!(cands[0].svlen, 50);
        assert_eq!(&cands[0].alt_seq[1..], donor);
        assert_eq!(cands[0].frags.len(), 9);

        // Case 2: Inverted inter-chromosomal templated insertion on chr1:200 from chr2:100..=149
        // Junction 1: (chr1:200, Plus) <-> (chr2:149, Plus)
        // Junction 2: (chr1:201, Minus) <-> (chr2:100, Minus)
        let ic1 = SvCandidate {
            tid1: 0, pos1: 200, dir1: Dir::Plus,
            tid2: 1, pos2: 149, dir2: Dir::Plus,
            svtype: SvType::Bnd, sr_count: 5, frags: vec![1, 2, 3, 4, 5], max_mapq: 60, mean_mapq: 55.0,
            ..Default::default()
        };
        let ic2 = SvCandidate {
            tid1: 0, pos1: 201, dir1: Dir::Minus,
            tid2: 1, pos2: 100, dir2: Dir::Minus,
            svtype: SvType::Bnd, sr_count: 4, frags: vec![6, 7, 8, 9], max_mapq: 60, mean_mapq: 55.0,
            ..Default::default()
        };
        let mut icands = vec![ic1, ic2];
        reconstruct_templated_insertions_with(&mut icands, &contigs, fetch);
        assert_eq!(icands.len(), 1);
        assert_eq!(icands[0].svtype, SvType::Ins);
        assert_eq!(icands[0].svlen, 50);
        assert_eq!(&icands[0].alt_seq[1..], revcomp(donor).as_slice());
    }

    #[test]
    fn test_balanced_reciprocal_translocation_is_not_converted_to_ins() {
        let contigs = vec![("chr1".to_string(), 10000), ("chr2".to_string(), 10000)];
        let seq = vec![b'A'; 500];
        let fetch = |_c: &str, beg: i64, end: i64| -> Option<Vec<u8>> {
            Some(seq[beg as usize..=end as usize].to_vec())
        };
        // Balanced translocation: chr1:200+ -> chr2:300- AND chr1:201- -> chr2:299+
        let t1 = SvCandidate {
            tid1: 0, pos1: 200, dir1: Dir::Plus,
            tid2: 1, pos2: 300, dir2: Dir::Minus,
            svtype: SvType::Bnd, sr_count: 8, pe_count: 10, frags: (1..=18).collect(),
            ..Default::default()
        };
        let t2 = SvCandidate {
            tid1: 0, pos1: 201, dir1: Dir::Minus,
            tid2: 1, pos2: 299, dir2: Dir::Plus,
            svtype: SvType::Bnd, sr_count: 8, pe_count: 10, frags: (19..=36).collect(),
            ..Default::default()
        };
        let mut cands = vec![t1, t2];
        reconstruct_templated_insertions_with(&mut cands, &contigs, fetch);
        assert_eq!(cands.len(), 2);
        assert_eq!(cands[0].svtype, SvType::Bnd);
        assert_eq!(cands[1].svtype, SvType::Bnd);
    }

    #[test]
    fn test_weak_partner_does_not_erase_strong_translocation() {
        let contigs = vec![("chr1".to_string(), 10000), ("chr2".to_string(), 10000)];
        let seq = vec![b'A'; 5000];
        let fetch = |_c: &str, beg: i64, end: i64| -> Option<Vec<u8>> {
            Some(seq[beg as usize..=end as usize].to_vec())
        };
        let strong = SvCandidate {
            tid1: 0, pos1: 1000, dir1: Dir::Plus,
            tid2: 1, pos2: 500, dir2: Dir::Minus,
            svtype: SvType::Bnd, sr_count: 10, pe_count: 20, frags: (1..=30).collect(),
            max_mapq: 60, mean_mapq: 60.0,
            ..Default::default()
        };
        // Weak 3-pair noisy partner 200bp away with MAPQ 28 or MAPQ 40
        for partner_mq in [28.0f32, 40.0f32] {
            let weak = SvCandidate {
                tid1: 0, pos1: 1200, dir1: Dir::Minus,
                tid2: 1, pos2: 2500, dir2: Dir::Plus,
                svtype: SvType::Bnd, sr_count: 0, pe_count: 3, frags: vec![101, 102, 103],
                max_mapq: partner_mq as u8, mean_mapq: partner_mq, imprecise: true,
                ..Default::default()
            };
            let mut cands = vec![strong.clone(), weak];
            reconstruct_templated_insertions_with(&mut cands, &contigs, fetch);
            assert_eq!(cands.len(), 2, "weak partner (mq={}) must not erase strong BND", partner_mq);
            assert_eq!(cands[0].svtype, SvType::Bnd);
        }
    }

    #[test]
    fn test_templated_ins_does_not_merge_into_different_length_ins() {
        let contigs = vec![("chr1".to_string(), 10000), ("chr2".to_string(), 10000)];
        let seq = vec![b'C'; 5000];
        let fetch = |_c: &str, beg: i64, end: i64| -> Option<Vec<u8>> {
            Some(seq[beg as usize..=end as usize].to_vec())
        };
        let small_ins = SvCandidate {
            tid1: 0, pos1: 500, tid2: 0, pos2: 501,
            svtype: SvType::Ins, svlen: 30,
            ref_seq: b"C".to_vec(), alt_seq: vec![b'C'; 31],
            cigar_count: 5, frags: (1..=5).collect(), max_mapq: 60, mean_mapq: 60.0,
            ..Default::default()
        };
        let b1 = SvCandidate {
            tid1: 0, pos1: 540, dir1: Dir::Plus,
            tid2: 1, pos2: 100, dir2: Dir::Minus,
            svtype: SvType::Bnd, sr_count: 6, frags: (10..=15).collect(), max_mapq: 60, mean_mapq: 60.0,
            ..Default::default()
        };
        let b2 = SvCandidate {
            tid1: 0, pos1: 541, dir1: Dir::Minus,
            tid2: 1, pos2: 1099, dir2: Dir::Plus,
            svtype: SvType::Bnd, sr_count: 6, frags: (20..=25).collect(), max_mapq: 60, mean_mapq: 60.0,
            ..Default::default()
        };
        let mut cands = vec![small_ins, b1, b2];
        reconstruct_templated_insertions_with(&mut cands, &contigs, fetch);
        assert_eq!(cands.len(), 2);
        let lens: Vec<i64> = cands.iter().map(|c| c.svlen).collect();
        assert!(lens.contains(&30) && lens.contains(&1000), "lens={:?}", lens);
    }

    #[test]
    fn test_recruited_insertion_replaces_neighbours_only_when_it_passes() {
        let ins = |pos1, svlen, recruited_gt: Option<&'static str>, filter| SvCandidate {
            pos1,
            svlen,
            svtype: SvType::Ins,
            gt: recruited_gt.unwrap_or("0/1"),
            recruited_gt,
            filter,
            ..Default::default()
        };
        let mut cands = vec![
            ins(970, 500, None, "PASS"),              // within 50bp of 0/1 recruited -> dropped
            ins(1000, 100, Some("0/1"), "PASS"),
            ins(1150, 120, None, "PASS"),             // within 300bp, compatible len -> dropped
            ins(1200, 600, None, "PASS"),             // within 300bp, distinct len (compound het) -> kept
            ins(5000, 100, Some("0/1"), "LOW_VAF"),
            ins(5010, 100, None, "PASS"),             // recruited did not pass -> kept
        ];
        resolve_overlapping_calls(&mut cands);
        assert_eq!(cands.iter().map(|c| c.pos1).collect::<Vec<_>>(), [1000, 1200, 5000, 5010]);
    }

    #[test]
    fn test_arbitration_dedups_overlapping_cores_and_recruited_conflicts() {
        let rep = |pos1, svtype, svlen, core, prob| SvCandidate {
            pos1,
            svtype,
            svlen,
            repeat: Some(RepeatCall {
                gt: "0/1",
                support: 10,
                hap_depth: 15.0,
                unexplained: 5,
                core,
                margin: 10.0,
                gain: 10.0,
                balanced: false,
                prob,
            }),
            ..Default::default()
        };
        let mut cands = vec![
            // Passing 1/1 recruited INS drops local DUP, repeat DEL, and shared-frag BND,
            // while keeping large DUP and an independent-frag BND.
            SvCandidate {
                pos1: 1000, svtype: SvType::Ins, svlen: 300, gt: "1/1", recruited_gt: Some("1/1"),
                frags: vec![1, 2, 3, 4], ..Default::default()
            },
            SvCandidate { pos1: 1000, svtype: SvType::Dup, svlen: 300, ..Default::default() },
            SvCandidate { pos1: 1000, svtype: SvType::Dup, svlen: 10_000, ..Default::default() },
            SvCandidate { pos1: 1005, tid2: 1, pos2: 9000, svtype: SvType::Bnd, frags: vec![1, 2, 3], ..Default::default() },
            SvCandidate { pos1: 1006, tid2: 1, pos2: 9500, svtype: SvType::Bnd, frags: vec![91, 92, 93], ..Default::default() },
            rep(1150, SvType::Del, -100, (950, 1200), 0.7),
            // Chain A(100, p=0.5), C(85, p=0.4), B(115, p=0.9): regardless of input order,
            // B drops A, so A must not drop C!
            rep(5000, SvType::Ins, 100, (4800, 5050), 0.50),
            rep(5000, SvType::Ins, 85, (4950, 5250), 0.40),
            rep(5000, SvType::Ins, 115, (4900, 5200), 0.90),
            // Two distinct diploid alleles from the SAME repeat core both survive
            rep(8000, SvType::Ins, 100, (7900, 8200), 0.80),
            rep(8000, SvType::Ins, 110, (7900, 8200), 0.70),
            // Non-repeat DEL near a passing repeat call is superseded
            SvCandidate { pos1: 8100, svtype: SvType::Del, svlen: -80, ..Default::default() },
        ];
        resolve_overlapping_calls(&mut cands);
        let kept: Vec<(i64, SvType, i64)> = cands.iter().map(|c| (c.pos1, c.svtype, c.svlen)).collect();
        assert_eq!(kept, vec![
            (1000, SvType::Ins, 300),
            (1000, SvType::Dup, 10_000),
            (1006, SvType::Bnd, 0),
            (5000, SvType::Ins, 85),
            (5000, SvType::Ins, 115),
            (8000, SvType::Ins, 100),
            (8000, SvType::Ins, 110),
        ]);
    }
}
