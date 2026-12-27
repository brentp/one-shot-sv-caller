use crate::assemble::{assemble_opposing_clip_indels, build_ins_consensus};
use crate::evidence::{ChunkEvidence, Dir, DiscPair, IndelEv, SplitEv};
use crate::hts::FastaReader;
use crate::stats::SampleProfile;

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
    pub sr_count: usize,
    pub pe_count: usize,
    pub cigar_count: usize,
    pub clip_count: usize,
    pub asm_count: usize,
    pub asm_ref_count: usize,
    pub asm_validated: bool,
    pub is_long_local_repeat_ins: bool,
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
            sr_count: 0,
            pe_count: 0,
            cigar_count: 0,
            clip_count: 0,
            asm_count: 0,
            asm_ref_count: 0,
            asm_validated: false,
            is_long_local_repeat_ins: false,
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
            alt_seq: if svtype == SvType::Ins { ins_cons } else { Vec::new() },
            sr_count: frags.len(),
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
            c.merge_frags(&frags);
            c.max_mapq = c.max_mapq.max(max_mapq);
            continue;
        }

        if frags.len() < profile.min_pe_only_support() {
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
    for asv in ev.assembled_svs {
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

    dedup_candidates(cands)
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

#[cfg(test)]
mod tests {
    use super::*;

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
}
