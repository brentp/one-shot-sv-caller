use crate::cluster::{SvCandidate, SvType};
use crate::evidence::Dir;
use crate::hts::{
    BamReader, BAM_FDUP, BAM_FMREVERSE, BAM_FMUNMAP, BAM_FPAIRED, BAM_FPROPER_PAIR, BAM_FQCFAIL,
    BAM_FREVERSE, BAM_FSECONDARY, BAM_FSUPPLEMENTARY, BAM_FUNMAP, CIGAR_D, CIGAR_EQ, CIGAR_I,
    CIGAR_M, CIGAR_N, CIGAR_S, CIGAR_X,
};
use crate::stats::SampleProfile;
use std::collections::HashMap;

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

/// Check whether a paired read at `(tid, rpos)` with mate at `(mtid, mpos)` matches the
/// candidate's partner breakend `(other_tid, other_pos)` and expected SV orientation.
pub fn normal_pair_matches(
    svtype: SvType,
    rpos: i64,
    is_rev: bool,
    mtid: i32,
    mpos: i64,
    mrev: bool,
    isize_abs: i64,
    other_tid: i32,
    other_pos: i64,
    profile: &SampleProfile,
) -> bool {
    if mtid != other_tid {
        return false;
    }
    let mate_tol = profile.isize_max.max(800);
    if (mpos - other_pos).abs() > mate_tol {
        return false;
    }
    match svtype {
        SvType::Bnd => true,
        SvType::Del => {
            let fr = (rpos < mpos && !is_rev && mrev) || (rpos > mpos && is_rev && !mrev);
            fr && isize_abs > profile.isize_max
        }
        SvType::Dup => {
            let rf = (rpos < mpos && is_rev && !mrev) || (rpos > mpos && !is_rev && mrev);
            rf && (mpos - rpos).abs() > profile.read_len
        }
        SvType::Inv => is_rev == mrev,
        SvType::Ins => false,
    }
}

/// Check whether an SA:Z tag string has a supplementary segment pointing near `(other_chrom, other_pos)`.
fn sa_points_near(sa_str: &str, other_chrom: &str, other_pos: i64, tol: i64) -> bool {
    for entry in sa_str.split(';') {
        if entry.is_empty() {
            continue;
        }
        let mut parts = entry.split(',');
        let rname = match parts.next() {
            Some(x) => x,
            None => continue,
        };
        if rname != other_chrom {
            continue;
        }
        let sa_pos: i64 = match parts.next().and_then(|x| x.parse::<i64>().ok()) {
            Some(x) => x - 1,
            None => continue,
        };
        if (sa_pos - other_pos).abs() <= tol {
            return true;
        }
    }
    false
}

/// Count local depth and reference-spanning reads at breakpoint `pos` on `tid`.
fn count_local_ref_and_dp(
    reader: &mut BamReader,
    tid: i32,
    pos: i64,
    profile: &SampleProfile,
) -> Result<(usize, usize), String> {
    let win_s = (pos - 10).max(0);
    let win_e = pos + 10;
    reader.seek_coords(tid, win_s, win_e)?;
    let skip_flags = BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FDUP | BAM_FSUPPLEMENTARY;
    let mut dp = 0usize;
    let mut ref_span = 0usize;

    while reader.next_record()? {
        let flag = reader.flag();
        if (flag & skip_flags) != 0 {
            continue;
        }
        let rstart = reader.pos();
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
        if rstart <= pos && rend > pos {
            dp += 1;
            let is_proper = (flag & BAM_FPAIRED) == 0 || (flag & BAM_FPROPER_PAIR) != 0;
            let has_sa = reader.aux_str(b"SA").is_some();
            if rstart + 12 <= pos
                && rend >= pos + 12
                && !has_big_indel
                && !has_near_clip
                && !has_sa
                && is_proper
            {
                ref_span += 1;
            }
        }
        if dp > (profile.max_local_depth() as usize) * 2 {
            break;
        }
    }
    Ok((dp, ref_span))
}

/// Count unique normal fragments supporting candidate `cand` inside a matched normal BAM.
fn count_normal_support(
    normal_reader: &mut BamReader,
    cand: &SvCandidate,
    contigs: &[(String, i64)],
    tid_map: &[Option<i32>],
    profile: &SampleProfile,
) -> Result<usize, String> {
    let skip_flags = BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FDUP | BAM_FSUPPLEMENTARY;
    let pad = if cand.imprecise {
        (profile.isize_max / 2).clamp(300, 600)
    } else {
        250
    };
    let n_tid1 = match tid_map.get(cand.tid1 as usize).copied().flatten() {
        Some(t) => t,
        None => return Ok(0),
    };
    let n_tid2 = match tid_map.get(cand.tid2 as usize).copied().flatten() {
        Some(t) => t,
        None => return Ok(0),
    };

    let c1_name = &contigs[cand.tid1 as usize].0;
    let c2_name = &contigs[cand.tid2 as usize].0;

    // Each probe carries (this_ntid, this_pos, this_dir, other_ntid, other_chrom_name, other_pos)
    let mut probes = vec![(n_tid1, cand.pos1, cand.dir1, n_tid2, c2_name.as_str(), cand.pos2)];
    if cand.tid1 != cand.tid2 || (cand.pos2 - cand.pos1).abs() > 400 {
        probes.push((n_tid2, cand.pos2, cand.dir2, n_tid1, c1_name.as_str(), cand.pos1));
    }

    let mut supp_frags: Vec<u64> = Vec::new();
    let sa_tol = pad.max(400);

    for (ntid, pos, dir, other_ntid, other_chrom, other_pos) in probes {
        let s = (pos - pad).max(0);
        let e = pos + pad;
        normal_reader.seek_coords(ntid, s, e)?;
        while normal_reader.next_record()? {
            let flag = normal_reader.flag();
            if (flag & skip_flags) != 0 {
                continue;
            }
            let rpos = normal_reader.pos();
            let cigar = normal_reader.cigar();
            let mut cur = rpos;
            let mut hit = false;
            let n_c = cigar.len();
            for (idx, &c) in cigar.iter().enumerate() {
                let op = c & 0xF;
                let len = (c >> 4) as i64;
                match op {
                    CIGAR_M | CIGAR_EQ | CIGAR_X | CIGAR_N => cur += len,
                    CIGAR_D => {
                        if cand.svtype == SvType::Del && len >= 20 && (cur - pos).abs() <= 80 {
                            hit = true;
                        }
                        cur += len;
                    }
                    CIGAR_I => {
                        if cand.svtype == SvType::Ins && len >= 20 && (cur - pos).abs() <= 80 {
                            hit = true;
                        }
                    }
                    CIGAR_S => {
                        if len >= 12 && (cur - pos).abs() <= 25 {
                            let is_left = idx == 0;
                            let is_right = idx + 1 == n_c;
                            // Match clip side to breakend direction (or either side for INS)
                            let dir_ok = cand.svtype == SvType::Ins
                                || (dir == Dir::Plus && is_right)
                                || (dir == Dir::Minus && is_left);
                            if dir_ok {
                                hit = true;
                            }
                        }
                    }
                    _ => {}
                }
            }
            if !hit {
                if let Some(sa) = normal_reader.aux_str(b"SA") {
                    if sa_points_near(sa, other_chrom, other_pos, sa_tol) {
                        hit = true;
                    }
                }
            }
            if !hit && (flag & BAM_FPAIRED) != 0 && (flag & BAM_FMUNMAP) == 0 {
                let mtid = normal_reader.mtid();
                let mpos = normal_reader.mpos();
                let is_rev = (flag & BAM_FREVERSE) != 0;
                let mrev = (flag & BAM_FMREVERSE) != 0;
                let isz = normal_reader.isize().abs();
                if normal_pair_matches(
                    cand.svtype,
                    rpos,
                    is_rev,
                    mtid,
                    mpos,
                    mrev,
                    isz,
                    other_ntid,
                    other_pos,
                    profile,
                ) {
                    hit = true;
                }
            }
            if hit {
                let qh = normal_reader.qname_hash();
                if !supp_frags.contains(&qh) {
                    supp_frags.push(qh);
                    if supp_frags.len() >= 5 {
                        return Ok(supp_frags.len());
                    }
                }
            }
        }
    }
    Ok(supp_frags.len())
}

/// Filter and genotype candidates in-place (single-threaded indexed BAM queries).
pub fn filter_and_genotype(
    cands: &mut [SvCandidate],
    bam_path: &str,
    normal_path: Option<&str>,
    ref_path: &str,
    contigs: &[(String, i64)],
    profile: &SampleProfile,
) -> Result<(), String> {
    let mut reader = BamReader::open(bam_path, ref_path, 2)?;
    let (mut normal_reader, normal_tid_map) = match normal_path {
        Some(p) => {
            let nr = BamReader::open(p, ref_path, 2)?;
            let mut name_to_ntid: HashMap<String, i32> = HashMap::new();
            for ntid in 0..nr.n_targets() as i32 {
                if let Some(name) = nr.target_name(ntid) {
                    name_to_ntid.insert(name, ntid);
                }
            }
            let map: Vec<Option<i32>> = contigs
                .iter()
                .map(|(name, _)| name_to_ntid.get(name).copied())
                .collect();
            (Some(nr), map)
        }
        None => (None, Vec::new()),
    };

    let min_sr = profile.min_sr_support();
    let min_pe_only = profile.min_pe_only_support();
    let max_dp = profile.max_local_depth() as usize;
    let is_somatic = normal_reader.is_some();

    for c in cands.iter_mut() {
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

        if matches!(c.svtype, SvType::Bnd | SvType::Inv) {
            if c.max_mapq < 30 || (c.sr_count == 0 && c.pe_count < min_pe_only + 2) {
                c.filter = "LOW_QUAL_REARR";
                continue;
            }
            if c.sr_count > 0 && c.pe_count == 0 && c.sr_count < min_sr + 2 {
                c.filter = "SR_ONLY_REARR";
                continue;
            }
        }

        let (dp, ref_span) = count_local_ref_and_dp(&mut reader, c.tid1, c.pos1, profile)?;
        c.local_dp = dp;
        let effective_ref = if c.asm_validated {
            c.asm_ref_count
        } else {
            ref_span
        };
        c.ref_reads = effective_ref;
        if dp > max_dp {
            c.filter = "HIGH_DEPTH";
            continue;
        }

        let alt = c.total_support();
        // For assembled calls, floor the VAF denominator by 3/4 of local_dp so tied repeat reads
        // that score equally on REF and ALT cannot artificially inflate VAF.
        let denom = if c.asm_validated {
            (alt + effective_ref).max(dp * 3 / 4).max(1) as f32
        } else {
            (alt + effective_ref).max(1) as f32
        };
        c.vaf = alt as f32 / denom;
        let min_vaf = if is_somatic { 0.06 } else { 0.12 };
        if c.vaf < min_vaf {
            c.filter = "LOW_VAF";
            continue;
        }

        c.gt = if c.vaf >= 0.78 && effective_ref <= 2 {
            "1/1"
        } else {
            "0/1"
        };

        if let Some(ref mut nr) = normal_reader {
            let ns = count_normal_support(nr, c, contigs, &normal_tid_map, profile)?;
            if ns >= 2 {
                c.filter = "GERMLINE";
                continue;
            }
        }

        c.filter = "PASS";
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_normal_pair_matches_bnd_does_not_match_ordinary_pairs() {
        let profile = SampleProfile::default();
        // BND between tid=0:10000 and tid=5:50000.
        // When probing breakend 2 (tid=5, other_tid=0, other_pos=10000),
        // an ordinary pair on tid=5 with mate on tid=5 MUST NOT match!
        assert!(!normal_pair_matches(
            SvType::Bnd, 50000, false, 5, 50300, true, 300, 0, 10000, &profile
        ));
        // A read on tid=5 whose mate is on tid=0 far away (90000) MUST NOT match!
        assert!(!normal_pair_matches(
            SvType::Bnd, 50000, false, 0, 90000, true, 0, 0, 10000, &profile
        ));
        // A read on tid=5 whose mate is on tid=0 near 10000 MUST match!
        assert!(normal_pair_matches(
            SvType::Bnd, 50000, false, 0, 10200, true, 0, 0, 10000, &profile
        ));
    }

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
}
