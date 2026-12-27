use crate::evidence::ClipEv;
use crate::hts::FastaReader;

#[derive(Debug, Clone)]
pub struct AssembledIndel {
    pub pos: i64, // 0-based anchor position
    pub ref_seq: Vec<u8>,
    pub alt_seq: Vec<u8>,
    pub left_clips: usize,
    pub right_clips: usize,
    pub mapq: u8,
    pub qhashes: Vec<u64>,
}

/// Build column-wise consensus from right-clips (aligned at index 0 = clip start)
/// or left-clips (aligned at the end = clip end).
pub fn build_clip_consensus(seqs: &[&[u8]], is_right: bool, min_cov_tail: usize) -> Vec<u8> {
    if seqs.is_empty() {
        return Vec::new();
    }
    let max_len = seqs.iter().map(|s| s.len()).max().unwrap_or(0);
    let mut out = Vec::with_capacity(max_len);

    for offset in 0..max_len {
        let mut counts = [0u32; 4]; // A, C, G, T
        let mut cov = 0usize;
        for s in seqs {
            if offset >= s.len() {
                continue;
            }
            let b = if is_right {
                s[offset]
            } else {
                s[s.len() - 1 - offset]
            };
            let idx = match b {
                b'A' | b'a' => 0,
                b'C' | b'c' => 1,
                b'G' | b'g' => 2,
                b'T' | b't' => 3,
                _ => continue,
            };
            counts[idx] += 1;
            cov += 1;
        }
        // Stop extending once coverage drops too low or consensus breaks down
        if cov < min_cov_tail && offset >= 15 {
            break;
        }
        if cov == 0 {
            break;
        }
        let (best_i, &best_c) = counts
            .iter()
            .enumerate()
            .max_by_key(|&(_, c)| c)
            .unwrap();
        if (best_c as f64) / (cov as f64) < 0.70 {
            break;
        }
        out.push(b"ACGT"[best_i]);
    }

    if !is_right {
        out.reverse();
    }
    out
}

/// Build consensus of equal/similar-length CIGAR insertion sequences by taking median length
/// and column-wise majority vote across sequences within 10% of median length.
pub fn build_ins_consensus(seqs: &[&[u8]]) -> Vec<u8> {
    if seqs.is_empty() {
        return Vec::new();
    }
    let mut lens: Vec<usize> = seqs.iter().map(|s| s.len()).collect();
    lens.sort_unstable();
    let med = lens[lens.len() / 2];
    if med == 0 {
        return Vec::new();
    }
    let tol = (med / 10).max(2);
    let near: Vec<&[u8]> = seqs
        .iter()
        .copied()
        .filter(|s| s.len().abs_diff(med) <= tol)
        .collect();
    let use_seqs = if near.is_empty() { seqs } else { &near };

    let mut out = Vec::with_capacity(med);
    for i in 0..med {
        let mut counts = [0u32; 4];
        for s in use_seqs {
            if i < s.len() {
                match s[i] {
                    b'A' | b'a' => counts[0] += 1,
                    b'C' | b'c' => counts[1] += 1,
                    b'G' | b'g' => counts[2] += 1,
                    b'T' | b't' => counts[3] += 1,
                    _ => {}
                }
            }
        }
        let (best_i, &best_c) = counts
            .iter()
            .enumerate()
            .max_by_key(|&(_, c)| c)
            .unwrap();
        out.push(if best_c > 0 { b"ACGT"[best_i] } else { b'N' });
    }
    out
}

/// Stitch a left-anchored contig `left_contig = ref[win_start..pos_l] + right_clip_cons`
/// with a right-anchored contig `right_contig = left_clip_cons + ref[pos_r..win_end]`
/// by finding the highest-scoring suffix-prefix overlap between `left_contig` and `right_contig`.
/// Then compare against `ref_win = ref[win_start..win_end]` to extract exact `(pos, REF, ALT)`.
pub fn stitch_opposing_clips(
    win_start: i64,
    ref_win: &[u8],
    pos_l: i64,
    right_clip_cons: &[u8],
    pos_r: i64,
    left_clip_cons: &[u8],
) -> Option<(i64, Vec<u8>, Vec<u8>)> {
    let win_end = win_start + ref_win.len() as i64;
    if pos_l < win_start + 10 || pos_r > win_end - 10 || pos_l > win_end || pos_r < win_start {
        return None;
    }
    if right_clip_cons.len() < 12 || left_clip_cons.len() < 12 {
        return None;
    }

    let l_flank = &ref_win[..(pos_l - win_start) as usize];
    let r_flank = &ref_win[(pos_r - win_start) as usize..];

    let mut left_contig = Vec::with_capacity(l_flank.len() + right_clip_cons.len());
    left_contig.extend_from_slice(l_flank);
    left_contig.extend_from_slice(right_clip_cons);

    let mut right_contig = Vec::with_capacity(left_clip_cons.len() + r_flank.len());
    right_contig.extend_from_slice(left_clip_cons);
    right_contig.extend_from_slice(r_flank);

    // Overlap `ov` aligns `left_contig[L - ov .. L]` with `right_contig[0 .. ov]`.
    // Require `ov >= 12` and the resulting alt contig must be strictly longer than `ref_win` by >= 25bp
    // (or shorter by >= 25bp for deletions), and the overlap must actually involve clipped bases.
    let min_ov = 12usize;
    let max_ov = left_contig.len().min(right_contig.len());
    let mut best_ov = 0usize;
    let mut best_score = 0i64;

    for ov in min_ov..=max_ov {
        let alt_len = left_contig.len() + right_contig.len() - ov;
        let net_diff = alt_len as i64 - ref_win.len() as i64;
        // Focus on insertions (net_diff >= 25) or deletions (net_diff <= -25)
        if net_diff.abs() < 25 || net_diff.abs() > 1500 {
            continue;
        }
        let a = &left_contig[left_contig.len() - ov..];
        let b = &right_contig[..ov];
        let mut mismatches = 0usize;
        let max_mm = (ov / 10).max(1);
        for i in 0..ov {
            if a[i] != b[i] {
                mismatches += 1;
                if mismatches > max_mm {
                    break;
                }
            }
        }
        if mismatches <= max_mm {
            let matches = (ov - mismatches) as i64;
            let score = matches * 2 - (mismatches as i64) * 6;
            if score > best_score {
                best_score = score;
                best_ov = ov;
            }
        }
    }

    if best_ov < min_ov || best_score < 24 {
        return None;
    }

    let mut alt_contig = Vec::with_capacity(left_contig.len() + right_contig.len() - best_ov);
    alt_contig.extend_from_slice(&left_contig);
    alt_contig.extend_from_slice(&right_contig[best_ov..]);

    // Trim common prefix and suffix between `ref_win` and `alt_contig`, keeping 1 anchor base on the left.
    let mut pref = 0usize;
    let min_len = ref_win.len().min(alt_contig.len());
    while pref < min_len && ref_win[pref] == alt_contig[pref] {
        pref += 1;
    }
    let mut r_end = ref_win.len();
    let mut a_end = alt_contig.len();
    while r_end > pref && a_end > pref && ref_win[r_end - 1] == alt_contig[a_end - 1] {
        r_end -= 1;
        a_end -= 1;
    }
    let anchor = pref.saturating_sub(1);
    let final_pos = win_start + anchor as i64;
    let final_ref = ref_win[anchor..r_end].to_vec();
    let final_alt = alt_contig[anchor..a_end].to_vec();

    let net = (final_alt.len() as i64 - final_ref.len() as i64).abs();
    if net < 25 || final_ref.is_empty() || final_alt.is_empty() {
        return None;
    }
    // Guard against messy complex rearrangements where both REF and ALT are huge
    if final_ref.len() > 20 && final_alt.len() > 20 && final_ref.len().min(final_alt.len()) > 50 {
        return None;
    }
    Some((final_pos, final_ref, final_alt))
}

/// Discover insertions (and short deletions) from opposing right-clip and left-clip clusters on a contig.
pub fn assemble_opposing_clip_indels(
    clips: &[ClipEv],
    chrom: &str,
    fasta: &FastaReader,
    min_side: usize,
) -> Vec<AssembledIndel> {
    if clips.len() < min_side * 2 {
        return Vec::new();
    }

    let mut right_clips: Vec<&ClipEv> = clips.iter().filter(|c| c.is_right).collect();
    let mut left_clips: Vec<&ClipEv> = clips.iter().filter(|c| !c.is_right).collect();
    right_clips.sort_by_key(|c| c.pos);
    left_clips.sort_by_key(|c| c.pos);

    // Cluster right clips within 8bp and left clips within 8bp
    let r_clusters = cluster_clips(&right_clips, 8, min_side);
    let l_clusters = cluster_clips(&left_clips, 8, min_side);

    let mut results = Vec::new();
    let mut l_idx = 0usize;
    for rc in &r_clusters {
        while l_idx < l_clusters.len() && l_clusters[l_idx].0 + 45 < rc.0 {
            l_idx += 1;
        }
        let mut best: Option<AssembledIndel> = None;
        let mut j = l_idx;
        while j < l_clusters.len() && l_clusters[j].0 <= rc.0 + 45 {
            let lc = &l_clusters[j];
            j += 1;

            let r_seqs: Vec<&[u8]> = rc.1.iter().map(|c| c.seq.as_slice()).collect();
            let l_seqs: Vec<&[u8]> = lc.1.iter().map(|c| c.seq.as_slice()).collect();
            let r_cons = build_clip_consensus(&r_seqs, true, 2);
            let l_cons = build_clip_consensus(&l_seqs, false, 2);
            if r_cons.len() < 12 || l_cons.len() < 12 {
                continue;
            }

            let flank = 80i64;
            let win_start = (rc.0.min(lc.0) - flank).max(0);
            let win_end = rc.0.max(lc.0) + flank;
            let ref_win = match fasta.fetch(chrom, win_start, win_end - 1) {
                Some(s) if s.len() >= 40 => s,
                _ => continue,
            };

            if let Some((pos, ref_seq, alt_seq)) =
                stitch_opposing_clips(win_start, &ref_win, rc.0, &r_cons, lc.0, &l_cons)
            {
                let mapq = rc
                    .1
                    .iter()
                    .chain(lc.1.iter())
                    .map(|c| c.mapq)
                    .max()
                    .unwrap_or(20);
                let mut qhashes: Vec<u64> = rc
                    .1
                    .iter()
                    .chain(lc.1.iter())
                    .map(|c| c.qhash)
                    .collect();
                qhashes.sort_unstable();
                qhashes.dedup();
                let cand = AssembledIndel {
                    pos,
                    ref_seq,
                    alt_seq,
                    left_clips: lc.1.len(),
                    right_clips: rc.1.len(),
                    mapq,
                    qhashes,
                };
                let replace = match &best {
                    None => true,
                    Some(prev) => {
                        (cand.left_clips + cand.right_clips) > (prev.left_clips + prev.right_clips)
                    }
                };
                if replace {
                    best = Some(cand);
                }
            }
        }
        if let Some(b) = best {
            results.push(b);
        }
    }
    results
}

fn cluster_clips<'a>(
    sorted: &[&'a ClipEv],
    max_gap: i64,
    min_count: usize,
) -> Vec<(i64, Vec<&'a ClipEv>)> {
    let mut out = Vec::new();
    let mut i = 0;
    while i < sorted.len() {
        let mut j = i + 1;
        while j < sorted.len() && sorted[j].pos - sorted[j - 1].pos <= max_gap {
            j += 1;
        }
        if j - i >= min_count {
            // Mode position (most frequent exact clip coordinate)
            let slice = &sorted[i..j];
            let mut mode_pos = slice[slice.len() / 2].pos;
            let mut mode_cnt = 0usize;
            let mut k = 0;
            while k < slice.len() {
                let mut m = k + 1;
                while m < slice.len() && slice[m].pos == slice[k].pos {
                    m += 1;
                }
                if m - k > mode_cnt {
                    mode_cnt = m - k;
                    mode_pos = slice[k].pos;
                }
                k = m;
            }
            // Keep clips within 2bp of mode_pos for clean column alignment
            let tight: Vec<&'a ClipEv> = slice
                .iter()
                .copied()
                .filter(|c| (c.pos - mode_pos).abs() <= 2)
                .collect();
            if tight.len() >= min_count {
                out.push((mode_pos, tight));
            }
        }
        i = j;
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_stitch_insertion_with_tsd() {
        // Ref: 30bp left + 10bp TSD + 30bp right
        let left = b"ACGTACGTACGTTTGCAATGCAACGTTAGC";
        let tsd = b"GCTAGCTAGC";
        let right = b"TTGGCCAATTGGCCAACGATCGATCGATCG";
        let ins_body = b"CAGTGGTCATAGCTTGAACCGGTTATCCGGAATGCTAGCA"; // 40bp non-periodic

        let mut ref_win = Vec::new();
        ref_win.extend_from_slice(left);
        ref_win.extend_from_slice(tsd);
        ref_win.extend_from_slice(right);

        // Alt = left + tsd + ins_body + tsd + right
        // Right-clip starts after left+tsd (pos_l = 40): ins_body[0..30]
        // Left-clip ends before tsd+right (pos_r = 30): ins_body[10..40]
        let r_clip = &ins_body[..30];
        let l_clip = &ins_body[10..];

        let (pos, ref_a, alt_a) =
            stitch_opposing_clips(1000, &ref_win, 1040, r_clip, 1030, l_clip).unwrap();
        assert_eq!(ref_a.len(), 1);
        assert_eq!(alt_a.len() - ref_a.len(), tsd.len() + ins_body.len());
        assert!(pos >= 1029 && pos <= 1040);
    }

    #[test]
    fn test_stitch_blunt_insertion() {
        let left = b"ACGTACGTACGTTTGCAATGCAACGTTAGCGCTAGCTAGC";
        let right = b"TTGGCCAATTGGCCAACGATCGATCGATCGGCTAGCTAGC";
        let ins = b"CAGTGGTCATAGCTTGAACCGGTTATCCGGAATGCTAGCATCGA"; // 44bp non-periodic
        let mut ref_win = Vec::new();
        ref_win.extend_from_slice(left);
        ref_win.extend_from_slice(right);

        let r_clip = &ins[..32];
        let l_clip = &ins[12..];
        let (pos, ref_a, alt_a) =
            stitch_opposing_clips(500, &ref_win, 540, r_clip, 540, l_clip).unwrap();
        assert_eq!(pos, 539);
        assert_eq!(ref_a.len(), 1);
        assert_eq!(&alt_a[1..], ins);
    }
}
