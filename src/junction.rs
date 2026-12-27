//! Tests the called allele itself in the sample, and in the matched normal if there is one.
//!
//! The candidate becomes one alternate haplotype across its junction, next to the reference haplotypes of
//! its breakends. The local reads are scored on all of them, so it does not matter where the read mapper put
//! the gap or a clip.

use crate::cluster::{SvCandidate, SvType};
use crate::evidence::{local_read, Dir};
use crate::filter::{genotype, has_sufficient_support, needs_pairs};
use crate::hts::{
    revcomp, BamReader, FastaReader, BAM_FDUP, BAM_FMREVERSE, BAM_FMUNMAP, BAM_FPAIRED, BAM_FQCFAIL, BAM_FREVERSE,
    BAM_FSECONDARY, BAM_FSUPPLEMENTARY, BAM_FUNMAP, CIGAR_H, CIGAR_S,
};
use crate::local_asm::{FxHashMap, HapIndex, LocalRead};
use crate::repeat_asm::{repeat_interval, JunctionEvidence, RepeatCall, MAX_CORE, MAX_PERIOD, MIN_CALL_PROB, MIN_JUNCTION_TEST_PROB};
use crate::stats::SampleProfile;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;
use std::thread;

/// Score by which a read must prefer one haplotype (11 matching bases).
const MARGIN: i32 = 22;
/// Tumor cells allowed in the normal sample.
const CONTAMINATION: f64 = 0.05;
/// Fraction of normal fragments that support a random junction by mistake.
const STRAY: f64 = 0.002;
/// Log prior odds (10:1) that an allele seen in the normal is germline.
const LN_PRIOR: f64 = 2.3;
/// Germline fragments that must be expected in the normal for their absence to mean something (5% chance of none).
const MIN_EXPECTED: f64 = 3.0;
/// Log-likelihood ratio (1000:1) at which fragment lengths confirm a deletion, or refute it if negative.
const LENGTH_LLR: f64 = 7.0;

/// Reads with at least this MAPQ are mapped uniquely.
const MIN_UNIQUE_MAPQ: u8 = 20;
/// One in so many alternate fragments must have such a read at either breakend, or the breakend may be any copy of a
/// mobile element or paralog. Applied to all rescued calls except `VNTR_DUP_ARTIFACT`, where a matched normal decides.
const UNIQUE_SHARE: usize = 4;

/// Filters that judge a candidate by its surroundings, by the mapping of its reads, or by a lack of read pairs. The
/// junction test is more specific and overrules them.
const INDIRECT: [&str; 10] = [
    "LOW_MAPQ",
    "MEI_DISPERSED",
    "LOW_QUAL_MATE",
    "LOW_QUAL_REARR",
    "LOW_MAPQ_REGION",
    "HIGH_XA_PARALOG",
    "SR_ONLY_REARR",
    "NO_PE_LARGE_SV",
    "VNTR_DUP_ARTIFACT",
    "LOW_VAF_MATE",
];
/// Minimum breakend-facing clip length and MAPQ for an `SA:Z:` split read on an imprecise junction.
const MIN_SA_CLIP: u32 = 10;
const MIN_SA_MAPQ: u8 = 15;
/// The one that is only overruled if a matched normal can tell a new copy of a repeat from a germline one.
const NEEDS_NORMAL: &str = "VNTR_DUP_ARTIFACT";

/// Does a net loss of so many bases show in the length of a single fragment (2 SD)?
fn changes_length(loss: i64, profile: &SampleProfile) -> bool {
    loss as f64 > 2.0 * profile.isize_sd
}

#[derive(Debug, Clone, Copy)]
struct Side {
    tid: i32,
    pos: i64,
    dir: Dir,
    /// Reference interval around the breakend, widened to the whole repeat it lies in.
    window: (i64, i64),
}

impl Side {
    /// Distance from the outer end of a read of length `len` to the breakend, if the read faces it.
    fn distance(&self, pos: i64, is_rev: bool, len: i64) -> Option<i64> {
        match (self.dir, is_rev) {
            (Dir::Plus, false) => Some(self.pos + 1 - pos),
            (Dir::Minus, true) => Some(pos + len - self.pos),
            _ => None,
        }
    }
}

/// A candidate as a junction between two breakends.
struct Junction {
    sides: [Side; 2],
    /// Contig names of both sides, populated only when `alt` is absent (for `SA:Z:` matching).
    names: Option<[String; 2]>,
    /// One haplotype if the windows of both sides overlap, else one per side.
    refs: Vec<HapIndex>,
    /// Absent if the breakpoints are only known from read pairs.
    alt: Option<HapIndex>,
    /// Reference bases between two breakends of a deletion, less those inserted there. 0 for other junctions.
    net_loss: i64,
}

/// What the reads of one fragment show.
#[derive(Debug, Default, Clone, Copy)]
struct Fragment {
    alt: bool,
    /// A read, not only the pair, prefers the alternate allele.
    exact: bool,
    reference: bool,
    /// See `Junction::length_llr`.
    length_llr: Option<f64>,
    /// A read at the breakend is mapped uniquely.
    unique: [bool; 2],
}

/// Evidence of one sample at a junction.
#[derive(Debug, Default, Clone, Copy, PartialEq)]
struct Counts {
    /// Fragments that prefer the alternate or the reference allele.
    alt: usize,
    reference: usize,
    /// Alternate fragments with a read across the junction.
    exact: usize,
    /// All reads in the windows, a measure of local depth.
    reads: usize,
    /// Alternate fragments across both breakends of a deletion.
    spanning: usize,
    /// Log-likelihood ratio of a deletion from the lengths of those fragments.
    length_llr: f64,
    /// Alternate fragments with a uniquely mapped read, at the breakend that has fewer of them.
    unique: usize,
}

impl Junction {
    fn new(c: &SvCandidate, contigs: &[(String, i64)], fasta: &FastaReader, profile: &SampleProfile) -> Option<Self> {
        // Resolved alleles share their first base with the reference
        let (pos2, ins) = match c.svtype {
            SvType::Del | SvType::Ins if !c.ref_seq.is_empty() => {
                (c.pos1 + c.ref_seq.len() as i64, c.alt_seq.get(1..)?.to_vec())
            }
            SvType::Ins => (c.pos1 + 1, c.alt_seq.clone()),
            _ => (c.pos2, c.ins_seq.clone()),
        };
        let side = |tid: i32, pos: i64, dir: Dir| {
            let start = (pos - MAX_CORE as i64 / 2).max(0);
            let seq = fasta.fetch(&contigs[tid as usize].0, start, pos + MAX_CORE as i64 / 2)?;
            let at = (pos - start) as usize;
            let (lo, hi) = repeat_interval(&seq, at, at + 1, profile.read_len as usize / 2, MAX_PERIOD);
            let window = (
                (start + lo as i64 - profile.read_len).max(0),
                (start + hi as i64 + profile.read_len).min(contigs[tid as usize].1),
            );
            Some(Side { tid, pos, dir, window })
        };
        let mut sides = [side(c.tid1, c.pos1, c.dir1)?, side(c.tid2, pos2, c.dir2)?];
        let [a, b] = sides;
        let merged = a.tid == b.tid && a.window.0 <= b.window.1 && b.window.0 <= a.window.1;
        if merged {
            let window = (a.window.0.min(b.window.0), a.window.1.max(b.window.1));
            sides.iter_mut().for_each(|s| s.window = window);
        }
        let refs: Vec<Vec<u8>> = sides[..if merged { 1 } else { 2 }]
            .iter()
            .map(|s| fasta.fetch(&contigs[s.tid as usize].0, s.window.0, s.window.1 - 1))
            .collect::<Option<_>>()?;
        let alt = if c.imprecise && c.alt_seq.is_empty() {
            None
        } else {
            let arm = |i: usize| {
                let at = (sides[i].pos - sides[i].window.0) as usize;
                let seq = &refs[i.min(refs.len() - 1)];
                if sides[i].dir == Dir::Plus { seq.get(..=at) } else { seq.get(at..) }
            };
            Some(HapIndex::new(join([sides[0].dir, sides[1].dir], arm(0)?, &ins, arm(1)?)))
        };
        let net_loss = match [sides[0].dir, sides[1].dir] {
            [Dir::Plus, Dir::Minus] if sides[0].tid == sides[1].tid => pos2 - c.pos1 - 1 - ins.len() as i64,
            _ => 0,
        };
        let names = alt.is_none().then(|| [contigs[c.tid1 as usize].0.clone(), contigs[c.tid2 as usize].0.clone()]);
        Some(Self { sides, names, refs: refs.into_iter().map(HapIndex::new).collect(), alt, net_loss })
    }

    /// Does a pair face the junction from side `i` with its mate at the other side, closer together across
    /// the junction than on the reference?
    fn pair_spans(&self, i: usize, read: (i64, bool), mate: (i64, bool), profile: &SampleProfile) -> bool {
        let (near, far, len) = (&self.sides[i], &self.sides[1 - i], profile.read_len);
        let (Some(a), Some(b)) = (near.distance(read.0, read.1, len), far.distance(mate.0, mate.1, len)) else {
            return false;
        };
        // Unless the breakpoint is exact, reads may reach past its estimate
        let min = if self.alt.is_some() { len / 2 } else { 0 };
        if a < min || b < min || a + b > profile.isize_max {
            return false;
        }
        let inward = read.1 != mate.1 && if read.1 { mate.0 <= read.0 } else { mate.0 >= read.0 };
        near.tid != far.tid || !inward || (mate.0 - read.0).abs() + len > profile.isize_max
    }

    /// Does a clipped read `(pos, is_rev, mapq)` near side `i` have an `SA:Z:` segment pointing near
    /// the partner breakend with compatible strand orientation and at least one reliably mapped side?
    fn sa_spans(
        &self,
        i: usize,
        read: (i64, bool, u8),
        cigar: &[u32],
        sa: &str,
        profile: &SampleProfile,
    ) -> bool {
        let (read_pos, read_rev, read_mapq) = read;
        let Some(names) = &self.names else { return false };
        let (near, far) = (&self.sides[i], &self.sides[1 - i]);
        let tol = if near.tid == far.tid {
            profile.isize_max.min((far.pos - near.pos).abs() / 2)
        } else {
            profile.isize_max
        };
        if (read_pos - near.pos).abs() > tol {
            return false;
        }
        // Require a clip on the breakend-facing end of the primary read
        let edge = if near.dir == Dir::Plus { cigar.last() } else { cigar.first() };
        if !edge.is_some_and(|&c| matches!(c & 0xF, CIGAR_S | CIGAR_H) && (c >> 4) >= MIN_SA_CLIP) {
            return false;
        }
        let other_name = &names[1 - i];
        let expect_flip = near.dir == far.dir;
        sa.split(';').any(|entry| {
            let mut parts = entry.split(',');
            let Some(rname) = parts.next() else { return false };
            let Some(pos) = parts.next().and_then(|p| p.parse::<i64>().ok()) else { return false };
            let Some(sa_rev) = parts.next().and_then(|s| match s {
                "+" => Some(false),
                "-" => Some(true),
                _ => None,
            }) else { return false };
            let _cigar = parts.next();
            let sa_mapq = parts.next().and_then(|m| m.parse::<u8>().ok()).unwrap_or(0);
            rname == other_name
                && (pos - 1 - far.pos).abs() <= tol
                && (sa_rev != read_rev) == expect_flip
                && read_mapq.max(sa_mapq) >= MIN_SA_MAPQ
        })
    }

    /// `(prefers alternate, prefers reference)` for one read.
    fn prefers(&self, r: &LocalRead, side: &Side) -> (bool, bool) {
        let Some(alt) = &self.alt else {
            return (false, r.pos < side.pos && r.ref_end > side.pos + 1);
        };
        // 60% of the best possible score
        let good = (r.seq.iter().filter(|&&b| b != b'N').count() as i32 * 6 / 5).max(70);
        let inverted = (self.sides[0].dir == self.sides[1].dir).then(|| revcomp(&r.seq));
        let scores = |score: &dyn Fn(&HapIndex, &[u8]) -> i32| {
            let s_alt = score(alt, &r.seq).max(inverted.as_ref().map_or(0, |seq| score(alt, seq)));
            (s_alt, self.refs.iter().map(|h| score(h, &r.seq)).max().unwrap_or(0))
        };
        let (mut s_alt, mut s_ref) = scores(&|h, seq| h.score_read(seq).0);
        // A small indel nearby must neither count as support nor hide it
        if s_alt >= good.max(s_ref + MARGIN) || (good / 2..good).contains(&s_alt.max(s_ref)) {
            let (a, r) = scores(&|h, seq| h.score_read_banded_small_indel(seq));
            (s_alt, s_ref) = (s_alt.max(a), s_ref.max(r));
        }
        (s_alt >= good.max(s_ref + MARGIN), s_ref >= good.max(s_alt + MARGIN))
    }

    /// Log-likelihood ratio of the length of a fragment that spans the deletion, without and with the deleted
    /// bases. Lengths beyond 3 SD count as chimeras. `None` if it does not span both breakends.
    fn length_llr(&self, r: &LocalRead, profile: &SampleProfile) -> Option<f64> {
        let (from, to) = (self.sides[0].pos, self.sides[1].pos);
        let len = r.isize.unsigned_abs() as i64;
        let start = if r.isize > 0 { r.pos } else { r.ref_end - len };
        if self.net_loss <= 0 || r.isize == 0 || start > from || start + len < to {
            return None;
        }
        let ln = |x: i64| -((x as f64 - profile.isize_median) / profile.isize_sd).powi(2).min(9.0) / 2.0;
        Some(ln(len - self.net_loss) - ln(len))
    }

    /// Least log-likelihood ratio of fragment lengths of a real allele. Fragments across a deletion of over 2 SD must
    /// favour it: library artifacts of that size come from short molecules, which look like normal fragments.
    fn min_length_llr(&self, profile: &SampleProfile) -> f64 {
        if changes_length(self.net_loss, profile) { 0.0 } else { -LENGTH_LLR }
    }

    /// Count the fragments of one sample; `tids` are its contig ids of both sides. `None` if depth is excessive.
    fn count(&self, reader: &mut BamReader, tids: [i32; 2], profile: &SampleProfile) -> Result<Option<Counts>, String> {
        let mut frags: FxHashMap<u64, Fragment> = FxHashMap::default();
        let mut reads = 0;
        for (i, side) in self.sides[..self.refs.len()].iter().enumerate() {
            // With one window, both sides are seen in one pass
            let here = if self.refs.len() == 1 { 0..2 } else { i..i + 1 };
            let pos = self.sides[here.clone()].iter().map(|s| s.pos);
            let beg = side.window.0.min(pos.clone().min().unwrap_or(0) - profile.isize_max).max(0);
            let end = side.window.1.max(pos.max().unwrap_or(0) + profile.isize_max);
            let max_reads = (profile.max_local_depth() * (end - beg) as f64 / profile.read_len as f64) as usize;
            let mut seen = 0;
            reader.seek_coords(tids[i], beg, end)?;
            while reader.next_record()? {
                let flag = reader.flag();
                if flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FQCFAIL | BAM_FDUP) != 0 {
                    continue;
                }
                seen += 1;
                if seen > max_reads {
                    return Ok(None);
                }
                if flag & (BAM_FPAIRED | BAM_FUNMAP | BAM_FMUNMAP) == BAM_FPAIRED {
                    let read = (reader.pos(), flag & BAM_FREVERSE != 0);
                    let mate = (reader.mpos(), flag & BAM_FMREVERSE != 0);
                    let spans = |j| reader.mtid() == tids[1 - j] && self.pair_spans(j, read, mate, profile);
                    if here.clone().any(spans) {
                        frags.entry(reader.qname_hash()).or_default().alt = true;
                    }
                }
                let sa_hit = self.alt.is_none()
                    && (flag & BAM_FUNMAP) == 0
                    && reader.aux_str(b"SA").is_some_and(|sa| {
                        let read = (reader.pos(), flag & BAM_FREVERSE != 0, reader.mapq());
                        let cig = reader.cigar();
                        here.clone().any(|j| self.sa_spans(j, read, cig, sa, profile))
                    });
                if sa_hit {
                    frags.entry(reader.qname_hash()).or_default().alt = true;
                }
                if reader.pos() >= side.window.1 {
                    continue;
                }
                let Some(r) = local_read(reader, Vec::new()).filter(|r| r.ref_end > side.window.0) else { continue };
                reads += 1;
                let (alt, reference) = if sa_hit { (false, false) } else { self.prefers(&r, side) };
                let f = frags.entry(r.qhash).or_default();
                f.alt |= alt;
                f.exact |= alt;
                f.reference |= reference;
                f.length_llr = self.length_llr(&r, profile);
                here.clone().for_each(|j| f.unique[j] |= r.mapq >= MIN_UNIQUE_MAPQ);
            }
        }
        Ok(Some(tally(frags.values(), reads)))
    }
}

/// Fragments with contradicting reads count for neither allele.
fn tally<'a>(frags: impl Iterator<Item = &'a Fragment>, reads: usize) -> Counts {
    let mut out = Counts { reads, ..Default::default() };
    let mut unique = [0; 2];
    for f in frags {
        if f.alt && !f.reference {
            out.alt += 1;
            out.exact += f.exact as usize;
            out.spanning += f.length_llr.is_some() as usize;
            out.length_llr += f.length_llr.unwrap_or(0.0);
            (0..2).for_each(|i| unique[i] += f.unique[i] as usize);
        }
        out.reference += (f.reference && !f.alt) as usize;
    }
    out.unique = unique[0].min(unique[1]);
    out
}

/// Join both arms of a junction, reading from side 1 to side 2 (or back, if that avoids a reverse
/// complement). `ins` is on the forward strand of side 1.
fn join(dirs: [Dir; 2], one: &[u8], ins: &[u8], two: &[u8]) -> Vec<u8> {
    match dirs {
        [Dir::Plus, Dir::Minus] => [one, ins, two].concat(),
        [Dir::Minus, Dir::Plus] => [two, ins, one].concat(),
        [Dir::Plus, Dir::Plus] => [one, ins, &revcomp(two)].concat(),
        [Dir::Minus, Dir::Minus] => [&revcomp(one), &revcomp(ins), two].concat(),
    }
}

/// Fragments with the allele expected in the normal if all copies had it as often as the tumor has.
fn expected(tumor: &Counts, normal: &Counts) -> f64 {
    tumor.alt as f64 * normal.reads as f64 / tumor.reads.max(1) as f64
}

/// Is the allele in the normal at a level expected of a germline variant, rather than tumor contamination?
///
/// A germline allele has at least half the tumor's allele fraction in the normal: it is on one of two copies
/// there, and on at most all copies in the tumor. This is tested on depth and on the fraction of informative
/// fragments, because either can mislead: reads of the reference allele may be uninformative in a repeat,
/// and the copy number may differ. Without any reference fragment the fraction says nothing (a read cannot
/// tell one copy of a long tandem duplication from the reference).
fn is_germline(tumor: &Counts, normal: &Counts) -> bool {
    let (alt, reference) = (normal.alt as f64, normal.reference as f64);
    let full = expected(tumor, normal);
    let (germline, somatic) = (full / 2.0, full * CONTAMINATION + STRAY * (alt + reference));
    let by_depth = alt * (germline / somatic).ln() - (germline - somatic);
    let fraction = tumor.alt as f64 / (tumor.alt + tumor.reference).max(1) as f64;
    let (germline, somatic) = (fraction / 2.0, fraction * CONTAMINATION + STRAY);
    let by_fraction = alt * (germline / somatic).ln() + reference * ((1.0 - germline) / (1.0 - somatic)).ln();
    let has_reference = tumor.reference + normal.reference > 0;
    normal.alt > 0 && (by_depth > -LN_PRIOR || has_reference && by_fraction > -LN_PRIOR)
}

/// May a breakend be another copy of a similar sequence, for all that the reads and fragment lengths show?
fn is_ambiguous(sample: &Counts) -> bool {
    sample.unique * UNIQUE_SHARE < sample.alt && sample.length_llr <= LENGTH_LLR
}

/// `tumor` is the sample itself if there is no matched normal.
fn classify(tumor: &Counts, normal: Option<&Counts>, min_support: usize, min_length_llr: f64) -> &'static str {
    // Fragment lengths are evidence besides the reads across the junction: those count twice if the lengths agree
    let support = tumor.alt + if tumor.length_llr > LENGTH_LLR { tumor.exact } else { 0 };
    if support < min_support {
        "UNCONFIRMED_ALLELE"
    } else if normal.is_some_and(|n| n.alt + n.reference == 0 && expected(tumor, n) / 2.0 < MIN_EXPECTED) {
        "UNINFORMATIVE_NORMAL"
    } else if normal.is_some_and(|n| is_germline(tumor, n)) {
        "GERMLINE"
    } else if tumor.spanning > 0 && tumor.length_llr <= min_length_llr {
        "FRAGMENT_LENGTH"
    } else {
        "PASS"
    }
}

/// Tumor fragments that must support the allele of a candidate for it to pass, or `None` if it is not tested.
///
/// The test can only overrule an earlier filter if there is an exact junction. Weak candidates are recounted if
/// split reads and read pairs agree: weak junctions seen by split reads alone are mostly library artifacts, which
/// only fragment lengths across a deletion can tell apart. The later checks of `filter_and_genotype` (mates, allele
/// fraction) are skipped on purpose: the recount replaces them.
fn min_support(c: &SvCandidate, has_normal: bool, profile: &SampleProfile) -> Option<usize> {
    let has_length = c.svtype == SvType::Del
        && changes_length(c.svlen.abs() - c.ins_seq.len() as i64, profile)
        && !needs_pairs(c, profile);
    match c.filter {
        // Repeat alleles calibrate probability with junction counts, and when a matched normal is
        // present, passing calls are also classified against the normal to separate somatic from germline.
        _ if c.repeat.as_ref().is_some_and(|r| r.prob >= MIN_JUNCTION_TEST_PROB) => Some(profile.min_sr_support()),
        _ if c.repeat.is_some() => None,
        "PASS" => Some(profile.min_sr_support()),
        _ if c.imprecise => None,
        "LOW_SUPPORT" if c.exact_support() >= 2 && (c.pe_count >= 2 || has_length) => Some(profile.min_combined_support()),
        // Weakly mapped candidates were not tested for support yet
        "LOW_MAPQ" if !has_sufficient_support(c, profile) => None,
        NEEDS_NORMAL if !has_normal => None,
        f if INDIRECT.contains(&f) => Some(profile.min_sr_support()),
        _ => None,
    }
}

/// Count fragments at `junction` in the matched normal, if one is provided.
fn count_normal(
    junction: &Junction,
    c: &SvCandidate,
    normal: Option<&mut BamReader>,
    normal_info: Option<&(Vec<Option<i32>>, SampleProfile)>,
) -> Result<Result<Option<Counts>, &'static str>, String> {
    let Some((reader, (tids, profile))) = normal.zip(normal_info) else {
        return Ok(Ok(None));
    };
    match (tids[c.tid1 as usize], tids[c.tid2 as usize]) {
        (Some(n1), Some(n2)) => Ok(junction.count(reader, [n1, n2], profile)?.map(Some).ok_or("HIGH_DEPTH")),
        _ => Ok(Err("UNINFORMATIVE_NORMAL")),
    }
}

/// Recalibrate a repeat-assembly candidate's probability using junction fragment counts,
/// and when a matched normal is present, classify calibrated passing calls against the normal.
#[allow(clippy::too_many_arguments)]
fn test_repeat_junction(
    c: &SvCandidate,
    r: &RepeatCall,
    min_support: usize,
    tumor: &mut BamReader,
    normal: Option<&mut BamReader>,
    normal_info: Option<&(Vec<Option<i32>>, SampleProfile)>,
    fasta: &FastaReader,
    contigs: &[(String, i64)],
    profile: &SampleProfile,
) -> Result<(f64, &'static str), String> {
    let Some(j) = Junction::new(c, contigs, fasta, profile) else {
        return Ok((r.prob, if normal.is_some() { "UNCONFIRMED_ALLELE" } else { c.filter }));
    };
    let Some(t) = j.count(tumor, [c.tid1, c.tid2], profile)? else {
        return Ok((r.prob, "HIGH_DEPTH"));
    };
    let evidence =
        JunctionEvidence { unique_alt: t.unique, reference: t.reference / j.refs.len(), length_llr: t.length_llr };
    let p = r.probability(c.svlen, profile.read_len, Some(&evidence));
    if p < MIN_CALL_PROB {
        return Ok((p, "LOW_REPEAT_PROB"));
    }
    let filter = match count_normal(&j, c, normal, normal_info)? {
        Ok(None) => "PASS",
        Ok(Some(n)) => classify(&t, Some(&n), min_support, j.min_length_llr(profile)),
        Err(reason) => reason,
    };
    Ok((p, filter))
}

/// Test passing candidates, and those removed for indirect reasons, on their junction. Set the filter of those that
/// are not confirmed, or not somatic if there is a matched normal, and pass the others.
#[allow(clippy::too_many_arguments)]
pub fn test_junctions(
    cands: &mut [SvCandidate],
    bam: &str,
    normal: Option<&str>,
    ref_fa: &str,
    contigs: &[(String, i64)],
    regions: &[(i32, i64, i64)],
    profile: &SampleProfile,
    threads: usize,
) -> Result<(), String> {
    // Contig ids and profile of the normal
    let normal_info = normal
        .map(|path| -> Result<_, String> {
            let reader = BamReader::open(path, ref_fa, 1)?;
            let tids: Vec<Option<i32>> = contigs.iter().map(|(name, _)| reader.name2tid(name)).collect();
            let regions: Vec<_> = regions.iter().filter_map(|&(t, s, e)| Some((tids[t as usize]?, s, e))).collect();
            Ok((tids, SampleProfile::estimate(path, ref_fa, &regions)?))
        })
        .transpose()?;
    let todo: Vec<_> = cands.iter().enumerate().filter_map(|(i, c)| Some((i, min_support(c, normal.is_some(), profile)?))).collect();
    let (next, found) = (AtomicUsize::new(0), Mutex::new(Vec::new()));
    let work = || -> Result<(), String> {
        let mut tumor = BamReader::open(bam, ref_fa, 1)?;
        let mut normal = normal.map(|path| BamReader::open(path, ref_fa, 1)).transpose()?;
        let fasta = FastaReader::open(ref_fa)?;
        while let Some(&(i, min_support)) = todo.get(next.fetch_add(1, Ordering::Relaxed)) {
            let c = &cands[i];
            if let Some(r) = &c.repeat {
                let (prob, filter) = test_repeat_junction(
                    c, r, min_support, &mut tumor, normal.as_mut(), normal_info.as_ref(), &fasta, contigs, profile,
                )?;
                found.lock().unwrap().push((i, filter, (0, 0), Some(prob)));
                continue;
            }
            let Some(junction) = Junction::new(c, contigs, &fasta, profile) else {
                found.lock().unwrap().push((i, "UNCONFIRMED_ALLELE", (0, 0), None));
                continue;
            };
            let sample = junction.count(&mut tumor, [c.tid1, c.tid2], profile)?;
            let matched = count_normal(&junction, c, normal.as_mut(), normal_info.as_ref())?;
            let mut seen = (0, 0);
            let filter = match (sample, matched) {
                // Pairs alone may belong to another junction nearby
                (Some(t), _) if c.filter != "PASS" && t.exact < 2 => "UNCONFIRMED_ALLELE",
                (Some(t), _)
                    if (c.filter == "SR_ONLY_REARR" || (c.filter != "PASS" && needs_pairs(c, profile)))
                        && t.alt - t.exact < 2 =>
                {
                    "UNCONFIRMED_ALLELE"
                }
                (Some(t), Ok(n)) => {
                    // Reference fragments per breakend
                    seen = (t.alt, t.reference / junction.refs.len());
                    match classify(&t, n.as_ref(), min_support, junction.min_length_llr(profile)) {
                        "PASS" if c.filter != "PASS" && c.filter != NEEDS_NORMAL && is_ambiguous(&t) => {
                            "AMBIGUOUS_BREAKEND"
                        }
                        verdict => verdict,
                    }
                }
                (None, _) => "HIGH_DEPTH",
                (_, Err(reason)) => reason,
            };
            found.lock().unwrap().push((i, filter, seen, None));
        }
        Ok(())
    };
    thread::scope(|scope| {
        let handles: Vec<_> = (0..threads).map(|_| scope.spawn(work)).collect();
        handles.into_iter().try_for_each(|h| h.join().expect("junction worker panicked"))
    })?;
    for (i, filter, (alt, reference), repeat_prob) in found.into_inner().unwrap() {
        let c = &mut cands[i];
        if let (Some(r), Some(p)) = (&mut c.repeat, repeat_prob) {
            r.prob = p;
        } else if c.filter != "PASS" && alt > 0 {
            (c.ref_reads, c.vaf) = (reference, alt as f32 / (alt + reference) as f32);
            c.local_dp = c.local_dp.max(c.total_support() + reference);
            c.gt = c.recruited_gt.unwrap_or(genotype(c.vaf, reference));
        }
        c.filter = filter;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dna(len: usize, mut x: u64) -> Vec<u8> {
        (0..len)
            .map(|_| {
                x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                b"ACGT"[(x >> 33) as usize & 3]
            })
            .collect()
    }

    fn read(seq: &[u8], pos: i64, isize: i32) -> LocalRead {
        LocalRead { pos, ref_end: pos + seq.len() as i64, isize, mapq: 60, flag: 0, qhash: 0, seq: seq.to_vec() }
    }

    /// Junction with breakends at `pos` (`None` for `ins` if imprecise) on one or two contigs.
    fn junction(contigs: &[&[u8]], pos: [i64; 2], dirs: [Dir; 2], ins: Option<&[u8]>) -> Junction {
        let last = contigs.len() - 1;
        let sides = [0, 1].map(|i| {
            let tid = i.min(last);
            Side { tid: tid as i32, pos: pos[i], dir: dirs[i], window: (0, contigs[tid].len() as i64) }
        });
        let arm = |i: usize| {
            let (seq, at) = (contigs[i.min(last)], pos[i] as usize);
            if dirs[i] == Dir::Plus { &seq[..=at] } else { &seq[at..] }
        };
        let lost = pos[1] - pos[0] - 1 - ins.map_or(0, |x| x.len() as i64);
        let names = ins.is_none().then(|| [0, 1].map(|i| format!("c{}", i.min(last))));
        Junction {
            net_loss: if dirs == [Dir::Plus, Dir::Minus] { lost } else { 0 },
            sides,
            names,
            refs: contigs.iter().map(|s| HapIndex::new(s.to_vec())).collect(),
            alt: ins.map(|x| HapIndex::new(join(dirs, arm(0), x, arm(1)))),
        }
    }

    fn counts(alt: usize, reference: usize, reads: usize) -> Counts {
        Counts { alt, reference, reads, ..Default::default() }
    }

    #[test]
    fn join_follows_the_breakend_orientations() {
        let j = |a, b| String::from_utf8(join([a, b], b"AAC", b"GT", b"CCA")).unwrap();
        assert_eq!(j(Dir::Plus, Dir::Minus), "AACGTCCA");
        assert_eq!(j(Dir::Minus, Dir::Plus), "CCAGTAAC");
        assert_eq!(j(Dir::Plus, Dir::Plus), "AACGTTGG");
        assert_eq!(j(Dir::Minus, Dir::Minus), "GTTACCCA");
    }

    #[test]
    fn allele_is_recognised_wherever_the_gap_was_placed_in_a_repeat() {
        // Four copies of a diverged 40 bp unit; the allele lacks one copy
        let unit = dna(40, 5);
        let mut repeat = Vec::new();
        for i in 0..4 {
            let mut u = unit.clone();
            u[7 * i + 3] = if u[7 * i + 3] == b'A' { b'C' } else { b'A' };
            repeat.extend(u);
        }
        let reference = [dna(200, 1), repeat, dna(200, 2)].concat();
        let j = junction(&[&reference], [239, 280], [Dir::Plus, Dir::Minus], Some(b""));
        let allele = [&reference[..240], &reference[280..]].concat();
        // The mapper may report such a read at either end of the repeat
        for pos in [185, 225] {
            assert_eq!(j.prefers(&read(&allele[185..335], pos, 0), &j.sides[0]), (true, false));
        }
        assert_eq!(j.prefers(&read(&reference[200..350], 200, 0), &j.sides[0]), (false, true));
        // Flank only
        assert_eq!(j.prefers(&read(&reference[20..170], 20, 0), &j.sides[0]), (false, false));
    }

    #[test]
    fn small_indel_nearby_neither_hides_nor_mimics_an_allele() {
        let seq = dna(800, 21);
        let j = junction(&[&seq], [399, 400], [Dir::Plus, Dir::Minus], Some(&dna(80, 22)));
        // The sample lacks 5 bases of the reference 30 bp before the insertion
        let allele = [&seq[..365], &seq[370..400], &dna(80, 22), &seq[400..]].concat();
        assert_eq!(j.prefers(&read(&allele[300..450], 300, 0), &j.sides[0]), (true, false));
        let without = [&seq[..365], &seq[370..]].concat();
        assert_eq!(j.prefers(&read(&without[300..450], 300, 0), &j.sides[0]), (false, true));
    }

    #[test]
    fn reads_on_either_side_of_an_inverted_junction_support_it() {
        let (a, b) = (dna(400, 11), dna(400, 12));
        let j = junction(&[&a, &b], [199, 199], [Dir::Plus, Dir::Plus], Some(b"ACGTA"));
        let hap = [&a[..200], b"ACGTA", &revcomp(&b[..200])].concat();
        let r = &hap[140..290];
        assert_eq!(j.prefers(&read(r, 140, 0), &j.sides[0]), (true, false));
        assert_eq!(j.prefers(&read(&revcomp(r), 115, 0), &j.sides[1]), (true, false));
        assert_eq!(j.prefers(&read(&b[120..270], 120, 0), &j.sides[1]), (false, true));
    }

    #[test]
    fn pairs_need_the_orientation_and_distance_of_the_junction() {
        let p = SampleProfile::default(); // reads of 150, inserts up to 950
        let seq = dna(20_000, 3);
        let del = junction(&[&seq], [5000, 15_000], [Dir::Plus, Dir::Minus], None);
        assert!(del.pair_spans(0, (4700, false), (15_100, true), &p));
        assert!(del.pair_spans(1, (15_100, true), (4700, false), &p));
        assert!(!del.pair_spans(0, (4700, true), (15_100, true), &p)); // wrong strand
        assert!(!del.pair_spans(0, (4700, false), (15_900, true), &p)); // too far from the breakend
        // An ordinary pair around a small deletion, and one that only the deletion explains
        let small = junction(&[&seq], [5000, 5400], [Dir::Plus, Dir::Minus], None);
        assert!(!small.pair_spans(0, (4800, false), (5410, true), &p));
        assert!(small.pair_spans(0, (4600, false), (5500, true), &p));
        // Everted pair across a tandem duplication
        let dup = junction(&[&seq], [5000, 5600], [Dir::Minus, Dir::Plus], None);
        assert!(dup.pair_spans(0, (5010, true), (5400, false), &p));
        let bnd = junction(&[&seq, &seq], [5000, 9000], [Dir::Plus, Dir::Minus], None);
        assert!(bnd.pair_spans(0, (4700, false), (9100, true), &p));
        assert!(!bnd.pair_spans(0, (4700, false), (9100, false), &p));
    }

    #[test]
    fn fragment_lengths_refute_a_deletion_between_similar_copies() {
        let p = SampleProfile::default(); // inserts of 400 +- 90
        let seq = dna(2000, 4);
        let j = junction(&[&seq], [800, 1101], [Dir::Plus, Dir::Minus], Some(b""));
        assert!(j.length_llr(&read(&seq[700..850], 700, 420), &p).unwrap() < -4.0);
        assert!(j.length_llr(&read(&seq[700..850], 700, 720), &p).unwrap() > 4.0);
        // Both reads on one side of the deletion tell nothing
        assert_eq!(j.length_llr(&read(&seq[700..850], 700, -400), &p), None);
        // A replacement is judged by its net length, and an inversion not at all
        let replaced = junction(&[&seq], [800, 1101], [Dir::Plus, Dir::Minus], Some(&dna(290, 9)));
        assert!(replaced.length_llr(&read(&seq[700..850], 700, 420), &p).unwrap() > -1.0);
        let inversion = junction(&[&seq], [800, 1101], [Dir::Plus, Dir::Plus], Some(b""));
        assert_eq!(inversion.length_llr(&read(&seq[700..850], 700, 420), &p), None);
    }

    #[test]
    fn contradicting_fragments_count_for_neither_allele() {
        let frags = [(true, false, 4.0), (true, false, -1.0), (true, true, -4.5), (false, true, -4.5), (false, false, -4.5)]
            .map(|(alt, reference, length_llr)| Fragment { alt, exact: alt, reference, length_llr: Some(length_llr), ..Default::default() });
        assert_eq!(tally(frags.iter(), 9), Counts { alt: 2, exact: 2, reference: 1, reads: 9, spanning: 2, length_llr: 3.0, unique: 0 });
    }

    #[test]
    fn exact_junctions_overrule_indirect_filters() {
        let p = SampleProfile::default(); // 30x: 3 fragments
        let c = |filter, sr_count, pe_count, imprecise| {
            min_support(&SvCandidate { filter, sr_count, pe_count, imprecise, ..Default::default() }, false, &p)
        };
        assert_eq!(c("PASS", 0, 9, true), Some(3));
        assert_eq!(c("MEI_DISPERSED", 9, 0, false), Some(3));
        assert_eq!(c("MEI_DISPERSED", 0, 9, true), None);
        assert_eq!(c("HIGH_DEPTH", 9, 9, false), None);
        // Weak candidates need split reads and pairs
        assert_eq!(c("LOW_SUPPORT", 2, 2, false), Some(4));
        assert_eq!(c("LOW_SUPPORT", 2, 0, false), None);
        // or a deletion that changes fragment lengths
        let long = SvCandidate { filter: "LOW_SUPPORT", svlen: -400, sr_count: 2, ..Default::default() };
        assert_eq!(min_support(&long, false, &p), Some(4));
        // A copy more of a tandem repeat is somatic only if the normal lacks it
        let vntr = SvCandidate { filter: "VNTR_DUP_ARTIFACT", sr_count: 9, ..Default::default() };
        assert_eq!([false, true].map(|normal| min_support(&vntr, normal, &p)), [None, Some(3)]);
        // A large deletion (> isize_max + 300) cannot be rescued from LOW_SUPPORT without read pairs
        let huge = SvCandidate { filter: "LOW_SUPPORT", svlen: -50_000, sr_count: 3, pe_count: 0, ..Default::default() };
        assert_eq!(min_support(&huge, false, &p), None);
        assert_eq!(min_support(&huge, true, &p), None);
        assert!(needs_pairs(&huge, &p));
        // Repeat assembly calls above MIN_JUNCTION_TEST_PROB are junction-tested in all modes
        let rep = SvCandidate {
            filter: "PASS",
            repeat: Some(crate::repeat_asm::RepeatCall {
                gt: "0/1",
                support: 8,
                margin: 12.0,
                gain: 20.0,
                balanced: false,
                prob: 0.6,
                hap_depth: 15.0,
                unexplained: 1,
                core: (1000, 1200),
            }),
            ..Default::default()
        };
        assert_eq!(min_support(&rep, false, &p), Some(3));
        assert_eq!(min_support(&rep, true, &p), Some(3));
        let low_rep = SvCandidate {
            filter: "LOW_REPEAT_PROB",
            repeat: Some(crate::repeat_asm::RepeatCall {
                gt: "0/1",
                support: 1,
                margin: -5.0,
                gain: 0.0,
                balanced: false,
                prob: 0.01,
                hap_depth: 15.0,
                unexplained: 10,
                core: (1000, 1200),
            }),
            ..Default::default()
        };
        assert_eq!(min_support(&low_rep, false, &p), None);
        assert_eq!(min_support(&low_rep, true, &p), None);
    }

    #[test]
    fn imprecise_sa_spans_matches_partner_breakend() {
        let p = SampleProfile::default();
        let seq = dna(20_000, 7);
        let right_clip = [(90 << 4) | 0, (60 << 4) | CIGAR_S];
        let left_clip = [(60 << 4) | CIGAR_S, (90 << 4) | 0];
        let no_clip = [(150 << 4) | 0];
        // Inverted (Plus, Plus) BND: requires right clip on side 0 and opposite strand on SA
        let bnd = junction(&[&seq, &seq], [5000, 9000], [Dir::Plus, Dir::Plus], None);
        assert!(bnd.sa_spans(0, (4950, true, 60), &right_clip, "c1,9050,+,50M100S,0,0;", &p));
        assert!(!bnd.sa_spans(0, (4950, false, 60), &right_clip, "c1,9050,+,50M100S,0,0;", &p)); // wrong strand
        assert!(!bnd.sa_spans(0, (4950, true, 60), &left_clip, "c1,9050,+,50M100S,0,0;", &p)); // wrong clip side
        assert!(!bnd.sa_spans(0, (4950, true, 60), &no_clip, "c1,9050,+,50M100S,0,0;", &p)); // unclipped
        assert!(!bnd.sa_spans(0, (4950, true, 5), &right_clip, "c1,9050,+,50M100S,0,0;", &p)); // low mapq both sides
        assert!(!bnd.sa_spans(0, (4950, true, 60), &right_clip, "c1,15000,+,50M100S,0,0;", &p)); // far partner
        // Same-strand (Plus, Minus) DEL: requires same strand on SA and disjoint breakend windows
        let del = junction(&[&seq], [5000, 6000], [Dir::Plus, Dir::Minus], None);
        assert!(del.sa_spans(0, (4950, false, 60), &right_clip, "c0,6020,+,50M100S,0,0;", &p));
        assert!(!del.sa_spans(0, (4950, false, 60), &right_clip, "c0,6020,-,50M100S,0,0;", &p)); // wrong strand
        assert!(!del.sa_spans(0, (4950, false, 60), &right_clip, "c0,5020,+,50M100S,0,0;", &p)); // same breakend
    }

    #[test]
    fn breakends_must_be_unique_or_confirmed_by_fragment_lengths() {
        let c = |unique, length_llr| Counts { unique, length_llr, ..counts(20, 40, 200) };
        assert!(is_ambiguous(&c(4, 0.0)));
        assert!(!is_ambiguous(&c(5, 0.0)));
        assert!(!is_ambiguous(&c(0, 20.0)));
        // The breakend with fewer unique reads counts
        let frags = [[true, false], [true, true]].map(|unique| Fragment { alt: true, unique, ..Default::default() });
        assert_eq!(tally(frags.iter(), 2).unique, 1);
    }

    #[test]
    fn germline_alleles_are_told_from_contamination() {
        // Heterozygous in both samples, at a third of the depth
        assert!(is_germline(&counts(50, 50, 300), &counts(16, 18, 100)));
        // Absent, or explained by 5% of tumor cells
        assert!(!is_germline(&counts(50, 50, 300), &counts(0, 34, 100)));
        assert!(!is_germline(&counts(90, 10, 300), &counts(2, 34, 100)));
        // Seen in few reads of a repeat in both samples: depth decides although most reads favour the reference
        assert!(is_germline(&counts(17, 0, 340), &counts(4, 30, 210)));
        // All informative reads carry it: the fraction decides although there are few
        assert!(is_germline(&counts(24, 0, 190), &counts(3, 0, 125)));
    }

    #[test]
    fn somatic_calls_need_evidence_in_both_samples() {
        assert_eq!(classify(&counts(40, 60, 300), Some(&counts(0, 35, 100)), 10, -LENGTH_LLR), "PASS");
        assert_eq!(classify(&counts(2, 60, 300), Some(&counts(0, 35, 100)), 10, -LENGTH_LLR), "UNCONFIRMED_ALLELE");
        assert_eq!(classify(&counts(40, 60, 300), Some(&counts(0, 0, 3)), 10, -LENGTH_LLR), "UNINFORMATIVE_NORMAL");
        assert_eq!(classify(&counts(40, 60, 300), Some(&counts(17, 18, 100)), 10, -LENGTH_LLR), "GERMLINE");
        // A duplication longer than a read leaves no read that prefers the reference
        assert_eq!(classify(&counts(40, 0, 300), Some(&counts(0, 0, 100)), 10, -LENGTH_LLR), "PASS");
        assert_eq!(classify(&counts(40, 0, 300), Some(&counts(1, 0, 100)), 10, -LENGTH_LLR), "PASS");
        assert_eq!(classify(&counts(40, 0, 300), Some(&counts(7, 0, 100)), 10, -LENGTH_LLR), "GERMLINE");
        // Without a normal the allele only has to be there
        assert_eq!(classify(&counts(40, 60, 300), None, 10, -LENGTH_LLR), "PASS");
        assert_eq!(classify(&counts(2, 60, 300), None, 10, -LENGTH_LLR), "UNCONFIRMED_ALLELE");
        let shortcut = Counts { spanning: 15, length_llr: -20.0, ..counts(15, 200, 900) };
        assert_eq!(classify(&shortcut, Some(&counts(0, 80, 300)), 10, -LENGTH_LLR), "FRAGMENT_LENGTH");
        // Fragment lengths make up for few reads, but not for very few
        let long = |alt| Counts { exact: alt, spanning: alt, length_llr: 20.0, ..counts(alt, 200, 900) };
        assert_eq!(classify(&long(5), Some(&counts(0, 80, 300)), 10, -LENGTH_LLR), "PASS");
        assert_eq!(classify(&long(4), Some(&counts(0, 80, 300)), 10, -LENGTH_LLR), "UNCONFIRMED_ALLELE");
        // Pairs are not counted again for their lengths
        assert_eq!(classify(&Counts { exact: 0, ..long(8) }, Some(&counts(0, 80, 300)), 10, 0.0), "UNCONFIRMED_ALLELE");
        // Lengths that do not show a long deletion refute it, but a lack of spanning fragments does not
        let spanned = Counts { spanning: 5, ..counts(40, 60, 300) };
        assert_eq!(classify(&spanned, Some(&counts(0, 35, 100)), 10, 0.0), "FRAGMENT_LENGTH");
        assert_eq!(classify(&counts(40, 60, 300), Some(&counts(0, 35, 100)), 10, 0.0), "PASS");
    }
}
