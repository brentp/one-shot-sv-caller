use crate::cluster::{SvCandidate, SvType};
use crate::evidence::Dir;
use crate::hts::FastaReader;
use std::fs::File;
use std::io::{self, BufWriter, Write};

fn bnd_alt(ref_base: char, dir1: Dir, mate_chrom: &str, mate_pos_1based: i64, dir2: Dir) -> String {
    match (dir1, dir2) {
        (Dir::Plus, Dir::Minus) => format!("{}[{}:{}[", ref_base, mate_chrom, mate_pos_1based),
        (Dir::Plus, Dir::Plus) => format!("{}]{}:{}]", ref_base, mate_chrom, mate_pos_1based),
        (Dir::Minus, Dir::Plus) => format!("]{}:{}]{}", mate_chrom, mate_pos_1based, ref_base),
        (Dir::Minus, Dir::Minus) => format!("[{}:{}[{}", mate_chrom, mate_pos_1based, ref_base),
    }
}

fn fetch_base(fasta: &FastaReader, chrom: &str, pos0: i64) -> char {
    fasta
        .fetch(chrom, pos0.max(0), pos0.max(0))
        .and_then(|v| v.first().copied())
        .map(|b| b as char)
        .unwrap_or('N')
}

const VCF_HEADER_BODY: &str = "\
##ALT=<ID=DEL,Description=\"Deletion\">
##ALT=<ID=INS,Description=\"Insertion\">
##ALT=<ID=DUP,Description=\"Tandem Duplication\">
##ALT=<ID=INV,Description=\"Inversion\">
##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type of structural variant\">
##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"Length of structural variant\">
##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position of variant\">
##INFO=<ID=MATEID,Number=1,Type=String,Description=\"ID of mate breakend\">
##INFO=<ID=SR,Number=1,Type=Integer,Description=\"Split-read fragment support\">
##INFO=<ID=PE,Number=1,Type=Integer,Description=\"Discordant read-pair fragment support\">
##INFO=<ID=CIG,Number=1,Type=Integer,Description=\"Intra-read CIGAR indel fragment support\">
##INFO=<ID=CLIP,Number=1,Type=Integer,Description=\"Opposing soft-clip read support\">
##INFO=<ID=ASM,Number=1,Type=Integer,Description=\"Local DBG assembly haplotype-validated fragment support\">
##INFO=<ID=MARGIN,Number=1,Type=Integer,Description=\"Log-likelihood ratio of a repeat allele over alleles of other lengths\">
##INFO=<ID=VAF,Number=1,Type=Float,Description=\"Estimated variant allele fraction\">
##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description=\"Imprecise structural variation\">
##INFO=<ID=RECRUITED,Number=0,Type=Flag,Description=\"Insertion assembled from mates recruited genome-wide\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths for ref and alt\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Local read depth\">
";

pub fn write_vcf(
    out_path: &str,
    sample_name: &str,
    contigs: &[(String, i64)],
    cands: &[SvCandidate],
    fasta: &FastaReader,
) -> io::Result<usize> {
    let f = File::create(out_path)?;
    let mut w = BufWriter::new(f);

    writeln!(w, "##fileformat=VCFv4.2\n##source=ossv")?;
    for (name, len) in contigs {
        writeln!(w, "##contig=<ID={},length={}>", name, len)?;
    }
    w.write_all(VCF_HEADER_BODY.as_bytes())?;
    writeln!(w, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}", sample_name)?;

    let mut pass_count = 0usize;
    let mut records: Vec<(i32, i64, String)> = Vec::new();
    let mut id_counter = 0usize;

    for c in cands {
        if c.filter != "PASS" {
            continue;
        }
        pass_count += 1;
        id_counter += 1;
        let c1 = &contigs[c.tid1 as usize].0;
        let c2 = &contigs[c.tid2 as usize].0;
        let (alt_supp, qual) = match &c.repeat {
            Some(r) => (r.support, (-10.0 * (1.0 - r.prob).max(1e-9).log10()).round() as usize),
            None => (c.total_support(), (c.total_support() * 15).min(999)),
        };
        let imp = match (c.imprecise, c.recruited_gt) {
            (true, _) => ";IMPRECISE",
            (_, Some(_)) => ";RECRUITED",
            _ => "",
        };
        let (base_info, fmt) = match &c.repeat {
            // Fragments are weighed jointly on both haplotypes, so there are no reference counts
            Some(r) => (format!("ASM={alt_supp};MARGIN={:.0}", r.margin), format!("{}:.,{alt_supp}:.", c.gt)),
            None => (
                format!(
                    "SR={};PE={};CIG={};CLIP={};ASM={};VAF={:.3}{}",
                    c.sr_count, c.pe_count, c.cigar_count, c.clip_count, c.asm_count, c.vaf, imp
                ),
                format!("{}:{},{}:{}", c.gt, c.ref_reads, alt_supp, c.local_dp.max(alt_supp)),
            ),
        };

        match c.svtype {
            SvType::Del => {
                let pos1_1b = c.pos1 + 1;
                let del_len = c.svlen.abs();
                let (ref_s, alt_s) = if !c.ref_seq.is_empty() && !c.alt_seq.is_empty() {
                    (
                        String::from_utf8_lossy(&c.ref_seq).into_owned(),
                        String::from_utf8_lossy(&c.alt_seq).into_owned(),
                    )
                } else if del_len <= 50_000 {
                    match fasta.fetch(c1, c.pos1, c.pos1 + del_len) {
                        Some(seq) if seq.len() == (del_len as usize + 1) => {
                            let anchor = seq[0] as char;
                            (String::from_utf8_lossy(&seq).into_owned(), anchor.to_string())
                        }
                        _ => (fetch_base(fasta, c1, c.pos1).to_string(), "<DEL>".to_string()),
                    }
                } else {
                    (fetch_base(fasta, c1, c.pos1).to_string(), "<DEL>".to_string())
                };
                let end_1b = if ref_s.len() > 1 {
                    pos1_1b + ref_s.len() as i64 - 1
                } else {
                    pos1_1b + del_len
                };
                let line = format!(
                    "{}\t{}\tossv_DEL_{}\t{}\t{}\t{}\tPASS\tSVTYPE=DEL;SVLEN={};END={};{}\tGT:AD:DP\t{}",
                    c1, pos1_1b, id_counter, ref_s, alt_s, qual, -del_len, end_1b, base_info, fmt
                );
                records.push((c.tid1, pos1_1b, line));
            }
            SvType::Ins => {
                let pos1_1b = c.pos1 + 1;
                let (ref_s, alt_s) = if !c.ref_seq.is_empty() && !c.alt_seq.is_empty() {
                    (
                        String::from_utf8_lossy(&c.ref_seq).into_owned(),
                        String::from_utf8_lossy(&c.alt_seq).into_owned(),
                    )
                } else {
                    let anchor = fetch_base(fasta, c1, c.pos1);
                    let mut a = String::with_capacity(1 + c.alt_seq.len());
                    a.push(anchor);
                    a.push_str(&String::from_utf8_lossy(&c.alt_seq));
                    (anchor.to_string(), a)
                };
                let svlen = alt_s.len() as i64 - ref_s.len() as i64;
                let end_1b = pos1_1b + ref_s.len() as i64 - 1;
                let line = format!(
                    "{}\t{}\tossv_INS_{}\t{}\t{}\t{}\tPASS\tSVTYPE=INS;SVLEN={};END={};{}\tGT:AD:DP\t{}",
                    c1, pos1_1b, id_counter, ref_s, alt_s, qual, svlen, end_1b, base_info, fmt
                );
                records.push((c.tid1, pos1_1b, line));
            }
            SvType::Dup => {
                // VCF POS for DUP is the 1-based base immediately before the duplicated interval [pos1..=pos2]
                let anchor0 = c.pos1.saturating_sub(1);
                let pos1_1b = anchor0 + 1;
                let end_1b = c.pos2 + 1;
                let dup_len = (end_1b - pos1_1b).max(1);
                let anchor = fetch_base(fasta, c1, anchor0);
                let line = format!(
                    "{}\t{}\tossv_DUP_{}\t{}\t<DUP>\t{}\tPASS\tSVTYPE=DUP;SVLEN={};END={};{}\tGT:AD:DP\t{}",
                    c1, pos1_1b, id_counter, anchor, qual, dup_len, end_1b, base_info, fmt
                );
                records.push((c.tid1, pos1_1b, line));
            }
            SvType::Inv | SvType::Bnd => {
                let p1_1b = c.pos1 + 1;
                let p2_1b = c.pos2 + 1;
                let b1 = fetch_base(fasta, c1, c.pos1);
                let b2 = fetch_base(fasta, c2, c.pos2);
                let alt1 = bnd_alt(b1, c.dir1, c2, p2_1b, c.dir2);
                let alt2 = bnd_alt(b2, c.dir2, c1, p1_1b, c.dir1);
                let id1 = format!("ossv_{}_{}_1", c.svtype.as_str(), id_counter);
                let id2 = format!("ossv_{}_{}_2", c.svtype.as_str(), id_counter);
                let line1 = format!(
                    "{}\t{}\t{}\t{}\t{}\t{}\tPASS\tSVTYPE=BND;MATEID={};{}\tGT:AD:DP\t{}",
                    c1, p1_1b, id1, b1, alt1, qual, id2, base_info, fmt
                );
                let line2 = format!(
                    "{}\t{}\t{}\t{}\t{}\t{}\tPASS\tSVTYPE=BND;MATEID={};{}\tGT:AD:DP\t{}",
                    c2, p2_1b, id2, b2, alt2, qual, id1, base_info, fmt
                );
                records.push((c.tid1, p1_1b, line1));
                records.push((c.tid2, p2_1b, line2));
            }
        }
    }

    records.sort_by_key(|r| (r.0, r.1));
    for (_, _, line) in records {
        writeln!(w, "{}", line)?;
    }
    w.flush()?;
    Ok(pass_count)
}
