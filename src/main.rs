mod assemble;
mod cluster;
mod evidence;
mod filter;
mod hts;
mod insertion;
mod local_asm;
mod repeat_asm;
mod stats;
mod vcf;

use crate::cluster::{
    call_contig_candidates, cluster_pairs_and_merge, cluster_splits,
    prefer_recruited_insertions, reconstruct_templated_insertions, SvCandidate,
};
use crate::evidence::{extract_chunk_evidence, DiscPair, SplitEv};
use crate::filter::filter_and_genotype;
use crate::hts::{BamReader, FastaReader};
use crate::insertion::{call_insertions, find_loci, Locus};
use crate::stats::SampleProfile;
use crate::vcf::write_vcf;
use std::collections::HashMap;
use std::env;
use std::sync::Mutex;
use std::thread;
use std::time::Instant;

struct Config {
    bam: String,
    normal: Option<String>,
    ref_fa: String,
    out: String,
    regions: Vec<String>,
    threads: usize,
}

fn parse_args() -> Result<Config, String> {
    let args: Vec<String> = env::args().collect();
    let mut bam = String::new();
    let mut normal = None;
    let mut ref_fa = String::new();
    let mut out = String::new();
    let mut regions = Vec::new();
    let mut threads = 4usize;

    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--bam" | "-b" => {
                i += 1;
                bam = args.get(i).cloned().ok_or("Missing --bam value")?;
            }
            "--normal" | "-n" => {
                i += 1;
                normal = Some(args.get(i).cloned().ok_or("Missing --normal value")?);
            }
            "--ref" | "-r" => {
                i += 1;
                ref_fa = args.get(i).cloned().ok_or("Missing --ref value")?;
            }
            "--out" | "-o" => {
                i += 1;
                out = args.get(i).cloned().ok_or("Missing --out value")?;
            }
            "--region" => {
                i += 1;
                regions.push(args.get(i).cloned().ok_or("Missing --region value")?);
            }
            "--threads" | "-t" => {
                i += 1;
                threads = args
                    .get(i)
                    .and_then(|s| s.parse::<usize>().ok())
                    .ok_or("Invalid --threads")?
                    .clamp(1, 8);
            }
            "--help" | "-h" => {
                eprintln!(
                    "Usage: ossv --bam <bam|cram> --ref <ref.fa> --out <out.vcf> [--normal <normal.bam>] [--region <chr[:s-e]> ...] [--threads N]"
                );
                std::process::exit(0);
            }
            other => return Err(format!("Unknown argument: {}", other)),
        }
        i += 1;
    }

    if bam.is_empty() || ref_fa.is_empty() || out.is_empty() {
        return Err("Required: --bam, --ref, --out".to_string());
    }
    Ok(Config {
        bam,
        normal,
        ref_fa,
        out,
        regions,
        threads,
    })
}

fn is_primary_contig(name: &str, len: i64) -> bool {
    // Exclude tiny unplaced/alt/decoy contigs (< 1Mb) and viral/EBV/hs37d5 by length/name pattern
    if len < 1_000_000 {
        return false;
    }
    if name.contains('_') || name.contains("decoy") || name.contains("EBV") || name == "hs37d5" {
        return false;
    }
    true
}

fn parse_region_spec(
    spec: &str,
    reader: &BamReader,
) -> Result<(i32, i64, i64), String> {
    if let Some((chrom, coords)) = spec.split_once(':') {
        let tid = reader
            .name2tid(chrom)
            .ok_or_else(|| format!("Unknown contig: {}", chrom))?;
        let clen = reader.target_len(tid);
        let (s, e) = coords
            .split_once('-')
            .ok_or_else(|| format!("Bad region: {}", spec))?;
        let start = s.parse::<i64>().map_err(|_| format!("Bad start: {}", s))?.saturating_sub(1);
        let end = e.parse::<i64>().map_err(|_| format!("Bad end: {}", e))?.min(clen);
        Ok((tid, start, end))
    } else {
        let tid = reader
            .name2tid(spec)
            .ok_or_else(|| format!("Unknown contig: {}", spec))?;
        let clen = reader.target_len(tid);
        Ok((tid, 0, clen))
    }
}

fn main() {
    let t0 = Instant::now();
    let cfg = match parse_args() {
        Ok(c) => c,
        Err(e) => {
            eprintln!("Error: {}", e);
            std::process::exit(1);
        }
    };

    let reader = BamReader::open(&cfg.bam, &cfg.ref_fa, 1).expect("open BAM failed");
    let n_targets = reader.n_targets();
    let mut contigs: Vec<(String, i64)> = Vec::with_capacity(n_targets);
    let mut name_to_tid: HashMap<String, i32> = HashMap::with_capacity(n_targets);
    let mut valid_tids = vec![false; n_targets];
    for tid in 0..n_targets as i32 {
        let name = reader.target_name(tid).unwrap_or_default();
        let len = reader.target_len(tid);
        if is_primary_contig(&name, len) {
            valid_tids[tid as usize] = true;
        }
        name_to_tid.insert(name.clone(), tid);
        contigs.push((name, len));
    }

    let target_regions: Vec<(i32, i64, i64)> = if cfg.regions.is_empty() {
        (0..n_targets as i32)
            .filter(|&tid| valid_tids[tid as usize])
            .map(|tid| (tid, 0, contigs[tid as usize].1))
            .collect()
    } else {
        let mut regs = Vec::new();
        for r in &cfg.regions {
            let parsed = parse_region_spec(r, &reader).expect("parse region");
            valid_tids[parsed.0 as usize] = true;
            regs.push(parsed);
        }
        regs
    };
    drop(reader);

    eprintln!(
        "[ossv] Profiling sample library across {} target region(s)...",
        target_regions.len()
    );
    let mut profile = SampleProfile::estimate(&cfg.bam, &cfg.ref_fa, &target_regions)
        .expect("sample profiling failed");
    profile.germline = cfg.normal.is_none();
    eprintln!(
        "[ossv] Profile: read_len={}, depth={:.1}x, isize_med={:.0}, isize_sd={:.0}, isize_max={}",
        profile.read_len, profile.mean_depth, profile.isize_median, profile.isize_sd, profile.isize_max
    );

    // Split target regions into chunks (~25Mb each) for bounded memory and parallelism
    let chunk_size = 25_000_000i64;
    let mut chunks: Vec<(i32, i64, i64)> = Vec::new();
    for &(tid, s, e) in &target_regions {
        let mut cur = s;
        while cur < e {
            let nxt = (cur + chunk_size).min(e);
            chunks.push((tid, cur, nxt));
            cur = nxt;
        }
    }

    // Extract evidence & perform intra-contig calling in parallel across chunks.
    // Note: intra-contig splits/pairs spanning chunk boundaries within the same contig are collected
    // per contig by keeping cross-chunk pairs/splits if pos2 falls outside the chunk.
    let next_idx = Mutex::new(0usize);
    let results: Mutex<(Vec<SvCandidate>, Vec<SplitEv>, Vec<DiscPair>, Vec<Locus>)> =
        Mutex::new((Vec::new(), Vec::new(), Vec::new(), Vec::new()));

    thread::scope(|scope| {
        for _ in 0..cfg.threads.min(chunks.len().max(1)) {
            scope.spawn(|| {
                let fasta = FastaReader::open(&cfg.ref_fa).expect("open fasta");
                let mut local_loci = Vec::new();
                let mut local_cands = Vec::new();
                let mut local_global_splits = Vec::new();
                let mut local_global_pairs = Vec::new();

                loop {
                    let idx = {
                        let mut g = next_idx.lock().unwrap();
                        let cur = *g;
                        if cur >= chunks.len() {
                            break;
                        }
                        *g += 1;
                        cur
                    };
                    let (tid, beg, end) = chunks[idx];
                    let chrom = &contigs[tid as usize].0;
                    let mut ev = extract_chunk_evidence(
                        &cfg.bam,
                        &cfg.ref_fa,
                        tid,
                        chrom,
                        beg,
                        end,
                        &fasta,
                        &profile,
                        &name_to_tid,
                        &valid_tids,
                    )
                    .expect("chunk extraction failed");

                    // Move inter-chromosomal AND cross-chunk intra-chromosomal splits/pairs to global pool
                    local_global_splits.append(&mut ev.inter_splits);
                    local_global_pairs.append(&mut ev.inter_pairs);

                    let mut keep_splits = Vec::with_capacity(ev.intra_splits.len());
                    for s in ev.intra_splits.drain(..) {
                        if s.pos1 < beg || s.pos1 >= end || s.pos2 < beg || s.pos2 >= end {
                            local_global_splits.push(s);
                        } else {
                            keep_splits.push(s);
                        }
                    }
                    ev.intra_splits = keep_splits;

                    let mut keep_pairs = Vec::with_capacity(ev.intra_pairs.len());
                    for p in ev.intra_pairs.drain(..) {
                        if p.pos1 < beg || p.pos1 >= end || p.pos2 < beg || p.pos2 >= end {
                            local_global_pairs.push(p);
                        } else {
                            keep_pairs.push(p);
                        }
                    }
                    ev.intra_pairs = keep_pairs;

                    local_loci.append(&mut find_loci(tid, &ev, &profile));
                    let mut chunk_cands = call_contig_candidates(ev, tid, chrom, &fasta, &profile);
                    local_cands.append(&mut chunk_cands);
                }

                let mut g = results.lock().unwrap();
                g.0.append(&mut local_cands);
                g.1.append(&mut local_global_splits);
                g.2.append(&mut local_global_pairs);
                g.3.append(&mut local_loci);
            });
        }
    });

    let (mut all_cands, mut global_splits, mut global_pairs, loci) = results.into_inner().unwrap();
    eprintln!(
        "[ossv] Extracted {} intra-chunk candidates, {} global splits, {} global pairs ({:.1}s)",
        all_cands.len(),
        global_splits.len(),
        global_pairs.len(),
        t0.elapsed().as_secs_f64()
    );

    // Cluster cross-chunk and inter-chromosomal candidates
    let mut global_cands = cluster_splits(&mut global_splits);
    cluster_pairs_and_merge(&mut global_pairs, &mut global_cands, &profile);
    all_cands.append(&mut global_cands);

    let n_loci = loci.len();
    let mut ins = call_insertions(loci, &cfg.bam, &cfg.ref_fa, &contigs, &profile, cfg.threads)
        .expect("insertion calling failed");
    eprintln!(
        "[ossv] Resolved {} of {} insertion loci ({:.1}s)",
        ins.len(),
        n_loci,
        t0.elapsed().as_secs_f64()
    );
    let fasta = FastaReader::open(&cfg.ref_fa).expect("open fasta");
    reconstruct_templated_insertions(&mut all_cands, &contigs, &fasta);
    all_cands.append(&mut ins);
    all_cands.sort_by_key(|c| (c.tid1, c.pos1, c.tid2, c.pos2));

    // Filter and genotype candidates
    filter_and_genotype(
        &mut all_cands,
        &cfg.bam,
        cfg.normal.as_deref(),
        &cfg.ref_fa,
        &contigs,
        &fasta,
        &profile,
    )
    .expect("filtering failed");
    prefer_recruited_insertions(&mut all_cands);

    let pass_n = write_vcf(&cfg.out, "SAMPLE", &contigs, &all_cands, &fasta)
        .expect("write vcf failed");
    eprintln!(
        "[ossv] Wrote {} PASS SVs to {} in {:.1}s",
        pass_n,
        cfg.out,
        t0.elapsed().as_secs_f64()
    );
}
