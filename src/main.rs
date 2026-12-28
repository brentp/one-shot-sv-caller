mod assemble;
mod cluster;
mod evidence;
mod filter;
mod hts;
mod insertion;
mod junction;
mod local_asm;
mod repeat_asm;
mod stats;
mod vcf;

use crate::cluster::{
    call_contig_candidates, cluster_pairs_and_merge, cluster_splits, drop_chained_pairs,
    reconstruct_templated_insertions, repeat_candidate, report_tandem_copies, resolve_overlapping_calls,
};
use crate::evidence::{extract_evidence, read_margin, ChunkEvidence};
use crate::filter::filter_and_genotype;
use crate::hts::{parallel, BamReader, FastaReader};
use crate::insertion::{call_insertions, find_loci};
use crate::junction::test_junctions;
use crate::repeat_asm::call_deferred_repeats;
use crate::stats::SampleProfile;
use crate::vcf::write_vcf;
use std::collections::HashMap;
use std::env;
use std::ops::Range;
use std::sync::Mutex;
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

    let fasta_check = FastaReader::open(&cfg.ref_fa).expect("open fasta");
    if let Some(name) = target_regions
        .iter()
        .map(|&(tid, _, _)| contigs[tid as usize].0.as_str())
        .find(|name| !fasta_check.has_seq(name))
    {
        eprintln!(
            "Error: target contig '{}' from BAM was not found in FASTA '{}' (check chr prefix / reference match)",
            name, cfg.ref_fa
        );
        std::process::exit(1);
    }
    drop(fasta_check);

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

    // Candidates are clustered in chunks of 25 Mb to bound memory. Threads share the work in smaller
    // tiles, and the one that finishes a chunk's last tile clusters it.
    const CHUNK: i64 = 25_000_000;
    const TILE: i64 = 2_500_000;
    let margin = read_margin(&profile);
    let mut chunks: Vec<(i32, Range<i64>, usize)> = Vec::new();
    let mut tiles: Vec<(usize, Range<i64>)> = Vec::new();
    for &(tid, s, e) in &target_regions {
        for beg in (s..e).step_by(CHUNK as usize) {
            let end = (beg + CHUNK).min(e);
            let (lo, hi) = ((beg - margin).max(0), end + margin);
            let before = tiles.len();
            tiles.extend((lo..hi).step_by(TILE as usize).map(|t| (chunks.len(), t..(t + TILE).min(hi))));
            chunks.push((tid, beg..end, tiles.len() - before));
        }
    }
    let scanned: Vec<Mutex<Vec<ChunkEvidence>>> = chunks.iter().map(|_| Mutex::default()).collect();
    let called = Mutex::new(Vec::new());
    parallel(tiles.len(), cfg.threads, &cfg.bam, &cfg.ref_fa, false, |i, reader, fasta| {
        let (chunk, range) = &tiles[i];
        let (tid, span, n_tiles) = &chunks[*chunk];
        let chrom = &contigs[*tid as usize].0;
        let ev = extract_evidence(
            reader, *tid, chrom, range.clone(), span.clone(), fasta, &profile, &name_to_tid, &valid_tids,
            &target_regions,
        )?;
        let mut parts = {
            let mut parts = scanned[*chunk].lock().unwrap();
            parts.push(ev);
            if parts.len() < *n_tiles {
                return Ok(());
            }
            std::mem::take(&mut *parts)
        };
        parts.sort_by_key(|p| p.depth_start);
        let mut ev = parts.into_iter().reduce(|mut a, b| { a.append(b); a }).unwrap_or_default();

        // Inter-chromosomal and cross-chunk splits and pairs are clustered together at the end
        let inside = |a: i64, b: i64| span.contains(&a) && span.contains(&b);
        let (keep, mut splits) = ev.intra_splits.into_iter().partition(|s| inside(s.pos1, s.pos2));
        let (keep_pairs, mut pairs) = ev.intra_pairs.into_iter().partition(|p| inside(p.pos1, p.pos2));
        (ev.intra_splits, ev.intra_pairs) = (keep, keep_pairs);
        splits.append(&mut ev.inter_splits);
        pairs.append(&mut ev.inter_pairs);
        let loci = find_loci(*tid, &ev, &profile);
        let deferred = std::mem::take(&mut ev.deferred_repeats);
        let cands = call_contig_candidates(ev, *tid, chrom, fasta, &profile);
        called.lock().unwrap().push((*chunk, cands, splits, pairs, loci, deferred));
        Ok(())
    })
    .expect("evidence extraction failed");

    // In genome order, whichever thread was first
    let mut called = called.into_inner().unwrap();
    called.sort_by_key(|c| c.0);
    let (mut all_cands, mut global_splits, mut global_pairs, mut loci, mut deferred_repeats) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for (_, mut cands, mut splits, mut pairs, mut l, mut dr) in called {
        all_cands.append(&mut cands);
        global_splits.append(&mut splits);
        global_pairs.append(&mut pairs);
        loci.append(&mut l);
        deferred_repeats.append(&mut dr);
    }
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
    let repeat_svs = call_deferred_repeats(&deferred_repeats, &cfg.bam, &cfg.ref_fa, &contigs, &profile, cfg.threads)
        .expect("repeat assembly failed");
    eprintln!(
        "[ossv] Resolved {} calls from {} deferred repeat loci ({:.1}s)",
        repeat_svs.len(),
        deferred_repeats.len(),
        t0.elapsed().as_secs_f64()
    );
    let fasta = FastaReader::open(&cfg.ref_fa).expect("open fasta");
    reconstruct_templated_insertions(&mut all_cands, &contigs, &fasta);
    all_cands.extend(repeat_svs.into_iter().map(repeat_candidate));
    all_cands.append(&mut ins);
    all_cands.sort_by_key(|c| (c.tid1, c.pos1, c.tid2, c.pos2));

    // Filter and genotype candidates
    filter_and_genotype(
        &mut all_cands,
        &cfg.bam,
        &cfg.ref_fa,
        &contigs,
        &fasta,
        &profile,
        cfg.threads,
    )
    .expect("filtering failed");
    test_junctions(
        &mut all_cands,
        &cfg.bam,
        cfg.normal.as_deref(),
        &cfg.ref_fa,
        &contigs,
        &target_regions,
        &profile,
        cfg.threads,
    )
    .expect("junction test failed");
    resolve_overlapping_calls(&mut all_cands);
    drop_chained_pairs(&mut all_cands, &profile);
    report_tandem_copies(&mut all_cands, &contigs, &fasta);

    let pass_n = write_vcf(&cfg.out, "SAMPLE", &contigs, &all_cands, &fasta)
        .expect("write vcf failed");
    eprintln!(
        "[ossv] Wrote {} PASS SVs to {} in {:.1}s",
        pass_n,
        cfg.out,
        t0.elapsed().as_secs_f64()
    );
}
