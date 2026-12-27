#!/usr/bin/env python3
"""Fixed HG002 evaluation script using truvari 5.5.0.

NEVER prints individual calls or loci on chr21, chr22, or chr18.
Reports per-chromosome and pooled aggregate counts, precision, recall, and F1.
"""
import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile

EVAL_DIR = "/media/brentp/external4tb/hg002-bwamem2-eval"
TRASH_DIR = "/media/brentp/external4tb/.Trash-1000/files"
REF = f"{EVAL_DIR}/GRCh38_no_alt.fa"


def find_truth(chrom_num: str) -> str:
    p1 = f"{EVAL_DIR}/eval_manta_chr{chrom_num}/truth.no-star.vcf.gz"
    if os.path.exists(p1):
        return p1
    p2 = f"{TRASH_DIR}/eval_manta_chr{chrom_num}/truth.no-star.vcf.gz"
    if os.path.exists(p2):
        return p2
    raise FileNotFoundError(f"Cannot find truth.no-star.vcf.gz for chr{chrom_num}")


def prepare_vcf(vcf_path: str, workdir: str) -> str:
    if vcf_path.endswith(".vcf.gz") and os.path.exists(vcf_path + ".tbi"):
        return vcf_path
    out_gz = os.path.join(workdir, "calls.sorted.vcf.gz")
    cmd = f"bcftools sort -Oz -o {out_gz} {vcf_path} && bcftools index -t {out_gz}"
    subprocess.run(cmd, shell=True, check=True)
    return out_gz


def run_chrom(comp_vcf_gz: str, chrom_num: str, out_dir: str) -> dict:
    truth = find_truth(chrom_num)
    bed = f"{EVAL_DIR}/chr{chrom_num}.confident.bed"
    if os.path.exists(out_dir):
        shutil.rmtree(out_dir)
    cmd = [
        "uvx", "--from", "truvari==5.5.0", "truvari", "bench",
        "-b", truth,
        "-c", comp_vcf_gz,
        "-o", out_dir,
        "--passonly", "--pick", "ac", "--dup-to-ins",
        "-r", "2000", "-C", "5000",
        "-p", "0.7", "-P", "0.7",
        "-s", "50", "-S", "30",
        "--sizemax", "50000",
        "--includebed", bed,
        "--reference", REF,
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        sys.stderr.write(res.stderr)
        raise RuntimeError(f"truvari failed on chr{chrom_num}")
    with open(os.path.join(out_dir, "summary.json")) as f:
        return json.load(f)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("vcf", help="Input VCF or bgzipped VCF")
    ap.add_argument("--chroms", nargs="+", default=["21", "22"], help="Chromosome numbers (e.g. 20 or 21 22)")
    ap.add_argument("--keep-dir", default=None, help="Directory to save truvari output (ONLY allowed for chr19/chr20)")
    args = ap.parse_args()

    chroms = [c.replace("chr", "") for c in args.chroms]
    if args.keep_dir:
        for c in chroms:
            if c not in ("19", "20"):
                raise ValueError(f"--keep-dir is disallowed for held-out/gate chr{c}")
        os.makedirs(args.keep_dir, exist_ok=True)

    tmp = tempfile.mkdtemp(prefix="ossv_eval_")
    try:
        comp_gz = prepare_vcf(args.vcf, tmp)
        tot_tp_base = 0
        tot_tp_comp = 0
        tot_fp = 0
        tot_fn = 0
        for c in chroms:
            out_dir = os.path.join(args.keep_dir, f"chr{c}") if args.keep_dir else os.path.join(tmp, f"chr{c}")
            s = run_chrom(comp_gz, c, out_dir)
            tp_b, tp_c, fp, fn = s["TP-base"], s["TP-comp"], s["FP"], s["FN"]
            p = s["precision"] or 0.0
            r = s["recall"] or 0.0
            f1 = s["f1"] or 0.0
            print(f"chr{c}: TP-base={tp_b} TP-comp={tp_c} FP={fp} FN={fn} P={p*100:.2f}% R={r*100:.2f}% F1={f1*100:.2f}%")
            tot_tp_base += tp_b
            tot_tp_comp += tp_c
            tot_fp += fp
            tot_fn += fn

        if len(chroms) > 1:
            p = tot_tp_comp / (tot_tp_comp + tot_fp) if (tot_tp_comp + tot_fp) > 0 else 0.0
            r = tot_tp_base / (tot_tp_base + tot_fn) if (tot_tp_base + tot_fn) > 0 else 0.0
            f1 = (2 * p * r / (p + r)) if (p + r) > 0 else 0.0
            label = "+".join(f"chr{c}" for c in chroms)
            print(f"POOLED({label}): TP-base={tot_tp_base} TP-comp={tot_tp_comp} FP={tot_fp} FN={tot_fn} P={p*100:.2f}% R={r*100:.2f}% F1={f1*100:.2f}%")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
