#!/usr/bin/env python3
"""Fixed COLO829 somatic SV evaluation script.

Rules (from AGENTS.md):
- Truth VCF has 134 records for 68 events (66 paired breakends + 2 single-record INS).
- Pair mates and count events, not records.
- A call matches an event if both breakends are within 200bp and the orientations agree
  (for single-record INS, same chrom, within 200bp, SVTYPE=INS).
- Each event and each call can match only once (greedy optimal by min breakpoint distance).
- COLO829-TN: every unmatched PASS call is a FP.
- COLO829-TO: report the same precision, plus how many FPs have support in the matched normal
  (separating germline calls from artifacts).
"""
import argparse
import gzip
import re
import subprocess
import sys
from collections import Counter

TRUTH_VCF = "/media/brentp/external4tb/colo829/truth/truthset_somaticSVs_COLO829.vcf"
NORMAL_BAM = "/media/brentp/external4tb/colo829/COLO829R_dedup.realigned.bam"
DIST_TOL = 200

BND_RE = re.compile(r"^([ACGTNacgtn.]*)(\[|\])([^:\[\]]+):(\d+)(\[|\])([ACGTNacgtn.]*)$")


def norm_chrom(c: str) -> str:
    return c[3:] if c.startswith("chr") else c


def canonical_pair(c1, p1, o1, c2, p2, o2):
    if (c1, p1, o1) <= (c2, p2, o2):
        return (c1, p1, o1, c2, p2, o2)
    return (c2, p2, o2, c1, p1, o1)


def parse_bnd_alt(chrom, pos, alt):
    m = BND_RE.match(alt)
    if not m:
        return None
    left_seq, br1, mchrom, mpos, br2, right_seq = m.groups()
    if br1 != br2:
        return None
    mchrom = norm_chrom(mchrom)
    mpos = int(mpos)
    # VCF 4.1/4.2 breakend orientation:
    # t[p[ -> (+, -)   t]p] -> (+, +)
    # ]p]t -> (-, +)   [p[t -> (-, -)
    if left_seq and not right_seq:
        o1 = "+"
        o2 = "-" if br1 == "[" else "+"
    elif right_seq and not left_seq:
        o1 = "-"
        o2 = "+" if br1 == "]" else "-"
    else:
        return None
    return canonical_pair(norm_chrom(chrom), pos, o1, mchrom, mpos, o2)


def parse_info(info_str: str) -> dict:
    d = {}
    for tok in info_str.split(";"):
        if "=" in tok:
            k, v = tok.split("=", 1)
            d[k] = v
        elif tok:
            d[tok] = True
    return d


def open_vcf(path: str):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "r")


def load_truth(path: str) -> list:
    by_eid = {}
    with open_vcf(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            chrom, pos, vid, ref, alt, _, flt, info_s = cols[:8]
            pos = int(pos)
            info = parse_info(info_s)
            svtype = info.get("SVTYPE", "BND")
            eid = "_".join(vid.split("_")[:2]) if "_" in vid else vid
            bnd = parse_bnd_alt(chrom, pos, alt)
            if bnd is not None:
                by_eid[eid] = {"id": eid, "kind": "PAIR", "svtype": svtype, "pair": bnd}
            else:
                by_eid[eid] = {"id": eid, "kind": "INS", "svtype": "INS", "chrom": norm_chrom(chrom), "pos": pos}
    return list(by_eid.values())


def load_calls(path: str) -> list:
    events = []
    seen_bnd = set()
    with open_vcf(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            chrom, pos, vid, ref, alt, _, flt, info_s = cols[:8]
            if flt not in ("PASS", "."):
                continue
            pos = int(pos)
            c = norm_chrom(chrom)
            info = parse_info(info_s)
            svtype = info.get("SVTYPE", "")
            bnd = parse_bnd_alt(c, pos, alt)
            if bnd is not None:
                key = bnd
                if key in seen_bnd:
                    continue
                seen_bnd.add(key)
                events.append({"id": vid, "kind": "PAIR", "svtype": svtype or "BND", "pair": bnd})
                continue
            # Non-BND record
            if not svtype:
                if len(alt) > len(ref):
                    svtype = "INS"
                elif len(ref) > len(alt):
                    svtype = "DEL"
            end = int(info["END"]) if "END" in info else None
            if svtype == "INS" or alt == "<INS>":
                events.append({"id": vid, "kind": "INS", "svtype": "INS", "chrom": c, "pos": pos})
            elif svtype == "DEL" or alt == "<DEL>":
                if end is None:
                    end = pos + max(1, len(ref) - len(alt))
                pair = canonical_pair(c, pos, "+", c, end, "-")
                events.append({"id": vid, "kind": "PAIR", "svtype": "DEL", "pair": pair})
            elif svtype == "DUP" or alt == "<DUP>":
                if end is None:
                    svlen = abs(int(float(info.get("SVLEN", 0))))
                    end = pos + svlen
                pair = canonical_pair(c, pos, "-", c, end, "+")
                events.append({"id": vid, "kind": "PAIR", "svtype": "DUP", "pair": pair})
            elif svtype == "INV" or alt == "<INV>":
                if end is None:
                    continue
                # Generic INV without explicit strand; allow matching either (+,+) or (-,-)
                events.append({"id": vid, "kind": "INV_ANY", "svtype": "INV", "chrom": c, "pos1": min(pos, end), "pos2": max(pos, end)})
    return events


def match_dist(truth_ev, call_ev):
    if truth_ev["kind"] == "INS":
        if call_ev["kind"] == "INS" and call_ev["chrom"] == truth_ev["chrom"]:
            d = abs(call_ev["pos"] - truth_ev["pos"])
            return d if d <= DIST_TOL else None
        return None
    tc1, tp1, to1, tc2, tp2, to2 = truth_ev["pair"]
    if call_ev["kind"] == "PAIR":
        cc1, cp1, co1, cc2, cp2, co2 = call_ev["pair"]
        if tc1 == cc1 and tc2 == cc2 and to1 == co1 and to2 == co2:
            d1 = abs(tp1 - cp1)
            d2 = abs(tp2 - cp2)
            if d1 <= DIST_TOL and d2 <= DIST_TOL:
                return d1 + d2
        return None
    if call_ev["kind"] == "INV_ANY":
        if tc1 == tc2 == call_ev["chrom"] and ((to1 == "+" and to2 == "+") or (to1 == "-" and to2 == "-")):
            d1 = abs(tp1 - call_ev["pos1"])
            d2 = abs(tp2 - call_ev["pos2"])
            if d1 <= DIST_TOL and d2 <= DIST_TOL:
                return d1 + d2
        return None
    return None


def check_normal_support(ev, normal_bam: str) -> bool:
    """Check if an unmatched FP call has junction-matching support in the matched normal BAM."""
    if ev["kind"] == "INS":
        probes = [(ev["chrom"], ev["pos"], None, None, None)]
    elif ev["kind"] == "PAIR":
        c1, p1, o1, c2, p2, o2 = ev["pair"]
        probes = [(c1, p1, o1, c2, p2)]
        if c1 != c2 or abs(p2 - p1) >= 500:
            probes.append((c2, p2, o2, c1, p1))
    else:
        c = ev["chrom"]
        probes = [(c, ev["pos1"], None, c, ev["pos2"]), (c, ev["pos2"], None, c, ev["pos1"])]

    cigar_re = re.compile(r"(\d+)([MIDNSHP=X])")
    supp_qnames = set()
    for chrom, pos, ori, other_chrom, other_pos in probes:
        s = max(1, pos - 250)
        e = pos + 250
        cmd = ["samtools", "view", "-F", "3844", normal_bam, f"{chrom}:{s}-{e}"]
        res = subprocess.run(cmd, capture_output=True, text=True, check=True)
        for line in res.stdout.splitlines():
            f = line.split("\t")
            qname = f[0]
            if qname in supp_qnames:
                continue
            flag = int(f[1])
            rpos = int(f[3])
            cigar = f[5]
            rnext = chrom if f[6] == "=" else norm_chrom(f[6])
            pnext = int(f[7])
            tlen = abs(int(f[8]))
            ops = cigar_re.findall(cigar)
            hit = False

            # Matching CIGAR indel for local events
            if ev["kind"] == "INS" and any(int(n) >= 20 and op == "I" for n, op in ops):
                hit = True
            elif ev["svtype"] == "DEL" and any(int(n) >= 20 and op == "D" for n, op in ops):
                hit = True

            # Directional soft-clip near breakpoint
            if not hit:
                ref_cur = rpos
                for idx, (n_s, op) in enumerate(ops):
                    n = int(n_s)
                    if op in ("S", "H") and n >= 12 and abs(ref_cur - pos) <= 25:
                        is_left = idx == 0
                        is_right = idx + 1 == len(ops)
                        if ori is None or (ori == "+" and is_right) or (ori == "-" and is_left):
                            hit = True
                    elif op in ("M", "D", "N", "=", "X"):
                        ref_cur += n

            # SA tag pointing near the partner breakend
            if not hit and other_chrom is not None and "\tSA:Z:" in line:
                for tok in f[11:]:
                    if tok.startswith("SA:Z:"):
                        for ent in tok[5:].split(";"):
                            if not ent:
                                continue
                            ep = ent.split(",")
                            if norm_chrom(ep[0]) == other_chrom and abs(int(ep[1]) - other_pos) <= 500:
                                hit = True

            # Discordant pair pointing near the partner breakend
            if not hit and other_chrom is not None and (flag & 0x8) == 0:
                if rnext == other_chrom and abs(pnext - other_pos) <= 1000:
                    if other_chrom != chrom or tlen > 1200 or (flag & 0x2) == 0:
                        hit = True

            if hit:
                supp_qnames.add(qname)
                if len(supp_qnames) >= 3:
                    return True
    return False


def touches_chrom(ev, chrom: str) -> bool:
    if ev["kind"] == "INS" or ev["kind"] == "INV_ANY":
        return ev["chrom"] == chrom
    c1, _, _, c2, _, _ = ev["pair"]
    return c1 == chrom or c2 == chrom


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("vcf", help="Input VCF from ossv")
    ap.add_argument("--mode", choices=["TN", "TO"], default="TN")
    ap.add_argument("--chrom", default=None, help="Restrict evaluation to events touching this chromosome (e.g. 7)")
    ap.add_argument("--truth", default=TRUTH_VCF)
    ap.add_argument("--normal-bam", default=NORMAL_BAM)
    ap.add_argument("--max-normal-check", type=int, default=2000,
                    help="Max FPs to probe in normal BAM for TO germline separation")
    ap.add_argument("--verbose", action="store_true")
    args = ap.parse_args()

    truth = load_truth(args.truth)
    calls = load_calls(args.vcf)
    if args.chrom is not None:
        c = norm_chrom(args.chrom)
        truth = [t for t in truth if touches_chrom(t, c)]
        calls = [ev for ev in calls if touches_chrom(ev, c)]

    pairs = []
    for ti, tev in enumerate(truth):
        for ci, cev in enumerate(calls):
            d = match_dist(tev, cev)
            if d is not None:
                pairs.append((d, ti, ci))
    pairs.sort()

    matched_t = set()
    matched_c = set()
    for d, ti, ci in pairs:
        if ti not in matched_t and ci not in matched_c:
            matched_t.add(ti)
            matched_c.add(ci)

    tp = len(matched_t)
    fn = len(truth) - tp
    fp = len(calls) - len(matched_c)
    p = tp / (tp + fp) if (tp + fp) > 0 else 0.0
    r = tp / (tp + fn) if (tp + fn) > 0 else 0.0
    f1 = 2 * p * r / (p + r) if (p + r) > 0 else 0.0

    print(f"COLO829-{args.mode}: TP={tp}/{len(truth)} FP={fp} FN={fn} P={p*100:.2f}% R={r*100:.2f}% F1={f1*100:.2f}%")

    tp_types = Counter(truth[i]["svtype"] for i in matched_t)
    tot_types = Counter(t["svtype"] for t in truth)
    print("Recall by SVTYPE:", ", ".join(f"{k}:{tp_types[k]}/{tot_types[k]}" for k in sorted(tot_types)))

    if args.mode == "TO":
        fps = [calls[i] for i in range(len(calls)) if i not in matched_c]
        if len(fps) <= args.max_normal_check:
            germ = sum(1 for ev in fps if check_normal_support(ev, args.normal_bam))
            art = len(fps) - germ
            print(f"COLO829-TO FP breakdown: total_FP={len(fps)} germline_in_normal={germ} somatic_artifacts={art}")
        else:
            # Sample uniformly if huge FP count
            step = max(1, len(fps) // args.max_normal_check)
            sampled = fps[::step][:args.max_normal_check]
            germ_s = sum(1 for ev in sampled if check_normal_support(ev, args.normal_bam))
            est_germ = int(round(germ_s * len(fps) / len(sampled)))
            print(f"COLO829-TO FP breakdown (sampled {len(sampled)}/{len(fps)}): total_FP={len(fps)} est_germline_in_normal={est_germ} est_artifacts={len(fps)-est_germ}")

    if args.verbose:
        print("--- Missed truth events ---")
        for i, t in enumerate(truth):
            if i not in matched_t:
                print("FN:", t)


if __name__ == "__main__":
    main()
