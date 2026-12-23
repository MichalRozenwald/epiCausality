#!/usr/bin/env python
"""
Step 1: assign every read overlapping the CD55 promoter SNP to an allele, and
report how many reads survive each requirement.

SNP: T2T-CHM13v2.0 chr1:206,586,630  ==  hg38 chr1:207,321,334  ==  TSS-344
(offset hg38 - T2T = 734,704, verified against the 137-CpG coordinate table)

Outputs one TSV per sample: read_id, allele, strand, mapq, span, landmark coverage.
"""
import os, sys, csv, argparse
import pysam

OFFSET = 734_704                 # hg38 = t2t + OFFSET
SNP_T2T = 206_586_630            # 1-based
TSS_T2T = 206_586_974
PROTO   = (206_587_009, 206_587_028)   # CRISPRoff protospacer, +35..+54
PAM     = (206_587_029, 206_587_031)   # +55..+57
PEAK    = (206_587_032, 206_587_060)   # differential CpGs 78-83, +58..+84
ISLAND  = (206_586_495, 206_587_315)   # UCSC CpG island
ROI     = (206_583_388, 206_589_748)   # 6.5 kb ROI

SAMPLES = {
 "day6_croff": "/home/michalula/data/cas9_nanopore/data/20241226_MR_nCATs_TPrES_CROFF90prD6_P2R9/pod5_converted_basecall/5mCG/to_t2t_v2_0/chr1_206560169_206614236.sort_align_t2t_v2_0_trim_20241226_MR_nCATs_TPrES_CROFF90prD6_P2R9.dna_r9.4.1_e8_sup@v3.3.5mCG.bam",
 "day6_unedited": "/home/michalula/data/cas9_nanopore/data/20241226_MR_nCATs_TcellsPrES_unedit_P2R9/passed_fast5/5mCG/to_t2t_v2_0/chr1_206560169_206614236.sort_chr1_sort_align_t2t_v2_0_trim_20241226_MR_nCATs_TcellsPrES_unedit_P2R9_passed_dna_r9_e8_supv3mCG.bam",
}

def base_at(read, ref_pos0):
    """Return (base, qual) at 0-based reference position, or ('DEL',None)/('NONE',None)."""
    for qpos, rpos in read.get_aligned_pairs(matches_only=False):
        if rpos == ref_pos0:
            if qpos is None:
                return "DEL", None
            b = read.query_sequence[qpos]
            q = read.query_qualities[qpos] if read.query_qualities is not None else None
            return b.upper(), q
    return "NONE", None

def covers(read, lo, hi):
    """True if the read's aligned block spans the whole 1-based inclusive interval."""
    return read.reference_start <= (lo - 1) and read.reference_end >= hi

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default=os.path.dirname(os.path.abspath(__file__)) + "/data")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    summary = []
    for name, bam_path in SAMPLES.items():
        if not os.path.exists(bam_path):
            print(f"MISSING {name}: {bam_path}", file=sys.stderr); continue
        bam = pysam.AlignmentFile(bam_path, "rb")
        total = bam.count()                      # whole region BAM
        rows = []
        for read in bam.fetch("chr1", SNP_T2T - 1, SNP_T2T):
            if read.is_unmapped or read.is_secondary or read.is_supplementary:
                continue
            b, q = base_at(read, SNP_T2T - 1)
            rows.append(dict(
                read_id=read.query_name,
                base=b,
                base_qual=q if q is not None else "",
                strand="-" if read.is_reverse else "+",
                mapq=read.mapping_quality,
                ref_start=read.reference_start + 1,
                ref_end=read.reference_end,
                aligned_len=read.reference_length,
                query_len=read.query_length,
                has_mm=int(read.has_tag("MM") or read.has_tag("Mm")),
                cov_snp_to_peak=int(covers(read, SNP_T2T, PEAK[1])),
                cov_proto=int(covers(read, *PROTO)),
                cov_pam=int(covers(read, *PAM)),
                cov_peak=int(covers(read, *PEAK)),
                cov_island=int(covers(read, *ISLAND)),
                cov_roi=int(covers(read, *ROI)),
            ))
        bam.close()
        out = os.path.join(args.outdir, f"{name}_snp_reads.tsv")
        with open(out, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
            w.writeheader(); w.writerows(rows)
        summary.append((name, total, rows, out))

    # ---- report ----
    print("=" * 78)
    print("FEASIBILITY: how many reads survive each requirement")
    print(f"SNP  T2T chr1:{SNP_T2T:,}  =  hg38 chr1:{SNP_T2T+OFFSET:,}  =  TSS{SNP_T2T-TSS_T2T:+d}")
    print("=" * 78)
    for name, total, rows, out in summary:
        n = len(rows)
        from collections import Counter
        bc = Counter(r["base"] for r in rows)
        ag = [r for r in rows if r["base"] in ("A", "G")]
        ag_mm = [r for r in ag if r["has_mm"]]
        ag_mm_q = [r for r in ag_mm if r["mapq"] >= 20]
        ag_peak = [r for r in ag_mm_q if r["cov_snp_to_peak"]]
        ag_isl  = [r for r in ag_mm_q if r["cov_island"]]
        print(f"\n## {name}")
        print(f"  reads in 54 kb region BAM .................. {total:,}")
        print(f"  primary reads overlapping the SNP .......... {n:,}  ({100*n/total:.1f}% of region)")
        print(f"  base composition at SNP: " + ", ".join(f"{k}={v:,} ({100*v/n:.1f}%)" for k, v in bc.most_common()))
        print(f"  carry A or G (phaseable) ................... {len(ag):,}  ({100*len(ag)/n:.1f}% of overlapping)")
        print(f"    ... and have MM/ML methylation tags ...... {len(ag_mm):,}")
        print(f"    ... and MAPQ >= 20 ....................... {len(ag_mm_q):,}")
        print(f"    ... and span SNP -> differential peak ..... {len(ag_peak):,}   <-- USABLE for the edit-site question")
        print(f"    ... and span the whole CpG island ......... {len(ag_isl):,}")
        if ag_peak:
            pc = Counter(r["base"] for r in ag_peak)
            sc = Counter((r["base"], r["strand"]) for r in ag_peak)
            print(f"  usable split by allele: " + ", ".join(f"{k}={v:,}" for k, v in sorted(pc.items())))
            print(f"  usable split by allele x strand: " + ", ".join(f"{k[0]}{k[1]}={v}" for k, v in sorted(sc.items())))
        print(f"  -> {out}")

if __name__ == "__main__":
    main()
