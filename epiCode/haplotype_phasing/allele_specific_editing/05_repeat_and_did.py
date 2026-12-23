#!/usr/bin/env python
"""
Step 5: (a) difference-in-differences, the CRISPRoff-attributable allelic asymmetry;
(b) does the (GC)n/(CA)n repeat differ in length between the two haplotypes? That
repeat (rs145228184) carries the only real allele-specific methylation we see, and a
length difference there would make the per-CpG calls alignment-dependent.
"""
import os, json
import numpy as np, pandas as pd, pysam
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.join(HERE, "data")
RNG = np.random.default_rng(99)
ADJ = 52
SNP = 206_586_630
REPEAT = (206_586_160, 206_586_240)      # 1-based: (gcgc)n + (ca)n tract
FLANK  = (206_586_900, 206_586_980)      # control interval, same length, unique sequence

BAMS = {
 "day6_croff": "/home/michalula/data/cas9_nanopore/data/20241226_MR_nCATs_TPrES_CROFF90prD6_P2R9/pod5_converted_basecall/5mCG/to_t2t_v2_0/chr1_206560169_206614236.sort_align_t2t_v2_0_trim_20241226_MR_nCATs_TPrES_CROFF90prD6_P2R9.dna_r9.4.1_e8_sup@v3.3.5mCG.bam",
 "day6_unedited": "/home/michalula/data/cas9_nanopore/data/20241226_MR_nCATs_TcellsPrES_unedit_P2R9/passed_fast5/5mCG/to_t2t_v2_0/chr1_206560169_206614236.sort_chr1_sort_align_t2t_v2_0_trim_20241226_MR_nCATs_TcellsPrES_unedit_P2R9_passed_dna_r9_e8_supv3mCG.bam",
}
res = json.load(open(os.path.join(DATA, "results.json")))
core = [c for c in res["window"]["cpgs"] if c != ADJ]
out = {}

def load(s):
    mat = pd.read_parquet(os.path.join(DATA, f"{s}_matrix.parquet")); mat.columns = mat.columns.astype(int)
    meta = pd.read_parquet(os.path.join(DATA, f"{s}_meta.parquet"))
    return mat, meta

def read_frac(mat, cl, thresh=0.5, min_cpg=5):
    sub = mat[[c for c in cl if c in mat.columns]]; called = sub.notna()
    n = called.sum(axis=1)
    f = ((sub > thresh) & called).sum(axis=1) / n.replace(0, np.nan)
    f[n < min_cpg] = np.nan
    return f

print("=" * 80)
print("9. DIFFERENCE-IN-DIFFERENCES: the allelic asymmetry CRISPRoff itself creates")
print("=" * 80)
print("  (A-G)_CRISPRoff  minus  (A-G)_unedited. Zero = CRISPRoff treats the alleles alike.")
croff, cm = load("day6_croff"); uned, um = load("day6_unedited")
WIN = {"core_gain": core, "peak_78_83": [78, 79, 80, 81, 82, 83]}
print(f"\n  {'window':12s} {'(A-G) unedited':>16} {'(A-G) CRISPRoff':>17} {'DiD':>9} {'95% CI':>20} {'p':>8}")
for wn, wc in WIN.items():
    vals = {}
    for tag, (mat, meta) in [("c", (croff, cm)), ("u", (uned, um))]:
        f = read_frac(mat, wc); df = pd.DataFrame({"frac": f}).join(meta).dropna(subset=["frac"])
        vals[tag] = (df.loc[df.allele == "A", "frac"].values, df.loc[df.allele == "G", "frac"].values)
    dc = vals["c"][0].mean() - vals["c"][1].mean()
    du = vals["u"][0].mean() - vals["u"][1].mean()
    did = dc - du
    boots = []
    for _ in range(4000):
        b = [RNG.choice(v, len(v)).mean() for v in (vals["c"][0], vals["c"][1], vals["u"][0], vals["u"][1])]
        boots.append((b[0] - b[1]) - (b[2] - b[3]))
    lo, hi = np.percentile(boots, [2.5, 97.5])
    p = 2 * min((np.array(boots) <= 0).mean(), (np.array(boots) >= 0).mean())
    print(f"  {wn:12s} {du:+16.4f} {dc:+17.4f} {did:+9.4f}  [{lo:+.4f},{hi:+.4f}] {p:8.3g}")
    out.setdefault("did", {})[wn] = dict(diff_unedited=float(du), diff_croff=float(dc),
                                         did=float(did), ci=[float(lo), float(hi)], p=float(p))

print("\n" + "=" * 80)
print("10. IS THE (GC)n/(CA)n REPEAT A LENGTH POLYMORPHISM BETWEEN THE HAPLOTYPES?")
print("=" * 80)
print(f"  repeat interval chr1:{REPEAT[0]:,}-{REPEAT[1]:,} (T2T) = the 31 bp Z-DNA window + (CA)n")
print(f"  control interval chr1:{FLANK[0]:,}-{FLANK[1]:,} (unique sequence, same length)")

def consumed(read, lo, hi):
    """Query bases aligned to the 1-based inclusive reference interval [lo,hi]."""
    n = 0; inside = False
    for qpos, rpos in read.get_aligned_pairs(matches_only=False):
        if rpos is not None:
            inside = (lo - 1) <= rpos <= (hi - 1)
        if inside and qpos is not None:
            n += 1
    return n

rows = []
for sname, path in BAMS.items():
    alle = pd.read_csv(os.path.join(DATA, f"{sname}_snp_reads.tsv"), sep="\t", dtype={"read_id": str})
    keep = alle[(alle.base.isin(["A", "G"])) & (alle.mapq >= 20)].set_index("read_id")["base"].to_dict()
    bam = pysam.AlignmentFile(path, "rb")
    for read in bam.fetch("chr1", REPEAT[0] - 1, REPEAT[1]):
        if read.is_unmapped or read.is_secondary or read.is_supplementary: continue
        al = keep.get(read.query_name)
        if al is None: continue
        if read.reference_start > REPEAT[0] - 1 or read.reference_end < REPEAT[1]: continue
        if read.reference_start > FLANK[0] - 1 or read.reference_end < FLANK[1]: continue
        rows.append(dict(sample=sname, read_id=read.query_name, allele=al,
                         strand="-" if read.is_reverse else "+",
                         rep_len=consumed(read, *REPEAT), ctl_len=consumed(read, *FLANK)))
    bam.close()
rl = pd.DataFrame(rows)
rl.to_csv(os.path.join(DATA, "repeat_length_by_allele.csv"), index=False)
ref_rep = REPEAT[1] - REPEAT[0] + 1; ref_ctl = FLANK[1] - FLANK[0] + 1
print(f"  reference length: repeat {ref_rep} bp, control {ref_ctl} bp\n")
print(f"  {'sample':14s} {'allele':>6} {'n':>5} {'repeat median':>14} {'repeat mean':>12} "
      f"{'control median':>15} {'control mean':>13}")
for sname in BAMS:
    s = rl[rl["sample"] == sname]
    for al in ["A", "G"]:
        v = s[s.allele == al]
        print(f"  {sname:14s} {al:>6} {len(v):5d} {v.rep_len.median():14.1f} {v.rep_len.mean():12.2f} "
              f"{v.ctl_len.median():15.1f} {v.ctl_len.mean():13.2f}")
    a = s[s.allele == "A"]; g = s[s.allele == "G"]
    pr = stats.mannwhitneyu(a.rep_len, g.rep_len, alternative="two-sided").pvalue
    pc = stats.mannwhitneyu(a.ctl_len, g.ctl_len, alternative="two-sided").pvalue
    print(f"    {sname}: repeat A-G = {a.rep_len.mean()-g.rep_len.mean():+.2f} bp (p={pr:.3g});  "
          f"control A-G = {a.ctl_len.mean()-g.ctl_len.mean():+.2f} bp (p={pc:.3g})")
    out.setdefault("repeat", {})[sname] = dict(
        n_A=int(len(a)), n_G=int(len(g)),
        repeat_mean_A=float(a.rep_len.mean()), repeat_mean_G=float(g.rep_len.mean()),
        repeat_median_A=float(a.rep_len.median()), repeat_median_G=float(g.rep_len.median()),
        repeat_p=float(pr), control_p=float(pc),
        control_mean_A=float(a.ctl_len.mean()), control_mean_G=float(g.ctl_len.mean()))
print("\n  repeat-length distribution, Day 6 unedited (bp aligned to the 81 bp reference interval):")
s = rl[rl["sample"] == "day6_unedited"]
tab = pd.crosstab(s.rep_len, s.allele)
print(tab[(tab.sum(axis=1) >= 10)].to_string())

json.dump(out, open(os.path.join(DATA, "results_repeat_did.json"), "w"), indent=2)
print(f"\nWrote {os.path.join(DATA, 'results_repeat_did.json')}")
