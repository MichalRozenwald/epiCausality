#!/usr/bin/env python
"""Step 11: the same single-molecule tests, run on every library and both donors.

Reads the packed browser data (docs/data/allele_molecules.js), so the numbers in
the report and the numbers on the allele-specific page are literally the same
numbers. Phasing there is allele_analysis.py's five-variant majority vote;
haplotype 1 is the allele this analysis calls A, confirmed read by read in
step 10 and by the (GC)n repeat length.
"""
import json, re
from pathlib import Path
import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
PACKED = Path("/home/michalula/code/tellmemore/docs/data/allele_molecules.js")
NOCALL, THR, MIN_CALLS = 255, 0.70, 3

raw = PACKED.read_text()
D = json.loads(raw[raw.index("window.ALLELES = ") + 17:].rstrip().rstrip(";\n").rstrip(";"))
N = len(D["cpgs"]["index"])
IDX = {v: i for i, v in enumerate(D["cpgs"]["index"])}
import base64
CALLS = {k: np.frombuffer(base64.b64decode(v["calls"]), dtype=np.uint8).reshape(-1, N)
         for k, v in D["samples"].items() if v["n_reads"]}

def slots(win):
    t = D["cpgs"]["t2t"]
    if win == "peak":     return [IDX[c] for c in range(78, 84)]
    if win == "amplicon": return [i for i in range(N) if D["cpgs"]["in_amplicon"][i]]
    if win == "island":
        lo, hi = D["landmarks"]["island"]
        return [i for i in range(N) if lo <= t[i] <= hi]
    return list(range(N))

def scores(key, sl):
    a = CALLS[key][:, sl].astype(np.int16)
    p = np.where(a == NOCALL, np.nan, a / 254.0)
    kept = np.fmax(p, 1 - p) >= THR
    n = np.nansum(kept, axis=1)
    m = np.nansum(kept & (p > 0.5), axis=1)
    f = np.where(n >= MIN_CALLS, m / np.maximum(n, 1), np.nan)
    return f, np.array(D["samples"][key]["hap"])

CONTROL = {"d6_control":"d6_control", "d6_croff":"d6_control",
           "d28_control":"d28_control", "d35_control":"d35_control",
           "d35_croff_rep1":"d35_control", "d35_croff_rep2b":"d35_control"}
ORDER = ["d6_control","d6_croff","d28_control","d35_control","d35_croff_rep1","d35_croff_rep2b"]
res = {}

for win in ["peak", "amplicon"]:
    sl = slots(win)
    print("=" * 96)
    print(f"WINDOW '{win}'  ({len(sl)} CpGs), 5mC call threshold {THR}")
    print("=" * 96)
    print(f"  {'library':16s} {'donor':5s} {'n':>6} {'hap1':>8} {'hap2':>8} {'h1-h2':>8} "
          f"{'95% CI':>20} {'p':>9}")
    for k in ORDER:
        if k not in CALLS: continue
        f, hap = scores(k, sl)
        ok = ~np.isnan(f)
        a, b = f[ok & (hap == 1)], f[ok & (hap == 2)]
        if len(a) < 2 or len(b) < 2: continue
        d = a.mean() - b.mean()
        se = np.sqrt(a.var(ddof=1)/len(a) + b.var(ddof=1)/len(b))
        lo, hi = d - 1.96*se, d + 1.96*se
        p = stats.mannwhitneyu(a, b, alternative="two-sided").pvalue
        print(f"  {k:16s} {D['samples'][k]['donor']:^5d} {len(a)+len(b):6d} "
              f"{a.mean()*100:7.2f}% {b.mean()*100:7.2f}% {d*100:+7.2f} "
              f" [{lo*100:+6.2f},{hi*100:+6.2f}] {p:9.3g}")
        res.setdefault(win, {})[k] = dict(
            donor=D["samples"][k]["donor"], n=int(len(a)+len(b)), n_h1=int(len(a)), n_h2=int(len(b)),
            mean_h1=float(a.mean()), mean_h2=float(b.mean()), diff=float(d),
            ci=[float(lo), float(hi)], p=float(p))
    print()

# ---- the mosaic ceiling, per library ----
print("=" * 96)
print("MOSAIC CEILING: fraction of molecules carrying deposited methylation")
print("  threshold = 95th percentile of that day's control; monoallelic editing could not pass 50%")
print("=" * 96)
sl = slots("peak")
thr_of = {}
for k in ["d6_control", "d28_control", "d35_control"]:
    f, _ = scores(k, sl); v = f[~np.isnan(f)]
    thr_of[k] = float(np.percentile(v, 95)) if len(v) >= 20 else None
print(f"  {'library':16s} {'donor':5s} {'threshold':>10} {'hap1':>16} {'hap2':>16} {'both':>16} {'vs 50%':>9}")
for k in ORDER:
    if k not in CALLS: continue
    t = thr_of.get(CONTROL[k])
    if t is None: continue
    f, hap = scores(k, sl); ok = ~np.isnan(f)
    row = {}
    for lbl, sel in (("h1", ok & (hap == 1)), ("h2", ok & (hap == 2)), ("all", ok)):
        v = f[sel]; kk = int((v > t).sum()); n = int(len(v))
        ci = stats.binomtest(kk, n).proportion_ci() if n else None
        row[lbl] = dict(k=kk, n=n, f=kk/n if n else float("nan"),
                        ci=[ci.low, ci.high] if ci else [float("nan")]*2)
    z = ((row["all"]["f"] - 0.5) / np.sqrt(0.25 / row["all"]["n"])) if row["all"]["n"] else float("nan")
    print(f"  {k:16s} {D['samples'][k]['donor']:^5d} {t:10.3f} "
          f"{row['h1']['f']*100:6.1f}% ({row['h1']['n']:5d}) "
          f"{row['h2']['f']*100:6.1f}% ({row['h2']['n']:5d}) "
          f"{row['all']['f']*100:6.1f}% ({row['all']['n']:5d}) {z:+8.0f}σ")
    res.setdefault("mosaic", {})[k] = dict(threshold=t, donor=D["samples"][k]["donor"],
                                           z_vs_half=float(z), **row)

# ---- the (GC)n repeat, per library ----
print("\n" + "=" * 96)
print("(GC)n REPEAT LENGTH BY HAPLOTYPE  (reference interval 81 bp)")
print("=" * 96)
print(f"  {'library':16s} {'donor':5s} {'hap1':>12} {'hap2':>12} {'diff':>8} {'control diff':>14}")
for k in ORDER:
    if k not in CALLS: continue
    s = D["samples"][k]
    rpt, ctl, hap = np.array(s["rpt"]), np.array(s["rptctl"]), np.array(s["hap"])
    def med(arr, sel): v = arr[sel & (arr >= 0)]; return float(np.median(v)) if len(v) else float("nan")
    m1, m2 = med(rpt, hap == 1), med(rpt, hap == 2)
    c1, c2 = med(ctl, hap == 1), med(ctl, hap == 2)
    n1 = int(((hap == 1) & (rpt >= 0)).sum()); n2 = int(((hap == 2) & (rpt >= 0)).sum())
    print(f"  {k:16s} {s['donor']:^5d} {m1:7.0f} bp ({n1:4d}) {m2:7.0f} bp ({n2:4d}) "
          f"{m1-m2:+7.1f} {c1-c2:+13.1f}")
    res.setdefault("repeat", {})[k] = dict(donor=s["donor"], median_h1=m1, median_h2=m2,
                                           n_h1=n1, n_h2=n2, diff=float(m1-m2),
                                           control_diff=float(c1-c2))

json.dump(res, open(DATA / "results_all_days.json", "w"), indent=2)
print(f"\nWrote {DATA / 'results_all_days.json'}")
