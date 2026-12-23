#!/usr/bin/env python
"""
Step 4: the decisive mosaicism argument, pre-existing ASM, threshold sensitivity,
and detection limits.
"""
import os, json
import numpy as np, pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.join(HERE, "data")
CPG_TABLE = "/home/michalula/code/ml_models/ml_epiCD55_model/data/reference/cd55_137cpgs_hg38_t2t.csv"
RNG = np.random.default_rng(7)
ADJ = 52

cpgs = pd.read_csv(CPG_TABLE).rename(columns={"CpG Index": "cpg_index"})
rel = cpgs.set_index("cpg_index")["rel_to_TSS_hg38"].to_dict()
pos = cpgs.set_index("cpg_index")["start_t2t"].to_dict()

def load(s):
    mat = pd.read_parquet(os.path.join(DATA, f"{s}_matrix.parquet")); mat.columns = mat.columns.astype(int)
    meta = pd.read_parquet(os.path.join(DATA, f"{s}_meta.parquet"))
    return mat, meta

croff, croff_meta = load("day6_croff")
uned,  uned_meta  = load("day6_unedited")
res = json.load(open(os.path.join(DATA, "results.json")))
core = [c for c in res["window"]["cpgs"] if c != ADJ]
out = {}

def read_frac(mat, cl, thresh, min_cpg=5):
    sub = mat[[c for c in cl if c in mat.columns]]; called = sub.notna()
    n = called.sum(axis=1)
    f = ((sub > thresh) & called).sum(axis=1) / n.replace(0, np.nan)
    f[n < min_cpg] = np.nan
    return f

print("=" * 80)
print("5. THE DECISIVE ARGUMENT AGAINST AN ALLELIC MOSAIC")
print("=" * 80)
print("""  Each nanopore read is one DNA molecule, so one allele of one cell. If CRISPRoff
  acted on only one allele per cell (a true allelic mosaic), then at most 50% of
  molecules could carry deposited methylation, whichever allele each cell chose.
  The observed edited-molecule fraction therefore bounds monoallelic editing directly,
  with no need to pair the two alleles of the same cell.""")
thr = res["edited_threshold"]
ef = res["edited_fraction"]["day6_croff"]
pooled_k = ef["A"]["k"] + ef["G"]["k"]; pooled_n = ef["A"]["n"] + ef["G"]["n"]
ci = stats.binomtest(pooled_k, pooled_n).proportion_ci(confidence_level=0.95)
print(f"\n  edited-molecule threshold (unedited 95th pct)        = {thr:.3f}")
print(f"  edited molecules, Day 6 CRISPRoff, both alleles      = {pooled_k:,}/{pooled_n:,} "
      f"= {pooled_k/pooled_n:.4f}  [{ci.low:.4f}, {ci.high:.4f}]")
print(f"  maximum compatible with strictly monoallelic editing  = 0.5000")
print(f"  -> monoallelic / mosaic editing is excluded by {(pooled_k/pooled_n - 0.5)/np.sqrt(0.25/pooled_n):.0f} SD")
out["mosaic_exclusion"] = dict(edited_fraction=pooled_k / pooled_n, ci=[ci.low, ci.high],
                               k=pooled_k, n=pooled_n, monoallelic_ceiling=0.5)

print("\n" + "=" * 80)
print("6. PRE-EXISTING ALLELE-SPECIFIC METHYLATION vs CRISPRoff-INDUCED")
print("=" * 80)
rows = []
for ci_ in sorted(set(croff.columns) & set(uned.columns)):
    r = {"cpg_index": int(ci_), "t2t": pos[ci_], "rel_to_TSS": rel[ci_]}
    ok = True
    for tag, (mat, meta) in [("croff", (croff, croff_meta)), ("uned", (uned, uned_meta))]:
        sub = pd.DataFrame({"q": mat[ci_]}).join(meta).dropna(subset=["q"])
        a = sub.loc[sub.allele == "A", "q"]; g = sub.loc[sub.allele == "G", "q"]
        if len(a) < 50 or len(g) < 50: ok = False; break
        fa = float((a > 0.5).mean()); fg = float((g > 0.5).mean())
        ct = [[int((a > 0.5).sum()), int((a <= 0.5).sum())], [int((g > 0.5).sum()), int((g <= 0.5).sum())]]
        r[f"frac_A_{tag}"] = fa; r[f"frac_G_{tag}"] = fg; r[f"diff_{tag}"] = fa - fg
        r[f"p_{tag}"] = float(stats.fisher_exact(ct).pvalue)
    if ok: rows.append(r)
pc = pd.DataFrame(rows)
for tag in ["croff", "uned"]:
    s = pc.sort_values(f"p_{tag}").reset_index(drop=True); m = len(s)
    s[f"q_{tag}"] = ((s[f"p_{tag}"] * m / (s.index + 1))[::-1].cummin()[::-1]).clip(upper=1.0)
    pc = pc.merge(s[["cpg_index", f"q_{tag}"]], on="cpg_index")
pc = pc.sort_values("cpg_index")
pc.to_csv(os.path.join(DATA, "per_cpg_allele_difference_both.csv"), index=False)

sig_both = pc[(pc.q_croff < 0.05) & (pc.q_uned < 0.05)]
sig_croff_only = pc[(pc.q_croff < 0.05) & (pc.q_uned >= 0.05)]
sig_uned_only = pc[(pc.q_uned < 0.05) & (pc.q_croff >= 0.05)]
r_sign = stats.spearmanr(pc.diff_croff, pc.diff_uned)
print(f"  CpGs tested in both samples: {len(pc)}")
print(f"    allele-different in CRISPRoff (q<0.05) ......... {int((pc.q_croff<0.05).sum())}")
print(f"    allele-different in unedited  (q<0.05) ......... {int((pc.q_uned<0.05).sum())}")
print(f"    in BOTH (pre-existing ASM, not CRISPRoff) ...... {len(sig_both)}")
print(f"    CRISPRoff only ................................. {len(sig_croff_only)}")
print(f"  Spearman corr. of (A-G) between samples: rho={r_sign.statistic:+.3f} p={r_sign.pvalue:.3g}")
print(f"\n  CpGs allele-different in BOTH samples (same direction = inherited haplotype difference):")
if len(sig_both):
    t = sig_both.copy(); t["same_sign"] = np.sign(t.diff_croff) == np.sign(t.diff_uned)
    print(t[["cpg_index", "t2t", "rel_to_TSS", "diff_uned", "diff_croff", "same_sign"]]
          .to_string(index=False, float_format=lambda v: f"{v:+.3f}"))
print(f"\n  Edit site (CpG 74-90, TSS+39..+114): any allele difference?")
es = pc[(pc.cpg_index >= 74) & (pc.cpg_index <= 90)]
print(f"    CRISPRoff q<0.05: {int((es.q_croff<0.05).sum())} of {len(es)}; "
      f"max |A-G| = {es.diff_croff.abs().max():.4f} at CpG_{int(es.loc[es.diff_croff.abs().idxmax(),'cpg_index'])}")
out["asm"] = dict(n_tested=len(pc), n_sig_croff=int((pc.q_croff < 0.05).sum()),
                  n_sig_uned=int((pc.q_uned < 0.05).sum()), n_sig_both=len(sig_both),
                  n_sig_croff_only=len(sig_croff_only), n_sig_uned_only=len(sig_uned_only),
                  spearman_rho=float(r_sign.statistic), spearman_p=float(r_sign.pvalue),
                  edit_site_n_sig=int((es.q_croff < 0.05).sum()), edit_site_n=len(es),
                  edit_site_max_abs_diff=float(es.diff_croff.abs().max()))

print("\n" + "=" * 80)
print("7. THRESHOLD SENSITIVITY  (the lab uses 5mC prob cut-offs 0.7 and 0.995)")
print("=" * 80)
print(f"  {'thresh':>7} {'sample':14s} {'mean A':>8} {'mean G':>8} {'A-G':>9} {'95% CI':>22} {'p':>10}")
sens = []
for t in [0.5, 0.7, 0.9, 0.995]:
    for sname, (mat, meta) in [("day6_croff", (croff, croff_meta)), ("day6_unedited", (uned, uned_meta))]:
        f = read_frac(mat, core, t)
        df = pd.DataFrame({"frac": f}).join(meta).dropna(subset=["frac"])
        a = df.loc[df.allele == "A", "frac"].values; g = df.loc[df.allele == "G", "frac"].values
        obs = a.mean() - g.mean()
        bx = RNG.choice(a, (4000, len(a))).mean(axis=1); by = RNG.choice(g, (4000, len(g))).mean(axis=1)
        lo, hi = np.percentile(bx - by, [2.5, 97.5])
        p = stats.mannwhitneyu(a, g, alternative="two-sided").pvalue
        print(f"  {t:>7.3f} {sname:14s} {a.mean():8.4f} {g.mean():8.4f} {obs:+9.4f} "
              f"  [{lo:+.4f},{hi:+.4f}] {p:10.3g}")
        sens.append(dict(thresh=t, sample=sname, mean_A=float(a.mean()), mean_G=float(g.mean()),
                         diff=float(obs), ci=[float(lo), float(hi)], p=float(p)))
out["threshold_sensitivity"] = sens

print("\n" + "=" * 80)
print("8. DETECTION LIMIT: what allelic difference would we have seen?")
print("=" * 80)
for wname in ["core_gain", "peak_78_83"]:
    e = res["allele_tests"][wname]["day6_croff"]
    half = (e["ci_hi"] - e["ci_lo"]) / 2
    print(f"  {wname:12s} n(A)={e['n_A']:,} n(G)={e['n_G']:,}  "
          f"observed A-G = {e['diff_A_minus_G']:+.4f}, 95% CI half-width = {half:.4f}")
    print(f"               -> any true allelic difference larger than "
          f"{max(abs(e['ci_lo']), abs(e['ci_hi']))*100:.1f} percentage points is excluded")
    out.setdefault("detection_limit", {})[wname] = dict(
        ci_half_width=float(half), excluded_above_pp=float(max(abs(e['ci_lo']), abs(e['ci_hi'])) * 100))

json.dump(out, open(os.path.join(DATA, "results_extra.json"), "w"), indent=2)
print(f"\nWrote {os.path.join(DATA, 'results_extra.json')}")
