#!/usr/bin/env python
"""
Step 3: allele-specific CRISPRoff methylation at CD55, single-molecule.

Question: does CRISPRoff methylate both alleles equally, or does it create an
allelic mosaic?

Phasing SNP: T2T chr1:206,586,630 = hg38 chr1:207,321,334 = TSS-344 (REF A / ALT G,
verified against chm13v2.0.fa and the Day 6 bcftools call 0/1).
"""
import os, json
import numpy as np, pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
OUT  = os.path.join(HERE, "data")
CPG_TABLE = "/home/michalula/code/ml_models/ml_epiCD55_model/data/reference/cd55_137cpgs_hg38_t2t.csv"
RNG = np.random.default_rng(20251223)

SNP_T2T = 206_586_630
CPG_ADJACENT_TO_SNP = 52          # T2T 206,586,628: its G is 1 bp from the SNP
MIN_CPG_PER_READ = 5              # within a window, to call a molecule

def load():
    cpgs = pd.read_csv(CPG_TABLE).rename(columns={"CpG Index": "cpg_index"})
    d = {}
    for s in ["day6_croff", "day6_unedited"]:
        mat = pd.read_parquet(os.path.join(DATA, f"{s}_matrix.parquet"))
        mat.columns = mat.columns.astype(int)
        meta = pd.read_parquet(os.path.join(DATA, f"{s}_meta.parquet"))
        d[s] = (mat, meta)
    return cpgs, d

def bulk_profile(mat, thresh=0.5):
    """Per-CpG fraction methylated, pooling molecules (allele-blind)."""
    called = mat.notna()
    meth = (mat > thresh) & called
    n = called.sum(axis=0)
    return (meth.sum(axis=0) / n.replace(0, np.nan)), n

def read_score(mat, cpg_list, thresh=0.5, min_cpg=MIN_CPG_PER_READ):
    """Per-read fraction of methylated CpGs inside a window; NaN if too few calls."""
    sub = mat[[c for c in cpg_list if c in mat.columns]]
    called = sub.notna()
    n = called.sum(axis=1)
    frac = ((sub > thresh) & called).sum(axis=1) / n.replace(0, np.nan)
    frac[n < min_cpg] = np.nan
    return frac, n

def boot_diff(x, y, n_boot=10000):
    """Bootstrap CI for mean(x) - mean(y)."""
    x = np.asarray(x); y = np.asarray(y)
    obs = x.mean() - y.mean()
    bx = RNG.choice(x, (n_boot, len(x)), replace=True).mean(axis=1)
    by = RNG.choice(y, (n_boot, len(y)), replace=True).mean(axis=1)
    lo, hi = np.percentile(bx - by, [2.5, 97.5])
    return obs, lo, hi

def cliffs_delta(x, y):
    """Rank-based effect size in [-1,1]; from the Mann-Whitney U statistic."""
    x = np.asarray(x); y = np.asarray(y)
    u = stats.mannwhitneyu(x, y, alternative="two-sided").statistic
    return 2.0 * u / (len(x) * len(y)) - 1.0

def bimodality_coefficient(v):
    """Sarle's BC; >5/9 = 0.555 suggests bimodality."""
    v = np.asarray(v, float); n = len(v)
    if n < 4: return np.nan
    g = stats.skew(v, bias=False); k = stats.kurtosis(v, fisher=True, bias=False)
    return (g**2 + 1) / (k + 3.0 * (n - 1)**2 / ((n - 2) * (n - 3)))

def main():
    cpgs, d = load()
    pos = cpgs.set_index("cpg_index")["start_t2t"].to_dict()
    rel = cpgs.set_index("cpg_index")["rel_to_TSS_hg38"].to_dict()
    res = {"snp": {"t2t": SNP_T2T, "hg38": SNP_T2T + 734704, "rel_to_tss": SNP_T2T - 206586974,
                   "ref": "A", "alt": "G"}}

    croff, croff_meta = d["day6_croff"]
    uned,  uned_meta  = d["day6_unedited"]

    # ---------- 1. allele-blind window selection ----------
    p_croff, n_croff = bulk_profile(croff)
    p_uned,  n_uned  = bulk_profile(uned)
    delta = (p_croff - p_uned)
    prof = pd.DataFrame({"cpg_index": p_croff.index,
                         "t2t": [pos[i] for i in p_croff.index],
                         "rel_to_TSS": [rel[i] for i in p_croff.index],
                         "frac_meth_croff": p_croff.values, "n_croff": n_croff.values,
                         "frac_meth_unedited": p_uned.values, "n_unedited": n_uned.values,
                         "delta": delta.values})
    prof.to_csv(os.path.join(OUT, "per_cpg_bulk_profile.csv"), index=False)

    gain = prof[prof.delta >= 0.25]
    core = sorted(gain.cpg_index.tolist())
    core_no_adj = [c for c in core if c != CPG_ADJACENT_TO_SNP]
    print("=" * 80)
    print("1. ALLELE-BLIND WINDOW SELECTION  (CRISPRoff - unedited, pooled molecules)")
    print("=" * 80)
    print(f"CpGs with gain >= 0.25: {len(core)}  "
          f"(index {min(core)}-{max(core)}, TSS{min(rel[c] for c in core):+d} to TSS{max(rel[c] for c in core):+d})")
    print(f"top 12 by gain:")
    print(gain.sort_values("delta", ascending=False).head(12)[
        ["cpg_index", "t2t", "rel_to_TSS", "frac_meth_unedited", "frac_meth_croff", "delta"]
        ].to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    res["window"] = {"rule": "pooled CRISPRoff - unedited gain >= 0.25, allele-blind",
                     "n_cpgs": len(core), "cpg_index_min": int(min(core)),
                     "cpg_index_max": int(max(core)),
                     "rel_tss_min": int(min(rel[c] for c in core)),
                     "rel_tss_max": int(max(rel[c] for c in core)),
                     "cpgs": core, "excluded_adjacent_to_snp": CPG_ADJACENT_TO_SNP in core}

    WINDOWS = {
        "core_gain": core_no_adj,
        "peak_78_83": [78, 79, 80, 81, 82, 83],
        "island_all": sorted(cpgs[(cpgs.start_t2t >= 206586495) & (cpgs.start_t2t <= 206587315)]
                             .cpg_index.tolist()),
    }
    WINDOWS["island_all"] = [c for c in WINDOWS["island_all"] if c != CPG_ADJACENT_TO_SNP]

    # ---------- 2. allele test ----------
    print("\n" + "=" * 80)
    print("2. ALLELE TEST: per-molecule methylation, A vs G")
    print("=" * 80)
    res["allele_tests"] = {}
    per_read_store = {}
    for wname, wc in WINDOWS.items():
        res["allele_tests"][wname] = {}
        print(f"\n--- window '{wname}': {len(wc)} CpGs "
              f"(TSS{min(rel[c] for c in wc):+d}..TSS{max(rel[c] for c in wc):+d}) ---")
        for sname, (mat, meta) in [("day6_croff", (croff, croff_meta)),
                                   ("day6_unedited", (uned, uned_meta))]:
            frac, ncall = read_score(mat, wc)
            df = pd.DataFrame({"frac": frac, "n_cpg": ncall}).join(meta)
            df = df.dropna(subset=["frac"])
            per_read_store[(wname, sname)] = df
            a = df.loc[df.allele == "A", "frac"].values
            g = df.loc[df.allele == "G", "frac"].values
            u = stats.mannwhitneyu(a, g, alternative="two-sided")
            obs, lo, hi = boot_diff(a, g)
            cd = cliffs_delta(a, g)
            entry = dict(n_A=int(len(a)), n_G=int(len(g)),
                         mean_A=float(a.mean()), mean_G=float(g.mean()),
                         median_A=float(np.median(a)), median_G=float(np.median(g)),
                         diff_A_minus_G=float(obs), ci_lo=float(lo), ci_hi=float(hi),
                         mannwhitney_p=float(u.pvalue), cliffs_delta=float(cd),
                         bc_A=float(bimodality_coefficient(a)), bc_G=float(bimodality_coefficient(g)))
            res["allele_tests"][wname][sname] = entry
            print(f"  {sname:14s} n(A)={len(a):5d} n(G)={len(g):5d}  "
                  f"mean A={a.mean():.3f} G={g.mean():.3f}  "
                  f"diff={obs:+.4f} [{lo:+.4f},{hi:+.4f}]  "
                  f"p={u.pvalue:.3g}  delta={cd:+.3f}")

    # ---------- 3. molecule-level all-or-none ----------
    print("\n" + "=" * 80)
    print("3. IS EDITING ALL-OR-NONE PER MOLECULE?  (window 'core_gain')")
    print("=" * 80)
    res["molecule_classes"] = {}
    for sname in ["day6_unedited", "day6_croff"]:
        df = per_read_store[("core_gain", sname)]
        v = df["frac"].values
        print(f"\n  {sname}: n={len(v):,}  BC={bimodality_coefficient(v):.3f} "
              f"(>0.555 suggests bimodal)")
        qs = np.percentile(v, [5, 25, 50, 75, 95])
        print("   percentiles  5%/25%/50%/75%/95% = " + "/".join(f"{q:.2f}" for q in qs))
        hist, edges = np.histogram(v, bins=10, range=(0, 1))
        print("   histogram   " + "  ".join(f"{edges[i]:.1f}-{edges[i+1]:.1f}:{hist[i]}" for i in range(10)))
        res["molecule_classes"][sname] = dict(bc=float(bimodality_coefficient(v)),
                                              percentiles=dict(zip(["p5","p25","p50","p75","p95"], map(float, qs))),
                                              hist=[int(h) for h in hist])

    # threshold from the unedited distribution: 95th percentile
    u_df = per_read_store[("core_gain", "day6_unedited")]
    thr = float(np.percentile(u_df["frac"].values, 95))
    print(f"\n  'edited molecule' threshold = unedited 95th pct of window methylation = {thr:.3f}")
    res["edited_threshold"] = thr

    print("\n  fraction of molecules above that threshold:")
    res["edited_fraction"] = {}
    for sname in ["day6_unedited", "day6_croff"]:
        df = per_read_store[("core_gain", sname)]
        row = {}
        for al in ["A", "G"]:
            v = df.loc[df.allele == al, "frac"].values
            k = int((v > thr).sum()); n = len(v)
            ci = stats.binomtest(k, n).proportion_ci(confidence_level=0.95)
            row[al] = dict(k=k, n=n, frac=k / n, ci=[ci.low, ci.high])
        a, g = row["A"], row["G"]
        ft = stats.fisher_exact([[a["k"], a["n"] - a["k"]], [g["k"], g["n"] - g["k"]]])
        row["fisher_p"] = float(ft.pvalue); row["odds_ratio"] = float(ft.statistic)
        res["edited_fraction"][sname] = row
        print(f"   {sname:14s} A: {a['k']:5d}/{a['n']:5d} = {a['frac']:.3f} "
              f"[{a['ci'][0]:.3f},{a['ci'][1]:.3f}]   "
              f"G: {g['k']:5d}/{g['n']:5d} = {g['frac']:.3f} "
              f"[{g['ci'][0]:.3f},{g['ci'][1]:.3f}]   "
              f"OR={ft.statistic:.3f} p={ft.pvalue:.3g}")

    # ---------- 4. controls ----------
    print("\n" + "=" * 80)
    print("4. CONTROLS")
    print("=" * 80)
    ctl = {}

    # 4a strand
    print("\n  4a. allele x strand (core_gain window, CRISPRoff) - basecalling/strand artifact check")
    df = per_read_store[("core_gain", "day6_croff")]
    st = df.groupby(["allele", "strand"])["frac"].agg(["count", "mean"]).round(4)
    print(st.to_string())
    ctl["strand"] = st.reset_index().to_dict(orient="records")
    for s in ["+", "-"]:
        a = df[(df.allele == "A") & (df.strand == s)]["frac"].values
        g = df[(df.allele == "G") & (df.strand == s)]["frac"].values
        o, lo, hi = boot_diff(a, g)
        p = stats.mannwhitneyu(a, g, alternative="two-sided").pvalue
        print(f"    strand {s}: A-G = {o:+.4f} [{lo:+.4f},{hi:+.4f}]  p={p:.3g}")
        ctl[f"strand_{s}_diff"] = dict(diff=float(o), ci=[float(lo), float(hi)], p=float(p))

    # 4b the CpG next to the SNP: expected artifact site
    print("\n  4b. CpG_52 (T2T 206,586,628, 1 bp from the SNP) - expected context artifact")
    for sname, (mat, meta) in [("day6_croff", (croff, croff_meta)), ("day6_unedited", (uned, uned_meta))]:
        sub = pd.DataFrame({"q": mat[CPG_ADJACENT_TO_SNP]}).join(meta).dropna(subset=["q"])
        a = (sub.loc[sub.allele == "A", "q"] > 0.5).mean()
        g = (sub.loc[sub.allele == "G", "q"] > 0.5).mean()
        na = (sub.allele == "A").sum(); ng = (sub.allele == "G").sum()
        print(f"    {sname:14s} frac meth  A={a:.3f} (n={na})  G={g:.3f} (n={ng})  A-G={a-g:+.3f}")
        ctl[f"cpg52_{sname}"] = dict(frac_A=float(a), frac_G=float(g), n_A=int(na), n_G=int(ng))
    print("    (a large A-G here, with none at the edit site 400 bp away, = local context artifact,")
    print("     not allele-specific methylation)")

    # 4c allele ratio and coverage
    print("\n  4c. allele representation and read geometry")
    for sname, meta in [("day6_croff", croff_meta), ("day6_unedited", uned_meta)]:
        vc = meta.allele.value_counts()
        ratio = vc.get("A", 0) / (vc.get("A", 0) + vc.get("G", 0))
        gm = meta.groupby("allele")[["ref_start", "ref_end", "mapq"]].median()
        print(f"    {sname:14s} A fraction = {ratio:.3f} (A={vc.get('A',0)}, G={vc.get('G',0)})")
        print(f"      median ref_start/ref_end/mapq by allele:\n{gm.to_string()}")
        ctl[f"allele_ratio_{sname}"] = float(ratio)
    # is the CRISPRoff allele ratio different from unedited?
    ac = croff_meta.allele.value_counts(); uc = uned_meta.allele.value_counts()
    ft = stats.fisher_exact([[ac.get("A",0), ac.get("G",0)], [uc.get("A",0), uc.get("G",0)]])
    print(f"    CRISPRoff vs unedited allele ratio: OR={ft.statistic:.3f} p={ft.pvalue:.3g}")
    ctl["allele_ratio_croff_vs_unedited"] = dict(odds_ratio=float(ft.statistic), p=float(ft.pvalue))

    # 4d per-CpG allele difference across the whole ROI
    print("\n  4d. per-CpG A-G difference, whole ROI (CRISPRoff) - top 8 by |difference|")
    rows = []
    for ci in croff.columns:
        sub = pd.DataFrame({"q": croff[ci]}).join(croff_meta).dropna(subset=["q"])
        a = sub.loc[sub.allele == "A", "q"]; g = sub.loc[sub.allele == "G", "q"]
        if len(a) < 50 or len(g) < 50: continue
        fa = (a > 0.5).mean(); fg = (g > 0.5).mean()
        ct = [[int((a > 0.5).sum()), int((a <= 0.5).sum())],
              [int((g > 0.5).sum()), int((g <= 0.5).sum())]]
        rows.append(dict(cpg_index=int(ci), t2t=pos[ci], rel_to_TSS=rel[ci],
                         frac_A=fa, frac_G=fg, diff=fa - fg, n_A=len(a), n_G=len(g),
                         p=stats.fisher_exact(ct).pvalue))
    per_cpg = pd.DataFrame(rows)
    # Benjamini-Hochberg
    per_cpg = per_cpg.sort_values("p").reset_index(drop=True)
    m = len(per_cpg)
    # Benjamini-Hochberg: the cumulative minimum runs from the LARGEST p downwards
    per_cpg["q"] = ((per_cpg["p"] * m / (per_cpg.index + 1))[::-1].cummin()[::-1]).clip(upper=1.0)
    per_cpg = per_cpg.sort_values("cpg_index")
    per_cpg.to_csv(os.path.join(OUT, "per_cpg_allele_difference_croff.csv"), index=False)
    print(per_cpg.reindex(per_cpg["diff"].abs().sort_values(ascending=False).index)
          .head(8)[["cpg_index", "t2t", "rel_to_TSS", "frac_A", "frac_G", "diff", "p", "q"]]
          .to_string(index=False, float_format=lambda v: f"{v:.4f}"))
    print(f"\n    CpGs with q < 0.05: {(per_cpg['q'] < 0.05).sum()} of {m} tested")
    sig = per_cpg[per_cpg["q"] < 0.05]
    if len(sig):
        print(sig[["cpg_index", "t2t", "rel_to_TSS", "frac_A", "frac_G", "diff", "q"]]
              .to_string(index=False, float_format=lambda v: f"{v:.4f}"))
    res["controls"] = ctl
    res["n_cpgs_allele_sig"] = int((per_cpg["q"] < 0.05).sum())

    # save per-read scores
    for (wname, sname), df in per_read_store.items():
        df.to_csv(os.path.join(OUT, f"per_read_{wname}_{sname}.csv"))
    with open(os.path.join(OUT, "results.json"), "w") as fh:
        json.dump(res, fh, indent=2)
    print(f"\nWrote {os.path.join(OUT, 'results.json')}")

if __name__ == "__main__":
    main()
