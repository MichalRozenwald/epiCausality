#!/usr/bin/env python
"""Figures for the allele-specific CRISPRoff analysis. Colour-vision-safe blue/orange
plus marker shape; matplotlib default DejaVu font."""
import os, json
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data"); FIG = os.path.join(HERE, "figures")
os.makedirs(FIG, exist_ok=True)
BLUE, ORANGE, GREY = "#0072B2", "#E69F00", "#999999"
SNP_T2T, TSS_T2T = 206_586_630, 206_586_974
PROTO, PAM, PEAK = (206_587_009, 206_587_028), (206_587_029, 206_587_031), (206_587_032, 206_587_060)
REPEAT = (206_586_160, 206_586_240)

prof = pd.read_csv(os.path.join(DATA, "per_cpg_bulk_profile.csv"))
both = pd.read_csv(os.path.join(DATA, "per_cpg_allele_difference_both.csv"))
rl = pd.read_csv(os.path.join(DATA, "repeat_length_by_allele.csv"))
res = json.load(open(os.path.join(DATA, "results.json")))

def landmarks(ax, y0, y1, label=True):
    ax.axvspan(*PROTO, color=GREY, alpha=.35, lw=0, zorder=0)
    ax.axvspan(*PAM, color="#444444", alpha=.45, lw=0, zorder=0)
    ax.axvspan(*PEAK, color=ORANGE, alpha=.18, lw=0, zorder=0)
    ax.axvspan(*REPEAT, facecolor="#CC79A7", alpha=.22, lw=0, zorder=0, hatch="///",
               edgecolor="#8E4A75")
    ax.axvline(SNP_T2T, color="#D55E00", ls="--", lw=1.4, zorder=5)
    ax.axvline(TSS_T2T, color="black", ls=":", lw=1.2, zorder=5)
    if label:
        ax.annotate("phasing SNP", (SNP_T2T, y1), textcoords="offset points", xytext=(0, 6),
                    ha="center", fontsize=8, color="#D55E00")
        ax.annotate("TSS", (TSS_T2T, y1), textcoords="offset points", xytext=(0, 6),
                    ha="center", fontsize=8)

# ---------------- Fig 1: bulk profile ----------------
fig, ax = plt.subplots(figsize=(12, 4.3))
ax.plot(prof.rel_to_TSS, prof.frac_meth_unedited, "-o", color=BLUE, ms=3.2, lw=1.1,
        label="Day 6 unedited", zorder=3)
ax.plot(prof.rel_to_TSS, prof.frac_meth_croff, "-s", color=ORANGE, ms=3.2, lw=1.1,
        label="Day 6 CRISPRoff", zorder=4)
R = lambda p: p - TSS_T2T
ax.axvspan(R(PROTO[0]), R(PROTO[1]), color=GREY, alpha=.35, lw=0, zorder=0)
ax.axvspan(R(PAM[0]), R(PAM[1]), color="#444444", alpha=.45, lw=0, zorder=0)
ax.axvspan(R(PEAK[0]), R(PEAK[1]), color=ORANGE, alpha=.18, lw=0, zorder=0)
ax.axvspan(R(REPEAT[0]), R(REPEAT[1]), facecolor="#CC79A7", alpha=.22, lw=0, zorder=0,
           hatch="///", edgecolor="#8E4A75")
ax.axvline(R(SNP_T2T), color="#D55E00", ls="--", lw=1.4, zorder=5)
ax.axvline(0, color="black", ls=":", lw=1.2, zorder=5)
ax.annotate("phasing SNP\nTSS-344", (R(SNP_T2T), 1.02), ha="center", fontsize=8, color="#D55E00")
ax.annotate("TSS", (0, 1.02), ha="center", fontsize=8)
ax.annotate("(GC)n/(CA)n\nrepeat", (R(REPEAT[0]+40), 1.02), ha="center", fontsize=8, color="#A0527F")
ax.annotate("CRISPRoff\ntarget", (R(PEAK[1]+40), 1.02), ha="left", fontsize=8, color="#B07400")
ax.set_xlim(-3800, 3000)
ax.set_ylim(-0.03, 1.18); ax.set_ylabel("fraction of molecules methylated")
ax.set_xlabel("distance from CD55 TSS (bp);  TSS = T2T chr1:206,586,974 = hg38 chr1:207,321,678")
ax.set_title("Day 6: CRISPRoff fills the unmethylated CD55 promoter valley. "
             "Flanking CpGs, already methylated, do not change.", fontsize=10.5)
ax.legend(loc="center left", frameon=False, fontsize=9.5)
fig.tight_layout(); fig.savefig(os.path.join(FIG, "fig1_bulk_profile.png"), dpi=200); plt.close(fig)

# ---------------- Fig 2: per-CpG allele difference ----------------
fig, axes = plt.subplots(2, 1, figsize=(12, 6.4), sharex=True)
for ax, tag, name, col, mk in [(axes[0], "uned", "Day 6 unedited", BLUE, "o"),
                               (axes[1], "croff", "Day 6 CRISPRoff", ORANGE, "s")]:
    sig = both[f"q_{tag}"] < 0.05
    ax.axhline(0, color="black", lw=.8)
    ax.plot(both.t2t, both[f"diff_{tag}"], "-", color=col, lw=1.0, alpha=.75, zorder=3)
    ax.plot(both.loc[~sig, "t2t"], both.loc[~sig, f"diff_{tag}"], mk, color=col,
            ms=4, mfc="white", mew=1.2, zorder=4, label="not significant")
    ax.plot(both.loc[sig, "t2t"], both.loc[sig, f"diff_{tag}"], mk, color=col,
            ms=6, zorder=5, label="q < 0.05")
    landmarks(ax, -0.3, 0.12, label=(ax is axes[0]))
    ax.set_ylim(-0.30, 0.14); ax.set_ylabel("methylation  A  minus  G")
    ax.set_title(name, fontsize=10, loc="left")
    ax.legend(loc="lower right", frameon=False, fontsize=8, ncol=2)
axes[1].set_xlabel("T2T-CHM13v2.0 chr1 position")
fig.suptitle("Allele-specific methylation per CpG. The only consistent allelic difference sits on the\n"
             "(GC)n/(CA)n repeat (pink), where the two haplotypes differ by ~11 bp. "
             "At the edit site: nothing.", fontsize=10)
fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig(os.path.join(FIG, "fig2_per_cpg_allele_difference.png"), dpi=200); plt.close(fig)

# ---------------- Fig 3: per-molecule distributions ----------------
fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
for ax, sname, name in [(axes[0], "day6_unedited", "Day 6 unedited"),
                        (axes[1], "day6_croff", "Day 6 CRISPRoff")]:
    df = pd.read_csv(os.path.join(DATA, f"per_read_core_gain_{sname}.csv"))
    bins = np.linspace(0, 1, 41)
    for al, col, mk in [("A", BLUE, "o"), ("G", ORANGE, "s")]:
        v = df.loc[df.allele == al, "frac"].values
        h, e = np.histogram(v, bins=bins, density=True)
        ctr = (e[:-1] + e[1:]) / 2
        ax.step(ctr, h, where="mid", color=col, lw=1.6)
        ax.plot(ctr[::3], h[::3], mk, color=col, ms=4,
                label=f"allele {al}  (n={len(v):,}, mean {v.mean():.3f})")
    ax.axvline(res["edited_threshold"], color=GREY, ls="--", lw=1.2)
    ax.annotate("edited-molecule threshold", (res["edited_threshold"], 0.42),
                textcoords="offset points", xytext=(7, 0), fontsize=8, color="#555555", rotation=90)
    ax.set_title(name, fontsize=10.5); ax.set_xlabel("fraction of window CpGs methylated, per molecule")
    ax.legend(frameon=False, fontsize=8.5, loc="upper right")
    ax.set_ylim(0, 8.4)
axes[0].set_ylabel("density of molecules")
fig.suptitle("Single-molecule methylation over the edited window: the two alleles have the same "
             "distribution,\nand there is no unmethylated subpopulation after editing", fontsize=10)
fig.tight_layout(rect=[0, 0, 1, 0.9])
fig.savefig(os.path.join(FIG, "fig3_per_molecule_distribution.png"), dpi=200); plt.close(fig)

# ---------------- Fig 4: single-molecule heatmap ----------------
cpgs = pd.read_csv(os.path.join(DATA, "cpgs_with_mask_flag.csv")) \
    if os.path.exists(os.path.join(DATA, "cpgs_with_mask_flag.csv")) else None
fig, axes = plt.subplots(1, 2, figsize=(13, 6), sharey=False)
for ax, sname, name in [(axes[0], "day6_unedited", "Day 6 unedited"),
                        (axes[1], "day6_croff", "Day 6 CRISPRoff")]:
    mat = pd.read_parquet(os.path.join(DATA, f"{sname}_matrix.parquet")); mat.columns = mat.columns.astype(int)
    meta = pd.read_parquet(os.path.join(DATA, f"{sname}_meta.parquet"))
    score = (mat[[c for c in res["window"]["cpgs"] if c in mat.columns]] > 0.5).sum(axis=1)
    order = meta.assign(s=score).sort_values(["allele", "s"], ascending=[True, False]).index
    sub = mat.loc[order]
    rng = np.random.default_rng(0)
    if len(sub) > 1200:
        idx = np.sort(rng.choice(len(sub), 1200, replace=False)); sub = sub.iloc[idx]; order = order[idx]
    im = ax.imshow(sub.values, aspect="auto", cmap="RdYlBu_r", vmin=0, vmax=1, interpolation="nearest")
    al = meta.loc[order, "allele"].values
    b = np.where(al[:-1] != al[1:])[0]
    for y in b: ax.axhline(y, color="black", lw=1.4)
    for lab, col in [("A", BLUE), ("G", ORANGE)]:
        ys = np.where(al == lab)[0]
        if len(ys): ax.annotate(f"allele {lab}", (-6, ys.mean()), ha="right", va="center",
                                fontsize=10, color=col, rotation=90, annotation_clip=False)
    for c, colr in [(52, "#D55E00")]:
        if c in sub.columns: ax.axvline(list(sub.columns).index(c), color=colr, lw=1, ls="--")
    for c in [78, 83]:
        if c in sub.columns: ax.axvline(list(sub.columns).index(c), color="black", lw=1, ls=":")
    ax.set_title(name, fontsize=10); ax.set_xlabel("CpG 1-137 (5' to 3')"); ax.set_yticks([])
    ax.set_ylabel("single molecules, grouped by allele then sorted by methylation")
fig.colorbar(im, ax=axes, fraction=.025, pad=.02, label="P(5mC) per CpG per molecule")
fig.suptitle("Single molecules, grouped by allele. Dashed orange = CpG_52 next to the SNP; "
             "dotted black = differential peak CpG_78-83.", fontsize=10)
fig.savefig(os.path.join(FIG, "fig4_single_molecule_heatmap.png"), dpi=200, bbox_inches="tight"); plt.close(fig)

# ---------------- Fig 5: repeat length validates the phasing ----------------
fig, axes = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
for ax, sname, name in [(axes[0], "day6_unedited", "Day 6 unedited"),
                        (axes[1], "day6_croff", "Day 6 CRISPRoff")]:
    s = rl[rl["sample"] == sname]
    bins = np.arange(50, 100) - .5
    for al, col in [("A", BLUE), ("G", ORANGE)]:
        v = s.loc[s.allele == al, "rep_len"].values
        ax.hist(v, bins=bins, color=col, alpha=.65, label=f"allele {al} (n={len(v):,}, median {np.median(v):.0f} bp)")
    ax.axvline(81, color="black", ls=":", lw=1.2)
    ax.annotate("reference\n81 bp", (81, ax.get_ylim()[1] * .85), xytext=(6, 0),
                textcoords="offset points", fontsize=8)
    ax.set_title(name, fontsize=10); ax.set_xlabel("bp aligned to the 81 bp (GC)n/(CA)n interval")
    ax.legend(frameon=False, fontsize=8.5, loc="upper left")
axes[0].set_ylabel("molecules")
fig.suptitle("The SNP-based phasing is confirmed by a second, independent marker: the two haplotypes\n"
             "differ by ~11 bp at the (GC)n/(CA)n repeat 460 bp away", fontsize=10)
fig.tight_layout(rect=[0, 0, 1, 0.9])
fig.savefig(os.path.join(FIG, "fig5_repeat_length_phasing.png"), dpi=200); plt.close(fig)

print("figures written to", FIG)
for f in sorted(os.listdir(FIG)): print("  ", f)
