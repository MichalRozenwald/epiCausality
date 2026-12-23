#!/usr/bin/env python
"""Fig 6: the headline answer. Allelic difference with 95% CIs, and the bound on
monoallelic (mosaic) editing."""
import os, json
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data"); FIG = os.path.join(HERE, "figures")
BLUE, ORANGE, GREY = "#0072B2", "#E69F00", "#999999"
res = json.load(open(os.path.join(DATA, "results.json")))
extra = json.load(open(os.path.join(DATA, "results_extra.json")))
rd = json.load(open(os.path.join(DATA, "results_repeat_did.json")))

rows = [
    ("CRISPRoff target peak, CpG_78-83 (TSS+58..+84)", "day6_croff", "peak_78_83", ORANGE, "s"),
    ("CRISPRoff target peak, CpG_78-83", "day6_unedited", "peak_78_83", BLUE, "o"),
    ("whole CpG island (71 CpGs)", "day6_croff", "island_all", ORANGE, "s"),
    ("whole CpG island (71 CpGs)", "day6_unedited", "island_all", BLUE, "o"),
    ("whole edited block (94 CpGs)", "day6_croff", "core_gain", ORANGE, "s"),
    ("whole edited block (94 CpGs)", "day6_unedited", "core_gain", BLUE, "o"),
]
fig, axes = plt.subplots(1, 2, figsize=(15, 5.2), gridspec_kw={"width_ratios": [1.6, 1]})

ax = axes[0]
ys = np.arange(len(rows))[::-1]
for y, (lab, s, w, col, mk) in zip(ys, rows):
    e = res["allele_tests"][w][s]
    ax.plot([e["ci_lo"], e["ci_hi"]], [y, y], color=col, lw=2.4, solid_capstyle="round")
    ax.plot(e["diff_A_minus_G"], y, mk, color=col, ms=8, zorder=5)
    ax.text(0.062, y, f"n(A)/n(G) = {e['n_A']:,}/{e['n_G']:,}      p = {e['mannwhitney_p']:.2g}",
            va="center", fontsize=8.5, color="#444444")
ax.axvline(0, color="black", lw=1)
ax.set_yticks(ys)
ax.set_yticklabels([f"{lab}\n{'CRISPRoff' if s=='day6_croff' else 'unedited'}"
                    for lab, s, *_ in rows], fontsize=8.5)
ax.set_xlim(-0.055, 0.175); ax.set_xticks([-0.05,-0.025,0,0.025,0.05]); ax.set_xlabel("methylation difference,  allele A minus allele G")
ax.set_title("Allelic difference per molecule, 95% bootstrap CI", fontsize=11, loc="left", pad=10)
_leg = [plt.Line2D([], [], marker="s", color=ORANGE, ls="", label="Day 6 CRISPRoff"),
        plt.Line2D([], [], marker="o", color=BLUE, ls="", label="Day 6 unedited")]
for sp in ("top", "right"): ax.spines[sp].set_visible(False)

ax = axes[1]
me = extra["mosaic_exclusion"]
ef = res["edited_fraction"]["day6_croff"]
bars = [("allele A", ef["A"]["frac"], ef["A"]["ci"], ORANGE),
        ("allele G", ef["G"]["frac"], ef["G"]["ci"], ORANGE),
        ("both alleles", me["edited_fraction"], me["ci"], "#8C6D1F")]
xs = np.arange(len(bars))
for x, (lab, v, ci, col) in zip(xs, bars):
    ax.bar(x, v, color=col, width=.58, zorder=2)
    ax.errorbar(x, v, yerr=[[v - ci[0]], [ci[1] - v]], color="black", capsize=4, lw=1.2)
    ax.text(x, v + .035, f"{v*100:.2f}%", ha="center", fontsize=9.5, fontweight="bold")
ax.axhline(0.5, color="#D55E00", ls="--", lw=1.8, zorder=4)
ax.text(0.5, 0.56, "ceiling if CRISPRoff edited only one allele per cell (50%)",
        transform=ax.get_yaxis_transform(), ha="center", fontsize=9, color="#D55E00",
        zorder=5, bbox=dict(fc="white", ec="none", alpha=.85, pad=1.5))
ax.set_xticks(xs); ax.set_xticklabels([b[0] for b in bars], fontsize=9.5)
ax.set_ylim(0, 1.13); ax.set_ylabel("fraction of molecules carrying deposited methylation")
ax.set_title("Day 6 CRISPRoff: nearly every molecule is methylated", fontsize=11, loc="left", pad=26)
for sp in ("top", "right"): ax.spines[sp].set_visible(False)

fig.legend(handles=_leg, frameon=False, fontsize=10, ncol=2,
           loc="upper left", bbox_to_anchor=(0.055, 0.995))
fig.tight_layout(w_pad=2.5, rect=[0, 0, 1, 0.93])
fig.savefig(os.path.join(FIG, "fig6_summary.png"), dpi=200)
print("wrote fig6_summary.png")
