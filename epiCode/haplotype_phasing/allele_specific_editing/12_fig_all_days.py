#!/usr/bin/env python
"""Fig 7: every library, both donors. Allelic difference, the mosaic ceiling, and
the association between repeat-length difference and apparent allele-specific
methylation."""
import json, os
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
DATA, FIG = os.path.join(HERE, "data"), os.path.join(HERE, "figures")
R = json.load(open(os.path.join(DATA, "results_all_days.json")))
BLUE, ORANGE, GREY, PINK = "#0072B2", "#E69F00", "#999999", "#CC79A7"
LAB = {"d6_control":"Day 6 unedited", "d6_croff":"Day 6 CRISPRoff",
       "d28_control":"Day 28 unedited", "d35_control":"Day 35 unedited",
       "d35_croff_rep1":"Day 35 CRISPRoff rep 1", "d35_croff_rep2b":"Day 35 CRISPRoff rep 2B"}
ORDER = ["d6_control","d6_croff","d28_control","d35_control","d35_croff_rep1","d35_croff_rep2b"]

fig = plt.figure(figsize=(15, 4.9))
gs = fig.add_gridspec(1, 3, width_ratios=[1.35, 1.0, 0.9], wspace=0.38)

# ---- A: allelic difference at the edit site, every library ----
ax = fig.add_subplot(gs[0, 0])
ys = np.arange(len(ORDER))[::-1]
for y, k in zip(ys, ORDER):
    e = R["peak"][k]
    col = ORANGE if "croff" in k else BLUE
    mk = "s" if "croff" in k else "o"
    ax.plot([e["ci"][0]*100, e["ci"][1]*100], [y, y], color=col, lw=2.4, solid_capstyle="round")
    ax.plot(e["diff"]*100, y, mk, color=col, ms=8, zorder=5)
    ax.text(9.6, y, f"n={e['n']:,}", va="center", fontsize=8.5, color="#444444")
ax.axvline(0, color="black", lw=1)
ax.set_yticks(ys)
ax.set_yticklabels([f"{LAB[k]}\ndonor {R['peak'][k]['donor']}" for k in ORDER], fontsize=8.5)
ax.set_xlim(-8.5, 13.5); ax.set_xticks([-5, 0, 5])
ax.set_xlabel("haplotype 1 minus haplotype 2, percentage points")
ax.set_title("A  No allelic preference at the edit site, in either donor",
             fontsize=10.5, loc="left")
for s in ("top", "right"): ax.spines[s].set_visible(False)

# ---- B: the mosaic ceiling ----
ax = fig.add_subplot(gs[0, 1])
xs = np.arange(len(ORDER))
for x, k in zip(xs, ORDER):
    m = R["mosaic"][k]
    col = ORANGE if "croff" in k else BLUE
    f, lo, hi = m["all"]["f"], m["all"]["ci"][0], m["all"]["ci"][1]
    ax.bar(x, f*100, color=col, width=.62, zorder=2)
    ax.errorbar(x, f*100, yerr=[[(f-lo)*100], [(hi-f)*100]], color="black", capsize=3.5, lw=1.1)
    ax.text(x, f*100 + 3.5, f"{f*100:.0f}%", ha="center", fontsize=9, fontweight="bold")
ax.axhline(50, color="#D55E00", ls="--", lw=1.8, zorder=4)
ax.text(len(ORDER)-0.5, 53, "ceiling if only one allele\nper cell were edited (50%)",
        ha="right", fontsize=8.5, color="#D55E00", zorder=5,
        bbox=dict(fc="white", ec="none", alpha=.85, pad=1.5))
ax.set_xticks(xs)
SHORT = {"d6_control":"D6\nNT", "d6_croff":"D6\nCR",
         "d28_control":"D28\nNT", "d35_control":"D35\nNT",
         "d35_croff_rep1":"D35\nCR1", "d35_croff_rep2b":"D35\nCR2B"}
ax.set_xticklabels([SHORT[k] for k in ORDER], fontsize=9)
ax.set_xlabel("NT = unedited control,  CR = CRISPRoff", fontsize=8.5, color="#666666")
ax.set_ylim(0, 116); ax.set_ylabel("molecules carrying deposited methylation (%)")
ax.set_title("B  Editing is biallelic in both donors", fontsize=10.5, loc="left")
for s in ("top", "right"): ax.spines[s].set_visible(False)

# ---- C: repeat-length difference against apparent ASM ----
ax = fig.add_subplot(gs[0, 2])
# only the unedited libraries: after editing, deposited methylation saturates both
# haplotypes and compresses any baseline difference, so they cannot be compared here
UNED = ["d6_control", "d28_control", "d35_control"]
for k in UNED:
    rd = R["repeat"][k]["diff"]
    asm = abs(R["amplicon"][k]["diff"]) * 100
    d = R["repeat"][k]["donor"]
    ax.plot(rd, asm, "o" if d == 1 else "^", color=(PINK if d == 1 else GREY),
            ms=12, mec="white", mew=1.2, zorder=4)
    ax.annotate(LAB[k].replace("Day ", "D").replace(" unedited", ""),
                (rd, asm), xytext=(0, -16), textcoords="offset points",
                fontsize=8.5, ha="center", color="#666666")
ax.set_xlabel("(GC)n repeat length difference\nbetween haplotypes (bp)")
ax.set_ylabel("allelic methylation difference\nover the amplicon (pp)")
ax.set_xlim(0, 13.5); ax.set_ylim(-0.6, 3.6)
ax.set_title("C  In unedited cells it tracks\n     the repeat, not the target", fontsize=10.5, loc="left")
ax.annotate("donor 1", (11, 2.82), xytext=(-8, 8), textcoords="offset points",
            fontsize=9, color="#A0527F", ha="right", fontweight="bold")
ax.annotate("donor 2", (2.5, 0.56), xytext=(6, 12), textcoords="offset points",
            fontsize=9, color="#555555", fontweight="bold")
for s in ("top", "right"): ax.spines[s].set_visible(False)

fig.suptitle("Day 6 and Day 35 agree, in two unrelated donors. "
             "The one allelic signal in the locus sits on a polymorphic repeat, not on the target.",
             fontsize=11, y=1.0)
fig.savefig(os.path.join(FIG, "fig7_all_days.png"), dpi=200, bbox_inches="tight")
print("wrote fig7_all_days.png")
