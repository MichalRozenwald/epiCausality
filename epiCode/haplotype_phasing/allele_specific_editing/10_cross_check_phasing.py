#!/usr/bin/env python
"""Step 10: do the two phasings agree, read by read?

This analysis phased Day 6 on one SNP (T2T chr1:206,586,630, alleles A and G).
The epicme.bio pipeline (epiCode/analysis/allele_analysis.py) phases on five
heterozygous positions by majority vote and calls the groups haplotype 1 and 2.
Both are used across the project, so the mapping between their labels has to be
written down once, with the agreement measured rather than assumed.
"""
import os, sys, json
import pandas as pd
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
AA_DIR = Path("/home/michalula/code/epicme.bio/epiCode/analysis")
sys.path.insert(0, str(AA_DIR))
os.chdir(AA_DIR)                      # allele_analysis resolves its paths relatively
import allele_analysis as AA          # noqa: E402

BAMS = Path("/home/michalula/data/ont_roi_calls")
PAIRS = {"day6_unedited": "d6_control", "day6_croff": "d6_croff"}

out = {}
print("=" * 76)
print("Single-SNP alleles (this analysis) vs five-variant haplotypes (allele_analysis.py)")
print("=" * 76)
for mine, theirs in PAIRS.items():
    bam = BAMS / f"{theirs}.roi.bam"
    alleles = {}
    for pos, ref, alt in AA.VARIANTS:
        for rid, base in AA.pileup_alleles(bam, pos, ref).items():
            if base in (ref, alt):
                alleles.setdefault(rid, {})[pos] = base
    assign, info = AA.phase(alleles, AA.VARIANTS)

    snp = pd.read_csv(DATA / f"{mine}_snp_reads.tsv", sep="\t", dtype={"read_id": str})
    snp = snp[(snp.base.isin(["A", "G"])) & (snp.mapq >= 20) & (snp.cov_snp_to_peak == 1)]
    snp["hap"] = snp.read_id.map(assign)

    both = snp.dropna(subset=["hap"]).copy()
    both["hap"] = both["hap"].astype(int)
    ct = pd.crosstab(both.base, both.hap)
    ct.columns = [f"hap{c}" for c in ct.columns]

    # the mapping is whichever pairing puts the most reads on the diagonal
    straight = ct.loc["A", "hap1"] + ct.loc["G", "hap2"]
    swapped  = ct.loc["A", "hap2"] + ct.loc["G", "hap1"]
    mapping = {"A": "hap1", "G": "hap2"} if straight >= swapped else {"A": "hap2", "G": "hap1"}
    agree = max(straight, swapped)

    print(f"\n## {mine}  ({theirs})")
    print(f"  phased here on the SNP ................ {len(snp):,}")
    print(f"  phased there on five variants ......... {len(assign):,}")
    print(f"  phased by both, so comparable ......... {len(both):,}")
    print(ct.to_string())
    print(f"  mapping: allele A = {mapping['A']}, allele G = {mapping['G']}")
    print(f"  agreement: {agree:,}/{len(both):,} = {100*agree/len(both):.2f}%")
    only_mine = len(snp) - len(both)
    only_theirs = len(assign) - len(both)
    print(f"  reads only this analysis has .......... {only_mine:,}")
    print(f"  reads only allele_analysis.py has ..... {only_theirs:,}")

    # repeat length ties the labels to a physical marker
    rl = pd.read_csv(DATA / "repeat_length_by_allele.csv")
    rl = rl[rl["sample"] == mine.replace("day6_unedited", "day6_unedited")
            .replace("day6_croff", "day6_croff")]
    med = rl.groupby("allele")["rep_len"].median().to_dict()
    print(f"  (GC)n repeat median: A {med.get('A', float('nan')):.0f} bp, "
          f"G {med.get('G', float('nan')):.0f} bp")

    out[mine] = dict(sample_there=theirs, n_here=int(len(snp)), n_there=int(len(assign)),
                     n_both=int(len(both)), agreement=float(agree / len(both)),
                     mapping=mapping, crosstab=ct.to_dict(),
                     repeat_median={k: float(v) for k, v in med.items()},
                     anchor=int(info["anchor"]),
                     variants_used=[int(v) for v in info["variants_used"]])

json.dump(out, open(DATA / "phasing_cross_check.json", "w"), indent=2)
print(f"\nWrote {DATA / 'phasing_cross_check.json'}")
