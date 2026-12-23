#!/usr/bin/env python
"""
Step 2: join modkit per-read CpG probabilities to the allele assignment and
build a reads x 137-CpG matrix per sample.

modkit convention (verified against chm13v2.0.fa in this analysis):
  ref_position is 0-BASED.
  ref_mod_strand '+' at 0-based p  -> CpG whose + strand C is at 1-based p+1
  ref_mod_strand '-' at 0-based p  -> CpG whose + strand C is at 1-based p
The 137-CpG table's start_t2t is the 1-based position of that + strand C.
"""
import os, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
CPG_TABLE = "/home/michalula/code/ml_models/ml_epiCD55_model/data/reference/cd55_137cpgs_hg38_t2t.csv"

def load_cpgs():
    c = pd.read_csv(CPG_TABLE)
    c = c.rename(columns={"CpG Index": "cpg_index"})
    c["cpg_index"] = c["cpg_index"].astype(int)
    return c

def build(sample, cpgs):
    ext = pd.read_csv(os.path.join(DATA, f"{sample}_extract.tsv"), sep="\t",
                      usecols=["read_id", "ref_position", "ref_strand", "ref_mod_strand",
                               "mod_qual", "mod_code", "alignment_start", "alignment_end"],
                      dtype={"read_id": str, "ref_position": np.int64,
                             "ref_strand": str, "ref_mod_strand": str,
                             "mod_qual": np.float64, "mod_code": str})
    ext = ext[ext["mod_code"] == "m"]
    ext = ext[ext["ref_mod_strand"].isin(["+", "-"])]
    ext["cpg_c_1based"] = np.where(ext["ref_mod_strand"].values == "+",
                                   ext["ref_position"].values + 1,
                                   ext["ref_position"].values)
    m = ext.merge(cpgs[["cpg_index", "cpg_id", "start_t2t", "rel_to_TSS_hg38", "region"]],
                  left_on="cpg_c_1based", right_on="start_t2t", how="inner")

    alle = pd.read_csv(os.path.join(DATA, f"{sample}_snp_reads.tsv"), sep="\t",
                       dtype={"read_id": str, "base": str})
    keep = alle[(alle["base"].isin(["A", "G"])) & (alle["mapq"] >= 20) &
                (alle["cov_snp_to_peak"] == 1)].copy()
    keep = keep.rename(columns={"base": "allele"})

    j = m.merge(keep[["read_id", "allele", "strand", "mapq", "ref_start", "ref_end"]],
                on="read_id", how="inner")

    dup = j.duplicated(subset=["read_id", "cpg_index"]).sum()
    print(f"[{sample}] extract rows {len(ext):,} -> on 137 CpGs {len(m):,} "
          f"-> on phased reads {len(j):,};  reads {j.read_id.nunique():,};  "
          f"duplicate (read,CpG) pairs {dup:,}")
    if dup:
        j = j.sort_values("mod_qual").drop_duplicates(subset=["read_id", "cpg_index"], keep="last")

    j.to_parquet(os.path.join(DATA, f"{sample}_read_cpg.parquet"), index=False)

    mat = j.pivot(index="read_id", columns="cpg_index", values="mod_qual")
    mat = mat.reindex(columns=range(1, 138))
    meta = keep.set_index("read_id").loc[mat.index, ["allele", "strand", "mapq", "ref_start", "ref_end"]]
    mat.to_parquet(os.path.join(DATA, f"{sample}_matrix.parquet"))
    meta.to_parquet(os.path.join(DATA, f"{sample}_meta.parquet"))

    cov = mat.notna().sum(axis=0)
    print(f"[{sample}] matrix {mat.shape[0]:,} reads x {mat.shape[1]} CpGs; "
          f"median CpGs called per read {int(mat.notna().sum(axis=1).median())}; "
          f"CpGs with >=100 reads: {(cov >= 100).sum()}/137")
    print(f"[{sample}] allele counts in matrix: {meta.allele.value_counts().to_dict()}")
    return mat, meta

if __name__ == "__main__":
    cpgs = load_cpgs()
    print(f"CpG table: {len(cpgs)} CpGs, T2T {cpgs.start_t2t.min():,}-{cpgs.start_t2t.max():,}")
    for s in ["day6_croff", "day6_unedited"]:
        build(s, cpgs)
        print()
