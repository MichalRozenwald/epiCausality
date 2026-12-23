# Allele-specific CRISPRoff methylation at CD55

Does CRISPRoff methylate both CD55 alleles equally, or does it create an allelic mosaic?
Answered on single molecules, by phasing Day 6 nanopore reads on the heterozygous promoter SNP
at T2T chr1:206,586,630 (hg38 chr1:207,321,334, TSS−344).

**Answer: both alleles, to the same depth, in essentially every cell. No mosaic.**
At the CRISPRoff target peak the two alleles differ by −0.06 percentage points
(95% CI −1.2 to +1.1, p = 0.76), and 99.44% of molecules carry deposited methylation,
far above the 50% ceiling that strictly monoallelic editing could not pass.

Report: [reports/allele_specific_crisproff_cd55.pdf](reports/allele_specific_crisproff_cd55.pdf),
with matching `.docx` and `.pptx`. Source: `reports/allele_specific_crisproff_cd55.md`.

## Running it

Scripts run in order, with the `cd55mo` conda environment:

```
python 01_assign_alleles.py      # phase reads at the SNP; prints the feasibility table
# modkit extract full --cpg --reference chm13v2.0.fa --region chr1:206583388-206589748 \
#   --mapped-only <bam> data/<sample>_extract.tsv      (see the report for both commands)
python 02_build_matrix.py        # reads x 137 CpGs, per sample
python 03_analyse.py             # window selection, allele tests, controls
python 04_extra.py               # mosaic bound, pre-existing ASM, threshold sensitivity
python 05_repeat_and_did.py      # difference-in-differences, (GC)n repeat length by allele
python 07_figures.py             # figures 1-5
python 08_fig_summary.py         # figure 6
python 09_build_pptx.py          # deck; PDF and DOCX come from cd55-multiomics/revision/md_docs.py
```

Numbered 06 is absent: a repeat-masked variant of the broad-window test was drafted and not run.
The conclusion does not rest on it, because the headline window (CpG_78-83, TSS+58 to +84) lies
in unique sequence 1.2 kb from the repeat.

## Inputs

Both libraries aligned to T2T-CHM13v2.0, R9.4.1 sup@v3.3 5mCG, subset to
chr1:206,560,169-206,614,236:

- `20241226_MR_nCATs_TPrES_CROFF90prD6_P2R9` — Day 6 CRISPRoff, 10,999 reads
- `20241226_MR_nCATs_TcellsPrES_unedit_P2R9` — Day 6 unedited, same donor and run, 3,876 reads

CpG coordinates from `ml_models/ml_epiCD55_model/data/reference/cd55_137cpgs_hg38_t2t.csv`.
