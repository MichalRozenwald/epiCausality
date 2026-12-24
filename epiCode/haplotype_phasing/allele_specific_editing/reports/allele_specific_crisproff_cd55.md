# Allele-specific CRISPRoff methylation at CD55, one molecule at a time

Michal (Misha) Rozenwald · UC Berkeley · Streets & Urnov labs
2026-12-23

CRISPRoff methylates both CD55 alleles, to the same depth, in essentially every cell. There is no
allelic mosaic, at Day 6 or at Day 35, in either of two unrelated donors.

## The answer in four numbers

At the CRISPRoff target peak, the six CpGs at TSS+58 to TSS+84, the two alleles are
indistinguishable: **77.1% of allele-A molecules methylated against 77.2% of allele-G molecules**,
a difference of −0.06 percentage points with a 95% confidence interval of −1.2 to +1.1 points
(Mann-Whitney p = 0.76, n = 2,682 A and 2,224 G molecules). Any real allelic preference larger
than about one percentage point would have been seen.

**99.44%** of Day 6 CRISPRoff molecules carry deposited methylation (6,613 of 6,650; 95% CI
99.23% to 99.61%). Each nanopore read is one molecule, so one allele of one cell. If CRISPRoff
silenced only one allele per cell, at most 50% of molecules could be methylated. The observed
value sits 81 standard deviations above that ceiling, so monoallelic editing is excluded
without needing to pair the two alleles of the same cell.

Editing is near-complete in **penetrance** but partial in **density**: the median edited molecule
carries methylation at 70% of the CpGs in the block, and the distribution is unimodal
(Sarle's bimodality coefficient 0.38, where values above 0.555 suggest two modes). There is no
unedited subpopulation hiding behind the average.

The one place in the locus with a genuine allelic difference is **not** the edit site. It is a
(GC)n/(CA)n repeat 460 bp upstream. In the Day 6 donor the two haplotypes differ by about 11 bp
there and carry an allelic methylation difference; in the second donor they differ by 2 to 4 bp and
carry almost none. The difference tracks the repeat, not the editor, which is discussed below as
both a validation and a caveat.

## How many reads survive: the feasibility question

Reads have to overlap the phasing SNP, and that is the binding constraint. The table below
follows the Day 6 CRISPRoff library through every requirement, with the unedited Day 6 library
beside it as the matched control. Both come from the same donor and the same 26 December 2024
nCATS run.

| requirement | Day 6 CRISPRoff | Day 6 unedited |
|---|---|---|
| reads in the 54 kb region BAM | 10,999 | 3,876 |
| primary reads overlapping the SNP | 8,298 (75.4%) | 2,980 (76.9%) |
| carrying A or G, so phaseable | 6,957 (83.8%) | 2,665 (89.4%) |
| and MAPQ at least 20 | 6,740 | 2,665 |
| **and spanning SNP to the differential peak** | **6,650** | **2,631** |
| and spanning the whole CpG island | 6,580 | 2,616 |
| final split, allele A / allele G | 3,749 / 2,901 | 1,396 / 1,235 |

Two-thirds of the aligned reads survive every filter. The analysis is not coverage-limited.

The losses are worth naming. About a quarter of region reads never reach the SNP, because nCATS
reads start and end at the Cas9 cut sites and many fall short. A further 13.1% of overlapping
Day 6 CRISPRoff reads carry a deletion at the SNP base and cannot be phased, against 8.6% in the
unedited library; this is ordinary R9.4.1 indel noise in a homopolymer-poor but repeat-adjacent
context, and it is higher in the deeper library. A residual 3.1% call C or T at the site, which
is basecalling error, since the site is a clean A/G variant.

The base composition at the SNP in the unedited library reproduces the IGV screenshot recorded in
the manual phasing notebook exactly: A = 1,407, G = 1,258, DEL = 255. That agreement is the first
check that the pipeline is reading the right base at the right place.

## The site and the coordinates

The phasing SNP is at **T2T-CHM13v2.0 chr1:206,586,630**, which is **hg38 chr1:207,321,334**, that
is **344 bp upstream of the CD55 TSS** and inside the 6.5 kb ROI. The reference base there is A and
the alternative is G; `bcftools` on the Day 6 CRISPRoff BAM calls the site heterozygous 0/1 with
allele depths 392 and 293. Reading the reference directly gives `CTGCGATACTT` across
206,586,625-206,586,635, confirming both the position and the A reference allele.

The A-to-G substitution neither creates nor destroys a CpG, so the two alleles present the same
CpG content to the methyltransferase and to the basecaller. The nearest CpG, CpG_52 at
206,586,628, has its G one base from the SNP and is handled separately as a possible
basecalling-context artifact.

The CRISPRoff protospacer sits at TSS+35 to +54 with its PAM at +55 to +57, and the differential
peak CpGs 78 to 83 at TSS+58 to +84. The SNP is therefore 400 to 430 bp from the edit site, which
is why the "spans SNP to peak" requirement in the table above is the one that matters.

![Figure 1. What CRISPRoff does at Day 6](../figures/fig1_bulk_profile.png)
Per-CpG methylation across the 137-CpG ROI, pooling molecules, in unedited and CRISPRoff-treated
Day 6 T cells.
**How to read.** Each point is one CpG; the height is the fraction of molecules methylated at it.
Blue circles are unedited cells, orange squares CRISPRoff. The unedited promoter is a deep
unmethylated valley running from about TSS−600 to TSS+1,600, sitting between flanks that are
already methylated at 80-95%. CRISPRoff fills the valley and leaves the flanks alone, which is
what a targeted methyltransferase should do. The dashed vermillion line is the phasing SNP, the
dotted black line the TSS, the solid grey band the protospacer, the dark band the PAM, the orange
band the differential peak, and the hatched pink band the (GC)n/(CA)n repeat.

## Both alleles, equally

Reads were split by the base they carry at the SNP and scored independently. Three windows were
used: the six differential-peak CpGs, the whole CpG island, and an allele-blind "edited block"
defined as every CpG gaining at least 25 percentage points between unedited and CRISPRoff cells.
That block selection uses only the treatment contrast and never looks at the allele, so it cannot
manufacture an allelic result.

| window | sample | mean A | mean G | A − G | 95% CI | p |
|---|---|---|---|---|---|---|
| peak, CpG_78-83 | CRISPRoff | 0.771 | 0.772 | −0.0006 | −0.0120 to +0.0106 | 0.76 |
| peak, CpG_78-83 | unedited | 0.052 | 0.057 | −0.0051 | −0.0144 to +0.0039 | 0.61 |
| CpG island, 71 CpGs | CRISPRoff | 0.660 | 0.650 | +0.0098 | +0.0039 to +0.0156 | 0.0024 |
| CpG island, 71 CpGs | unedited | 0.072 | 0.076 | −0.0044 | −0.0085 to −0.0003 | 0.043 |
| edited block, 94 CpGs | CRISPRoff | 0.690 | 0.686 | +0.0041 | −0.0017 to +0.0099 | 0.26 |
| edited block, 94 CpGs | unedited | 0.103 | 0.123 | −0.0203 | −0.0251 to −0.0155 | 4.2e-16 |

At the edit site itself the null is clean and tight. Across the whole island there is a
statistically significant difference of one percentage point, which with 6,650 molecules is what
a large sample does to a negligible effect: Cliff's delta is +0.043, and the same comparison in
unedited cells gives a difference of the same size in the opposite direction. Neither is evidence
that CRISPRoff prefers an allele.

Testing every CpG separately and correcting by Benjamini-Hochberg, **none of the 17 CpGs between
TSS+39 and TSS+114 shows an allelic difference** at a 5% false discovery rate, and the largest
absolute difference among them is 2.6 percentage points.

![Figure 6. The answer](../figures/fig6_summary.png)
Left: allelic difference per molecule in each window, with 95% bootstrap confidence intervals.
Right: fraction of Day 6 CRISPRoff molecules carrying deposited methylation, by allele.
**How to read.** On the left, a marker on the vertical zero line means the two alleles behave
identically; the bar through it is the confidence interval, so a short bar near zero is a
confident null rather than a weak test. On the right, the dashed vermillion line at 50% is the
hard ceiling that strictly monoallelic editing could not exceed, because each molecule is one
allele. Both allele bars stand far above it.

## Why this rules out a mosaic

The argument does not require pairing the two alleles of one cell, which long-read data over a
single locus cannot do. It runs on the marginal rate alone.

If every edited cell methylated exactly one of its two CD55 alleles, then across the population
at most half of all molecules could carry deposited methylation, whichever allele each cell
happened to choose. Observed: 99.44% of molecules. If instead cells were all-or-none, with some
cells editing both alleles and others neither, the molecule rate would equal the fraction of
edited cells, which is then at least 99.2%. Either way there is no room for an unedited or
half-edited subpopulation.

Allele A and allele G are edited at the same rate, 99.52% against 99.35% (Fisher p = 0.41). The
per-molecule distributions are superimposable.

![Figure 3. One distribution, not two](../figures/fig3_per_molecule_distribution.png)
Distribution of per-molecule methylation over the edited block, by allele, in unedited and
CRISPRoff cells.
**How to read.** Each curve is the density of single molecules at a given methylation level. In
unedited cells both alleles pile up near zero. In CRISPRoff cells both alleles move together to a
single broad peak around 0.70, with the blue and orange curves lying on top of each other. Two
things matter: the curves overlap, which is the allele answer, and there is only one peak, which
means editing is graded rather than all-or-none. Had editing been mosaic, the right-hand panel
would show a second peak left of the dashed threshold.

![Figure 4. The molecules themselves](../figures/fig4_single_molecule_heatmap.png)
Single-molecule methylation across the 137 CpGs, grouped by allele and sorted by methylation
within each allele.
**How to read.** Each row is one DNA molecule and each column one CpG, red for methylated and
blue for unmethylated. The horizontal black line separates allele A above from allele G below.
The two blocks look the same: the same unmethylated promoter window in unedited cells, the same
filled block after CRISPRoff, with no band of unedited molecules on either allele. The dotted
black lines mark the differential peak and the dashed orange line marks CpG_52 next to the SNP.

## Both donors, three timepoints

The Day 6 libraries are one donor. The project also has Day 28 and Day 35 libraries, and the
genotypes show these are a different person: two of the five variants are homozygous at Day 6 at a
depth of thousands of reads and heterozygous at Day 28 and 35. One genome cannot do that. The lab
record agrees. So Day 6 against Day 35 is not one experiment continued, but two independent tests
of the same question in unrelated people.

Those libraries were phased with the project's five-variant majority vote rather than the single
SNP used above, and scored with the same per-molecule arithmetic. Everything below is at a 5mC call
threshold of 0.70, over the six CpGs of the differential peak.

| library | donor | molecules | hap 1 | hap 2 | difference | 95% CI | p |
|---|---|---|---|---|---|---|---|
| Day 6 unedited | 1 | 2,711 | 3.78% | 3.85% | −0.07 | −0.85 to +0.71 | 0.83 |
| Day 6 CRISPRoff | 1 | 5,029 | 79.12% | 79.22% | −0.10 | −1.37 to +1.16 | 0.28 |
| Day 28 unedited | 2 | 41 | 3.47% | 3.10% | +0.37 | −5.21 to +5.95 | 0.85 |
| Day 35 unedited | 2 | 251 | 2.83% | 1.32% | +1.52 | −0.20 to +3.24 | 0.062 |
| Day 35 CRISPRoff rep 1 | 2 | 448 | 82.54% | 85.31% | −2.77 | −6.79 to +1.26 | 0.21 |
| Day 35 CRISPRoff rep 2B | 2 | 357 | 78.58% | 80.07% | −1.49 | −6.63 to +3.64 | 0.86 |

No library shows an allelic preference at the edit site. The Day 35 confidence intervals are wider
because the libraries are twenty times shallower, so they exclude differences above about 7 points
rather than above 1.

The mosaic argument also repeats. Taking each day's own unedited control to set the threshold,
the fraction of molecules carrying deposited methylation is **97.0%** at Day 6, **97.5%** at Day 35
replicate 1 and **95.2%** at replicate 2B, against the 50% ceiling that strictly monoallelic editing
could not pass, which puts them 67, 20 and 17 standard deviations above it. The unedited libraries
sit at 4 to 5%.

**Biallelic methylation is therefore established by Day 6 and still biallelic at Day 35**, which is
the maintenance question the Day 6 data alone could not reach.

One library is missing from this table. Day 28 CRISPRoff has 13 to 18 reads at each variant and no
read survives phasing, so it contributes nothing; Day 28 unedited, at 41 molecules, is reported but
too thin to carry weight.

![Figure 7. Two donors, three timepoints](../figures/fig7_all_days.png)
Every library: the allelic difference at the edit site, the fraction of molecules carrying
deposited methylation, and how the apparent allelic difference relates to the repeat.
**How to read.** Panel A: a marker on the zero line means the two haplotypes behave alike; short
bars are confident nulls, the long Day 28 bar is a thin library rather than a different answer.
Panel B: the dashed line at 50% is the ceiling monoallelic editing could not pass, and every
CRISPRoff library stands far above it. Panel C uses only the unedited libraries, because after
editing the deposited methylation saturates both haplotypes and hides any baseline difference.
There, the donor with an 11 bp repeat-length difference carries a 2.8 point allelic methylation
difference, and the donor with 2 to 4 bp carries 0.1 to 0.6.

## Controls

**Strand.** Methylation calls on R9.4.1 depend on which strand a read came from, and a SNP could
in principle bias that. Splitting the CRISPRoff molecules by allele and strand, the allelic
difference is +0.0048 on the plus strand (p = 0.21) and +0.0032 on the minus strand (p = 0.83).
The null holds on both.

**The CpG next to the SNP.** CpG_52 has its G one base from the variant, so the basecaller's k-mer
context differs between alleles there. It shows an allelic difference of −0.030 in CRISPRoff cells
and −0.005 in unedited cells. The effect is small, it is confined to that CpG, and CpG_52 is
excluded from every window above.

**Read geometry.** Median alignment start, end and mapping quality are identical between the two
alleles in both libraries, so the alleles are not sampled from different molecules.

**Allele representation.** Allele A makes up 56.4% of usable CRISPRoff molecules and 53.1% of
unedited ones (Fisher OR 1.14, p = 0.004). The skew is small but real and is noted in the
limitations.

**Probability threshold.** The result does not depend on where the methylation call is cut.

| 5mC cut-off | CRISPRoff A − G | unedited A − G |
|---|---|---|
| 0.5 | +0.0041 (p = 0.26) | −0.0203 (p = 4.2e-16) |
| 0.7 | −0.0006 (p = 0.74) | −0.0222 (p = 4.7e-25) |
| 0.9 | −0.0082 (p = 0.012) | −0.0236 (p = 4.3e-41) |
| 0.995 | −0.0150 (p = 2.9e-06) | −0.0159 (p = 4.6e-43) |

At the strict cut-offs the lab normally uses, the edited and unedited libraries show allelic
differences of the same sign and nearly the same size. The difference-in-differences, which is the
allelic asymmetry CRISPRoff itself creates, is **+0.0045 with a 95% interval of −0.0102 to +0.0180
(p = 0.57)** at the peak. Over the whole block the difference-in-differences is +0.024 and
nominally significant, but that number is produced by the repeat CpGs below, where the unedited
alleles start far apart and CRISPRoff saturates both against a ceiling.

## An 11 bp haplotype difference at the (GC)n repeat

The only CpGs with a consistent allelic methylation difference in both libraries are eight CpGs
between TSS−853 and TSS−790, all in the same direction, with allele G more methylated. Those CpGs
sit on the alternating purine-pyrimidine tract that the structure work identified as Z-DNA-prone,
the (GC)9 run plus the CA-rich extension, which dbSNP records as the length polymorphism
rs145228184.

Measuring how many read bases align to that 81 bp reference interval, split by allele, the two
haplotypes separate cleanly: **allele A carries a median 80 bp and allele G a median 69 bp**, an
11 bp difference, reproduced independently in both libraries. A control interval of the same
length in unique sequence 700 bp away shows a difference of 0.03 bp (p = 0.32).

The second donor settles what this means. There the two haplotypes differ by only 2 to 4 bp at the
same repeat, and the allelic methylation difference over the amplicon falls to 0.06 points at Day 28
and 0.56 at Day 35, against 2.82 points in the Day 6 donor. The apparent allele-specific methylation
scales with the repeat-length difference rather than appearing wherever two haplotypes are compared.

This cuts two ways, and both are worth keeping.

It is a strong **validation of the phasing**. An 11 bp length polymorphism 460 bp from the SNP
segregates perfectly with the SNP allele, in two libraries. Two independent markers agreeing like
this means the phasing is real rather than noise, and it supplies a second way to phase reads that
miss the SNP.

It is also a **confound**. Allele G has about 11 fewer bp of (GC)n repeat, so it has fewer CpGs
there, and the per-CpG methylation calls in that tract come from aligning reads across a
contracted microsatellite. Apparent allele-specific methylation inside a variable-length repeat
cannot be separated from alignment artifact with this data. The upstream difference should not be
reported as allele-specific methylation until it is re-derived per haplotype, against each
haplotype's own sequence. It does not affect the edit site, which is 1.2 kb away in unique
sequence.

![Figure 5. A second marker confirms the phasing](../figures/fig5_repeat_length_phasing.png)
Bases aligned to the 81 bp (GC)n/(CA)n interval, by allele, in both libraries.
**How to read.** Each histogram counts molecules by how much sequence they carry across the
repeat. The two alleles form separate peaks about 11 bp apart, in the edited and the unedited
library alike, while the reference length of 81 bp (dotted line) falls on the allele-A peak. The
separation is the point: the SNP allele predicts the repeat length, so the two markers are in
phase.

![Figure 2. Where the allelic differences are, and are not](../figures/fig2_per_cpg_allele_difference.png)
Per-CpG methylation difference between alleles, in unedited cells above and CRISPRoff cells below.
Filled markers pass a 5% false discovery rate.
**How to read.** Points above the zero line mean allele A is more methylated, below means allele
G. In unedited cells the only real excursion is a deep dip inside the hatched repeat band, where
allele G reads as more methylated by up to 22 points. In CRISPRoff cells the same dip is much
shallower, because deposited methylation saturates both alleles. Across the edit site, marked by
the orange band, both panels sit flat on zero.

## What this analysis cannot say

**It cannot pair alleles within a cell.** Every statement above is about the population of
molecules. The mosaic question is answered through the 50% ceiling argument, which is sound, but
a direct observation of both alleles in one cell would need single-cell long-read data.

**The deep data is one donor.** Day 6 CRISPRoff and Day 6 unedited come from the same donor and the
same run, which is what makes that comparison clean. Day 28 and Day 35 are a second donor and do
reproduce the result, but they are twenty times shallower, so they exclude allelic differences above
about 7 points rather than above 1. Two donors is not a population: an allelic preference that
depended on a variant neither donor carries would not show up here.

**The allele ratio is mildly skewed** towards A in the CRISPRoff library relative to the unedited
one. With 99.4% of molecules edited on both alleles there is no plausible route from a 3-point
sampling skew to the conclusion, but the cause is unexplained.

**Methylation is called by an R9.4.1 sup@v3.3 model.** Absolute levels depend on the model and the
probability cut-off; the allelic comparison is internal to each library and does not.

**The upstream ASM result is not safe** for the reason given above, and is reported as a lead
rather than a finding.

## What to do next

Re-derive the upstream repeat region per haplotype, assembling each haplotype's own sequence and
calling CpGs against it, which would settle whether the ASM there is real.

Use the repeat length as a second phasing marker to recover reads that miss the SNP, which would
add roughly the 2,683 Day 6 CRISPRoff reads that fall short of it. The two haplotypes' length
distributions barely overlap in that donor, so length alone is informative, and it would also give
Day 28 a chance, where phasing currently returns nothing.

Deepen Day 28, or drop it. At 13 to 18 reads per variant the CRISPRoff library cannot be phased at
all and the unedited one carries 41 molecules.

Check whether any of the five variants is transcribed. Without allele-resolved expression the
upstream allelic methylation stays a curiosity; two of the variants sit at TSS+1,106 and TSS+1,873,
inside the gene body, so it is worth seeing whether either reaches mature mRNA.

## Concepts, definitions and references

**Allele-specific methylation (ASM).** A difference in DNA methylation between the two parental
copies of a locus in the same cell. Imprinting is the best-known cause; sequence differences and
random monoallelic silencing also produce it.

**Phasing.** Assigning each sequencing read to one of the two parental haplotypes. Here it is done
directly, by the base a read carries at a heterozygous SNP, rather than by a statistical phasing
tool such as WhatsHap, because a single informative SNP inside long reads needs no inference.

**Mosaic editing.** A population in which cells differ in their editing outcome. For a diploid
target it has two distinct forms: cell-level mosaicism, where some cells are edited and others not,
and allele-level mosaicism, where an edited cell carries the change on only one of its two copies.
Bulk methylation assays cannot tell these apart from uniform partial editing; single molecules can.

**CRISPRoff.** A fusion of catalytically dead Cas9 with a DNA methyltransferase domain (Dnmt3A and
Dnmt3L) and a KRAB repressor, delivered transiently, that writes CpG methylation around its target
and leaves a heritable silent state.

**Penetrance against density.** Penetrance is the fraction of molecules carrying any deposited
methylation; density is how many CpGs a given edited molecule carries. At Day 6 CRISPRoff is near
100% penetrant and about 70% dense.

**Cliff's delta.** A rank-based effect size between −1 and +1 giving the probability that a random
value from one group exceeds one from the other, minus the reverse. Values under 0.15 are
conventionally negligible. It is reported here because with thousands of molecules a p-value says
little about whether a difference matters.

**Sarle's bimodality coefficient.** A summary of skewness and kurtosis; above 5/9, about 0.555,
the distribution is more consistent with two modes than one.

**Difference-in-differences.** The allelic difference in edited cells minus the allelic difference
in unedited cells, which removes any pre-existing allelic asymmetry and isolates what the
treatment created.

**Benjamini-Hochberg false discovery rate.** A multiple-testing correction controlling the
expected share of false positives among the tests called significant, used here across the 137
per-CpG tests.

Vienot F, Brettel H, Mollon JD (1999). Digital video colourmaps for checking the legibility of
displays by dichromats. *Color Research and Application* 24:243-252. Used to verify the figures
under simulated colour-vision deficiency.

Nunez JK, Chen J, Pommier GC, et al. (2021). Genome-wide programmable transcriptional memory by
CRISPR-based epigenome editing. *Cell* 184:2503-2519.

Cliff N (1993). Dominance statistics: ordinal analyses to answer ordinal questions.
*Psychological Bulletin* 114:494-509.

Benjamini Y, Hochberg Y (1995). Controlling the false discovery rate. *Journal of the Royal
Statistical Society B* 57:289-300.

## Data, code and how this was run

Libraries, both aligned to T2T-CHM13v2.0, basecalled with the R9.4.1 sup@v3.3 5mCG model:
Day 6 CRISPRoff, `20241226_MR_nCATs_TPrES_CROFF90prD6_P2R9`; Day 6 unedited,
`20241226_MR_nCATs_TcellsPrES_unedit_P2R9`. Both subset to chr1:206,560,169-206,614,236.

Per-read CpG probabilities were extracted with `modkit extract full --cpg` against
`chm13v2.0.fa`, giving 839,343 calls on 10,872 CRISPRoff reads and 359,720 on 3,857 unedited
reads. modkit reports 0-based positions; a plus-strand call at p and a minus-strand call at p+1
belong to the same CpG, which was verified against the reference before any call was used. CpG
coordinates come from `cd55_137cpgs_hg38_t2t.csv`; the hg38-to-T2T offset is 734,704, checked on
every CpG. No read contributed two calls to one CpG.

**Two phasings, and how they line up.** The Day 6 analysis above phases on the single SNP at
T2T chr1:206,586,630. The project's `epiCode/analysis/allele_analysis.py` phases on five
heterozygous positions by majority vote and names the groups haplotype 1 and 2. Compared read by
read on the Day 6 libraries, **allele A is haplotype 1 and allele G is haplotype 2**, agreeing on
2,434 of 2,497 jointly phased unedited reads (97.5%) and 4,490 of 4,790 CRISPRoff reads (93.7%).
The (GC)n repeat length ties the labels to something physical: allele A and haplotype 1 both carry
the 80 bp form, allele G and haplotype 2 the 68 bp form. Most of the disagreement is the single-SNP
call being wrong, since a majority vote over five positions is the more robust of the two; the
single SNP in exchange phases 1,860 Day 6 CRISPRoff reads that the five-variant vote drops.

Scripts, run in order, in `epiCode/haplotype_phasing/allele_specific_editing/`:
`01_assign_alleles.py`, `02_build_matrix.py`, `03_analyse.py`, `04_extra.py`,
`05_repeat_and_did.py`, `07_figures.py`, `08_fig_summary.py`, `10_cross_check_phasing.py`,
`11_all_days.py`, `12_fig_all_days.py`. Results are in `data/`, as `results.json`,
`results_extra.json`, `results_repeat_did.json`, `phasing_cross_check.json`,
`results_all_days.json`, the per-CpG tables and the per-read score tables. The Day 28 and Day 35
numbers are computed from the packed browser data that also feeds the site's allele page
(`tellmemore/docs/data/allele_molecules.js`, written by
`epicme.bio/epiCode/analysis/export_alleles_browser.py`), so the report and the page cannot drift
apart. Confidence intervals are 10,000-sample bootstraps where not stated
otherwise; group comparisons are two-sided Mann-Whitney or Fisher exact tests.
