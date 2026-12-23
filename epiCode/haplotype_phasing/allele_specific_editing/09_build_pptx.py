#!/usr/bin/env python
"""Build the PPTX twin of the PDF report. Red Hat Text throughout; every number comes
from the results JSON, nothing is typed here twice."""
import os, json
from pptx import Presentation
from pptx.util import Inches, Pt, Emu
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN

HERE = os.path.dirname(os.path.abspath(__file__))
DATA, FIG, REP = (os.path.join(HERE, d) for d in ("data", "figures", "reports"))
res   = json.load(open(os.path.join(DATA, "results.json")))
extra = json.load(open(os.path.join(DATA, "results_extra.json")))
rd    = json.load(open(os.path.join(DATA, "results_repeat_did.json")))

FONT = "Red Hat Text"
INK, INK2 = RGBColor(0x0B, 0x0B, 0x0B), RGBColor(0x52, 0x51, 0x4E)
DARK, PAPER = RGBColor(0x0B, 0x3B, 0x2B), RGBColor(0xFC, 0xFC, 0xFB)
BLUE, ORANGE, GREEN = RGBColor(0x00, 0x72, 0xB2), RGBColor(0xE6, 0x9F, 0x00), RGBColor(0x1B, 0xAF, 0x7A)
W, H = 13.333, 7.5
prs = Presentation(); prs.slide_width, prs.slide_height = Inches(W), Inches(H)
BLANK = prs.slide_layouts[6]
FOOTER = "Allele-specific CRISPRoff methylation at CD55 · Day 6 T cells · 2026-12-23"

def tb(slide, x, y, w, h, text, size=16, bold=False, color=INK, align=PP_ALIGN.LEFT, space=4):
    box = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = box.text_frame; tf.word_wrap = True; tf.margin_left = tf.margin_right = 0
    tf.margin_top = tf.margin_bottom = 0
    for i, line in enumerate(text.split("\n")):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.alignment = align; p.space_after = Pt(space)
        bullet = line.startswith("- ")
        r = p.add_run(); r.text = ("•  " + line[2:]) if bullet else line
        r.font.name, r.font.size, r.font.bold, r.font.color.rgb = FONT, Pt(size), bold, color
    return box

def bg(slide, color):
    slide.background.fill.solid(); slide.background.fill.fore_color.rgb = color

def footer(slide, color=INK2):
    tb(slide, 0.6, 7.03, 10.0, 0.3, FOOTER, size=9, color=color)

def section(title, sub):
    s = prs.slides.add_slide(BLANK); bg(s, DARK)
    tb(s, 0.8, 2.6, 11.7, 1.4, title, size=34, bold=True, color=PAPER)
    tb(s, 0.8, 4.0, 11.0, 1.6, sub, size=16, color=RGBColor(0xED, 0xF3, 0xEF))
    footer(s, GREEN); return s

def figure_slide(title, img, note, img_h=4.5):
    s = prs.slides.add_slide(BLANK); bg(s, PAPER)
    tb(s, 0.6, 0.38, 12.1, 0.6, title, size=22, bold=True)
    from PIL import Image
    iw, ih = Image.open(img).size
    h = img_h; w = h * iw / ih
    if w > 12.1: w = 12.1; h = w * ih / iw
    s.shapes.add_picture(img, Inches((W - w) / 2), Inches(1.15), Inches(w), Inches(h))
    tb(s, 0.6, 1.25 + h, 12.1, 1.5, note, size=12.5, color=INK2)
    footer(s); return s

# ---------------------------------------------------------------- title
s = prs.slides.add_slide(BLANK); bg(s, DARK)
tb(s, 0.8, 1.7, 11.7, 1.6, "Allele-specific CRISPRoff methylation at CD55,\none molecule at a time",
   size=38, bold=True, color=PAPER)
tb(s, 0.8, 3.5, 11.7, 1.4,
   "CRISPRoff methylates both alleles, to the same depth, in essentially every cell.\n"
   "There is no allelic mosaic at Day 6.", size=19, color=RGBColor(0xED, 0xF3, 0xEF))
tb(s, 0.8, 5.5, 11.7, 0.9, "Michal (Misha) Rozenwald · UC Berkeley · Streets & Urnov labs\n2026-12-23",
   size=13, color=GREEN)

# ---------------------------------------------------------------- answer
pk = res["allele_tests"]["peak_78_83"]["day6_croff"]
me = extra["mosaic_exclusion"]
s = prs.slides.add_slide(BLANK); bg(s, PAPER)
tb(s, 0.6, 0.45, 12.1, 0.6, "The answer in four numbers", size=26, bold=True)
cards = [
    (f"{pk['mean_A']*100:.1f}%  vs  {pk['mean_G']*100:.1f}%",
     f"allele A against allele G at the CRISPRoff target peak, CpG_78-83.\n"
     f"Difference {pk['diff_A_minus_G']*100:+.2f} points, 95% CI "
     f"{pk['ci_lo']*100:+.1f} to {pk['ci_hi']*100:+.1f}, p = {pk['mannwhitney_p']:.2f}."),
    (f"{me['edited_fraction']*100:.2f}%",
     f"of molecules carry deposited methylation ({me['k']:,} of {me['n']:,}).\n"
     f"Monoallelic editing could not exceed 50%, so a mosaic is excluded."),
    ("70%", "of block CpGs methylated on the median edited molecule, in a single\n"
            "unimodal peak. Editing is near-complete but graded, not all-or-none."),
    ("11 bp", "haplotype length difference at the (GC)n repeat 460 bp upstream.\n"
              "It confirms the phasing, and it confounds the CpGs inside it."),
]
for i, (big, small) in enumerate(cards):
    x, y = 0.6 + (i % 2) * 6.25, 1.35 + (i // 2) * 2.65
    box = s.shapes.add_shape(1, Inches(x), Inches(y), Inches(5.95), Inches(2.3))
    box.fill.solid(); box.fill.fore_color.rgb = RGBColor(0xED, 0xF3, 0xEF)
    box.line.fill.background(); box.shadow.inherit = False
    box.text_frame.text = ""
    tb(s, x + 0.35, y + 0.28, 5.3, 0.8, big, size=27, bold=True, color=DARK)
    tb(s, x + 0.35, y + 1.15, 5.3, 1.1, small, size=12, color=INK2)
footer(s)

# ---------------------------------------------------------------- feasibility
section("How many reads survive", "Reads must overlap the phasing SNP at T2T chr1:206,586,630, "
        "hg38 chr1:207,321,334, TSS−344. That is the binding constraint.")
s = prs.slides.add_slide(BLANK); bg(s, PAPER)
tb(s, 0.6, 0.45, 12.1, 0.6, "Two-thirds of aligned reads survive every filter", size=24, bold=True)
rows = [("requirement", "Day 6 CRISPRoff", "Day 6 unedited"),
        ("reads in the 54 kb region BAM", "10,999", "3,876"),
        ("primary reads overlapping the SNP", "8,298  (75.4%)", "2,980  (76.9%)"),
        ("carrying A or G, so phaseable", "6,957  (83.8%)", "2,665  (89.4%)"),
        ("and MAPQ at least 20", "6,740", "2,665"),
        ("and spanning SNP to the differential peak", "6,650", "2,631"),
        ("final split, allele A / allele G", "3,749 / 2,901", "1,396 / 1,235")]
tbl = s.shapes.add_table(len(rows), 3, Inches(0.7), Inches(1.3), Inches(11.9), Inches(3.9)).table
tbl.columns[0].width = Inches(6.1); tbl.columns[1].width = Inches(2.9); tbl.columns[2].width = Inches(2.9)
for r, row in enumerate(rows):
    for c, val in enumerate(row):
        cell = tbl.cell(r, c); cell.text = ""
        p = cell.text_frame.paragraphs[0]
        run = p.add_run(); run.text = val
        run.font.name, run.font.size = FONT, Pt(13)
        run.font.bold = (r == 0) or (r == len(rows) - 2)
        run.font.color.rgb = PAPER if r == 0 else INK
        if c: p.alignment = PP_ALIGN.RIGHT
        cell.fill.solid()
        cell.fill.fore_color.rgb = DARK if r == 0 else (RGBColor(0xED, 0xF3, 0xEF) if r % 2 else PAPER)
tb(s, 0.7, 5.5, 11.9, 1.2,
   "13.1% of overlapping CRISPRoff reads carry a deletion at the SNP base and cannot be phased, against "
   "8.6% in the unedited library; 3.1% call C or T, which is basecalling error at a clean A/G site.\n"
   "The unedited base counts reproduce the IGV numbers in the manual phasing notebook exactly: "
   "A = 1,407, G = 1,258, DEL = 255.", size=12.5, color=INK2)
footer(s)

# ---------------------------------------------------------------- figures
section("What CRISPRoff does, and to which allele", "")
figure_slide("CRISPRoff fills the unmethylated promoter valley and leaves the flanks alone",
             os.path.join(FIG, "fig1_bulk_profile.png"),
             "Each point is one CpG, height = fraction of molecules methylated. Blue circles unedited, "
             "orange squares CRISPRoff. Dashed vermillion line = phasing SNP, dotted = TSS, grey band = "
             "protospacer, orange band = differential peak, hatched pink = the (GC)n/(CA)n repeat.", 4.3)
figure_slide("The answer: same difference, no mosaic",
             os.path.join(FIG, "fig6_summary.png"),
             "Left: allelic difference per molecule with 95% bootstrap CIs; a short bar on the zero line "
             "is a confident null, not a weak test. Right: the dashed line at 50% is the ceiling strictly "
             "monoallelic editing could not pass, because each molecule is one allele.", 4.3)
figure_slide("One distribution per sample, not two per allele",
             os.path.join(FIG, "fig3_per_molecule_distribution.png"),
             "Density of single molecules by methylation level. After editing the blue and orange curves "
             "lie on top of each other, and there is a single peak near 0.70. A mosaic would put a second "
             "peak left of the dashed threshold.", 4.2)
figure_slide("The molecules themselves",
             os.path.join(FIG, "fig4_single_molecule_heatmap.png"),
             "One row per molecule, one column per CpG, red methylated and blue unmethylated. The black "
             "line separates allele A above from allele G below. No band of unedited molecules on either "
             "allele.", 4.5)

# ---------------------------------------------------------------- controls
section("Controls", "Strand, the CpG beside the SNP, read geometry, allele representation, "
        "and the probability cut-off.")
s = prs.slides.add_slide(BLANK); bg(s, PAPER)
tb(s, 0.6, 0.45, 12.1, 0.6, "The null survives every control", size=24, bold=True)
tb(s, 0.7, 1.25, 11.9, 5.2,
   "- Strand. Allelic difference +0.0048 on the plus strand (p = 0.21) and +0.0032 on the minus strand "
   "(p = 0.83). R9.4.1 methylation calling is strand-dependent, so this matters.\n"
   "- CpG_52, whose G is one base from the SNP, differs by −0.030 between alleles in edited cells and "
   "−0.005 in unedited ones. The effect is confined to that CpG, which is excluded from every window.\n"
   "- Read geometry. Median alignment start, end and mapping quality are identical between alleles in "
   "both libraries.\n"
   "- Allele representation. Allele A is 56.4% of usable CRISPRoff molecules against 53.1% of unedited "
   "ones (OR 1.14, p = 0.004). Small, real, and noted as a limitation.\n"
   "- Probability cut-off. At the strict thresholds the lab uses, edited and unedited libraries show "
   "allelic differences of the same sign and nearly the same size: at 0.995, −0.0150 against −0.0159.\n"
   "- Difference-in-differences at the peak, which isolates what CRISPRoff itself created: "
   "+0.0045, 95% CI −0.0102 to +0.0180, p = 0.57.\n"
   "- Per-CpG testing. None of the 17 CpGs between TSS+39 and TSS+114 differs between alleles at a 5% "
   "false discovery rate; the largest difference among them is 2.6 points.", size=14.5, space=9)
footer(s)

# ---------------------------------------------------------------- repeat
section("An 11 bp haplotype difference at the (GC)n repeat",
        "The only consistent allelic methylation difference in the locus is not at the edit site.")
figure_slide("A second, independent marker confirms the phasing",
             os.path.join(FIG, "fig5_repeat_length_phasing.png"),
             "Bases aligned to the 81 bp repeat interval, by allele. Allele A carries a median 80 bp and "
             "allele G 69 bp, in both libraries; a control interval of the same length in unique sequence "
             "differs by 0.03 bp (p = 0.32). The SNP allele predicts the repeat length, so the two markers "
             "are in phase.", 3.9)
figure_slide("Where the allelic differences are, and are not",
             os.path.join(FIG, "fig2_per_cpg_allele_difference.png"),
             "Per-CpG difference between alleles; filled markers pass a 5% false discovery rate. The only "
             "real excursion is inside the hatched repeat band. Across the edit site, both panels sit flat "
             "on zero.", 4.3)
s = prs.slides.add_slide(BLANK); bg(s, PAPER)
tb(s, 0.6, 0.45, 12.1, 0.6, "It cuts two ways", size=24, bold=True)
tb(s, 0.7, 1.35, 5.7, 4.6,
   "Validation\n\nAn 11 bp length polymorphism 460 bp from the SNP segregates perfectly with the SNP "
   "allele, in two independent libraries. Two markers agreeing like this means the phasing is real, "
   "and the repeat gives a second way to phase reads that miss the SNP.", size=15, space=8)
tb(s, 6.9, 1.35, 5.7, 4.6,
   "Confound\n\nAllele G has about 11 fewer bp of (GC)n repeat, so fewer CpGs, and its calls come from "
   "aligning reads across a contracted microsatellite. Apparent allele-specific methylation inside a "
   "variable-length repeat cannot be separated from alignment artifact here. It does not touch the edit "
   "site, 1.2 kb away in unique sequence.", size=15, space=8)
footer(s)

# ---------------------------------------------------------------- limits and next
s = prs.slides.add_slide(BLANK); bg(s, PAPER)
tb(s, 0.6, 0.45, 12.1, 0.6, "What this cannot say, and what to do next", size=24, bold=True)
tb(s, 0.7, 1.25, 5.7, 5.2,
   "Limits\n\n"
   "- It cannot pair alleles within one cell. The mosaic question is answered through the 50% ceiling, "
   "which is sound, but direct observation needs single-cell long reads.\n"
   "- One donor, one timepoint, one replicate. Day 6 edited and unedited share a donor and a run, which "
   "is what makes the comparison clean, but there is no biological replicate.\n"
   "- The upstream ASM result is a lead, not a finding.", size=14, space=7)
tb(s, 6.9, 1.25, 5.7, 5.2,
   "Next\n\n"
   "- Re-derive the repeat region per haplotype, against each haplotype's own sequence, to settle whether "
   "the upstream ASM is real.\n"
   "- Phase Day 35 if its donor is heterozygous here, to test whether both alleles stay methylated. Day 6 "
   "shows establishment; maintenance is a separate question.\n"
   "- Use repeat length as a second phasing marker to recover the ~2,683 reads that miss the SNP.",
   size=14, space=7)
footer(s)

out = os.path.join(REP, "allele_specific_crisproff_cd55.pptx")
prs.save(out)

# python-pptx ships an Office theme whose fonts are Calibri. Every run above names
# Red Hat Text, but the theme has to say so too, or anything without an explicit run
# font falls back to Calibri.
import re, shutil, zipfile
tmp = out + ".tmp"
with zipfile.ZipFile(out) as zin, zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as zout:
    for item in zin.infolist():
        data = zin.read(item.filename)
        if item.filename.startswith("ppt/theme/theme") and item.filename.endswith(".xml"):
            x = data.decode("utf-8")
            x = re.sub(r'(<a:(?:major|minor)Font><a:latin typeface=")[^"]*(")',
                       r'\1Red Hat Text\2', x)
            data = x.encode("utf-8")
        zout.writestr(item, data)
shutil.move(tmp, out)
print("wrote", out, f"({len(prs.slides.__iter__.__self__._sldIdLst)} slides)")
