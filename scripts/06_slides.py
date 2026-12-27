"""
Build the three-slide deck in the course template.

Slide 1  title and problem
Slide 2  idea and methods
Slide 3  results

Input   slides/template.pptx, results/tables/*.tsv
Output  slides/assets/results_slide.png
        slides/Project_3_hyperparasite_codon_usage.pptx
"""
import copy
import pathlib
import sys
from importlib import import_module

import numpy as np
import pandas as pd
from scipy import stats

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import shutil
import zipfile

from pptx import Presentation
from pptx.util import Inches, Pt
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR

sys.path.insert(0, str(pathlib.Path(__file__).parent))
figs = import_module("05_figures")

SLIDES = pathlib.Path("slides")
ASSETS = SLIDES / "assets"
ASSETS.mkdir(parents=True, exist_ok=True)
TAB = pathlib.Path("results/tables")

INK = RGBColor(0x1A, 0x1A, 0x1A)
MUTED = RGBColor(0x55, 0x55, 0x55)
BLUE = RGBColor(0x2A, 0x78, 0xD6)
BLUE_BG = RGBColor(0xE3, 0xEE, 0xFA)
RED = RGBColor(0xD1, 0x49, 0x5B)
RED_BG = RGBColor(0xFA, 0xE6, 0xE9)
NAVY = RGBColor(0x14, 0x21, 0x3D)
GREY_BG = RGBColor(0xEE, 0xEE, 0xEE)
ORANGE = RGBColor(0xC2, 0x50, 0x1F)


# ------------------------------------------------------------ slide figure
def results_figure(path):
    """Three panels that carry the whole result, sized for one slide."""
    figs.apply_figure_style(sizes=(10, 9, 8))
    A = pd.read_csv(TAB / "host_rank.tsv", sep="\t")
    B = pd.read_csv(TAB / "hyperparasite_test.tsv", sep="\t")
    screen = pd.read_csv(TAB / "screen_unknown_host.tsv", sep="\t")
    vir, cel = figs.tests.load()
    vir = vir[vir.n_codons >= 300].reset_index(drop=True)

    fig, axs = plt.subplots(1, 3, figsize=(8.8, 2.9),
                            gridspec_kw=dict(width_ratios=[1.1, 0.95, 1.15], wspace=0.65),
                            layout="constrained")

    # a. parasite or animal
    ax = axs[0]
    B = B.assign(genus=B.host.str.split().str[0])
    order = B.groupby("genus").log_ratio.median().sort_values().index.tolist()
    rng = np.random.default_rng(3)
    for i, genus in enumerate(order):
        grp = B[B.genus == genus]
        colors = ["#2a78d6" if c else "#eb8a34" for c in grp.closer_to_parasite]
        ax.scatter(grp.log_ratio, i + rng.uniform(-0.13, 0.13, len(grp)), s=28,
                   color=colors, lw=0.4, edgecolor="white", zorder=3)
    ax.axvline(0, ls="--", lw=0.9, color="#6B6B6B")
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels(order, fontsize=7.5, style="italic")
    lim = max(abs(B.log_ratio)) * 1.25
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-0.7, len(order) - 0.3)
    ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(3))
    ax.set_xlabel("log$_2$($d_{animal}$ / $d_{parasite}$)")
    k, n = int(B.closer_to_parasite.sum()), len(B)
    p = stats.binomtest(k, n, 0.5, alternative="greater").pvalue
    ax.set_title(f"A   {k} of {n}, p = {p:.2f}", loc="left", fontweight="bold")

    # b. each family against its own hosts' typicality
    ax = axs[1]
    typ = pd.read_csv(TAB / "genome_typicality.tsv", sep="\t").set_index("genome").typicality
    fams = [f for f, g in A.groupby("family") if len(g) >= 5]
    rows = []
    for f in fams:
        grp = A[A.family == f]
        rows.append((f, grp.percentile.mean(), float(typ[grp.host.unique()].mean())))
    rows.sort(key=lambda r: r[1] - r[2])
    y = np.arange(len(rows))
    ax.barh(y - 0.19, [r[2] for r in rows], height=0.36, color="#c9c8c3",
            )
    ax.barh(y + 0.19, [r[1] for r in rows], height=0.36,
            color=["#d1495b" if r[0] == "Mitoviridae" else "#2a78d6" for r in rows])
    ax.set_yticks(y)
    ax.set_yticklabels([r[0].replace("viridae", "") for r in rows], fontsize=8)
    ax.set_xlim(0, 1.0)
    ax.set_xticks([0, 0.5, 1.0])
    ax.tick_params(axis="x", labelsize=7.5)
    ax.set_ylim(-0.7, len(rows) - 0.3)
    ax.set_xlabel("percentile of the true host")
    top_i = len(rows) - 1
    ax.text(rows[top_i][1] + 0.02, top_i + 0.19, "observed", va="center",
            fontsize=7, color="#2a78d6")
    ax.text(rows[top_i][2] + 0.02, top_i - 0.19, "baseline", va="center",
            fontsize=7, color="#6B6B6B")
    ax.set_title("B   Mitoviruses fall below\n     their own hosts", loc="left",
                 fontweight="bold")

    # c. the microsporidia screen
    ax = axs[2]
    micro = cel[cel.role == "microsporidium"]
    meta = vir[["id", "gc3", "family"]].rename(columns={"gc3": "v_gc3",
                                                        "family": "v_family"})
    hits = screen[screen.nearest_role == "microsporidium"].merge(
        meta, left_on="acc", right_on="id", how="left")
    other = screen[screen.nearest_role != "microsporidium"].merge(
        meta, left_on="acc", right_on="id", how="left")
    ax.axhspan(micro.gc3.min(), micro.gc3.max(), color="#d1495b", alpha=0.12, lw=0)
    rng = np.random.default_rng(1)
    for i, grp in enumerate((other, hits)):
        ax.scatter(i + rng.uniform(-0.16, 0.16, len(grp)), grp.v_gc3, s=16,
                   color=("#8a8986", "#d1495b")[i], alpha=0.6, lw=0)
        ax.plot([i - 0.28, i + 0.28], [grp.v_gc3.median()] * 2, color="#111111", lw=1.8)
        ax.text(i, 1.09, f"{grp.v_gc3.median():.2f}", ha="center",
                fontsize=7.5, color="#111111")
    mito = hits[hits.v_family == "Mitoviridae"]
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["other", "micro."], fontsize=7.5)
    ax.set_xlim(-0.6, 1.6)
    ax.set_ylim(0.05, 1.24)
    ax.set_ylabel("GC3 of the virus")
    ax.set_xlabel("nearest genome")
    ax.set_title(f"C   {len(mito)} of {len(hits)} hits\n     are mitoviruses",
                 loc="left", fontweight="bold")

    fig.savefig(path, dpi=300)
    figs.check_figure(fig, str(path), final_width_in=8.8, min_pt=6)
    plt.close(fig)
    return path


# ----------------------------------------------------------------- helpers
def ph(slide, idx, n=0):
    return [s for s in slide.placeholders if s.placeholder_format.idx == idx][n]


def set_text(shape, paras, size=None, color=INK):
    tf = shape.text_frame
    tf.word_wrap = True
    ppr = tf.paragraphs[0]._p.find(
        "{http://schemas.openxmlformats.org/drawingml/2006/main}pPr")
    for p in list(tf.paragraphs)[1:]:
        p._p.getparent().remove(p._p)
    for r in list(tf.paragraphs[0].runs):
        r._r.getparent().remove(r._r)
    for i, para in enumerate(paras):
        if i == 0:
            p = tf.paragraphs[0]
        else:
            p = tf.add_paragraph()
            if ppr is not None:
                p._p.insert(0, copy.deepcopy(ppr))
        for text, opt in (para if isinstance(para, list) else [(para, {})]):
            run = p.add_run()
            run.text = text
            run.font.size = Pt(opt.get("size", size or 11))
            run.font.bold = opt.get("bold", None)
            run.font.italic = opt.get("italic", None)
            run.font.color.rgb = opt.get("color", color)
        if isinstance(para, list) and para and para[0][1].get("space") is not None:
            p.space_before = Pt(para[0][1]["space"])


def drop_pictures(slide):
    for shape in list(slide.shapes):
        if shape.shape_type == 13:
            shape._element.getparent().remove(shape._element)


def drop_notes(slide):
    """Remove the slide's notes page entirely, not just its text."""
    for rid, rel in list(slide.part.rels.items()):
        if "notesSlide" in rel.reltype:
            slide.part.drop_rel(rid)


def drop_placeholder(slide, idx, n=0):
    try:
        shape = ph(slide, idx, n)
    except IndexError:
        return
    shape._element.getparent().remove(shape._element)


def box(slide, x, y, w, h, paras, fill, size=10, name=None, anchor_top=True):
    shape = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(x), Inches(y),
                                   Inches(w), Inches(h))
    if name:
        shape.name = name
    shape.fill.solid()
    shape.fill.fore_color.rgb = fill
    shape.line.fill.background()
    shape.shadow.inherit = False
    shape.adjustments[0] = 0.08
    tf = shape.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_right = Inches(0.09)
    tf.margin_top = tf.margin_bottom = Inches(0.05)
    tf.vertical_anchor = MSO_ANCHOR.TOP if anchor_top else MSO_ANCHOR.MIDDLE
    for i, para in enumerate(paras):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.alignment = PP_ALIGN.LEFT
        for text, opt in para:
            run = p.add_run()
            run.text = text
            run.font.size = Pt(opt.get("size", size))
            run.font.bold = opt.get("bold", False)
            run.font.italic = opt.get("italic", False)
            run.font.color.rgb = opt.get("color", INK)
    return shape


def textbox(slide, x, y, w, h, paras, size=8, color=MUTED, align=PP_ALIGN.LEFT):
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_right = 0
    tf.margin_top = tf.margin_bottom = 0
    set_text(tb, paras, size=size, color=color)
    for p in tf.paragraphs:
        p.alignment = align
    return tb


# ------------------------------------------------------------------- build
def build(fig_path):
    prs = Presentation(str(SLIDES / "template.pptx"))
    # keep only Problem, Methods, Results
    xml_slides = prs.slides._sldIdLst
    for index in (4, 0):
        sid = list(xml_slides)[index]
        prs.part.drop_rel(sid.get("{http://schemas.openxmlformats.org/"
                                  "officeDocument/2006/relationships}id"))
        xml_slides.remove(sid)
    s1, s2, s3 = prs.slides

    # ---------------------------------------------------------- slide 1
    drop_pictures(s1)
    set_text(ph(s1, 0), ["Can a hyperparasite be recognised by its codon usage?"])
    body = ph(s1, 1)
    body.left, body.top, body.width, body.height = (Inches(0.18), Inches(0.66),
                                                    Inches(9.55), Inches(0.52))
    set_text(body, [
        [("A virus that lives inside a parasite uses the parasite's ribosomes, so its "
          "codon usage should follow the parasite rather than the animal around it. "
          "If that is strong enough, a hyperparasite can be predicted from sequence "
          "alone.", {"size": 10.5})]])
    drop_placeholder(s1, 2)
    drop_placeholder(s1, 3)
    drop_placeholder(s1, 1, 1)

    box(s1, 0.18, 1.24, 3.05, 0.86, [
        [("H0  ", {"bold": True, "size": 10.5, "color": INK}),
         ("composition is uninformative", {"size": 10.5})],
        [("a virus of a parasite is no closer to the parasite than to the animal",
          {"size": 9})]], GREY_BG)
    box(s1, 3.43, 1.24, 3.05, 0.86, [
        [("H1  ", {"bold": True, "size": 10.5, "color": BLUE}),
         ("the host leaves a mark", {"size": 10.5})],
        [("the virus follows the cell it replicates in, so hyperparasites are "
          "recognisable", {"size": 9})]], BLUE_BG)
    box(s1, 6.68, 1.24, 3.05, 0.86, [
        [("Why not microsporidia first?", {"bold": True, "size": 10.5, "color": RED})],
        [("only two viruses of microsporidia exist in NCBI, for a phylum of 1,700 "
          "species: too few to train on, enough to test on", {"size": 9})]], RED_BG)

    pic = s1.shapes.add_picture(str(pathlib.Path("results/figures/"
                                                 "Fig1_composition_space.png")),
                                Inches(1.40), Inches(2.20), width=Inches(7.20))
    pic.name = "Fig1"
    textbox(s1, 0.18, 4.86, 1.15, 0.44,
            [[("Anna Chesnokova", {}), ], [("github.com/anisssum", {})]], size=8)
    textbox(s1, 1.40, 4.90, 7.20, 0.24,
            [[("556 viral genomes in 133 homology clusters against 111 cellular ones, "
               "including 47 microsporidia and 16 mitochondria.", {})]],
            size=8, align=PP_ALIGN.CENTER)

    # ---------------------------------------------------------- slide 2
    drop_pictures(s2)
    set_text(ph(s2, 0), ["Methods: one number per genome pair, and five tests"])
    left = ph(s2, 2)
    left.left, left.top, left.width, left.height = (Inches(0.18), Inches(0.70),
                                                    Inches(4.35), Inches(4.35))
    set_text(left, [
        [("Data.", {"bold": True, "size": 10.5}),
         (" Eight RefSeq families that each contain viruses of several kingdoms "
          "(Orthototiviridae, Pseudototiviridae, Narnaviridae, Mitoviridae, Partitiviridae, "
          "Botourmiaviridae, Leishbuviridae, Picobirnaviridae), so the host comparison "
          "is controlled for viral phylogeny.", {"size": 10})],
        [("Labels.", {"bold": True, "size": 10.5, "space": 6}),
         (" taken from each record's own /host field and resolved against NCBI "
          "Taxonomy; only the list of parasitic protist genera is curated.",
          {"size": 10})],
        [("Feature.", {"bold": True, "size": 10.5, "space": 6}),
         (" the share of every codon within its synonymous family, 59 numbers. It "
          "says how a genome spells its proteins, not which proteins it encodes.",
          {"size": 10})],
        [("Baseline and unit.", {"bold": True, "size": 10.5, "space": 6}),
         (" a central genome scores high against any virus, so the null is the same "
          "hosts dealt to the wrong viruses. And 148 viruses come from 23 host "
          "genomes, so every test is also reported per host. 9,999 permutations, "
          "seed 42; ~25 comparisons, uncorrected.", {"size": 10})],
    ], size=10)
    drop_placeholder(s2, 1)
    drop_placeholder(s2, 3)

    steps = [
        ("1   556 viral + 111 cellular genomes", "coding sequences via NCBI E-utilities"),
        ("2   678 proteins \u2192 152 homology groups", "133 clusters of genomes: the unit of independence"),
        ("3   59-number codon vector each", "share of each codon within its family"),
        ("4   rank the true host", "against a baseline matched to the panel, not 0.5"),
        ("5   parasite or animal?", "B: the question the project asks"),
    ]
    y = 0.80
    for i, (head, sub) in enumerate(steps):
        fill = BLUE_BG if i < 4 else RED_BG
        box(s2, 4.75, y, 4.98, 0.72, [
            [(head, {"bold": True, "size": 10.5})],
            [(sub, {"size": 9, "color": MUTED})]], fill)
        y += 0.84

    # ---------------------------------------------------------- slide 3
    drop_pictures(s3)
    set_text(ph(s3, 0), ["Results: the trace is real, and smaller than it looks"])
    body = ph(s3, 2)
    body.left, body.top, body.width, body.height = (Inches(0.18), Inches(0.72),
                                                    Inches(2.42), Inches(3.40))
    set_text(body, [
        [("The host is findable", {"bold": True, "size": 10, "color": BLUE})],
        [("true host at percentile 0.71 against a panel-matched baseline of 0.67, "
          "p = 0.005 (n = 148)", {"size": 9})],
        [("but not per host genome", {"bold": True, "size": 10, "space": 5,
                                      "color": ORANGE})],
        [("those 148 viruses come from 23 hosts; collapsed, 0.62 vs 0.58, p = 0.21",
          {"size": 9})],
        [("Parasite or animal: no answer", {"bold": True, "size": 10, "space": 5,
                                            "color": ORANGE})],
        [("8 of 18, and 11 of 18 under another geometry; the test could only have "
          "caught a rule working 78% of the time", {"size": 9})],
        [("Compartment beats organism", {"bold": True, "size": 10, "space": 5,
                                         "color": BLUE})],
        [("mitoviruses land below their own hosts' baseline; every cytoplasmic "
          "family lands above it", {"size": 9})],
        [("And on the real thing", {"bold": True, "size": 10, "space": 5,
                                    "color": RED})],
        [("both viruses of microsporidia sit closer to the animal", {"size": 9})],
    ], size=9)
    drop_placeholder(s3, 1)
    drop_placeholder(s3, 3)

    pic = s3.shapes.add_picture(str(fig_path), Inches(2.78), Inches(0.72),
                                width=Inches(7.0))
    pic.name = "Fig results"
    textbox(s3, 2.78, 2.98, 7.0, 0.24,
            [[("A: viruses of parasites, by genus.   B: each family against its own hosts' "
               "baseline.   C: the microsporidia screen.", {})]], size=8)
    textbox(s3, 2.78, 3.26, 7.0, 0.60,
            [[("Three quarters of the distance is |\u0394GC3| alone. Per host genome the "
               "codon vector gains +0.05 over its baseline, GC alone +0.04. "
               "~25 comparisons, uncorrected; 23 independent hosts.", {})]], size=7.5)

    bar = box(s3, 0.18, 4.14, 9.55, 0.78, [
        [("Conclusion", {"bold": True, "size": 11, "color": RGBColor(0xEB, 0x8A, 0x34)})],
        [("Coevolution leaves a compositional trace of the order of hundredths of a "
          "percentile point, and it is not separable from which hosts have been "
          "sequenced most. Composition alone cannot call a sequence a hyperparasite. "
          "What survives is about compartment, not organism: a virus tracks where it "
          "translates.", {"size": 9.5, "color": RGBColor(0xFF, 0xFF, 0xFF)})],
    ], NAVY, name="Conclusion")
    bar.text_frame.vertical_anchor = MSO_ANCHOR.MIDDLE
    for p in bar.text_frame.paragraphs:
        p.alignment = PP_ALIGN.CENTER

    for slide in (s1, s2, s3):
        drop_notes(slide)

    out = SLIDES / "Project_3_hyperparasite_codon_usage.pptx"
    prs.save(str(out))
    rename_template_author(out)
    print("saved", out, "slides:", len(Presentation(str(out)).slides))
    return out


def rename_template_author(path, old="Daniil Smutin", new="Anna Chesnokova"):
    """The course template carries its author's name in the slide master's footer.
    It is not the author of these slides, so it is replaced."""
    tmp = path.with_suffix(".tmp.pptx")
    with zipfile.ZipFile(path) as src, zipfile.ZipFile(
            tmp, "w", zipfile.ZIP_DEFLATED) as dst:
        for item in src.infolist():
            data = src.read(item.filename)
            if item.filename.endswith(".xml") and old.encode() in data:
                data = data.replace(old.encode(), new.encode())
            dst.writestr(item, data)
    shutil.move(str(tmp), str(path))


if __name__ == "__main__":
    fig = results_figure(ASSETS / "results_slide.png")
    build(fig)
