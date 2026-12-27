"""
Figures.

Fig. 1  the panel, how far a virus follows its host, and the true host against
        a baseline matched to the panel
Fig. 2  the tests: parasite or animal, family by family against each family's
        own baseline, and the feature sets
Fig. 3  microsporidia: what the screen returns, and why

Input   data/features_*.tsv, data/viruses_labelled.tsv, results/tables/*.tsv
Output  results/figures/Fig{1,2,3}_*.png
"""
import glob as _glob
import os
import pathlib
import sys
from importlib import import_module

import numpy as np
import pandas as pd
from scipy import stats

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

try:  # Claude Science figure helpers; the figure is drawn without them too
    _plugins = os.environ.get("CS_PLUGINS") or (
        os.environ["CS_WORKDIR"].rpartition("/claude-science-work/")[0]
        if os.environ.get("CS_WORKDIR") else os.environ.get("HOME", "")) + "/.claude/plugins/synced/*"
    _files = [f for g in ("", "~g*") for f in
              _glob.glob(_plugins + "/claude-science" + g + "/skills/sci-core-figure-style/kernel.py")
              if os.path.isfile(f) and os.access(f, os.R_OK)]
    exec(pathlib.Path(max(_files, key=os.path.getctime)).read_text(encoding="utf-8"))
except Exception:
    print("figure helpers not loaded", file=sys.stderr)
    apply_figure_style = lambda **k: None
    set_frame = panel_letter = check_figure = lambda *a, **k: None

sys.path.insert(0, str(pathlib.Path(__file__).parent))
SYN_CODONS = import_module("02_composition").SYN_CODONS
tests = import_module("03_tests")

FIG = pathlib.Path("results/figures")
FIG.mkdir(parents=True, exist_ok=True)
TAB = pathlib.Path("results/tables")

ROLE_COLOR = {
    "microsporidium": "#d1495b", "parasite": "#2a78d6", "animal": "#eb8a34",
    "fungus": "#1baf7a", "plant": "#7a5bb5", "oomycete": "#00b2c7",
    "free_protist": "#8a8986", "mitochondrion": "#4a4a4a",
}
ROLE_LABEL = {
    "microsporidium": "Microsporidia", "parasite": "Parasitic protists",
    "animal": "Animals", "fungus": "Fungi", "plant": "Plants",
    "oomycete": "Oomycetes", "free_protist": "Free-living protists",
    "mitochondrion": "Mitochondria",
}
INK, MUTED = "#111111", "#6B6B6B"
BLUE, RED, GREY = "#2a78d6", "#d1495b", "#c9c8c3"


def mean_ci(values):
    values = np.asarray(values, float)
    if len(values) < 2:
        return float(values.mean()), 0.0
    half = stats.t.ppf(0.975, len(values) - 1) * values.std(ddof=1) / np.sqrt(len(values))
    return float(values.mean()), float(half)


# ----------------------------------------------------------------- figure 1
def figure_one(vir, cel, A, typ):
    fig, axs = plt.subplots(1, 3, figsize=(7.6, 3.0),
                            gridspec_kw=dict(width_ratios=[1.35, 1.0, 1.0], wspace=0.45),
                            layout="constrained")

    # a. the panel itself, which is what makes the baseline necessary
    ax = axs[0]
    order = ["microsporidium", "parasite", "mitochondrion", "fungus", "oomycete",
             "plant", "free_protist", "animal"]
    order = [r for r in order if (cel.role == r).any()]
    rng = np.random.default_rng(7)
    for i, role in enumerate(order):
        vals = cel.loc[cel.role == role, "gc3"].to_numpy(float)
        ax.scatter(vals, i + rng.uniform(-0.17, 0.17, len(vals)), s=16,
                   color=ROLE_COLOR.get(role, "#555"), lw=0.3, edgecolor="white",
                   zorder=3)
        ax.plot([np.median(vals)] * 2, [i - 0.3, i + 0.3], color=INK, lw=1.6, zorder=4)
    vgc = vir.gc3.to_numpy(float)
    ax.scatter(vgc, len(order) + rng.uniform(-0.17, 0.17, len(vgc)), s=4,
               color=GREY, lw=0, zorder=2)
    ax.plot([np.median(vgc)] * 2, [len(order) - 0.3, len(order) + 0.3], color=INK, lw=1.6)
    ax.set_yticks(range(len(order) + 1))
    ax.set_yticklabels([ROLE_LABEL.get(r, r) for r in order] + ["Viruses"],
                       fontsize=8)
    ax.set_xlim(0.02, 1.02)
    ax.set_xticks([0.2, 0.5, 0.8])
    ax.set_ylim(-0.7, len(order) + 0.5)
    ax.set_xlabel("GC3 of the genome")
    n_micro = int((cel.role == "microsporidium").sum())
    n_nuc = int((cel.role != "mitochondrion").sum())
    ax.set_title(f"a   {n_micro} of {n_nuc} genomes are\n     microsporidia, and AT-rich",
                 loc="left", fontweight="bold")

    # b. how far a virus follows its host, at both levels
    ax = axs[1]
    ax.scatter(A.host_gc3, A.gc3, s=10, color=BLUE, alpha=0.30, lw=0, zorder=2)
    host_level = A.groupby("host").agg(host_gc3=("host_gc3", "first"),
                                       gc3=("gc3", "mean"), n=("gc3", "size"))
    ax.scatter(host_level.host_gc3, host_level.gc3, s=30, color=RED, lw=0.5,
               edgecolor="white", zorder=4)
    ax.plot([0.1, 0.9], [0.1, 0.9], ls="--", lw=0.8, color=MUTED)
    fit = stats.linregress(A.host_gc3, A.gc3)
    xs = np.linspace(A.host_gc3.min(), A.host_gc3.max(), 50)
    ax.plot(xs, fit.intercept + fit.slope * xs, lw=1.6, color=BLUE, zorder=3)
    fit_h = stats.linregress(host_level.host_gc3, host_level.gc3)
    ax.plot(xs, fit_h.intercept + fit_h.slope * xs, lw=1.6, color=RED, zorder=5)
    ax.set_ylim(0.02, 1.08)
    ax.set_xticks([0.3, 0.6])
    ax.text(0.03, 0.97, f"per virus {fit.slope:.2f}\nper host {fit_h.slope:.2f}",
            transform=ax.transAxes, va="top", ha="left", fontsize=7.5, color=INK,
            bbox=dict(fc="white", ec="none", alpha=0.85, pad=1.5))
    ax.set_xlabel("GC3 of the host genome")
    ax.set_ylabel("GC3 of the virus")
    ax.set_title(f"b   {len(A)} viruses, but only\n     {len(host_level)} host genomes",
                 loc="left", fontweight="bold")

    # c. the true host against a baseline matched to the panel
    ax = axs[2]
    ax.hist(A.percentile, bins=np.linspace(0, 1, 21), color=BLUE, alpha=0.85, lw=0)
    base = float(pd.read_csv(TAB / "block_a_baseline.tsv",
                             sep="\t").matched_baseline.iloc[0])
    obs = A.percentile.mean()
    top = ax.get_ylim()[1]
    ax.set_ylim(0, top * 1.22)
    ax.axvline(base, ls="--", lw=1.2, color=MUTED)
    ax.axvline(obs, lw=1.8, color=RED)
    ax.annotate(f"observed {obs:.2f}", xy=(obs, top * 1.14), xytext=(0.06, top * 1.14),
                fontsize=7.5, color=RED, va="center",
                arrowprops=dict(arrowstyle="->", color=RED, lw=0.8))
    ax.annotate(f"baseline {base:.2f}", xy=(base, top * 0.60),
                xytext=(0.02, top * 0.60), fontsize=8, color=MUTED, va="center",
                arrowprops=dict(arrowstyle="->", color=MUTED, lw=0.8))
    ax.set_xlabel("percentile of the true host")
    ax.set_ylabel(f"viruses (n = {len(A)})")
    ax.set_title("c   The gain over the panel\n     itself is 0.04", loc="left",
                 fontweight="bold")

    path = FIG / "Fig1_composition_space.png"
    fig.savefig(path, dpi=300)
    check_figure(fig, str(path), final_width_in=7.2, min_pt=6.5)
    plt.close(fig)
    return path


# ----------------------------------------------------------------- figure 2
def figure_two(B, A, typ):
    fig, axs = plt.subplots(1, 3, figsize=(7.8, 3.0),
                            gridspec_kw=dict(width_ratios=[1.1, 1.25, 0.9], wspace=0.6),
                            layout="constrained")

    # a. parasite or animal, under two geometries
    ax = axs[0]
    B = B.assign(genus=B.host.str.split().str[0])
    order = B.groupby("genus").log_ratio.median().sort_values().index.tolist()
    rng = np.random.default_rng(3)
    for i, genus in enumerate(order):
        grp = B[B.genus == genus]
        colors = [BLUE if c else "#eb8a34" for c in grp.closer_to_parasite]
        ax.scatter(grp.log_ratio, i + rng.uniform(-0.13, 0.13, len(grp)), s=26,
                   color=colors, lw=0.4, edgecolor="white", zorder=3)
    ax.axvline(0, ls="--", lw=0.9, color=MUTED)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels(order, fontsize=7.5, style="italic")
    ax.set_xlabel("log$_2$($d_{animal}$ / $d_{parasite}$)")
    lim = max(abs(B.log_ratio)) * 1.25
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-0.7, len(order) - 0.3)
    ax.set_xticks([-0.8, 0, 0.8])
    ax.tick_params(axis="x", labelsize=7)
    k, n = int(B.closer_to_parasite.sum()), len(B)
    k2 = int(B.closer_to_parasite_clr.sum())
    ax.set_title(f"a   {k} of {n}; {k2} of {n} under\n     another geometry",
                 loc="left", fontweight="bold")

    # b. each family against its own hosts' typicality
    ax = axs[1]
    fams = [f for f, g in A.groupby("family") if len(g) >= 5]
    rows = []
    for f in fams:
        grp = A[A.family == f]
        rows.append((f, grp.percentile.mean(), float(typ[grp.host.unique()].mean()),
                     len(grp), grp.host.nunique()))
    rows.sort(key=lambda r: r[1] - r[2])
    y = np.arange(len(rows))
    ax.barh(y - 0.19, [r[2] for r in rows], height=0.36, color=GREY,
            label="baseline: those hosts against all viruses")
    ax.barh(y + 0.19, [r[1] for r in rows], height=0.36,
            color=[RED if r[0] == "Mitoviridae" else BLUE for r in rows])
    ax.barh([], [], color=BLUE, label="observed (red: Mitoviridae)")
    ax.set_yticks(y)
    ax.set_yticklabels([r[0].replace("viridae", "") for r in rows], fontsize=8)
    ax.set_xlim(0, 1.0)
    ax.set_xticks([0, 0.5, 1.0])
    ax.tick_params(axis="x", labelsize=7)
    ax.set_ylim(-0.7, len(rows) - 0.3)
    ax.set_xlabel("percentile of the true host")
    ax.set_title("b   Mitoviruses fall below\n     their own hosts", loc="left",
                 fontweight="bold")

    # c. feature sets, each against its own baseline
    ax = axs[2]
    control = pd.read_csv(TAB / "gc_control.tsv", sep="\t", index_col=0)
    names = ["GC only", "GC3 only", "synonymous codon usage"]
    obs = [float(control.loc[n, "per_host"]) for n in names]
    bases = [float(control.loc[n, "baseline"]) for n in names]
    y = np.arange(3)
    ax.barh(y - 0.19, bases, height=0.36, color=GREY)
    ax.barh(y + 0.19, obs, height=0.36, color=[GREY, GREY, BLUE])
    for i, (o, b) in enumerate(zip(obs, bases)):
        ax.text(o + 0.02, i + 0.19, f"+{o - b:.02f}", va="center", fontsize=8,
                color=INK)
    ax.set_yticks(y)
    ax.set_yticklabels(["GC", "GC3", "codons"], fontsize=7.5)
    ax.set_xlim(0, 0.95)
    ax.set_xticks([0.0, 0.6])
    ax.tick_params(axis="x", labelsize=7)
    ax.set_ylim(-0.7, 2.5)
    ax.set_xlabel("per host genome")
    ax.set_title("c   Gain over baseline", loc="left", fontweight="bold")

    fig.legend(*axs[1].get_legend_handles_labels(), loc="outside lower center",
               ncols=2, fontsize=7.5, handletextpad=0.4, columnspacing=1.4)
    path = FIG / "Fig2_hypothesis_test.png"
    fig.savefig(path, dpi=300)
    check_figure(fig, str(path), final_width_in=7.2, min_pt=6)
    plt.close(fig)
    return path


# ----------------------------------------------------------------- figure 3
def figure_three(screen, cel, vir):
    fig, axs = plt.subplots(1, 2, figsize=(6.4, 2.7),
                            gridspec_kw=dict(width_ratios=[1.0, 1.1], wspace=0.4),
                            layout="constrained")

    ax = axs[0]
    counts = screen.nearest_role.value_counts()
    colors = [ROLE_COLOR.get(r, "#555") for r in counts.index]
    ax.barh(range(len(counts))[::-1], counts.values, color=colors, height=0.66)
    ax.set_yticks(range(len(counts))[::-1])
    ax.set_yticklabels([ROLE_LABEL.get(r, r) for r in counts.index], fontsize=7)
    for i, v in enumerate(counts.values):
        ax.text(v + 0.4, len(counts) - 1 - i, str(v), va="center", fontsize=7, color=INK)
    ax.set_xlabel(f"viruses with no host\nin the record (n = {len(screen)})")
    ax.set_title("a   Nearest cellular genome", loc="left", fontweight="bold")
    ax.margins(x=0.12)

    ax = axs[1]
    micro = cel[cel.role == "microsporidium"]
    meta = vir[["id", "gc3", "family"]].rename(columns={"gc3": "v_gc3",
                                                        "family": "v_family"})
    hits = screen[screen.nearest_role == "microsporidium"].merge(
        meta, left_on="acc", right_on="id", how="left")
    other = screen[screen.nearest_role != "microsporidium"].merge(
        meta, left_on="acc", right_on="id", how="left")
    ax.axhspan(micro.gc3.min(), micro.gc3.max(), color=RED, alpha=0.12, lw=0)
    rng = np.random.default_rng(1)
    for i, grp in enumerate((other, hits)):
        ax.scatter(i + rng.uniform(-0.16, 0.16, len(grp)), grp.v_gc3, s=16,
                   color=("#8a8986", RED)[i], alpha=0.6, lw=0)
        ax.plot([i - 0.28, i + 0.28], [grp.v_gc3.median()] * 2, color=INK, lw=1.8)
        ax.text(i, 1.03, f"median {grp.v_gc3.median():.2f}\nn = {len(grp)}",
                ha="center", fontsize=7, color=INK)
    mito = hits[hits.v_family == "Mitoviridae"]
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["nearest is\nsomething else", "nearest is a\nmicrosporidium"],
                       fontsize=7.5)
    ax.set_xlim(-0.5, 1.5)
    ax.set_ylim(0.05, 1.22)
    ax.set_ylabel("GC3 of the virus")
    ax.text(1.46, micro.gc3.max(), "GC3 range of\nthe 47 microsporidia", fontsize=7,
            color=RED, va="top", ha="right")
    ax.set_title(f"b   The hits are AT-rich; {len(mito)} of {len(hits)}\n"
                 f"     are mitoviruses", loc="left", fontweight="bold")

    path = FIG / "Fig3_microsporidia_screen.png"
    fig.savefig(path, dpi=300)
    check_figure(fig, str(path), final_width_in=7.2, min_pt=6)
    plt.close(fig)
    return path


if __name__ == "__main__":
    apply_figure_style(sizes=(10, 9, 8))
    vir, cel = tests.load()
    vir = vir[vir.n_codons >= 300].reset_index(drop=True)
    A = pd.read_csv(TAB / "host_rank.tsv", sep="\t")
    B = pd.read_csv(TAB / "hyperparasite_test.tsv", sep="\t")
    screen = pd.read_csv(TAB / "screen_unknown_host.tsv", sep="\t")
    typ = pd.read_csv(TAB / "genome_typicality.tsv", sep="\t").set_index("genome").typicality

    # Shows: The panel and what a virus's composition is worth: GC3 by kind of
    # genome, virus GC3 against host GC3 at two levels, and the true host's
    # percentile against a baseline matched to the panel. 47 of 95 nuclear genomes
    # are microsporidia; the slope falls from 0.23 per virus to 0.15 per host; the
    # true host reaches 0.71 against a matched baseline of 0.67.
    # Methods: Fig1_composition_space.png
    # 1. Coding sequences of 556 viral and 111 cellular genomes were fetched from NCBI.
    # 2. Each genome became a 59-number vector: the share of every codon within its
    #    synonymous family, which removes the effect of which proteins are encoded.
    # 3. Panel a plots GC3 for every genome, with a bar at each group's median.
    # 4. Panel b uses the 148 viruses whose annotated host is in the panel. Faint
    #    points are viruses, solid points the mean of each of the 23 distinct host
    #    genomes, with a least-squares line for each level.
    # 5. Panel c ranks each of those viruses' true host among the 95 nuclear genomes.
    #    The dashed baseline is the mean percentile those same host genomes reach
    #    against all 556 viruses, which is what the observed value must beat.
    print(figure_one(vir, cel, A, typ))

    # Shows: The tests: distance to the parasite against the animal for 18 viruses
    # of parasites under two geometries, each viral family against its own hosts'
    # typicality, and three feature sets. The parasite test gives 8 of 18 and 11 of
    # 18 depending on the geometry; mitoviruses fall 0.15 below their hosts'
    # typicality while every cytoplasmic family rises above it.
    # Methods: Fig2_hypothesis_test.png
    # 1. Panel a pairs every virus of a parasitic protist with that parasite's genome
    #    and with the animal the parasite lives in; right of zero is closer to the
    #    parasite. The second count uses a centred-log-ratio geometry on the same
    #    vectors.
    # 2. Panel b shows, for each family with at least five viruses, the mean
    #    percentile its viruses give their true hosts beside the mean percentile
    #    those same host genomes reach against all viruses. Labels give viruses and
    #    distinct hosts.
    # 3. Panel c repeats the ranking with GC alone, GC3 alone and the full codon
    #    vector, averaged per host genome, each beside its own baseline.
    print(figure_two(B, A, typ))

    # Shows: The microsporidia screen: what the 80 host-less viruses sit closest to,
    # and the GC3 of those that land on a microsporidium. The hits are AT-rich and
    # most are mitoviruses, whose replication compartment is the mitochondrion.
    # Methods: Fig3_microsporidia_screen.png
    # 1. Every virus whose GenBank record names no host was matched to the closest of
    #    the 111 cellular genomes by the same codon vector.
    # 2. Panel a counts what kind of genome each one landed on.
    # 3. Panel b compares the GC3 of the viruses that landed on a microsporidium with
    #    the rest, against the GC3 range of the 47 microsporidian genomes.
    print(figure_three(screen, cel, vir))
