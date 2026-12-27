"""
Figures.

Fig. 1  the data: where each group of genomes sits, how far a virus follows its
        host, and how high the true host ranks
Fig. 2  the test: the parasite-or-animal comparison, the same by viral family,
        and how much of it is base composition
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


def mean_ci(values):
    values = np.asarray(values, float)
    if len(values) < 2:
        return float(values.mean()), 0.0
    half = stats.t.ppf(0.975, len(values) - 1) * values.std(ddof=1) / np.sqrt(len(values))
    return float(values.mean()), float(half)


# ----------------------------------------------------------------- figure 1
def figure_one(vir, cel, A):
    fig, axs = plt.subplots(1, 3, figsize=(7.6, 3.0),
                            gridspec_kw=dict(width_ratios=[1.35, 1.0, 1.0], wspace=0.45),
                            layout="constrained")

    # a. the panel of genomes, along the axis that turns out to matter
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
               color="#c9c8c3", lw=0, zorder=2)
    ax.plot([np.median(vgc)] * 2, [len(order) - 0.3, len(order) + 0.3], color=INK, lw=1.6)
    ax.set_yticks(range(len(order) + 1))
    ax.set_yticklabels([f"{ROLE_LABEL.get(r, r)} ({(cel.role == r).sum()})" for r in order]
                       + [f"Viruses ({len(vgc)})"], fontsize=7.5)
    ax.set_xlim(0.02, 1.02)
    ax.set_xticks([0.2, 0.5, 0.8])
    ax.set_ylim(-0.7, len(order) + 0.5)
    ax.set_xlabel("GC3 of the genome")
    ax.set_title("a   Microsporidia spread wider\n     than any other group",
                 loc="left", fontweight="bold")

    # b. how far a virus follows its host
    ax = axs[1]
    ax.scatter(A.host_gc3, A.gc3, s=12, color="#2a78d6", alpha=0.55, lw=0)
    ax.plot([0.1, 0.9], [0.1, 0.9], ls="--", lw=0.8, color=MUTED)
    fit = stats.linregress(A.host_gc3, A.gc3)
    xs = np.linspace(A.host_gc3.min(), A.host_gc3.max(), 50)
    ax.plot(xs, fit.intercept + fit.slope * xs, lw=1.6, color="#d1495b")
    r = stats.pearsonr(A.host_gc3, A.gc3)
    ax.set_ylim(0.02, 1.08)
    ax.set_xticks([0.3, 0.6])
    ax.text(0.03, 0.97, f"slope {fit.slope:.2f}\nr = {r.statistic:.2f}",
            transform=ax.transAxes, va="top", ha="left", fontsize=8, color=INK,
            bbox=dict(fc="white", ec="none", alpha=0.85, pad=1.5))
    ax.set_xlabel("GC3 of the host genome")
    ax.set_ylabel("GC3 of the virus")
    ax.set_title("b   Viruses follow the host\n     only part way", loc="left",
                 fontweight="bold")

    # c. where the true host ranks
    ax = axs[2]
    ax.hist(A.percentile, bins=np.linspace(0, 1, 21), color="#2a78d6", alpha=0.85, lw=0)
    ax.axvline(0.5, ls="--", lw=0.9, color=MUTED)
    obs = A.percentile.mean()
    ax.axvline(obs, lw=1.8, color="#d1495b")
    top = ax.get_ylim()[1]
    ax.set_ylim(0, top * 1.18)
    ax.text(obs + 0.03, top * 1.09, f"mean {obs:.2f}", ha="left", fontsize=8,
            color="#d1495b")
    ax.text(0.52, top * 0.93, "chance", ha="left", fontsize=8, color=MUTED)
    ax.set_xlabel("percentile of the true host")
    ax.set_ylabel(f"viruses (n = {len(A)})")
    ax.set_title("c   The true host ranks\n     far above chance", loc="left",
                 fontweight="bold")

    path = FIG / "Fig1_composition_space.png"
    fig.savefig(path, dpi=300)
    check_figure(fig, str(path), final_width_in=7.2, min_pt=6.5)
    plt.close(fig)
    return path


# ----------------------------------------------------------------- figure 2
def figure_two(B, A):
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 3.0),
                            gridspec_kw=dict(width_ratios=[1.15, 1.1, 0.8], wspace=0.6),
                            layout="constrained")

    # a. the parasite-or-animal comparison, one row per parasite genus
    ax = axs[0]
    B = B.assign(genus=B.host.str.split().str[0])
    order = B.groupby("genus").log_ratio.median().sort_values().index.tolist()
    rng = np.random.default_rng(3)
    for i, genus in enumerate(order):
        grp = B[B.genus == genus]
        ys = i + rng.uniform(-0.13, 0.13, len(grp))
        colors = ["#2a78d6" if c else "#eb8a34" for c in grp.closer_to_parasite]
        ax.scatter(grp.log_ratio, ys, s=26, color=colors, lw=0.4, edgecolor="white",
                   zorder=3)
    ax.axvline(0, ls="--", lw=0.9, color=MUTED)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels(order, fontsize=7.5, style="italic")
    ax.set_xlabel("log$_2$($d_{animal}$ / $d_{parasite}$)")
    lim = max(abs(B.log_ratio)) * 1.25
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-0.7, len(order) - 0.3)
    ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(3))
    k, n = int(B.closer_to_parasite.sum()), len(B)
    p = stats.binomtest(k, n, 0.5, alternative="greater").pvalue
    ax.set_title(f"a   {k} of {n}, p = {p:.2f}", loc="left", fontweight="bold")

    # b. the same question by viral family
    ax = axs[1]
    fams = [f for f, g in A.groupby("family") if len(g) >= 5]
    stat = [(f, *mean_ci(A[A.family == f].percentile), len(A[A.family == f])) for f in fams]
    stat.sort(key=lambda r: r[1])
    ypos = np.arange(len(stat))
    colors = ["#d1495b" if s[0] == "Mitoviridae" else "#2a78d6" for s in stat]
    ax.barh(ypos, [s[1] for s in stat], xerr=[s[2] for s in stat], color=colors,
            height=0.62, error_kw=dict(lw=0.9, ecolor=INK, capsize=2))
    ax.axvline(0.5, ls="--", lw=0.9, color=MUTED)
    ax.set_yticks(ypos)
    ax.set_yticklabels([f"{s[0].replace('viridae', '')} ({s[3]})" for s in stat],
                       fontsize=7.5)
    ax.set_xlim(0, 1.06)
    ax.set_xticks([0, 0.5, 1.0])
    ax.set_ylim(-0.7, len(stat) - 0.2)
    ax.set_xlabel("host percentile (95% CI)")
    ax.set_title("b   Mitoviruses at chance", loc="left", fontweight="bold")

    # c. how much is base composition
    ax = axs[2]
    control = pd.read_csv(TAB / "gc_control.tsv", sep="\t", index_col=0)
    names = ["GC only", "GC3 only", "synonymous codon usage"]
    vals = [float(control.loc[n, "mean_percentile"]) for n in names]
    ax.barh(range(3), vals, color=["#c9c8c3", "#c9c8c3", "#2a78d6"], height=0.62)
    ax.axvline(0.5, ls="--", lw=0.9, color=MUTED)
    for i, v in enumerate(vals):
        ax.text(v + 0.02, i, f"{v:.2f}", va="center", fontsize=8, color=INK)
    ax.set_yticks(range(3))
    ax.set_yticklabels(["GC", "GC3", "codons"], fontsize=7.5)
    ax.set_xlim(0, 1.0)
    ax.set_xticks([0, 0.5, 1.0])
    ax.set_ylim(-0.7, 2.5)
    ax.set_xlabel("host percentile")
    ax.set_title("c   Mostly GC", loc="left", fontweight="bold")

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
    ax.axhspan(micro.gc3.min(), micro.gc3.max(), color="#d1495b", alpha=0.12, lw=0)
    rng = np.random.default_rng(1)
    for i, grp in enumerate((other, hits)):
        xs = i + rng.uniform(-0.16, 0.16, len(grp))
        ax.scatter(xs, grp.v_gc3, s=16, color=("#8a8986", "#d1495b")[i], alpha=0.6, lw=0)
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
            color="#d1495b", va="top", ha="right")
    ax.set_title(f"b   The hits are AT-rich, and {len(mito)} of {len(hits)}\n"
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

    # Shows: The genomes and how far viruses follow them: GC3 by kind of genome,
    # virus GC3 against host GC3, and the rank of the true host. Microsporidia span
    # GC3 0.18 to 0.76; viruses follow their host with slope 0.22; the true host sits
    # at mean percentile 0.72 against 0.50 by chance.
    # Methods: Fig1_composition_space.png
    # 1. Coding sequences of 554 viral and 109 cellular genomes were fetched from NCBI.
    # 2. Each genome became a 59-number vector: the share of every codon within its
    #    synonymous family, which removes the effect of which proteins are encoded.
    # 3. Panel a plots GC3, the GC content of third codon positions, for each genome,
    #    with a bar at the median of each group.
    # 4. Panel b uses the 147 viruses whose annotated host is in the panel; the red
    #    line is an ordinary least-squares fit, the dashed line is equal composition.
    # 5. Panel c ranks, for each of those viruses, its true host among the 93 nuclear
    #    genomes; 1.0 means the true host is the closest genome of all.
    print(figure_one(vir, cel, A))

    # Shows: The hyperparasite test: distance to the parasite against distance to the
    # animal for 18 viruses of parasites, the host percentile by viral family, and
    # three feature sets. Only 8 of 18 are closer to the parasite (p = 0.76);
    # mitoviruses sit at chance; codon usage reaches 0.72 against 0.64 for GC alone.
    # Methods: Fig2_hypothesis_test.png
    # 1. Panel a pairs every virus of a parasitic protist with that parasite's genome
    #    and with the genome of the animal the parasite lives in; a point right of
    #    zero is closer to the parasite, a point left of it closer to the animal.
    # 2. The p value is a one-sided binomial test against an even split.
    # 3. Panel b averages the host percentile of panel c of Fig. 1 within each viral
    #    family with at least five viruses; bars are 95% t confidence intervals.
    # 4. Panel c repeats the same ranking using only GC, only GC3, and the full
    #    59-number codon vector.
    print(figure_two(B, A))

    # Shows: The microsporidia screen: what the 80 host-less viruses sit closest to,
    # and the GC3 of those that land on a microsporidium. The hits are AT-rich and
    # mostly mitoviruses, whose replication compartment is the mitochondrion.
    # Methods: Fig3_microsporidia_screen.png
    # 1. Every virus whose GenBank record names no host was matched to the closest of
    #    the 109 cellular genomes by the same codon vector.
    # 2. Panel a counts what kind of genome each one landed on.
    # 3. Panel b compares the GC3 of the viruses that landed on a microsporidium with
    #    the rest, against the GC3 range of the 47 microsporidian genomes.
    print(figure_three(screen, cel, vir))
