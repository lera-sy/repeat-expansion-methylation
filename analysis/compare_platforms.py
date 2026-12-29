#!/usr/bin/env python3
"""Every number and figure in the README, from the per-read tables in data/.

    python analysis/compare_platforms.py        -> docs/results.md, docs/*.png
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, wilcoxon

ROOT = Path(__file__).resolve().parent.parent
DATA, DOCS = ROOT / "data", ROOT / "docs"
BLUE, ORANGE, GREY = "#0072B2", "#D55E00", "#8A8A8A"
MIN_CPG = 10                    # confident CpG calls within 1 kb of the repeat = "usable"
LONG = 900                      # bp; "expanded" in the PacBio-only comparison
SETTINGS = ["original", "v3.3 default", "v3.3 large", "v3.6 default", "v3.6 large"]


def wilson(k, n, z=1.96):
    p, d = k / n, 1 + z * z / n
    mid, half = (p + z * z / (2 * n)) / d, z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return p, mid - half, mid + half


def load():
    pb = pd.read_csv(DATA / "pacbio_per_read.tsv.gz", sep="\t")
    pb["cell"] = pb["sample"].str.extract(r"^(\w\w\d+)")[0]
    pb["has_5mc"] = pb.tag_5mc > 0
    ont = pd.read_csv(DATA / "ont_sizes_original_basecalls.tsv", sep="\t")
    ont = ont.rename(columns={"sample": "cell", "size_bp": "size original", "status": "status original",
                              "motif_bp": "motif original"})
    ont = ont[["read", "cell", "locus", "strand", "size original", "status original", "motif original"]]
    for name, f in {"v3.3 default": "v3.3_chunk10000", "v3.3 large": "v3.3_chunk80000",
                    "v3.6 default": "v3.6_chunk10000", "v3.6 large": "v3.6_chunk80000"}.items():
        d = pd.read_csv(DATA / f"ont_{f}.tsv", sep="\t")
        keep = {"size_bp": "size", "status": "status", "motif_bp": "motif"}
        if "flank_meth" in d:
            keep |= {"flank_cpg": "cpg", "flank_meth": "meth"}
        ont = ont.merge(d[["read", *keep]].rename(columns={k: f"{v} {name}" for k, v in keep.items()}), on="read")

    # Copy each Nanopore read comes from, by its size in the original basecalls. A read that
    # ends early counts as expanded only if most of what follows the anchor is repeat.
    size, status = ont["size original"], ont["status original"]
    long_cut = ont.cell.map({"NA15850": 0, "NA16215": 200, "NA03697": 200, "NA06905": 150, "NA05131": 150, "NA04026": 150})
    purity = pd.concat([ont[f"motif {s}"] / ont[f"size {s}"].where(ont[f"size {s}"] > 0)
                        for s in ("original", "v3.3 default", "v3.6 default")], axis=1).max(axis=1)
    ont["copy"] = None
    ont.loc[(status == "both") & (size < long_cut), "copy"] = "normal"
    ont.loc[(status == "both") & (size >= long_cut), "copy"] = "expanded"
    ont.loc[status.isin(["left", "right"]) & (size >= long_cut) & (purity >= 0.6), "copy"] = "expanded"
    ont["usable"] = ont["cpg v3.3 default"] >= MIN_CPG

    # PacBio median size of the same copy = reference for the Nanopore sizes
    ref = {}
    for cell, lo, hi, name in (("NA15850", 0, 2600, "a"), ("NA15850", 2600, 1e9, "b"), ("NA16215", 1000, 1e9, ""),
                               ("NA06905", 150, 1e9, ""), ("NA03697", 200, 1e9, "")):
        s = pb[(pb.cell == cell) & (pb.spans == 1)]
        if cell == "NA15850":      # both copies are expanded; use TRGT's allele
            s = s[s.allele == (0 if name == "a" else 1)]
        else:
            s = s[s.repeat_bp >= lo]
        ref[cell + name] = s.repeat_bp.median()
    key = ont.cell.where(ont.cell != "NA15850", "NA15850" + np.where(size >= 2500, "b", "a"))
    ont["reference"] = key.map(ref).where((ont["copy"] == "expanded") & (status == "both"))
    for s in SETTINGS:
        ont[f"error {s}"] = 100 * (ont[f"size {s}"].where(ont[f"status {s}"] == "both") / ont.reference - 1)
    return pb, ont


def permutation(x, y, n=20000, seed=1):
    rng, z, d = np.random.default_rng(seed), np.r_[x, y], abs(x.mean() - y.mean())
    hits = 0
    for _ in range(n):
        rng.shuffle(z)
        hits += abs(z[:len(x)].mean() - z[len(x):].mean()) >= d - 1e-12
    return (hits + 1) / (n + 1)


def report(pb, ont):
    out = ["# Results", "", "Written by `analysis/compare_platforms.py`. Do not edit by hand.", ""]

    def table(title, df):
        head = [str(c) for c in df.columns]
        out.extend([f"## {title}", "", "| " + " | ".join(head) + " |", "|" + "---|" * len(head)])
        out.extend("| " + " | ".join(str(v) for v in r) + " |" for r in df.itertuples(index=False))
        out.append("")

    bins = [("1-2", 1, 2), ("3-4", 3, 4), ("5-7", 5, 7), ("8 or more", 8, 10**6)]
    rows = []
    for name, a, b in bins:
        d = pb[pb.passes.between(a, b)]
        rows.append({"passes": name, "reads": len(d), "with 5mC values": int(d.has_5mc.sum()), "%": round(100 * d.has_5mc.mean(), 1)})
    table("PacBio: 5mC values by sequencing passes (all reads)", pd.DataFrame(rows))

    rows = []
    span = pb[pb.spans == 1]
    for locus in ("DMPK", "FMR1", "RFC1", "FXN"):
        d = span[(span.locus == locus) & (span.repeat_bp >= LONG)]
        hifi = d[(d.passes >= 3) & (d.rq >= 0.99)]
        rows.append({"locus": locus, "reads": len(d), "median passes": int(d.passes.median()), "Q20 and 3+ passes": len(hifi),
                     "with 5mC values": int(d.has_5mc.sum()), "% with 5mC": round(100 * d.has_5mc.mean()),
                     "Q20, 3+ passes and 5mC": int(hifi.has_5mc.sum())})
    table(f"PacBio: reads from copies with a repeat of {LONG} bp or longer", pd.DataFrame(rows))

    fxn_o = ont[(ont.locus == "FXN") & (ont["copy"] == "expanded")]
    fxn_p = span[span.cell.isin(["NA15850", "NA16215"]) & (span.repeat_bp >= 200)]
    k = [(fxn_p.flank_cpg >= MIN_CPG).sum(), fxn_o.usable.sum()]
    n = [len(fxn_p), len(fxn_o)]
    p = fisher_exact([[k[0], n[0] - k[0]], [k[1], n[1] - k[1]]])[1]
    table("FXN expanded copies in NA15850 and NA16215: usable methylation", pd.DataFrame(
        {"platform": ["PacBio", "Nanopore"], "reads": n, "usable": k, "%": [round(100 * a / b) for a, b in zip(k, n)]}))
    out += [f"Usable: at least {MIN_CPG} confident CpG calls within 1 kb of the repeat. Fisher's exact test over reads, p = {p:.1e}.", ""]

    rows = []
    for cell, copy, lo in (("NA06905", "normal", 0), ("NA06905", "expanded", 150), ("NA03697", "normal", 0),
                           ("NA03697", "expanded", 200), ("NA15850", "expanded", 0)):
        hi = lo if copy == "expanded" else {"NA06905": 150, "NA03697": 200}[cell]
        a = span[(span.cell == cell) & (span.flank_cpg >= MIN_CPG) & ((span.repeat_bp >= hi) if copy == "expanded" else (span.repeat_bp < hi))]
        b = ont[(ont.cell == cell) & (ont["copy"] == copy) & ont.usable]
        m = {s: b[b.strand == s]["meth v3.3 default"] for s in "+-"}
        m8 = {s: b[b.strand == s]["meth v3.3 large"] for s in "+-"}
        rows.append({"cell line": cell, "locus": b.locus.iloc[0], "copy": copy, "PacBio": f"{a.flank_meth.mean():.2f} (n={len(a)})",
                     "Nanopore +": f"{m['+'].mean():.2f} (n={len(m['+'])})", "Nanopore -": f"{m['-'].mean():.2f} (n={len(m['-'])})",
                     "p, + vs -": f"{permutation(m['+'].to_numpy(), m['-'].to_numpy()):.3f}",
                     "large chunks +": f"{m8['+'].mean():.2f}", "large chunks -": f"{m8['-'].mean():.2f}"})
    table("Mean methylation within 1 kb of the repeat", pd.DataFrame(rows))
    out += ["p: permutation test over reads, not corrected for the number of rows.", ""]

    rows = []
    d = ont[ont.reference.notna()]
    for (locus, strand), g in d.groupby(["locus", "strand"]):
        rows.append({"locus": locus, "strand": strand, "reads": len(g)} |
                    {s: f"{g[f'error {s}'].median():+.0f}% ({(g[f'error {s}'].abs() > 20).sum()})" for s in SETTINGS})
    table("Nanopore repeat size against PacBio: median error (reads more than 20% off)", pd.DataFrame(rows))
    f = d[(d.locus == "FXN")]
    for model in ("v3.3", "v3.6"):
        for s in "+-":
            g = f[f.strand == s]
            p = wilcoxon(g[f"error {model} default"].abs(), g[f"error {model} large"].abs()).pvalue
            out.append(f"- FXN, {model}, strand {s}: default vs large chunks, paired Wilcoxon on absolute error, p = {p:.3f} (n = {len(g)})")
    out.append("")

    rows = []
    for cell in ("ND11494", "ND14442"):
        g = pb[pb.cell == cell]
        h = g[g.status.isin(["left", "right"]) & (g.motif_bp >= 150) & (g.motif_bp >= 0.6 * g.size_bp)]
        rows.append({"cell line": cell, "reads": len(g), "TRGT median units, by allele": " / ".join(
            f"{v:.0f}" for v in g[g.spans == 1].groupby("allele").repeat_units.median()),
            "reads ending inside an expansion": len(h), "longest, bp (lower bound)": int(h.size_bp.max()) if len(h) else "-"})
    table("C9orf72 carriers: what the genotype says and what the reads hold", pd.DataFrame(rows))
    (DOCS / "results.md").write_text("\n".join(out))


def style():
    plt.rcParams.update({
        "font.family": "sans-serif", "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "legend.fontsize": 8,
        "xtick.labelsize": 8, "ytick.labelsize": 8, "axes.spines.top": False, "axes.spines.right": False,
        "axes.titlelocation": "left", "legend.frameon": False, "savefig.dpi": 300, "figure.dpi": 150})


def dot(ax, x, k, n, color, marker, label=None, face=None):
    p, lo, hi = (100 * v for v in wilson(k, n))
    ax.errorbar(x, p, yerr=[[max(p - lo, 0)], [max(hi - p, 0)]], fmt=marker, ms=6, color=color,
                mfc=face or color, lw=1.2, label=label, zorder=3)


def figure_recovery(pb, ont):
    fig, ax = plt.subplots(1, 2, figsize=(7.0, 3.3), width_ratios=[1.75, 1], layout="constrained")
    span = pb[pb.spans == 1]
    loci = ["DMPK", "FMR1", "RFC1", "FXN"]
    ticks = []
    for i, locus in enumerate(loci):
        d = span[span.locus == locus]
        d = d[d["sample"].isin(d[d.repeat_bp >= LONG]["sample"])]
        a, b = d[d.repeat_bp < 300], d[d.repeat_bp >= LONG]
        if len(a) and locus != "FMR1":
            dot(ax[0], i - .14, a.has_5mc.sum(), len(a), GREY, "s", "normal copy" if i == 0 else None, "white")
        dot(ax[0], i + .14, b.has_5mc.sum(), len(b), BLUE, "o", f"expanded copy (≥{LONG} bp)" if i == 0 else None)
        ticks.append(f"{locus}\n" + (f"{len(a)} vs {len(b)}" if len(a) and locus != "FMR1" else f"{len(b)}"))
    ax[0].set_xticks(range(4), ticks)
    ax[0].set(ylim=(-4, 104), xlim=(-.5, 3.5), xlabel="Repeat, and number of reads", ylabel="Reads with methylation values (%)",
              title="PacBio loses methylation on expanded\nFXN and RFC1, not DMPK")
    ax[0].legend(loc="lower left", handletextpad=.3)
    p = span[span.cell.isin(["NA15850", "NA16215"]) & (span.repeat_bp >= 200)]
    o = ont[(ont.locus == "FXN") & (ont["copy"] == "expanded")]
    dot(ax[1], 0, (p.flank_cpg >= MIN_CPG).sum(), len(p), BLUE, "o")
    dot(ax[1], 1, o.usable.sum(), len(o), ORANGE, "D")
    ax[1].set_xticks([0, 1], [f"PacBio\n{len(p)}", f"Nanopore\n{len(o)}"])
    ax[1].set(ylim=(-4, 104), xlim=(-.5, 1.5), xlabel="Platform, and number of reads", ylabel=f"Reads with ≥{MIN_CPG} CpG calls\nnear the repeat (%)",
              title="Nanopore recovers it for\nexpanded FXN, same 2 cell lines")
    for a in ax:
        a.yaxis.grid(True, color="#E6E6E6", lw=.6)
        a.set_axisbelow(True)
    return fig


def figure_size(ont):
    fig, axes = plt.subplots(2, 2, figsize=(7.0, 5.0), sharex=True, sharey=True, layout="constrained")
    names = ["original", "v3.3\ndefault", "v3.3\nlarge", "v3.6\ndefault", "v3.6\nlarge"]
    d = ont[ont.reference.notna()]
    for r, (cells, text) in enumerate(((["NA15850", "NA16215"], "FXN, 1.9–3.2 kb"), (["NA06905"], "FMR1, 0.24 kb"))):
        for c, s in enumerate("+-"):
            ax, g = axes[r, c], d[d.cell.isin(cells) & (d.strand == s)]
            y = g[[f"error {k}" for k in SETTINGS]].to_numpy()
            order = np.argsort(np.argsort(y[:, 0]))
            x = np.arange(5) + ((order - (len(g) - 1) / 2) / max(len(g) - 1, 1) * .42)[:, None]
            ax.axhline(0, color="#6B6B6B", lw=.8, zorder=1)
            col = [GREY, ORANGE, BLUE, ORANGE, BLUE]
            for i in range(5):
                ax.scatter(x[:, i], y[:, i], s=15, color=col[i], marker="soDoD"[i], alpha=.75, lw=0, zorder=3)
                ax.plot([i - .33, i + .33], [np.median(y[:, i])] * 2, color="black", lw=2, zorder=4)
            ax.set_title(f"{text}, {'+' if s == '+' else '−'} strand ({len(g)} reads)")
            ax.set_xticks(range(5), names)
            ax.set(ylim=(-100, 40), yticks=[-100, -75, -50, -25, 0, 25])
            ax.yaxis.grid(True, color="#E6E6E6", lw=.6)
            ax.set_axisbelow(True)
    fig.supylabel("Repeat size compared with PacBio (%)", fontsize=9)
    return fig


if __name__ == "__main__":
    DOCS.mkdir(exist_ok=True)
    style()
    pb, ont = load()
    report(pb, ont)
    for name, fig in (("methylation_recovery", figure_recovery(pb, ont)), ("size_by_basecaller", figure_size(ont))):
        fig.savefig(DOCS / f"{name}.png")
        plt.close(fig)
