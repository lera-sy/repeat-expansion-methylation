#!/usr/bin/env python3
"""Healthy controls: do reads, assemblies and published haplotypes give the same repeat sizes?

    python analysis/controls.py        -> docs/controls.md, docs/controls.png
"""
import gzip
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
DATA, DOCS = ROOT / "data" / "controls", ROOT / "docs"
BLUE, ORANGE, GREY = "#0072B2", "#D55E00", "#8A8A8A"
MODES = {"trio": "trio", "hic": "Hi-C", "hifi_only": "HiFi-only"}
PATIENT_LOCI = ["AR", "ATN1", "ATXN1", "ATXN3", "C9ORF72", "DMPK", "FMR1", "FXN", "HTT", "PABPN1", "RFC1"]


def load():
    rows = []
    for sample in ("HG002", "KSA001"):
        contigs = pd.read_csv(DATA / f"{sample}.contigs.tsv.gz", sep="\t")
        reads = pd.read_csv(DATA / f"{sample}.reads.tsv.gz", sep="\t")
        trgt = {}
        for line in gzip.open(DATA / f"{sample}.trgt.vcf.gz", "rt"):
            if line[0] != "#":
                f = line.rstrip("\n").split("\t")
                name = dict(x.split("=", 1) for x in f[7].split(";"))["TRID"]
                call = dict(zip(f[8].split(":"), f[9].split(":")))
                trgt[name] = sorted(int(x) for x in call["AL"].split(",") if x != ".")
        for locus, g in contigs.groupby("locus"):
            r = {"sample": sample, "locus": locus, "chrom": g.chrom.iloc[0], "trgt": trgt[locus]}
            for name, a, b in [("ref", "reference.maternal", "reference.paternal"),
                               *((m, f"assembly.{m}.hap1", f"assembly.{m}.hap2") for m in MODES)]:
                x = g[g.source.isin([a, b]) & (g.status == "found")]
                r[name] = sorted(x.size_bp.astype(int))
            s = reads[(reads.locus == locus) & (reads.status == "both")]
            r["reads"] = sorted(s.size_bp.astype(int))
            r["copies"] = g.next_best.max() > 0.9       # a near-identical copy of the locus exists elsewhere
            rows.append(r)
    d = pd.DataFrame(rows)
    alleles = np.where((d["sample"] == "HG002") & (d.chrom == "chrX"), 1, 2)     # HG002 is male
    return d, d[d.ref.str.len() == alleles].copy()


def two_alleles_in_reads(r, need=5, near=2):
    """Both TRGT alleles differ, and each has at least `need` reads within `near` bp."""
    return len(r.trgt) == 2 and r.trgt[1] - r.trgt[0] > 2 * near and all(
        sum(abs(x - a) <= near for x in r.reads) >= need for a in r.trgt)


def lost(r, mode):
    a = getattr(r, mode)
    return len(a) == 2 and a[1] - a[0] <= 2


def report(everything, d):
    out = ["# Healthy controls", "", "Written by `analysis/controls.py`. Do not edit by hand.", ""]

    def table(title, rows):
        out.extend([f"## {title}", "", "| " + " | ".join(rows[0]) + " |", "|" + "---|" * len(rows[0])])
        out.extend("| " + " | ".join(str(v) for v in r.values()) + " |" for r in rows)
        out.append("")

    left_out = everything[~everything.index.isin(d.index)]
    out += [f"{everything.locus.nunique()} catalog loci. Left out, because the published haplotypes could not be measured: "
            + ", ".join(f"{r.locus} ({r.sample})" for r in left_out.itertuples()) + ".", ""]
    rows = []
    for m, label in {"trgt": "TRGT on the reads", **{k: f"hifiasm, {v}" for k, v in MODES.items()}}.items():
        for sample, g in d.groupby("sample"):
            g = g[g[m].str.len() == g.ref.str.len()]
            e = np.concatenate([np.abs(np.array(a) - np.array(b)) for a, b in zip(g[m], g.ref)])
            rows.append({"source": label, "person": sample, "loci": len(g), "alleles": len(e), "same length": (e == 0).sum(),
                         "within 1 bp": (e <= 1).sum(), "largest difference, bp": e.max()})
    table("Repeat length against the published haplotypes", rows)

    rows = []
    for sample, g in d.groupby("sample"):
        e = np.array([min(abs(x - a) for a in r.ref) for r in g.itertuples() for x in r.reads])
        rows.append({"person": sample, "spanning reads": len(e), "exact": f"{100 * (e == 0).mean():.0f}%",
                     "within 3 bp": f"{100 * (e <= 3).mean():.0f}%"})
    table("Single reads (bin/size_reads.py) against the nearest published allele", rows)

    het = d[[two_alleles_in_reads(r) for r in d.itertuples()]]
    rows = [{"person": s, "assembly": v, "repeats with two alleles in the reads": sum(len(getattr(r, m)) == 2 for r in g.itertuples()),
             "both haplotypes got the same allele": sum(lost(r, m) for r in g.itertuples()),
             "which": ", ".join(r.locus for r in g.itertuples() if lost(r, m))}
            for s, g in het.groupby("sample") for m, v in MODES.items()]
    table("Alleles missing from the assemblies", rows)
    out += ["Two alleles in the reads: the TRGT alleles differ by more than 4 bp, and each has at least 5 spanning reads within 2 bp. "
            "Only repeats measured on both haplotypes of that assembly are counted.", ""]

    rows = []
    for r in d.itertuples():
        if any(getattr(r, m) != r.ref for m in ("trgt", *MODES)):
            show = lambda a: " / ".join(map(str, a))
            rows.append({"person": r.sample, "locus": r.locus + (" (*)" if r.copies else ""), "published": show(r.ref), "TRGT": show(r.trgt),
                         **{v: show(getattr(r, m)) for m, v in MODES.items()},
                         "most common read sizes (reads)": ", ".join(f"{k} ({n})" for k, n in Counter(r.reads).most_common(4))})
    table("Every disagreement, in bp", rows)
    out += ["(*) a near-identical copy of this locus exists elsewhere in the genome, so reads or contigs may belong to the copy.", ""]
    table("The patients' genes in the two controls, in bp", [
        {"locus": l, **{s: " / ".join(map(str, d[(d.locus == l) & (d["sample"] == s)].ref.iloc[0])) for s in ("HG002", "KSA001")}} for l in PATIENT_LOCI])
    (DOCS / "controls.md").write_text("\n".join(out))
    return het


def figure(d, het):
    plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "legend.fontsize": 8, "xtick.labelsize": 8,
                         "ytick.labelsize": 8, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.titlelocation": "left", "legend.frameon": False, "savefig.dpi": 300})
    fig, ax = plt.subplots(1, 2, figsize=(7.0, 5.2), width_ratios=[1, 1.45], layout="constrained")
    ax[0].plot([9, 900], [9, 900], color="#6B6B6B", lw=.8, zorder=1)
    for s, c, k in (("HG002", BLUE, "o"), ("KSA001", ORANGE, "D")):
        p = np.array([(a, b) for r in d[d["sample"] == s].itertuples() if len(r.ref) == len(r.trgt) for a, b in zip(r.ref, r.trgt)])
        ax[0].scatter(p[:, 0], p[:, 1], s=20, facecolors="none", edgecolors=c, marker=k, lw=.9, label=f"{s}, {len(p)} alleles", zorder=3)
    ticks = [10, 30, 100, 300]
    ax[0].set(xscale="log", yscale="log", xlim=(9, 900), ylim=(9, 900), xlabel="Repeat length, published haplotypes (bp)",
              ylabel="Repeat length, TRGT on reads (bp)", title="Reads agree with the\npublished haplotypes")
    for axis in (ax[0].xaxis, ax[0].yaxis):
        axis.set_major_locator(matplotlib.ticker.FixedLocator(ticks))
        axis.set_major_formatter(matplotlib.ticker.FixedFormatter([str(t) for t in ticks]))
        axis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax[0].legend(loc="upper left", handletextpad=.2)

    show = [r for r in het.itertuples() if lost(r, "trio") or lost(r, "hic")]
    show.sort(key=lambda r: (r.sample, r.locus), reverse=True)
    for y, r in enumerate(show):
        base = r.trgt[0]
        n = Counter(r.reads)
        for size, k in n.items():
            if -8 <= size - base <= 30:
                ax[1].scatter([size - base] * k, y + .08 + np.arange(k) * .028, s=5, color=GREY, lw=0, zorder=2)
        for m, c, k, off in (("trio", BLUE, "o", -.08), ("hic", ORANGE, "D", -.32)):
            for size, times in Counter(getattr(r, m)).items():
                ax[1].scatter(size - base, y + off, s=26, color=c, marker=k, lw=0, zorder=3)
                if times == 2:
                    ax[1].annotate("×2", (size - base, y + off), xytext=(5, 0), textcoords="offset points", va="center", fontsize=8)
        ax[1].axhline(y - .48, color="#E6E6E6", lw=.6, zorder=0)
    ax[1].set_yticks(range(len(show)), [f"{r.locus}\n{r.sample}" for r in show])
    ax[1].set(ylim=(-.52, len(show) - .4), xlim=(-8, 30), xlabel="Length compared with the shorter allele (bp)",
              title="At some repeats, hifiasm puts the same\nallele on both haplotypes (×2)")
    handles = [plt.Line2D([], [], ls="", marker=k, color=c, ms=s, label=t) for k, c, s, t in
               (("o", GREY, 3, "one read"), ("o", BLUE, 5, "trio haplotype"), ("D", ORANGE, 5, "Hi-C haplotype"))]
    fig.legend(handles=handles, loc="outside lower right", ncols=3, handletextpad=.2, columnspacing=1.2)
    return fig


if __name__ == "__main__":
    everything, d = load()
    fig = figure(d, report(everything, d))
    fig.savefig(DOCS / "controls.png")
