#!/usr/bin/env python3
"""Size a repeat in every read by finding the unique sequence on each side of it.

The same code runs on PacBio and Nanopore reads, so a difference between platforms
cannot come from the software. Reads that enter the repeat but end inside it are kept
and labelled 'left' or 'right': their size is a lower bound, not a measurement.
"""
import argparse
import csv
import re
import sys

import pysam

COMP = str.maketrans("ACGTN", "TGCAN")
ANCHOR = 500      # bp next to the repeat. FXN sits inside an Alu (~300 bp), so a shorter anchor
                  # also matches other Alu copies nearby.
MAX_ERR = 0.25    # share of the anchor allowed to differ


def best_end(pattern, text):
    """Myers' bit-parallel search: (edit distance, end) of the best, first match."""
    m = len(pattern)
    mask, top = (1 << m) - 1, 1 << (m - 1)
    peq = {}
    for i, c in enumerate(pattern):
        peq[c] = peq.get(c, 0) | 1 << i
    pv, mv, score = mask, 0, m
    best, end = m, 0
    for j, c in enumerate(text, 1):
        eq = peq.get(c, 0)
        xv = eq | mv
        xh = (((eq & pv) + pv) ^ pv) | eq
        ph = mv | (~(xh | pv) & mask)
        mh = pv & xh
        if ph & top:
            score += 1
        elif mh & top:
            score -= 1
        ph = (ph << 1) & mask
        mh = (mh << 1) & mask
        pv = mh | (~(xv | ph) & mask)
        mv = ph & xv
        if score < best:
            best, end = score, j
    return best, end


class Locus:
    def __init__(self, bed, genome):
        chrom, start, end, info = open(bed).readline().rstrip("\n").split("\t")[:4]
        self.chrom, self.start, self.end = chrom, int(start), int(end)
        info = dict(kv.split("=", 1) for kv in info.split(";"))
        self.id = info["ID"]
        motifs = [m for m in info["MOTIFS"].split(",") if len(m) > 1]
        self.unit = len(motifs[0])   # FXN is listed as A,GAA: skip the single base
        self.motif = re.compile("|".join(sorted(map(re.escape, motifs), key=len, reverse=True)))
        with pysam.FastaFile(genome) as fa:
            self.left = fa.fetch(chrom, self.start - ANCHOR, self.start).upper()
            self.right = fa.fetch(chrom, self.end, self.end + ANCHOR).upper()

    def locate(self, seq):
        """(status, repeat start, repeat end, bp of recognisable motif) in reference orientation."""
        limit = MAX_ERR * ANCHOR
        d1, e1 = best_end(self.left, seq)
        d2, e2 = best_end(self.right[::-1], seq[::-1])
        a = e1 if d1 <= limit else None
        b = len(seq) - e2 if d2 <= limit else None
        if a is not None and b is not None and b < a:
            return "none", None, None, 0
        status = {(1, 1): "both", (1, 0): "left", (0, 1): "right", (0, 0): "none"}[a is not None, b is not None]
        if status == "none":
            return status, None, None, 0
        inside = seq[0 if a is None else a: len(seq) if b is None else b]
        return status, a, b, sum(len(m) for m in self.motif.findall(inside))


def primary(bam):
    with pysam.AlignmentFile(bam) as f:
        for r in f.fetch(until_eof=True):
            if not (r.is_unmapped or r.is_secondary or r.is_supplementary):
                yield r


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for x in ("bam", "locus", "genome", "sample", "platform"):
        p.add_argument(f"--{x}", required=True)
    o = p.parse_args()
    L = Locus(o.locus, o.genome)
    w = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    w.writerow(["sample", "platform", "locus", "read", "strand", "read_len", "status",
                "size_bp", "size_units", "motif_bp", "aligned_across"])
    for r in primary(o.bam):
        seq = r.query_sequence.upper()
        st, a, b, motif = L.locate(seq)
        bp = (len(seq) if b is None else b) - (a or 0) if st != "none" else "NA"
        w.writerow([o.sample, o.platform, L.id, r.query_name, "-" if r.is_reverse else "+", len(seq), st,
                    bp, round(bp / L.unit, 1) if bp != "NA" else "NA", motif,
                    int(r.reference_start <= L.start - ANCHOR and r.reference_end >= L.end + ANCHOR)])
