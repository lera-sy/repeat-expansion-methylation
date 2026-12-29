#!/usr/bin/env python3
"""Size every catalog repeat in one assembled haplotype.

The 10 kb on each side of a repeat are mapped to the haplotype. The stretch between them is then
measured by the same code that sizes reads, so contigs, references and reads are comparable.

status: found      measured
        split      both sides are there, but not together on one contig
        absent     at least one side is missing (expected for X loci on a father's haplotype of a son)
        unclear    both sides together, but the sequence next to the repeat does not match
next_best: matching bases of the runner-up place, as a share of the chosen one. Close to 1 means
           the locus has near-identical copies and may have been measured at the wrong one.
"""
import argparse
import csv
import subprocess
import sys
import tempfile
from collections import defaultdict

import pysam

from size_reads import COMP, Locus

FLANK, KEEP, MAX_GAP = 10_000, 2_000, 60_000


def hits(fasta, flanks, threads):
    cmd = ["minimap2", "-c", "-x", "asm20", "-N", "20", "-p", "0.5", "-t", str(threads), fasta, flanks]
    out = defaultdict(list)
    for line in subprocess.run(cmd, stdout=subprocess.PIPE, text=True, check=True).stdout.splitlines():
        f = line.split("\t")
        q, qs, qe, strand, contig, ts, te, match = f[0], int(f[2]), int(f[3]), f[4], f[5], int(f[7]), int(f[8]), int(f[9])
        side = q[-1]
        # the hit has to reach the repeat, and be long enough to be more than a shared repeat element
        if match >= 3000 and (qe > FLANK - 1000 if side == "L" else qs < 1000):
            out[q].append((contig, strand, ts, te, match))
    return out


def pairs(left, right):
    for c, s, a0, a1, m in left:
        for c2, s2, b0, b1, m2 in right:
            gap = b0 - a1 if s == "+" else a0 - b1
            if c == c2 and s == s2 and -3000 <= gap <= MAX_GAP:
                inner = (a1, b0) if s == "+" else (b1, a0)
                yield m + m2, c, s, min(inner) - KEEP, max(inner) + KEEP


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for x in ("fasta", "catalog", "genome", "sample", "source"):
        p.add_argument(f"--{x}", required=True)
    p.add_argument("--threads", type=int, default=4)
    o = p.parse_args()

    loci = []
    with tempfile.TemporaryDirectory() as tmp:
        with pysam.FastaFile(o.genome) as g, open(f"{tmp}/flanks.fa", "w") as fa:
            for n, line in enumerate(x for x in open(o.catalog) if x.strip() and not x.startswith("#")):
                with open(f"{tmp}/one.bed", "w") as f:
                    f.write(line)
                L = Locus(f"{tmp}/one.bed", o.genome)
                loci.append(L)
                fa.write(f">{n}L\n{g.fetch(L.chrom, L.start - FLANK, L.start)}\n")
                fa.write(f">{n}R\n{g.fetch(L.chrom, L.end, L.end + FLANK)}\n")
        found = hits(o.fasta, f"{tmp}/flanks.fa", o.threads)

    w = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    w.writerow(["sample", "source", "locus", "chrom", "status", "size_bp", "size_units", "motif_bp", "contig", "position", "next_best"])
    with pysam.FastaFile(o.fasta) as asm:
        for n, L in enumerate(loci):
            left, right = found[f"{n}L"], found[f"{n}R"]
            best = sorted(pairs(left, right), reverse=True)
            row = ["NA"] * 6
            status = "absent" if not (left and right) else "split"
            if best:
                _, contig, strand, a, b = best[0]
                a = max(a, 0)
                seq = asm.fetch(contig, a, b).upper()
                if strand == "-":
                    seq = seq.translate(COMP)[::-1]
                st, i, j, motif = L.locate(seq)
                status = "found" if st == "both" else "unclear"
                rival = next((m for m, c, s, x, y in best[1:] if c != contig or y < a or x > b), 0)
                row[3:] = [contig, a, round(rival / best[0][0], 3)]
                if st == "both":
                    row[:3] = [j - i, round((j - i) / L.unit, 1), motif]
            w.writerow([o.sample, o.source, L.id, L.chrom, status, *row])
