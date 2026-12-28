#!/usr/bin/env python3
"""One row per read: repeat length next to 5mC on the same molecule.

Size comes twice: from TRGT (allele, repeat_bp) and from size_reads.py (status, size_bp).
Flanks are measured along the read, not the reference, because aligners clip one side
of a read that carries a long expansion.

A read without 5mC calls gets NA, never 0: in PacBio's C+m? tag a missing call is
unknown, not unmethylated. 6mA calls in the same tag are ignored.
"""
import argparse
import csv
import gzip
import sys
from collections import defaultdict

import pysam
from size_reads import Locus, primary

p = argparse.ArgumentParser()
for a in ("sample", "bam", "locus", "genome", "mods"):
    p.add_argument(f"--{a}", required=True)
p.add_argument("--spanning", help="TRGT spanning BAM; leave out for Nanopore, which TRGT does not read")
p.add_argument("--flank", type=int, default=1000)
p.add_argument("--high", type=float, default=0.8)
p.add_argument("--low", type=float, default=0.2)
a = p.parse_args()
L = Locus(a.locus, a.genome)

# TRGT's spanning BAM: sequence = left flank + repeat + right flank, FL = flank lengths
alleles = {}
if a.spanning:
    with pysam.AlignmentFile(a.spanning, check_sq=False) as f:
        for r in f.fetch(until_eof=True):
            left, right = r.get_tag("FL")
            alleles[r.query_name] = (r.get_tag("AL"), len(r.query_sequence) - left - right)

reads = {}
for r in primary(a.bam):
    seq = r.query_sequence.upper()
    status, left, right, motif = L.locate(seq)
    # CpGs with a 5mC value in the C+m tag; -1 if there is no C+m tag. An MM tag alone
    # proves nothing: it may hold only 6mA.
    tag = [t for t in (r.get_tag("MM") if r.has_tag("MM") else "").split(";") if t.startswith("C+m")]
    reads[r.query_name] = dict(
        len=len(seq), full=r.infer_read_length(), rev=r.is_reverse,
        off=r.cigartuples[0][1] if r.cigartuples[0][0] == 5 else 0,
        status=status, left=left, right=right, motif=motif,
        n5mc=tag[0].count(",") if tag else -1,
        passes=r.get_tag("np") if r.has_tag("np") else "NA",
        rq=round(r.get_tag("rq"), 5) if r.has_tag("rq") else "NA",
        clip=sum(n for op, n in r.cigartuples if op in (4, 5)))

WHERE = ("left", "right", "repeat")
calls = defaultdict(lambda: {w: [0, 0, 0] for w in WHERE})  # methylated, unmethylated, unsure
with gzip.open(a.mods, "rt") as f:
    for m in csv.DictReader(f, delimiter="\t"):
        r = reads.get(m["read_id"])
        if m["mod_code"] != "m" or r is None or r["status"] == "none":
            continue
        q = int(m["forward_read_position"])   # along the sequenced strand
        q = (r["full"] - 1 - q if r["rev"] else q) - r["off"]
        lo, hi = r["left"], r["right"]
        if lo is not None and lo - a.flank <= q < lo:
            where = "left"
        elif hi is not None and hi <= q < hi + a.flank:
            where = "right"
        elif lo is not None and hi is not None and lo <= q < hi:
            where = "repeat"
        else:
            continue
        prob = float(m["mod_qual"])
        calls[m["read_id"]][where][0 if prob >= a.high else 1 if prob <= a.low else 2] += 1


def frac(c):
    n = c[0] + c[1]
    return n, round(c[0] / n, 3) if n else "NA"


w = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
w.writerow(["sample", "locus", "read", "read_len", "spans", "allele", "repeat_bp", "repeat_units",
            "status", "size_bp", "motif_bp", "left_cpg", "left_meth", "right_cpg", "right_meth",
            "flank_cpg", "flank_meth", "repeat_cpg", "repeat_meth", "tag_5mc", "passes", "rq", "clipped_bp",
            "strand"])
for name, r in sorted(reads.items()):
    al, bp = alleles.get(name, ("NA", "NA"))
    size = "NA" if r["status"] == "none" else (r["len"] if r["right"] is None else r["right"]) - (r["left"] or 0)
    c = calls[name]
    flank = [x + y for x, y in zip(c["left"], c["right"])]
    w.writerow([a.sample, L.id, name, r["len"], int(name in alleles), al, bp,
                round(bp / L.unit, 1) if bp != "NA" else "NA", r["status"], size, r["motif"],
                *frac(c["left"]), *frac(c["right"]), *frac(flank), *frac(c["repeat"]),
                r["n5mc"], r["passes"], r["rq"], r["clip"], "-" if r["rev"] else "+"])
