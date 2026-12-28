#!/usr/bin/env python3
"""Simulate a small dataset with known repeat sizes and methylation."""
import csv
import os
import random
import subprocess
import sys

import pysam

random.seed(1)
out = sys.argv[1]
os.makedirs(out, exist_ok=True)
rnd = lambda n: "".join(random.choice("ACGT") for _ in range(n))
comp = str.maketrans("ACGT", "TGCA")
LOCI = {"FMR1": ("chrX", "CGG", 20), "HTT": ("chr4", "CAG", 19),
        "FXN": ("chr9", "GAA", 6),
        "C9ORF72": ("chr12", "GGCCCC", 3)}
flanks, fa, bed = {}, "", ""
for g, (c, m, n) in LOCI.items():
    L, R = rnd(8000) + "T", "T" + rnd(8000)
    flanks[g] = (L, R)
    fa += f">{c}\n{L}{m * n}{R}\n"
    bed += f"{c}\t{len(L)}\t{len(L) + len(m) * n}\tID={g};MOTIFS={'A,' if g == 'FXN' else ''}{m};STRUC=<{g}>\n"
open(f"{out}/toy.fa", "w").write(fa)
open(f"{out}/toy.bed", "w").write(bed)
pysam.faidx(f"{out}/toy.fa")

# sample, locus, karyotype, [(units, reads, P(CpG methylated))]
SAMPLES = [("premutation", "FMR1", "XX", [(23, 20, 0.02), (73, 20, 0.95)]),
           ("full_male", "FMR1", "XY", [(900, 20, 0.95)]),
           ("htt", "HTT", "XX", [(17, 300, 0.5), (70, 300, 0.5)]),
           ("fxn", "FXN", "XX", [(9, 20, 0.5), (800, 20, 0.5)]),
           # every read of the expanded copy ends inside the repeat
           ("hidden", "C9ORF72", "XX", [(2, 30, 0.02), (-400, 6, 0.02)])]
sheet = csv.writer(open(f"{out}/samples.tsv", "w"), delimiter="\t", lineterminator="\n")
sheet.writerow(["sample", "coriell", "locus", "karyotype", "bam"])
truth = csv.writer(open(f"{out}/truth.tsv", "w"), delimiter="\t", lineterminator="\n")
truth.writerow(["sample", "read", "units", "p_meth", "tagged"])
for s, g, k, alleles in SAMPLES:
    L, R = flanks[g]
    fq = open(f"{out}/{s}.fq", "w")
    for ai, (units, n, pm) in enumerate(alleles):
        for i in range(n):
            seq = L[-random.randint(1800, 2500):] + LOCI[g][1] * abs(units)
            if units > 0:
                seq += R[:random.randint(1800, 2500)]
            if i % 2:
                seq = seq[::-1].translate(comp)
            name, tagged = f"m0/{ai}{i:04d}/ccs", i != 0  # first read of each allele has only 6mA
            mm, ml, skip = "MM:Z:A+a.,0;", [10], 0
            if tagged:
                deltas = []
                for j, b in enumerate(seq):
                    if b == "C":
                        if seq[j + 1:j + 2] == "G":
                            deltas.append(skip); skip = 0
                            ml.append(random.randint(230, 255) if random.random() < pm else random.randint(0, 25))
                        else:
                            skip += 1
                mm += "C+m?," + ",".join(map(str, deltas)) + ";"
            if s == "hidden" and units < 0:
                truth.writerow([s, name, units, pm, int(tagged)])
                fq.write(f"@{name}\t{mm}\tML:B:C,{','.join(map(str, ml))}\trq:f:0.99\tnp:i:5\n{seq}\n+\n{'I' * len(seq)}\n")
                continue
            fq.write(f"@{name}\t{mm}\tML:B:C,{','.join(map(str, ml))}\trq:f:0.999\tnp:i:12\n{seq}\n+\n{'I' * len(seq)}\n")
            truth.writerow([s, name, units, pm, int(tagged)])
    fq.close()
    subprocess.run(f"minimap2 -a -Y -y -x map-hifi -R '@RG\\tID:{s}\\tSM:{s}' {out}/toy.fa {out}/{s}.fq 2>/dev/null"
                   f" | samtools sort -o {out}/{s}.bam - 2>/dev/null && samtools index {out}/{s}.bam", shell=True, check=True)
    os.remove(f"{out}/{s}.fq")
    sheet.writerow([s, s, g, k, f"{s}.bam"])
