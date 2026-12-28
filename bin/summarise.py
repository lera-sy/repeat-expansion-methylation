#!/usr/bin/env python3
"""Stack the per-read tables and summarise each allele."""
import sys

import pandas as pd

d = pd.concat([pd.read_csv(f, sep="\t") for f in sorted(sys.argv[1:])], ignore_index=True)
d.to_csv("per_read.tsv", sep="\t", index=False, na_rep="NA")

out = []
for (sample, locus), s in d.groupby(["sample", "locus"]):
    spanning = s[s.spans == 1]
    longest = spanning.groupby("allele").repeat_bp.median().max() if len(spanning) else 0
    # Reads that end inside a repeat clearly longer than any allele TRGT called:
    # evidence of an expansion that the genotype misses.
    hidden = s[s.status.isin(["left", "right"]) & (s.motif_bp >= max(150, 1.5 * longest))
               & (s.motif_bp >= 0.6 * s.size_bp)]   # drops unresolved multi-copy reads
    for allele, g in spanning.groupby("allele"):
        both = g[g.status == "both"]
        out.append(dict(
            sample=sample, locus=locus, allele=int(allele), reads=len(g),
            bp_median=g.repeat_bp.median(), sizer_bp_median=both.size_bp.median(),
            units_median=g.repeat_units.median(), units_min=g.repeat_units.min(),
            units_max=g.repeat_units.max(), passes_median=g.passes.median(),
            has_5mc_values=int((g.tag_5mc > 0).sum()),
            left_meth=round(g.left_meth.mean(), 3), right_meth=round(g.right_meth.mean(), 3),
            flank_meth=round(g.flank_meth.mean(), 3), repeat_meth=round(g.repeat_meth.mean(), 3),
            sample_reads=len(s), sample_not_spanning=int((s.spans == 0).sum()),
            hidden_expansion_reads=len(hidden),
            hidden_longest_bp=int(hidden.size_bp.max()) if len(hidden) else 0))
pd.DataFrame(out).to_csv("per_allele.tsv", sep="\t", index=False, na_rep="NA")
