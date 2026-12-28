#!/usr/bin/env python3
"""Compare the pipeline's per-read table with the simulated truth."""
import sys

import pandas as pd

r = pd.read_csv(sys.argv[1], sep="\t").merge(pd.read_csv(sys.argv[2], sep="\t"), on=["sample", "read"], how="right")
h = r[r.units < 0]
assert h.spans.eq(0).all() and h.status.isin(["left", "right"]).all() and h.motif_bp.min() > 2000, "hidden expansion missed"
r = r[r.units > 0]
assert r.spans.eq(1).all(), "some reads were not genotyped"
assert (r.repeat_units - r.units).abs().max() <= 1, "wrong repeat size"
assert r.status.eq("both").all() and (r.size_bp - r.repeat_bp).abs().max() <= 6, "sizer disagrees with TRGT"
t = r[r.tagged == 1]
assert r[r.tagged == 0].flank_meth.isna().all(), "a read without 5mC calls was given a value"
assert (t.groupby(["sample", "units"]).flank_meth.mean() - t.groupby(["sample", "units"]).p_meth.mean()).abs().max() < 0.05
c = t[t.locus == "FMR1"]
assert (c.repeat_cpg - c.units).abs().max() <= 2, "CpGs inside the repeat were lost"
assert (c.groupby(["sample", "units"]).repeat_meth.mean() - c.groupby(["sample", "units"]).p_meth.mean()).abs().max() < 0.05
print(f"PASS: {len(r)} reads match the simulated sizes and methylation")
