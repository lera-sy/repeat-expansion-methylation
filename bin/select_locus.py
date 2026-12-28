#!/usr/bin/env python3
"""Print the one TRGT catalog row whose ID matches a gene (case-insensitive)."""
import sys

catalog, wanted = sys.argv[1:3]
rows = {}
for line in open(catalog):
    if line.strip() and not line.startswith("#"):
        info = dict(kv.split("=", 1) for kv in line.rstrip("\n").split("\t")[3].split(";"))
        rows[info["ID"]] = line.rstrip("\n")
hits = [i for i in rows if i.upper() == wanted.upper()]
if not hits:  # some catalogs name loci like FTDALS1_C9orf72
    hits = [i for i in rows if wanted.upper() in i.upper().replace("-", "_").split("_")]
if len(hits) != 1:
    sys.exit(f"{wanted}: expected one catalog row, found {hits}. Catalog IDs: {', '.join(rows)}")
print(rows[hits[0]])
