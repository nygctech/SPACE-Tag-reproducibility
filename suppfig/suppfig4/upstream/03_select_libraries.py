#!/usr/bin/env python3
"""Library set per mark: the HCl-before library plus the three HCl-after libraries of the same mark with the most
in-tissue fragments (step 02). The choice uses only library depth and is made before any counting in peaks.
depth_target = the smallest in-tissue depth of the four; step 05 subsamples every library of the mark to it.

usage: python3 03_select_libraries.py libraries.tsv selection.tsv
  libraries.tsv  tab-separated, header: library mark hcl in_tissue_fragments  (hcl = before | after; one row per
                 candidate library, in_tissue_fragments = the number printed by step 02)
  selection.tsv  tab-separated, header: mark library hcl in_tissue_fragments depth_target
                 (per mark: the HCl-before library, then the three HCl-after libraries, deepest first)
Python 3 standard library only.
"""
import csv, sys, collections

src, out = sys.argv[1], sys.argv[2]
by = collections.defaultdict(list)
for r in csv.DictReader(open(src), delimiter="\t"):
    by[r["mark"]].append((int(r["in_tissue_fragments"]), r["library"], r["hcl"]))
with open(out, "w") as o:
    o.write("mark\tlibrary\thcl\tin_tissue_fragments\tdepth_target\n")
    for mark, v in by.items():
        new = [(n, l, h) for n, l, h in v if h == "before"]
        assert len(new) == 1, f"{mark}: expected one HCl-before library, found {len(new)}"
        old = [(n, l, h) for n, l, h in sorted(v, reverse=True) if h == "after"][:3]
        sel = new + old
        N = min(n for n, _, _ in sel)
        for n, l, h in sel:
            o.write(f"{mark}\t{l}\t{h}\t{n}\t{N}\n")
