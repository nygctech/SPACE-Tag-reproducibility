#!/usr/bin/env python3
"""Writes the notebook inputs into OUT_DIR and their md5 lists (MANIFEST.md5, 01_inputs.md5) into the current folder
(run from suppfig4/). Libraries get neutral IDs: <mark>_before, and <mark>_after_01, _02, ... in order of decreasing
in-tissue fragments.

usage: python3 upstream/06_export_inputs.py OUT_DIR libraries.tsv selection.tsv PEAK_DIR COUNT_DIR
  libraries.tsv  input of step 03 (library mark hcl in_tissue_fragments), all candidate libraries
  selection.tsv  output of step 03
  PEAK_DIR       holds peaks_<mark>.bed (step 04)
  COUNT_DIR      holds <mark>_peaks_<library>.txt (step 05)
outputs:
  OUT_DIR/suppfig4_libraries.tsv           mark, library (neutral ID), hcl, in_tissue_fragments
  OUT_DIR/<mark>_peak_counts.tsv.gz        chrom, start, end, then one count column per selected library (neutral ID),
                                           HCl-before library first; every peak of the step 04 BED
Python 3 standard library only; gzip header time is set to 0 so that the md5 does not depend on the run date.
"""
import csv, gzip, hashlib, sys
from pathlib import Path

out, libs, selp, pkd, cnd = Path(sys.argv[1]), sys.argv[2], sys.argv[3], Path(sys.argv[4]), Path(sys.argv[5])
out.mkdir(parents=True, exist_ok=True)
rows = list(csv.DictReader(open(libs), delimiter="\t"))
ids = {}
for mark in dict.fromkeys(r["mark"] for r in rows):
    g = [r for r in rows if r["mark"] == mark]
    for r in g:
        if r["hcl"] == "before":
            ids[r["library"]] = f"{mark}_before"
    after = sorted((r for r in g if r["hcl"] == "after"), key=lambda r: -int(r["in_tissue_fragments"]))
    for k, r in enumerate(after, 1):
        ids[r["library"]] = f"{mark}_after_{k:02d}"
order = sorted(rows, key=lambda r: (r["mark"], r["hcl"] != "before", -int(r["in_tissue_fragments"])))
with open(out / "suppfig4_libraries.tsv", "w") as o:
    o.write("mark\tlibrary\thcl\tin_tissue_fragments\n")
    for r in order:
        o.write(f"{r['mark']}\t{ids[r['library']]}\t{r['hcl']}\t{r['in_tissue_fragments']}\n")

sel = list(csv.DictReader(open(selp), delimiter="\t"))
files = ["suppfig4_libraries.tsv"]
for mark in dict.fromkeys(r["mark"] for r in sel):
    lib = [r["library"] for r in sel if r["mark"] == mark]
    peaks = [l.rstrip("\n").split("\t")[:3] for l in open(pkd / f"peaks_{mark}.bed")]
    cols = [[l.strip() for l in open(cnd / f"{mark}_peaks_{x}.txt")] for x in lib]
    assert all(len(c) == len(peaks) for c in cols), f"{mark}: count files and peak BED differ in length"
    name = f"{mark}_peak_counts.tsv.gz"
    with open(out / name, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0, filename="") as gz:
        gz.write(("chrom\tstart\tend\t" + "\t".join(ids[x] for x in lib) + "\n").encode())
        for i, p in enumerate(peaks):
            gz.write(("\t".join(p + [c[i] for c in cols]) + "\n").encode())
    files.append(name)

h = {f: hashlib.md5((out / f).read_bytes()).hexdigest() for f in files}
rel = out.resolve().relative_to(Path.cwd().resolve())
Path("MANIFEST.md5").write_text("".join(f"{h[f]}  {rel / f}\n" for f in files))
Path("01_inputs.md5").write_text("".join(f"{h[f]}  {f}\n" for f in files))
for f in files:
    print(h[f], f)
