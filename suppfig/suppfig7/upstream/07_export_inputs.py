#!/usr/bin/env python3
"""Export the inputs of the Supplementary Fig. 7 notebook (k-means version) into OUTDIR.

Copies the two deepTools matrices and the two union peak files written by 05_make_matrix_union.sh. The matrices are
already gzip and are copied byte for byte (not recompressed), so their md5 equals the source. Writes MANIFEST.md5
(md5, two spaces, file name; sorted by name). Refuses to overwrite a file in OUTDIR whose content differs.
The notebook reads only the files this script writes.

Inputs: SRC_K27ME3/ and SRC_K27AC/, each holding matrix.gz and union_peaks.bed (out_dir of
05_make_matrix_union.sh for H3K27me3 and for H3K27ac).
Outputs: OUTDIR/<mark>_matrix.gz, <mark>_union_peaks.bed, MANIFEST.md5. Software: Python 3 standard library.

usage: 07_export_inputs.py OUTDIR SRC_K27ME3 SRC_K27AC
"""
import sys, os, gzip, shutil, hashlib

# out_dirs of 05_make_matrix_union.sh, one per mark (arguments 2 and 3)
SRC_ME3 = sys.argv[2] if len(sys.argv) == 4 else "<out_dir of 05_make_matrix_union.sh for H3K27me3>"
SRC_AC = sys.argv[3] if len(sys.argv) == 4 else "<out_dir of 05_make_matrix_union.sh for H3K27ac>"
FILES = [  # (source, name in OUTDIR)
    (f"{SRC_ME3}/matrix.gz",       "k27me3_matrix.gz"),
    (f"{SRC_ME3}/union_peaks.bed", "k27me3_union_peaks.bed"),
    (f"{SRC_AC}/matrix.gz",        "k27ac_matrix.gz"),
    (f"{SRC_AC}/union_peaks.bed",  "k27ac_union_peaks.bed"),
]


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def die(msg):
    sys.exit(f"07_export_inputs.py: {msg}")


if len(sys.argv) != 4:
    die("usage: 07_export_inputs.py OUTDIR SRC_K27ME3 SRC_K27AC")
dst = sys.argv[1]

# every source must exist and be non-empty before anything is written
missing = [s for s, _ in FILES if not os.path.isfile(s) or os.path.getsize(s) == 0]
if missing:
    die("missing or empty input(s):\n  " + "\n  ".join(missing))

# matrices: gzip magic bytes and a deepTools JSON header line
for s, name in FILES:
    if name.endswith("_matrix.gz"):
        with open(s, "rb") as fh:
            if fh.read(2) != b"\x1f\x8b":
                die(f"{s} is not gzip")
        with gzip.open(s, "rt") as fh:
            if not fh.readline().startswith("@"):
                die(f"{s} has no deepTools header line")

os.makedirs(dst, exist_ok=True)
sums = {}
for s, name in FILES:
    d = os.path.join(dst, name); h = md5(s)
    if os.path.exists(d):
        if md5(d) != h:
            die(f"{d} exists with different content; not overwriting")
        print(f"unchanged {d}")
    else:
        shutil.copyfile(s, d)                               # bytes as is
        if md5(d) != h:
            die(f"copy of {s} does not match its source")
        print(f"copied    {s} -> {d}")
    sums[name] = h

manifest = "".join(f"{sums[n]}  {n}\n" for n in sorted(sums))
mpath = os.path.join(dst, "MANIFEST.md5")
if os.path.exists(mpath):
    with open(mpath) as fh:
        if fh.read() != manifest:
            die(f"{mpath} exists with different content; not overwriting")
else:
    with open(mpath, "w") as fh:
        fh.write(manifest)
print(manifest, end="")
