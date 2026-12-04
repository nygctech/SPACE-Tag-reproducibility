"""Supp Fig 7, k-means version.

Not needed to reproduce the figure: 01_suppfig_7.ipynb reimplements this script and supersedes it.
Inputs: <base_dir>/{k27me3,k27ac}/matrix.gz. Outputs: <out_prefix>.pdf, .png, _cluster_summary.tsv,
_<mark>_rows.tsv. Software: Python 3, NumPy, scikit-learn, Matplotlib (versions in the notebook).

Per mark: union (deduplicated) of the top-N peaks by five rankings (see 05_make_matrix_union.sh), deepTools matrix
(+-3 kb, 50 bp bins). k-means (k = 3, scikit-learn, n_init = 20, random_state = 0) on the SPACE-Tag rows only,
so ATAC is an independent readout. Clusters ordered by mean SPACE-Tag signal (highest first); rows within a cluster
sorted by mean SPACE-Tag signal. All clusters are shown.

Usage: python 06_plot_suppfig7_kmeans.py <base_dir> <out_prefix>
"""
import gzip, json, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from sklearn.cluster import KMeans

fam = "Nimbus Sans" if any("Nimbus Sans" in f.name for f in font_manager.fontManager.ttflist) else "Helvetica"
plt.rcParams.update({"font.family": fam, "pdf.fonttype": 42, "font.size": 7})
base, out_prefix = sys.argv[1], sys.argv[2]
K, SEED, ZMAX = 3, 0, 50
marks = [("H3K27me3", f"{base}/k27me3/matrix.gz"), ("H3K27ac", f"{base}/k27ac/matrix.gz")]


def load(p):
    with gzip.open(p, "rt") as fh:
        fh.readline()
        rows = [l.rstrip("\n").split("\t") for l in fh]
    regions = [r[:4] for r in rows]
    m = np.array([[np.nan if v == "nan" else float(v) for v in r[6:]] for r in rows])
    nb = m.shape[1] // 2
    return regions, np.nan_to_num(m[:, :nb]), np.nan_to_num(m[:, nb:]), nb


def centre_flank(mat, nb):
    c = mat[:, nb // 2 - 10: nb // 2 + 10].mean(1)          # +-500 bp
    f = np.concatenate([mat[:, :20], mat[:, -20:]], 1).mean(1)  # 2-3 kb on both sides
    return c, f


fig = plt.figure(figsize=(6.2, 4.4))
xpos = [0.12, 0.30, 0.60, 0.78]; w, h, y0 = 0.16, 0.68, 0.2
summary = open(f"{out_prefix}_cluster_summary.tsv", "w")
summary.write("mark\tcluster\tn_peaks\tSPACE_Tag_centre_mean\tSPACE_Tag_flank_mean\tATAC_centre_mean\tATAC_flank_mean\tATAC_centre_over_flank\n")
for i, (mark, path) in enumerate(marks):
    regions, atac, st, nb = load(path)
    lab = KMeans(n_clusters=K, n_init=20, random_state=SEED).fit_predict(st)
    corder = sorted(range(K), key=lambda k: -st[lab == k].mean())
    order, bounds, sizes = [], [], []
    for k in corder:
        idx = np.where(lab == k)[0]
        idx = idx[np.argsort(-st[idx].mean(1), kind="stable")]
        order.extend(idx); sizes.append(len(idx)); bounds.append(len(order))
    order = np.array(order)
    newlab = {k: n + 1 for n, k in enumerate(corder)}
    ac, af = centre_flank(atac, nb); sc, sf = centre_flank(st, nb)
    for k in corder:
        s = lab == k
        summary.write(f"{mark}\tC{newlab[k]}\t{s.sum()}\t{sc[s].mean():.3f}\t{sf[s].mean():.3f}\t{ac[s].mean():.3f}\t{af[s].mean():.3f}\t{ac[s].mean()/af[s].mean():.2f}\n")
    with open(f"{out_prefix}_{mark}_rows.tsv", "w") as fh:
        fh.write("rank\tcluster\tchrom\tstart\tend\tATAC_mean\tSPACE_Tag_mean\n")
        for r, j in enumerate(order):
            g = regions[j]
            fh.write(f"{r+1}\tC{newlab[lab[j]]}\t{g[0]}\t{g[1]}\t{g[2]}\t{atac[j].mean():.3f}\t{st[j].mean():.3f}\n")
    for j, (mat, cmap, top, cblab) in enumerate([
            (atac[order], "Blues", "ATAC (prefrontal cortex)\nCusanovich et al.", "ATAC-seq signal"),
            (st[order], "Reds", f"{mark} (cortex)\nSPACE-Tag", "SPACE-Tag signal")]):
        ax = fig.add_axes([xpos[2 * i + j], y0, w, h])
        im = ax.imshow(mat, aspect="auto", cmap=cmap, vmin=0, vmax=ZMAX, interpolation="bilinear")
        for b in bounds[:-1]:
            ax.axhline(b - 0.5, color="black", lw=0.6)
        ax.set_xticks([-0.5, nb / 2 - 0.5, nb - 0.5])
        ax.set_xticklabels(["−3 kb", "Center", "3 kb"])
        tl = ax.get_xticklabels(); tl[0].set_ha("left"); tl[2].set_ha("right")
        if j == 0:
            # tiny clusters are a few rows tall: label them together at the top edge
            big = [n for n, s in enumerate(sizes) if s >= 0.02 * len(order)]
            small = [n for n in range(K) if n not in big]
            ticks, labels = [], []
            if small:
                ticks.append(0); labels.append(" + ".join(f"C{n+1} ({sizes[n]:,})" for n in small))
            starts = [0] + bounds[:-1]
            for n in big:
                ticks.append((starts[n] + bounds[n]) / 2); labels.append(f"C{n+1}\n{sizes[n]:,}")
            ax.set_yticks(ticks)
            ax.set_yticklabels(labels, fontsize=5.5)
            ax.tick_params(axis="y", length=0, pad=2)
        else:
            ax.set_yticks([])
        ax.set_title(top, fontsize=6.5, pad=3)
        for s in ax.spines.values():
            s.set_linewidth(0.6)
        cax = fig.add_axes([xpos[2 * i + j], 0.08, w, 0.025])
        cb = fig.colorbar(im, cax=cax, orientation="horizontal", ticks=[0, 20, 40])
        cb.outline.set_linewidth(0.5); cax.tick_params(labelsize=6, length=2)
        cb.set_label(cblab, fontsize=7, labelpad=2)
    fig.text((xpos[2 * i] + xpos[2 * i + 1] + w) / 2, 0.97, f"{mark} peaks", ha="center", va="top",
             fontsize=8, fontweight="bold")
    print(mark, "peaks", len(order), "cluster sizes", sizes)
summary.close()
fig.savefig(f"{out_prefix}.pdf"); fig.savefig(f"{out_prefix}.png", dpi=200)
