"""Shared helpers for spatial maps of spot- or hexbin-level values."""

import numpy as np
import matplotlib.pyplot as plt


def transform_coords(x, y, rotate=0, flip_x=False, flip_y=False):
    """Rotate (clockwise, degrees) and optionally mirror 2D coordinates."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    rotate = rotate % 360
    if rotate == 90:
        x, y = y, -x
    elif rotate == 180:
        x, y = -x, -y
    elif rotate == 270:
        x, y = -y, x
    if flip_x:
        x = -x
    if flip_y:
        y = -y
    return x, y


def plot_spatial_continuous(ax, x, y, values, vmin=None, vmax=None, cmap='magma',
                            s=1, title=None, colorbar_label=None, seed=None, rasterized=True):
    """Continuous spatial map; values outside [vmin, vmax] are clipped by the colormap."""
    x, y, values = np.asarray(x), np.asarray(y), np.asarray(values)
    order = np.arange(len(values))
    if seed is not None:
        order = np.random.default_rng(seed).permutation(len(values))
    sc = ax.scatter(x[order], y[order], c=values[order], cmap=cmap, vmin=vmin, vmax=vmax,
                    s=s, linewidths=0, rasterized=rasterized)
    ax.set_aspect('equal')
    ax.axis('off')
    if title is not None:
        ax.set_title(title)
    cb = plt.colorbar(sc, ax=ax, shrink=0.6)
    if colorbar_label is not None:
        cb.set_label(colorbar_label)
    return sc


def plot_spatial_discrete(ax, x, y, labels, color_map, s=1, title=None, legend=True, rasterized=True):
    """Discrete spatial map; color_map maps label -> color."""
    x, y, labels = np.asarray(x), np.asarray(y), np.asarray(labels)
    for lab, col in color_map.items():
        m = labels == lab
        if m.any():
            ax.scatter(x[m], y[m], c=col, s=s, linewidths=0, label=str(lab), rasterized=rasterized)
    ax.set_aspect('equal')
    ax.axis('off')
    if title is not None:
        ax.set_title(title)
    if legend:
        ax.legend(markerscale=4, frameon=False, bbox_to_anchor=(1, 0.5), loc='center left')
