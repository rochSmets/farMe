#!/usr/bin/env python3
"""Plots of the .npz files written by radial_histogram.py (no computation here).
Usage: python plot_radial_histogram.py hist_ni_t0.npz hist_ni_t10.npz ...
"""
import sys

import matplotlib.pyplot as plt
import numpy as np


def load(filename):
    d = np.load(filename, allow_pickle=False)
    return {k: (d[k].item() if d[k].ndim == 0 else d[k]) for k in d.files}


files = sys.argv[1:]
if not files:
    sys.exit(__doc__)

LEVEL_COLORS = ["tab:blue", "tab:orange", "tab:green", "tab:red"]
fig, axes = plt.subplots(2, len(files), figsize=(5 * len(files), 8), squeeze=False)
for ax, f in zip(axes[0], files):
    h = load(f)
    # second row : the raw points, colored by AMR level (coarse drawn first)
    a2 = axes[1][list(axes[0]).index(ax)]
    for l in np.unique(h["level"]):
        m = h["level"] == l
        a2.scatter(h["r"][m], h["v"][m], s=2, alpha=0.5,
                   color=LEVEL_COLORS[int(l) % 4], label=f"L{int(l)} ({m.sum()})")
    a2.set_xlabel("r")
    a2.set_ylabel(str(h["qty"]))
    a2.set_xlim(h["r_edges"][0], h["r_edges"][-1])
    a2.legend(markerscale=5)
    im = ax.pcolormesh(h["r_edges"], h["v_edges"], h["counts"].T,
                       cmap="viridis", norm="log")
    rc = 0.5 * (h["r_edges"][1:] + h["r_edges"][:-1])
    ax.plot(rc, h["mean"], "w-", lw=1.2, label="mean")
    ax.set_xlabel("r")
    ax.set_ylabel(str(h["qty"]))
    ax.set_title(f"{h['qty']}  t={float(h['time']):g}")
    plt.colorbar(im, ax=ax, label="counts")
    ax.legend()
fig.tight_layout()
fig.savefig("radial_histogram.png", dpi=150)
plt.show()
