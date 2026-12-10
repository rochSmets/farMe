#!/usr/bin/env python3
"""Ion density (hierarchy plot, all AMR levels) with iso-contours of Az on top.

Az comes from Run.GetMagneticFlux (Bx = dAz/dy, By = -dAz/dx).
Usage: python plot_density_flux.py [run_dir] [t1 t2 ...]
"""
import sys

import matplotlib.pyplot as plt
import numpy as np
from pyphare.pharesee.run import Run

run_dir = sys.argv[1] if len(sys.argv) > 1 else "plumes.run"
times = [float(t) for t in sys.argv[2:]] or [0.0, 5.0, 10.0, 20.0]
NLEVELS = 15  # number of Az contours

run = Run(run_dir)

fig, axes = plt.subplots(1, len(times), figsize=(5 * len(times), 4.6), squeeze=False)
for ax, t in zip(axes[0], times):
    # density on every level, patch boundaries drawn
    run.GetNi(t).plot(
        ax=ax, time=t, plot_patches=True, vmin=0, vmax=1,
        cmap="magma", title=f"n and Az, t={t:g}",
        patchcolors={0: "w", 1: "c", 2: "g"},
    )
    # vector potential on a uniform finest-resolution grid
    Az, (xn, yn) = run.GetMagneticFlux(t)
    ax.contour(xn, yn, Az.T, levels=NLEVELS, colors="w", linewidths=0.6)

fig.tight_layout()
fig.savefig("density_az.png", dpi=150)
plt.show()
