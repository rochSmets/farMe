#!/usr/bin/env python3
"""Radial histogram of any (single-quantity) hierarchy around the plume center.

Computation only, no graphics : see plot_radial_histogram.py for the plots.

For a hierarchy at time t, every point of the finest data available
(flat_finest_field : finest level wherever it exists, coarser elsewhere) gets
r = |(x, y) - center|. We then build

  counts[ir, iv] : 2D histogram of (r, value)
  mean[ir], std[ir] : mean and standard deviation of value in each r bin

r bins span [0, RMAX], RMAX = half the domain = 0.5*cells*dl (10 here).

Works with anything having ONE quantity: a ScalarField, one component of a
VectorField (e.g. run.GetB(t).x), or a raw hierarchy plus `qty=`.
"""
import numpy as np
from pyphare.pharesee.hierarchy.hierarchy_utils import (
    flat_finest_field, overlap_mask_2d)

from plumes import CELLS, DL, Centers

CENTER = Centers[0]
RMAX = 0.5 * min(CELLS[0] * DL[0], CELLS[1] * DL[1])  # 10


def radius(coords, center=CENTER):
    """r of each point; coords has shape [Npoints, 2]"""
    return np.hypot(coords[:, 0] - center[0], coords[:, 1] - center[1])


def flat_finest_field_levels(hier, qty, time):
    """same points as flat_finest_field (2D), plus the AMR level of each point
    -> data[N], coords[N, 2], level[N]"""
    levels = hier.levels(time)
    finest = hier.finest_level(time)
    D, C, L = [], [], []
    for ilvl in range(finest + 1):
        for patch in levels[ilvl].patches:
            pdata = patch.patch_datas[qty]
            ng = pdata.ghosts_nbr - 1
            data = pdata.dataset[ng[0]:-ng[0], ng[1]:-ng[1]]
            x = pdata.x[ng[0]:-ng[0]]
            y = pdata.y[ng[1]:-ng[1]]
            xv, yv = np.meshgrid(x, y, indexing="ij")
            keep = np.ones(data.shape, bool).ravel()
            if ilvl < finest:
                keep = ~overlap_mask_2d(x, y, pdata.dl, hier.level(ilvl + 1, time), qty)
            D.append(data.ravel()[keep])
            C.append(np.stack((xv.ravel()[keep], yv.ravel()[keep]), axis=1))
            L.append(np.full(keep.sum(), ilvl))
    return np.concatenate(D), np.concatenate(C), np.concatenate(L)


def radial_histogram(hier, time, qty=None, center=CENTER, rmax=RMAX,
                     nr=50, nv=60, vrange=None):
    """returns a dict of arrays
    r_edges[nr+1], v_edges[nv+1], counts[nr, nv], mean[nr], std[nr], time, qty,
    and the raw points r[N], v[N], level[N] (AMR level of each point)
    vrange=(vmin, vmax) fixes the value axis (default : min/max of the data).
    """
    if qty is None:
        qties = hier.quantities()
        if len(qties) != 1:
            raise ValueError(f"hierarchy has quantities {qties} : give qty=")
        qty = qties[0]

    data, coords, lvl = flat_finest_field_levels(hier, qty, time)
    r = radius(coords, center)
    keep = r <= rmax
    r, data, lvl = r[keep], data[keep], lvl[keep]

    if vrange is None:
        vrange = (data.min(), data.max())
        if vrange[0] == vrange[1]:
            vrange = (vrange[0] - 0.5, vrange[1] + 0.5)

    r_edges = np.linspace(0.0, rmax, nr + 1)
    v_edges = np.linspace(vrange[0], vrange[1], nv + 1)
    counts, _, _ = np.histogram2d(r, data, bins=(r_edges, v_edges))

    # mean / std per r bin
    ib = np.clip(np.digitize(r, r_edges) - 1, 0, nr - 1)
    n = np.bincount(ib, minlength=nr).astype(float)
    s1 = np.bincount(ib, weights=data, minlength=nr)
    s2 = np.bincount(ib, weights=data**2, minlength=nr)
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = s1 / n
        std = np.sqrt(np.maximum(s2 / n - mean**2, 0.0))

    return dict(r_edges=r_edges, v_edges=v_edges, counts=counts,
                mean=mean, std=std, time=time, qty=qty,
                r=r, v=data, level=lvl)  # raw points, for scatter plots


def save(hist, filename):
    np.savez(filename, **hist)


def load(filename):
    d = np.load(filename, allow_pickle=False)
    return {k: (d[k].item() if d[k].ndim == 0 else d[k]) for k in d.files}


if __name__ == "__main__":
    # example : density histogram at a few times, written in .npz files
    import sys
    from pyphare.pharesee.run import Run

    run = Run(sys.argv[1] if len(sys.argv) > 1 else "plumes.run")
    for t in [float(a) for a in sys.argv[2:]] or [0.0, 5.0, 10.0, 20.0]:
        h = radial_histogram(run.GetNi(t), t, vrange=(0.0, 1.0))
        save(h, f"hist_ni_t{t:g}.npz")
        print(f"wrote hist_ni_t{t:g}.npz")
