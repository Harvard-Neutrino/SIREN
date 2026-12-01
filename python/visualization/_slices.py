"""Matplotlib cross-sections of a SIREN model, colored by material."""

import math

from ._common import _material_name, _sector_density, _sectors


_PLANES = {
    #  name : (horizontal axis, vertical axis, fixed axis)
    "yz": ("z", "y", "x"),
    "xy": ("x", "y", "z"),
    "xz": ("x", "z", "y"),
}


_AXIS = {"x": 0, "y": 1, "z": 2}


_AXIS_LABEL = {"x": "x  (west)", "y": "y  (up)", "z": "z  (beam)"}


def plot_cross_sections(model, center=(0.0, 0.0, 0.0), half=15.0,
                        planes=("yz", "xy"), n=240, path=None, show=False,
                        title=None):
    """Plot material-colored 2-D cross-sections of *model*.

    Samples the detector mass density on an ``n x n`` grid in each requested
    plane and colors each cell by its material. The legend lists only the
    materials that actually appear in the slices.

    :param center: (x, y, z) in meters (detector-local) about which to slice.
    :param half: half-width of each slice in meters.
    :param planes: any of ``"yz"``, ``"xy"``, ``"xz"``.
    :param path: if given, save the figure (PNG).
    :param show: open an interactive window.
    :returns: the matplotlib Figure.
    """
    import numpy as np
    import matplotlib
    if not show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.cm as cm
    from matplotlib.colors import ListedColormap, BoundaryNorm
    from matplotlib.patches import Patch
    from siren.detector import DetectorPosition
    from siren.math import Vector3D

    def dens(x, y, z):
        return model.GetMassDensity(DetectorPosition(Vector3D(float(x), float(y), float(z))))

    # density -> material name, from the sectors (used only for labelling)
    name_of = {}
    for s in _sectors(model):
        name_of.setdefault(round(_sector_density(s), 6), _material_name(model, s.material_id))

    # sample every requested plane first
    planes = [p for p in planes if p in _PLANES]
    coord = np.linspace(-half, half, n)
    grids = []
    for pl in planes:
        ha, va, fa = _PLANES[pl]
        grid = np.empty((n, n))
        for iv, vv in enumerate(coord):
            for ih, hh in enumerate(coord):
                p = list(center)
                p[_AXIS[ha]] = center[_AXIS[ha]] + hh
                p[_AXIS[va]] = center[_AXIS[va]] + vv
                grid[iv, ih] = dens(*p)
        grids.append(grid)

    # legend = only the materials that actually appear in the slices
    present = sorted({round(float(v), 6) for g in grids for v in np.unique(g)}) or [1.0]

    def label_for(d):
        if d in name_of:
            return name_of[d]
        keys = list(name_of)
        if not keys:
            return "%.3g" % d
        k = min(keys, key=lambda x: abs(math.log((x or 1e-9) / (d or 1e-9))))
        return name_of.get(k, "%.3g" % d)

    labels = [label_for(d) for d in present]
    # turbo only exists in matplotlib >= 3.3; degrade to viridis on older ones
    cmap_src = getattr(cm, "turbo", cm.viridis)
    colors = cmap_src(np.linspace(0.04, 0.96, len(present)))
    cmap = ListedColormap(colors)
    norm = BoundaryNorm(np.arange(len(present) + 1) - 0.5, len(present))
    idx_of = {d: i for i, d in enumerate(present)}

    def to_idx(g):
        out = np.zeros(g.shape, dtype=int)
        R = np.round(g, 6)
        for d, i in idx_of.items():
            out[R == d] = i
        return out

    fig, axes = plt.subplots(1, len(planes), figsize=(6.4 * len(planes), 6.4),
                             squeeze=False)
    for ax, pl, grid in zip(axes[0], planes, grids):
        ha, va, fa = _PLANES[pl]
        ax.imshow(to_idx(grid), origin="lower", cmap=cmap, norm=norm,
                  extent=[coord[0], coord[-1], coord[0], coord[-1]],
                  aspect="equal", interpolation="nearest")
        ax.set_xlabel(_AXIS_LABEL[ha] + " [m]")
        ax.set_ylabel(_AXIS_LABEL[va] + " [m]")
        ax.set_title("%s slice  (%s = %.3g m)" % (pl, fa, center[_AXIS[fa]]))
        ax.axhline(0, color="w", lw=0.4, alpha=0.3)
        ax.axvline(0, color="w", lw=0.4, alpha=0.3)

    handles = [Patch(facecolor=colors[i], edgecolor="k",
                     label="%s  (%.3g g/cm^3)" % (labels[i], present[i]))
               for i in range(len(present))]
    fig.legend(handles=handles, loc="lower center",
               ncol=min(len(present), 6), fontsize=8, frameon=False,
               bbox_to_anchor=(0.5, -0.02))
    if title:
        fig.suptitle(title)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    if path:
        fig.savefig(path, dpi=120, bbox_inches="tight")
    if show:
        plt.show()
    return fig
