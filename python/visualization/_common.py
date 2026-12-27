"""Constants and small helpers shared by the viewer's modules."""

import math


def _sectors(model):
    return list(model.Sectors)


def _material_name(model, mid):
    try:
        return model.Materials.GetMaterialName(mid)
    except Exception:
        return "mat%d" % mid


def _sector_density(s):
    """Scalar density (g/cm^3) of a sector, evaluated at its geo center."""
    try:
        return float(s.density.Evaluate(s.geo.placement.Position))
    except Exception:
        return 1.0


def density_color(density, highest):
    """(r, g, b) of a density in g/cm^3: blue for the lowest, red for *highest*.

    The scale is logarithmic and starts at 1e-4 g/cm^3, below air, so that gases
    and vacuum are all at the blue end.
    """
    import colorsys
    low, high = math.log(1e-4), math.log(max(highest, 1e-30))
    t = 0.5 if high <= low else min(max((math.log(max(density, 1e-30)) - low) / (high - low), 0.0), 1.0)
    return colorsys.hsv_to_rgb(0.66 * (1.0 - t), 0.85, 0.95)


def _material_vis_options(registry, VisOpt, rows=(), opacity=0.9):
    """Map every material in *registry* to a color so the viewer is not all
    gray (the predefined-material viewer only colors known names like G4_*).

    Color runs by log-density (blue = low -> red = high) unless the caller's
    preset *rows* name one, and gases (rho < 0.05) are made semi-transparent so
    you can see through air to the volumes inside.
    """
    from ._presets import material_row
    dens = {}
    for nm, mt in registry.materialDict.items():
        try:
            dens[nm] = max(float(mt.density), 1e-30)
        except Exception:
            dens[nm] = 1.0
    highest = max(dens.values(), default=1.0)
    out = {}
    for nm, d in dens.items():
        row = material_row(nm, rows)
        color = row["color"] if row and row["color"] is not None else density_color(d, highest)
        out[nm] = VisOpt(colour=[round(c, 3) for c in color],
                         alpha=(0.12 if d < _LOW_DENSITY else opacity))
    return out


# pyg4ometry/VTK work in millimeters; SIREN geometry is in meters. The exported
# GDML carries lunit="m", which the reader scales by this factor when meshing, so
# a VTK world coordinate divided by this is a SIREN geometry-frame metre.
_GDML_MM_PER_M = 1000.0


# Materials at or below this density (g/cm^3) are treated as gases/vacuum: drawn
# semi-transparent and toggled together by the 'g' key (matches the air cut in
# _material_vis_options so you can see through air to the volumes inside).
_LOW_DENSITY = 0.05


# pyg4ometry meshes curved solids (Sphere/Orb/Tubs/Cons) with this many angular
# slices/stacks. The library default for a <sphere> is only 10x10, which makes
# the MiniBooNE oil shells visibly faceted and their intersections hard to read;
# raise it so spheres/pipes render smoothly. Higher = smoother but more polygons.
_MESH_SLICES = 48


# Near/far clipping is driven by the camera's distance to its focal point
# (cam.GetDistance()), NOT by the scene's total extent. VTK's default ties the
# near plane to the far plane (near ~ tol x far); with an Earth-sized model far
# is thousands of km, so even a tiny tolerance leaves the near plane kilometers
# out and you cannot zoom into metre- (let alone mm-) scale features. We instead
# put the near plane at this fraction of the view distance, so zooming in (which
# shrinks that distance) shrinks the near plane in lockstep. Depth resolution at
# the focal point stays ~ view_distance / (frac * 2^depthbits) -- a fixed
# fraction of whatever you are looking at, hence crisp at every scale.
_NEAR_DIST_FRAC = 1e-3


# Absolute near-plane floor (mm) so it never reaches zero when zoomed to microns.
_NEAR_FLOOR_MM = 1e-3


def _apply_placement(tris, geo):
    """Transform LOCAL-frame triangle vertices to WORLD frame via the geo's placement."""
    import numpy as np
    pl = geo.placement
    pos = pl.Position
    t = np.array([pos.GetX(), pos.GetY(), pos.GetZ()])
    q = pl.Quaternion
    rx, ry, rz = q.GetEulerAnglesXYZs()
    cx, sx = np.cos(rx), np.sin(rx)
    cy, sy = np.cos(ry), np.sin(ry)
    cz, sz = np.cos(rz), np.sin(rz)
    R = (np.array([[cz, -sz, 0.], [sz, cz, 0.], [0., 0., 1.]])
         @ np.array([[cy, 0., sy], [0., 1., 0.], [-sy, 0., cy]])
         @ np.array([[1., 0., 0.], [0., cx, -sx], [0., sx, cx]]))
    pts = tris.reshape(-1, 3)
    pts = (R @ pts.T).T + t
    return pts.reshape(tris.shape)


def _scene_bounds(viewer):
    """Aggregate (xmin,xmax,ymin,ymax,zmin,zmax) over the geometry actors, or None.

    Call before any 2-D overlay actors are added -- those are attached to the
    renderer, not ``viewer.actors``, so they never enter this aggregate anyway.
    """
    lo, hi = [1e30] * 3, [-1e30] * 3
    for a in viewer.actors.values():
        try:
            b = a.GetBounds()
        except Exception:
            continue
        if b is None:
            continue
        for i in range(3):
            if b[2 * i] <= b[2 * i + 1] and math.isfinite(b[2 * i]) and math.isfinite(b[2 * i + 1]):
                lo[i] = min(lo[i], b[2 * i])
                hi[i] = max(hi[i], b[2 * i + 1])
    if hi[0] < lo[0]:
        return None
    return (lo[0], hi[0], lo[1], hi[1], lo[2], hi[2])
