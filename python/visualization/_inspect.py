"""Headless inspection of a SIREN model: materials, volumes, the sector at a point."""

import math

from ._common import _material_name, _sector_density, _sectors
from ._gdml import _bbox


def describe(model, printout=True):
    """Summarise the geometry by material: (name, density, sector count).

    A viewer-agnostic way to see what is in the model and at what density.
    :returns: list of (material_name, density_g_cm3, n_sectors), most-used first.
    """
    rows = {}
    for s in _sectors(model):
        mid = int(s.material_id)
        if mid not in rows:
            rows[mid] = [_material_name(model, mid), _sector_density(s), 0]
        rows[mid][2] += 1
    table = sorted((tuple(r) for r in rows.values()), key=lambda r: -r[2])
    if printout:
        print("%-30s %14s %9s" % ("material", "density[g/cm^3]", "sectors"))
        print("-" * 56)
        for nm, d, c in table:
            print("%-30s %14.5g %9d" % (nm, d, c))
        print("-" * 56)
        print("%-30s %14s %9d" % ("TOTAL (%d materials)" % len(table), "", sum(r[2] for r in table)))
    return table


def at(model, x, y, z, printout=True):
    """Identify the volume at the geometry-frame point (*x*, *y*, *z*) [m].

    Queries SIREN's own geometry (``GetContainingSector`` / ``GetMassDensity``),
    so it is exact and robust for *every* volume -- including the large outer
    ones the VTK picker crashes on. :returns: (name, material, density).
    """
    from siren.detector import GeometryPosition
    from siren.math import Vector3D
    dp = model.GeoPositionToDetPosition(
        GeometryPosition(Vector3D(float(x), float(y), float(z))))
    sec = model.GetContainingSector(dp)
    nm, mat, d = sec.name, _material_name(model, sec.material_id), model.GetMassDensity(dp)
    if printout:
        print("(%g, %g, %g) m  ->  %s   material=%s   rho=%.5g g/cm^3"
              % (x, y, z, nm, mat, d))
    return nm, mat, d


def list_volumes(model, sort="size", n=40, printout=True):
    """List the model's sectors: name, material, density, center, size (m).

    Sorted by *sort* -- ``"size"`` (largest first, the default) is handy for
    verifying the big outer volumes (site geology, beamline enclosures) by their
    numbers instead of the crash-prone 3-D picker; ``"name"`` sorts
    alphabetically. Positions/sizes are in geometry-frame meters.
    :returns: list of dicts (name, material, density, center, size, maxdim).
    """
    rows = []
    for s in _sectors(model):
        bb = _bbox(s.geo)
        if bb is None:
            continue
        (cx, cy, cz), (hx, hy, hz) = bb
        if not all(math.isfinite(v) for v in (cx, cy, cz, hx, hy, hz)):
            continue
        rows.append(dict(name=s.name, material=_material_name(model, s.material_id),
                         density=_sector_density(s), center=(cx, cy, cz),
                         size=(2 * hx, 2 * hy, 2 * hz), maxdim=2 * max(hx, hy, hz)))
    if sort == "size":
        rows.sort(key=lambda r: -r["maxdim"])
    elif sort == "name":
        rows.sort(key=lambda r: r["name"])
    shown = rows if n is None else rows[:n]
    if printout:
        print("%-26s %-16s %9s  %-26s %-24s" %
              ("volume", "material", "rho", "center (m)", "size  L x W x H (m)"))
        print("-" * 108)
        for r in shown:
            c, sz = r["center"], r["size"]
            print("%-26.26s %-16.16s %9.4g  (%8.1f %8.1f %8.1f)  (%7.2f %7.2f %7.2f)"
                  % (r["name"], r["material"], r["density"],
                     c[0], c[1], c[2], sz[0], sz[1], sz[2]))
        if n is not None and len(rows) > n:
            print("... %d more (pass n=None for all)" % (len(rows) - n))
    return rows
