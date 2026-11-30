"""Standard GDML export of a SIREN model's sectors."""

import math

from ._common import _material_name, _sector_density, _sectors


def _fmt(x):
    return repr(float(x))


def _sanitize(name):
    """A GDML-safe identifier from an arbitrary sector/material name."""
    out = "".join(c if (c.isalnum() or c == "_") else "_" for c in str(name))
    return out or "x"


def _solid_xml(geo, name):
    """Return GDML <solid> XML for *geo*, or None to fall back to a bbox."""
    cls = type(geo).__name__
    if cls == "Box":
        # Box.X/Y/Z and GDML <box> x/y/z are both full widths.
        return ('<box name="%s" lunit="m" x="%s" y="%s" z="%s"/>'
                % (name, _fmt(geo.X), _fmt(geo.Y), _fmt(geo.Z)))
    if cls == "Sphere":
        return ('<sphere name="%s" lunit="m" aunit="rad" rmin="%s" rmax="%s" '
                'startphi="%s" deltaphi="%s" starttheta="%s" deltatheta="%s"/>'
                % (name, _fmt(geo.InnerRadius), _fmt(geo.Radius),
                   _fmt(geo.StartPhi), _fmt(geo.DeltaPhi),
                   _fmt(geo.StartTheta), _fmt(geo.DeltaTheta)))
    if cls == "Cylinder":
        return ('<tube name="%s" lunit="m" aunit="rad" rmin="%s" rmax="%s" '
                'z="%s" startphi="0" deltaphi="%s"/>'
                % (name, _fmt(geo.InnerRadius), _fmt(geo.Radius),
                   _fmt(geo.Z), _fmt(2 * math.pi)))
    if cls == "Cone":
        return ('<cone name="%s" lunit="m" aunit="rad" rmin1="%s" rmax1="%s" '
                'rmin2="%s" rmax2="%s" z="%s" startphi="0" deltaphi="%s"/>'
                % (name, _fmt(geo.Rmin1), _fmt(geo.Rmax1), _fmt(geo.Rmin2),
                   _fmt(geo.Rmax2), _fmt(geo.Z), _fmt(2 * math.pi)))
    if cls == "Polycone":
        zs, rmin, rmax = geo.ZPlanes, geo.Rmin, geo.Rmax
        planes = "".join(
            '<zplane rmin="%s" rmax="%s" z="%s"/>' % (_fmt(rmin[i]), _fmt(rmax[i]), _fmt(zs[i]))
            for i in range(len(zs)))
        return ('<polycone name="%s" lunit="m" aunit="rad" startphi="0" '
                'deltaphi="%s">%s</polycone>' % (name, _fmt(2 * math.pi), planes))
    return None


def _bbox(geo):
    """(center, half-sizes) of the world-frame AABB (``min_corner``/``max_corner``)."""
    try:
        bb = geo.GetWorldBoundingBox()
        lo, hi = bb.min_corner, bb.max_corner
        lo = (lo.GetX(), lo.GetY(), lo.GetZ())
        hi = (hi.GetX(), hi.GetY(), hi.GetZ())
    except Exception:
        return None
    center = tuple((lo[i] + hi[i]) / 2 for i in range(3))
    half = tuple(max((hi[i] - lo[i]) / 2, 1e-6) for i in range(3))
    return center, half


def _placement(geo):
    """(position xyz, euler xyz) for the GDML physvol (passive rotation)."""
    pl = geo.placement
    pos = pl.Position
    pos = (pos.GetX(), pos.GetY(), pos.GetZ())
    # GDML <physvol> rotation is passive -> use the inverse rotation's angles.
    rx, ry, rz = (~pl.Quaternion).GetEulerAnglesXYZs()
    return pos, (rx, ry, rz)


def to_gdml(model, path, world_margin=2.0, region=None, region_center=None,
            skip_geo_types=()):
    """Export *model*'s sectors to a self-contained standard GDML file.

    Each sector becomes a ``<volume>`` named after the sector, referencing a
    material (named after the SIREN material, carrying the sector density) and a
    solid. **Identical solid shapes are emitted once and shared** -- the many
    replicated placements in the composite (decay-pipe segments, absorber
    plates, the NuMI beamline) would otherwise produce hundreds of duplicate
    solid definitions. Box/Sphere/Cylinder/Cone/Polycone are exact; any other
    solid is approximated by its bounding box; unbounded sectors (the infinite
    universe-boundary sphere) are skipped.

    :param region: if given, a half-size (m) of a cube about *region_center* --
        only sectors whose center is inside are exported. Use this to drop the
        huge site-geology blocks / far beamline and keep just the detector
        region (much smaller, faster, and avoids a pyg4ometry picker crash on
        very large volumes).
    :param region_center: (x, y, z) in geometry coords for the crop center;
        defaults to the model's ``DetectorOrigin``.
    :returns: dict with ``n_sectors``, ``n_exact``, ``n_bbox``, ``n_skipped``,
        ``n_cropped``, ``n_solids`` (distinct), ``n_materials``, ``path`` and
        ``bbox_sectors``, the indices of the sectors written as bounding boxes.
    """
    import re
    sectors = _sectors(model)
    crop = None
    if region is not None:
        if region_center is None:
            try:
                o = model.DetectorOrigin.get()
                region_center = (o.GetX(), o.GetY(), o.GetZ())
            except Exception:
                region_center = (0.0, 0.0, 0.0)
        crop = (region_center, float(region))
    solid_cache, solid_defs = {}, []       # signature -> name ; emitted <solid>s
    mat_cache, mat_defs, used = {}, [], set()
    structs, physvols = [], []
    lo, hi = [1e30] * 3, [-1e30] * 3
    stats = dict(n_sectors=len(sectors), n_exact=0, n_bbox=0, n_skipped=0,
                 n_cropped=0, n_mesh=0, bbox_sectors=[])

    def share_solid(xml_tmp):
        sig = re.sub(r'\sname="[^"]*"', "", xml_tmp, count=1)
        if sig not in solid_cache:
            nm = "sol%d" % len(solid_cache)
            solid_cache[sig] = nm
            # replace the placeholder name with the canonical shared name
            solid_defs.append("    " + re.sub(r'name="[^"]*"', 'name="%s"' % nm,
                                              xml_tmp, count=1))
        return solid_cache[sig]

    for i, s in enumerate(sectors):
        geo = s.geo
        # Meshes are skipped here when requested: pyg4ometry would CSG them
        # (slow) or, lacking a <tessellated> emitter, fall back to a bounding box.
        # The viewer renders them straight to VTK instead (see _add_mesh_actors).
        if type(geo).__name__ in skip_geo_types:
            stats["n_mesh"] += 1
            continue
        bb = _bbox(geo)
        if bb is None or not all(math.isfinite(c) for c in (bb[0] + bb[1])):
            stats["n_skipped"] += 1
            continue
        if crop is not None:
            (cx, cy, cz), _ = bb
            (rx, ry, rz), rh = crop
            if abs(cx - rx) > rh or abs(cy - ry) > rh or abs(cz - rz) > rh:
                stats["n_cropped"] += 1
                continue
        # material: dedup by id, named after the SIREN material + its density
        mid = int(s.material_id)
        if mid not in mat_cache:
            base = _sanitize(_material_name(model, mid))
            nm = base if base not in used else "%s_%d" % (base, mid)
            used.add(nm)
            mat_cache[mid] = nm
            mat_defs.append('    <material name="%s" Z="1"><D value="%s" unit="g/cm3"/>'
                            '<atom value="1.008"/></material>'
                            % (nm, _fmt(max(_sector_density(s), 1e-30))))
        # solid: exact where possible, else bbox; placement carried on the physvol
        try:
            xml = _solid_xml(geo, "TMP")
        except Exception:
            xml = None
        if xml is not None and ("inf" in xml or "nan" in xml):
            xml = None
        if xml is not None:
            pos, rot = _placement(geo)
            stats["n_exact"] += 1
        else:
            # _bbox returns HALF-extents; GDML <box> x/y/z are FULL lengths, so
            # double them -- else bbox-approximated solids (booleans, etc.) render
            # at half size, shrunk toward their center and visibly misaligned with
            # the full-size exact solids around them.
            (cx, cy, cz), (hx, hy, hz) = bb
            xml = '<box name="TMP" lunit="m" x="%s" y="%s" z="%s"/>' % (
                _fmt(2 * hx), _fmt(2 * hy), _fmt(2 * hz))
            pos, rot = (cx, cy, cz), None
            stats["n_bbox"] += 1
            stats["bbox_sectors"].append(i)
        sname = share_solid(xml)
        base = _sanitize(s.name)
        rxml = ('<rotation unit="rad" x="%s" y="%s" z="%s"/>'
                % (_fmt(rot[0]), _fmt(rot[1]), _fmt(rot[2]))) if rot else ""
        structs.append('    <volume name="%s__%d"><materialref ref="%s"/>'
                       '<solidref ref="%s"/></volume>' % (base, i, mat_cache[mid], sname))
        physvols.append('      <physvol name="%s__pv%d"><volumeref ref="%s__%d"/>'
                        '<position unit="m" x="%s" y="%s" z="%s"/>%s</physvol>'
                        % (base, i, base, i, _fmt(pos[0]), _fmt(pos[1]), _fmt(pos[2]), rxml))
        (cx, cy, cz), (hx, hy, hz) = bb
        lo = [min(lo[k], (cx, cy, cz)[k] - (hx, hy, hz)[k]) for k in range(3)]
        hi = [max(hi[k], (cx, cy, cz)[k] + (hx, hy, hz)[k]) for k in range(3)]

    stats["n_solids"] = len(solid_cache)
    stats["n_materials"] = len(mat_cache)

    if hi[0] < lo[0]:
        lo, hi = [-1, -1, -1], [1, 1, 1]
    # World box is centered at the origin, so its half-extent on each axis must
    # reach the farthest sector (plus a margin). GDML <box> x/y/z are FULL
    # lengths, so double it -- else the world is half the size it needs to be and
    # the outer sectors poke out of it.
    wh = [2.0 * (max(abs(lo[k]), abs(hi[k])) + world_margin) for k in range(3)]

    mat_defs.insert(0, '    <material name="WORLD_VAC" Z="1"><D value="1e-25" '
                       'unit="g/cm3"/><atom value="1.008"/></material>')
    gdml = (
        '<?xml version="1.0" encoding="UTF-8"?>\n<gdml>\n  <define/>\n'
        '  <materials>\n%s\n  </materials>\n  <solids>\n%s\n'
        '    <box name="WORLD" lunit="m" x="%s" y="%s" z="%s"/>\n  </solids>\n'
        '  <structure>\n%s\n    <volume name="World">\n'
        '      <materialref ref="WORLD_VAC"/>\n      <solidref ref="WORLD"/>\n'
        '%s\n    </volume>\n  </structure>\n'
        '  <setup name="Default" version="1.0"><world ref="World"/></setup>\n</gdml>\n'
        % ("\n".join(mat_defs), "\n".join(solid_defs),
           _fmt(wh[0]), _fmt(wh[1]), _fmt(wh[2]),
           "\n".join(structs), "\n".join(physvols)))
    with open(path, "w") as f:
        f.write(gdml)
    stats["path"] = path
    return stats
