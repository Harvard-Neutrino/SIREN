"""
Shared GDML composition engine for SBN detector loaders.

Generates a stub GDML that references source GDML files via the <file>
element. The SIREN GDML parser handles name collision resolution
automatically via GDMLData::MergeFrom.
"""

from __future__ import annotations

import hashlib
import os
import re
from typing import Any

import numpy as np


def _ensure_gdml_files(abs_dir: str, sources: list[dict[str, Any]]) -> None:
    """Download missing GDML files using siren.download."""
    from siren.download import ensure_files
    specs = []
    for src in sources:
        if not src.get("file"):
            continue
        specs.append({
            "path": os.path.join(abs_dir, src["file"]),
            "url": src.get("url", ""),
            "sha256": src.get("sha256", ""),
        })
    ensure_files(specs)


# Isotope table: (Z, A, molar_mass_g_per_mol).
# Each entry produces an <isotope> and a single-fraction <element>.
_ISOTOPES = [
    (1,   1,   1.008),
    (6,  12,  12.0),
    (7,  14,  14.0),
    (8,  16,  16.0),
    (11, 23,  22.990),
    (12, 24,  24.0),
    (13, 27,  26.982),
    (14, 28,  28.086),
    (19, 39,  39.098),
    (20, 40,  40.0),
    (26, 56,  55.845),
]

# Material table: (name, state, density_g_cm3, {element_key: mass_fraction}).
# element_key is (Z, A) referencing an entry in _ISOTOPES.
_MATERIALS = [
    # -- Site geology (used by GDML volumes) --
    # Glacial till: mean density of four soil samples from the Fermilab site
    # and measured mass fractions (FERMILAB-TM-2083, Tables 1 and 2, from
    # Borak et al., Health Phys. 23 (1972) 679). Hydrogen is that of the mean
    # moisture, 13.15% by weight. The oxygen of Table 2 (64%) is more than
    # minerals and water can bind. Assumed: the 13.4% of the weight that this
    # leaves unexplained is quartz (Table 2 has 14.5% silicon). Other
    # Fermilab values of the density: 2.25 (same report) and 2.29 (overburden
    # of the MINOS near detector, arXiv:1012.3391).
    ("env_GlacialTill", "solid", 2.15, {
        (8, 16): 0.5717, (14, 28): 0.2075, (20, 40): 0.0700, (6, 12): 0.0512,
        (12, 24): 0.0379, (13, 27): 0.0244, (1, 1): 0.0147, (26, 56): 0.0111,
        (19, 39): 0.0081, (11, 23): 0.0034,
    }),
    # Silurian dolomite, CaMg(CO3)2. Fermilab documents give densities from
    # 2.41 (72 m of dolomite and shale, arXiv:1012.3391) to 2.8 (TM-2083).
    ("env_Dolomite", "solid", 2.6, {
        (20, 40): 0.2171, (12, 24): 0.1318,
        (6, 12): 0.1304, (8, 16): 0.5207,
    }),
    ("env_Air", "gas", 0.001225, {(7, 14): 0.7562, (8, 16): 0.2438}),
    # -- PREM Earth model (used by AddSector layers; density here is
    #    nominal -- actual density comes from each sector's
    #    DensityDistribution). --
    ("ROCK",      "solid",  2.6,   {(14, 28): 0.4674, (8, 16): 0.5326}),
    ("MANTLE",    "solid",  3.3,   {(14, 28): 0.4674, (8, 16): 0.5326}),
    ("OUTERCORE", "solid", 10.0,   {(26, 56): 1.0}),
    ("INNERCORE", "solid", 13.0,   {(26, 56): 1.0}),
    ("AIR",       "gas",    0.001225, {(7, 14): 0.7562, (8, 16): 0.2438}),
]


def _build_materials_xml() -> str:
    """Generate GDML <materials> content from the isotope and material tables."""
    lines = []
    for Z, A, mass in _ISOTOPES:
        iso = f"env_Z{Z}_A{A}"
        el = f"env_el_Z{Z}_A{A}"
        lines.append(f'    <isotope N="{A}" Z="{Z}" name="{iso}">')
        lines.append(f'      <atom unit="g/mole" value="{mass}"/>')
        lines.append(f'    </isotope>')
        lines.append(f'    <element name="{el}">')
        lines.append(f'      <fraction n="1.0" ref="{iso}"/>')
        lines.append(f'    </element>')
    for name, state, density, comp in _MATERIALS:
        lines.append(f'    <material name="{name}" state="{state}">')
        lines.append(f'      <D value="{density}" unit="g/cm3"/>')
        for (Z, A), frac in comp.items():
            lines.append(f'      <fraction n="{frac}" ref="env_el_Z{Z}_A{A}"/>')
        lines.append(f'    </material>')
    return "\n".join(lines)


# Ground-level elevation in BNB coordinates (meters above the BNB target).
# Fermilab grade is approximately 7.62 m above the BNB beam axis.
_BNB_BERM_Y = 7.62

# Glacial till thickness below grade (meters). The Quaternary glacial
# deposits at Fermilab are 18-30 m thick; we use 20 m as a representative
# value. Below this is Silurian dolomite bedrock.
_TILL_THICKNESS = 20.0


# ----------------------------------------------------------------------
# MiniBooNE detector and enclosure
#
# A spherical steel tank of mineral oil stands on six legs in a cylindrical
# concrete vault. An aluminium optical barrier divides the oil into the main
# region and the veto region. The access portal on top of the tank reaches
# through the vault ceiling into the room above. An entrance corridor leaves
# the room, with a utility pit under its floor. Earth covers the building.
#
# Sources of the numbers:
#   TDR      MiniBooNE Technical Design Report, FERMILAB-TM-2207 (2001)
#   DP       detector paper, NIM A 599 (2009) 28 [arXiv:0806.4201]
#   drawing  read from the scaled section of the enclosure, TDR Fig. 3.3;
#            the scale is fixed by the 43 ft vault height, and the 40 ft
#            tank then measures 40.0 ft; good to about 5 cm. The corridor
#            is also read from the plan TDR Fig. 3.7.
#   assumed  no source gives the number
#
# Vault diameter: the TDR text and DP Sec. 1.4 give 45 ft (inner). The two
# scaled drawings of the TDR (Fig. 3.3 and 3.7) give 49 ft, and FermiNews of
# 10 November 2000 gives 50 ft. The drawings are used.
#
# Not described: the phototubes and their support structure, the opening
# between room and corridor, the door, the shielding blocks and the equipment
# in room, corridor and pit.
#
# All lengths in metres. Heights (_Y) are relative to the tank centre.
# ----------------------------------------------------------------------
_MB_INCH = 0.0254
_MB_FOOT = 0.3048

# Tank and access portal (TDR Fig. 3.4 and 3.6).
_MB_TANK_INNER_R = 240.0 * _MB_INCH       # 6.096 m
# Steel wall: average thickness of 0.447 inch. The shell then weighs 41.7 t at
# the density used here. DP quotes "approximately 37" t, which would be 1.0 cm.
_MB_TANK_WALL = 0.447 * _MB_INCH
_MB_PORTAL_INNER_R = 4.0 * _MB_FOOT       # "8 feet in diameter"
# The portal stands 39.25 inches high on the sphere (TDR Fig. 4.8), so its
# top is 274.4 inches above the tank centre. TDR Fig. 3.4 labels the top with
# 277 inches but draws it at about 273.
_MB_PORTAL_TOP_Y = np.sqrt(_MB_TANK_INNER_R**2 - _MB_PORTAL_INNER_R**2) + 39.25 * _MB_INCH
_MB_PORTAL_WALL = 0.010                   # assumed
# Oil level. The lower edge of the overflow slot in the drawing TDR Fig. 3.6
# is 5 cm higher, at 6.61 m. Nitrogen fills the portal above the oil.
_MB_OIL_LEVEL_Y = 6.56
_MB_PORTAL_BOTTOM_Y = 5.90                # the portal solids start here, inside the sphere
_MB_OIL_DENSITY = 0.845                   # Marcol 7, DP Table 1

# Optical barrier (TDR Sec. 4.2 and Table 4.3). The hoops that carry it are
# 2 inch tubes on a sphere of 5.771 m radius; their inner edge is the
# published barrier radius of 5.746 m. The aluminium panels are 1/16 inch
# thick and sit behind a 1/16 inch strip on the inner side of the hoops.
_MB_BARRIER_OUTER_R = 5.771 - 1.0 * _MB_INCH - _MB_INCH / 16.0
_MB_BARRIER_INNER_R = _MB_BARRIER_OUTER_R - _MB_INCH / 16.0

# Six steel legs from the floor to the equator (TDR Fig. 3.1, 3.3, 4.4).
# In TDR Fig. 3.3 three legs stand at -3.83, +2.02 and +5.85 m from the tank
# axis and are 0.73 m wide. Legs 60 degrees apart on a circle of 5.94 m
# radius, seen 10 degrees from one leg, give these positions.
_MB_LEG_AXIS_R = 5.94
_MB_LEG_R = 0.365
_MB_LEG_WALL = 0.008                      # the six legs then weigh 5.0 t
_MB_LEG_FIRST_AZIMUTH_DEG = 20.0          # TDR Fig. 4.4; counted from +z towards +x (assumed)

# Vault and room.
_MB_VAULT_INNER_R = 24.5 * _MB_FOOT       # drawing; see the note on the diameter above
_MB_VAULT_WALL = 1.5 * _MB_FOOT           # TDR Sec. 3.2.1
_MB_VAULT_HEIGHT = 43.0 * _MB_FOOT        # TDR Sec. 3.2.1
_MB_FLOOR_TOP_Y = -7.07                   # drawing
_MB_FLOOR_SLAB = 0.99                     # drawing
_MB_CEILING_SLAB = 0.31                   # drawing; its top is the floor of the room
_MB_CEILING_HOLE_R = 1.50                 # opening for the portal, assumed
_MB_ROOM_HEIGHT = 3.66                    # drawing
_MB_ROOM_WALL = 0.30                      # drawing
_MB_ROOF_SLAB = 0.79                      # drawing
_MB_ROOF_R = 8.25                         # drawing; the roof slab reaches beyond the room wall

# Earth overburden (TDR Fig. 3.3): a truncated cone centred on the tank.
_MB_BERM_TOP_Y = 12.08                    # drawing: 19.6 ft above the grade (TDR text: 24 ft)
_MB_BERM_TOP_R = 7.70                     # drawing, on the side away from the entrance
_MB_BERM_SLOPE = 2.0                      # horizontal over vertical, drawing
# On the entrance side the flat top reaches 10.67 m from the tank axis and
# falls with the same slope onto the corridor roof. A second cone, moved
# towards the entrance, describes this.
_MB_BERM_ENTRANCE_SHIFT = 2.97

# Entrance side, from the section TDR Fig. 3.3 and the plan TDR Fig. 3.7. A
# corridor leaves the room at its floor level and ends in a wall with the
# door. Lengths along the corridor are distances from the tank axis; "right"
# is the right side of the plan, which is taken to be a view from above.
_MB_ENTRANCE_AZIMUTH_DEG = 230.7          # site plan TDR Fig. 3.2; from +z towards +x: upstream, beam right
_MB_CORRIDOR_HALF_WIDTH = 2.06            # inside
_MB_CORRIDOR_WALL = 0.37                  # the plan has a second line 0.29 m further out
_MB_CORRIDOR_END = 15.00                  # outer face of the end wall
_MB_CORRIDOR_END_WALL = 0.32
_MB_CORRIDOR_ROOF_SLAB = 0.35
_MB_CORRIDOR_FLOOR_BOTTOM_Y = 20.0 * _MB_FOOT   # the floor slab is taken to reach down to the grade of TDR Sec. 3.2
# Utility pit under the corridor floor: inside 4.56 m long and 2.00 m wide,
# its centre 0.71 m right of the corridor axis, on a wider footing.
_MB_PIT_NEAR, _MB_PIT_FAR = 9.71, 14.27
_MB_PIT_LEFT, _MB_PIT_RIGHT = -0.29, 1.71
_MB_PIT_WALL = 0.25
_MB_PIT_FLOOR_Y = 3.92
_MB_FOOTING_NEAR, _MB_FOOTING_FAR = 8.82, 16.08
_MB_FOOTING_SIDE = 0.63                   # beyond the pit walls on both sides, assumed
_MB_FOOTING_THICKNESS = 0.54

# Common grade of the SBN site model: the top of the glacial till for all
# detectors, in the frame of the MiniBooNE tank centre. It was introduced as
# the level of the MiniBooNE room floor in an earlier description of the
# enclosure, and is kept because the LBNF frame is tied to it. In TDR
# Fig. 3.3 the room floor is at 6.35 m; the TDR text puts the grade 20 ft
# (6.10 m) above the tank centre.
_FNAL_SITE_GRADE_Y = 6.4733
_MB_Y_BNB = 1.89614


def _build_miniboone_gdml():
    """GDML text of the MiniBooNE tank, enclosure and overburden.

    The frame is MiniBooNE_local: origin at the tank centre, y up, z along
    the beam. Each volume is placed inside the volume that contains it:
    enclosure > hall air > tank > veto oil > optical barrier > main oil.
    The corridor and the utility pit stand beside the enclosure, each with
    its air inside.

    GDML cylinders and polycones lie along their local z. The building is
    therefore written in a frame with z up and placed with a rotation of
    +90 deg about x. The tank is placed in the hall with -90 deg about x,
    which brings its own frame back to MiniBooNE_local.
    """
    upright = '<rotation unit="deg" x="90" y="0" z="0"/>'

    def polycone(name, planes):
        """Solid of revolution about z from (z, inner radius, outer radius)."""
        zplanes = "\n".join(f'      <zplane z="{z:.4f}" rmin="{rmin:.4f}" rmax="{rmax:.4f}"/>'
                            for z, rmin, rmax in planes)
        return (f'    <polycone name="{name}" lunit="m" aunit="deg" startphi="0" deltaphi="360">\n'
                f'{zplanes}\n    </polycone>')

    def tube(name, rmin, rmax, length):
        return (f'    <tube name="{name}" lunit="m" aunit="deg" rmin="{rmin:.4f}" rmax="{rmax:.4f}" '
                f'z="{length:.4f}" startphi="0" deltaphi="360"/>')

    def sphere_with_portal(name, sphere_r, portal_r, portal_top):
        """A ball joined to an upright cylinder from inside the ball up to portal_top."""
        centre = 0.5 * (portal_top + _MB_PORTAL_BOTTOM_Y)
        return "\n".join([
            f'    <orb name="{name}_sphere" lunit="m" r="{sphere_r:.4f}"/>',
            tube(f"{name}_portal", 0.0, portal_r, portal_top - _MB_PORTAL_BOTTOM_Y),
            f'    <union name="{name}">',
            f'      <first ref="{name}_sphere"/><second ref="{name}_portal"/>',
            f'      <position unit="m" x="0" y="{centre:.4f}" z="0"/>{upright}',
            '    </union>'])

    # Levels of the building.
    floor_bottom = _MB_FLOOR_TOP_Y - _MB_FLOOR_SLAB
    ceiling = _MB_FLOOR_TOP_Y + _MB_VAULT_HEIGHT
    room_floor = ceiling + _MB_CEILING_SLAB
    room_ceiling = room_floor + _MB_ROOM_HEIGHT
    roof_top = room_ceiling + _MB_ROOF_SLAB
    outer_r = _MB_VAULT_INNER_R + _MB_VAULT_WALL
    gas_top = _MB_PORTAL_TOP_Y - _MB_PORTAL_WALL   # the lid is steel of the wall thickness

    def berm_r(y):
        return _MB_BERM_TOP_R + _MB_BERM_SLOPE * (_MB_BERM_TOP_Y - y)

    # One leg: an upright pipe from the floor to the equator, with the part
    # that would be inside the tank removed. Written in the frame with z up,
    # where a point (x, y, z) of MiniBooNE_local is (x, -z, y).
    leg_solids, leg_volumes, leg_placements = [], [], []
    for k in range(6):
        azimuth = np.radians(_MB_LEG_FIRST_AZIMUTH_DEG + 60.0 * k)
        x = _MB_LEG_AXIS_R * np.sin(azimuth)
        y = -_MB_LEG_AXIS_R * np.cos(azimuth)
        z = 0.5 * _MB_FLOOR_TOP_Y
        leg_solids.append(
            f'    <subtraction name="mb_leg_{k + 1}">\n'
            f'      <first ref="mb_leg_pipe"/><second ref="mb_leg_cut"/>\n'
            f'      <position unit="m" x="{-x:.4f}" y="{-y:.4f}" z="{-z:.4f}"/>\n'
            f'    </subtraction>')
        leg_volumes.append(
            f'    <volume name="vol_mb_leg_{k + 1}"><materialref ref="MB_CARBON_STEEL"/>'
            f'<solidref ref="mb_leg_{k + 1}"/></volume>')
        leg_placements.append(
            f'      <physvol name="pv_mb_leg_{k + 1}"><volumeref ref="vol_mb_leg_{k + 1}"/>'
            f'<position unit="m" x="{x:.4f}" y="{y:.4f}" z="{z:.4f}"/></physvol>')

    # Entrance frame: x along the corridor away from the tank, y to the right
    # in the plan, z up, origin at the tank centre. A turn about the vertical
    # takes it to the frame with z up of the building.
    turn_deg = _MB_ENTRANCE_AZIMUTH_DEG - 90.0
    cos_turn, sin_turn = np.cos(np.radians(turn_deg)), np.sin(np.radians(turn_deg))

    def turned(v):
        """A point of the entrance frame in the frame with z up of the building."""
        return np.array([cos_turn * v[0] - sin_turn * v[1], sin_turn * v[0] + cos_turn * v[1], v[2]])

    def xyz(v):
        return f'x="{v[0]:.9f}" y="{v[1]:.9f}" z="{v[2]:.9f}"'

    entrance_solids = []

    def entrance_box(name, x, y, z):
        """Add a box between the given limits in the entrance frame; return its centre."""
        entrance_solids.append(f'    <box name="{name}" lunit="m" x="{x[1] - x[0]:.4f}" y="{y[1] - y[0]:.4f}" '
                               f'z="{z[1] - z[0]:.4f}"/>')
        return np.array([0.5 * (x[0] + x[1]), 0.5 * (y[0] + y[1]), 0.5 * (z[0] + z[1])])

    def boolean(tag, name, first, second, position, turn=False):
        """Add a union or subtraction; position and turn move the second solid.

        In a boolean solid the angle is the rotation of the second solid
        itself; for a placed volume GDML takes the inverse.
        """
        rotation = f'<rotation unit="deg" x="0" y="0" z="{turn_deg:.4f}"/>' if turn else ""
        entrance_solids.append(f'    <{tag} name="{name}"><first ref="{first}"/><second ref="{second}"/>'
                               f'<position unit="m" {xyz(position)}/>{rotation}</{tag}>')

    # Corridor: a concrete box with air inside, both cut where the round
    # enclosure stands (which needs no rotation, being round).
    corridor_side = _MB_CORRIDOR_HALF_WIDTH + _MB_CORRIDOR_WALL
    corridor_roof = room_ceiling + _MB_CORRIDOR_ROOF_SLAB
    inside_room = 7.0                  # the boxes start here, inside the round room
    corridor_centre = entrance_box("mb_corridor_box", (inside_room, _MB_CORRIDOR_END),
                                   (-corridor_side, corridor_side), (_MB_CORRIDOR_FLOOR_BOTTOM_Y, corridor_roof))
    corridor_air_centre = entrance_box("mb_corridor_air_box", (inside_room, _MB_CORRIDOR_END - _MB_CORRIDOR_END_WALL),
                                       (-_MB_CORRIDOR_HALF_WIDTH, _MB_CORRIDOR_HALF_WIDTH), (room_floor, room_ceiling))
    boolean("subtraction", "mb_corridor", "mb_corridor_box", "mb_enclosure", -corridor_centre)
    boolean("subtraction", "mb_corridor_air", "mb_corridor_air_box", "mb_enclosure", -corridor_air_centre)
    # Utility pit: concrete walls on a footing, air inside, up to the corridor floor slab.
    pit_centre = entrance_box("mb_pit_walls", (_MB_PIT_NEAR - _MB_PIT_WALL, _MB_PIT_FAR + _MB_PIT_WALL),
                              (_MB_PIT_LEFT - _MB_PIT_WALL, _MB_PIT_RIGHT + _MB_PIT_WALL),
                              (_MB_PIT_FLOOR_Y, _MB_CORRIDOR_FLOOR_BOTTOM_Y))
    footing_centre = entrance_box("mb_pit_footing", (_MB_FOOTING_NEAR, _MB_FOOTING_FAR),
                                  (_MB_PIT_LEFT - _MB_PIT_WALL - _MB_FOOTING_SIDE,
                                   _MB_PIT_RIGHT + _MB_PIT_WALL + _MB_FOOTING_SIDE),
                                  (_MB_PIT_FLOOR_Y - _MB_FOOTING_THICKNESS, _MB_PIT_FLOOR_Y))
    pit_air_centre = entrance_box("mb_pit_air", (_MB_PIT_NEAR, _MB_PIT_FAR), (_MB_PIT_LEFT, _MB_PIT_RIGHT),
                                  (_MB_PIT_FLOOR_Y, _MB_CORRIDOR_FLOOR_BOTTOM_Y))
    boolean("union", "mb_utility_pit", "mb_pit_walls", "mb_pit_footing", footing_centre - pit_centre)
    # Overburden from the site grade: two truncated cones. Removed from them:
    # the enclosure, the corridor and the open cut in front of the door, which
    # is taken to be as wide as the corridor. The two boxes that are removed
    # start below the grade so that no faces coincide.
    foot = _MB_BERM_ENTRANCE_SHIFT + berm_r(_FNAL_SITE_GRADE_Y)
    entrance_solids.append(polycone("mb_berm_cone", [(_FNAL_SITE_GRADE_Y, 0.0, berm_r(_FNAL_SITE_GRADE_Y)),
                                                     (_MB_BERM_TOP_Y, 0.0, _MB_BERM_TOP_R)]))
    corridor_cut_centre = entrance_box("mb_corridor_cut", (inside_room, _MB_CORRIDOR_END),
                                       (-corridor_side, corridor_side), (_FNAL_SITE_GRADE_Y - 0.1, corridor_roof))
    entrance_cut_centre = entrance_box("mb_entrance_cut", (_MB_CORRIDOR_END, foot + 0.1),
                                       (-corridor_side, corridor_side),
                                       (_FNAL_SITE_GRADE_Y - 0.1, _MB_BERM_TOP_Y + 0.1))
    boolean("union", "mb_berm", "mb_berm_cone", "mb_berm_cone", turned((_MB_BERM_ENTRANCE_SHIFT, 0.0, 0.0)))
    boolean("subtraction", "mb_berm_around_enclosure", "mb_berm", "mb_enclosure", np.zeros(3))
    boolean("subtraction", "mb_berm_around_corridor", "mb_berm_around_enclosure", "mb_corridor_cut",
            turned(corridor_cut_centre), turn=True)
    boolean("subtraction", "mb_overburden", "mb_berm_around_corridor", "mb_entrance_cut",
            turned(entrance_cut_centre), turn=True)

    solids = "\n".join([
        sphere_with_portal("mb_tank", _MB_TANK_INNER_R + _MB_TANK_WALL,
                           _MB_PORTAL_INNER_R + _MB_PORTAL_WALL, _MB_PORTAL_TOP_Y),
        sphere_with_portal("mb_veto_oil", _MB_TANK_INNER_R, _MB_PORTAL_INNER_R, _MB_OIL_LEVEL_Y),
        tube("mb_portal_gas", 0.0, _MB_PORTAL_INNER_R, gas_top - _MB_OIL_LEVEL_Y),
        f'    <orb name="mb_barrier" lunit="m" r="{_MB_BARRIER_OUTER_R:.4f}"/>',
        f'    <orb name="mb_main_oil" lunit="m" r="{_MB_BARRIER_INNER_R:.4f}"/>',
        tube("mb_leg_pipe", _MB_LEG_R - _MB_LEG_WALL, _MB_LEG_R, -_MB_FLOOR_TOP_Y),
        f'    <orb name="mb_leg_cut" lunit="m" r="{_MB_TANK_INNER_R + _MB_TANK_WALL + 0.0001:.4f}"/>',
        *leg_solids,
        # Concrete of floor, walls, ceiling and roof as one cylinder; the air
        # of vault, portal opening and room is the volume placed inside it.
        polycone("mb_enclosure", [(floor_bottom, 0.0, outer_r), (room_ceiling, 0.0, outer_r),
                                  (room_ceiling, 0.0, _MB_ROOF_R), (roof_top, 0.0, _MB_ROOF_R)]),
        polycone("mb_hall_air", [
            (_MB_FLOOR_TOP_Y, 0.0, _MB_VAULT_INNER_R), (ceiling, 0.0, _MB_VAULT_INNER_R),
            (ceiling, 0.0, _MB_CEILING_HOLE_R), (room_floor, 0.0, _MB_CEILING_HOLE_R),
            (room_floor, 0.0, outer_r - _MB_ROOM_WALL), (room_ceiling, 0.0, outer_r - _MB_ROOM_WALL)]),
        *entrance_solids,
        f'    <box name="mb_world" lunit="m" x="{2.0 * foot + 2.0:.4f}" '
        f'y="{2.0 * _MB_BERM_TOP_Y + 2.0:.4f}" z="{2.0 * foot + 2.0:.4f}"/>',
    ])

    # Corridor and pit are placed in the world, whose frame has y up: a point
    # (x, y, z) of the frame with z up is (x, z, -y) there.
    def in_world(v):
        return np.array([v[0], v[2], -v[1]])

    entrance_placements = "\n".join(
        f'      <physvol name="pv_{name}"><volumeref ref="vol_{name}"/>'
        f'<position unit="m" {xyz(in_world(turned(centre)))}/>'
        f'<rotation unit="deg" x="90" y="0" z="{-turn_deg:.4f}"/></physvol>'
        for name, centre in (("mb_corridor", corridor_centre), ("mb_utility_pit", pit_centre)))

    gas_centre = 0.5 * (gas_top + _MB_OIL_LEVEL_Y)
    volumes = "\n".join([
        '    <volume name="vol_mb_main_oil"><materialref ref="MINERAL_OIL"/><solidref ref="mb_main_oil"/></volume>',
        '    <volume name="vol_mb_barrier"><materialref ref="MB_ALUMINIUM"/><solidref ref="mb_barrier"/>',
        '      <physvol name="pv_mb_main_oil"><volumeref ref="vol_mb_main_oil"/></physvol>',
        '    </volume>',
        '    <volume name="vol_mb_veto_oil"><materialref ref="MINERAL_OIL"/><solidref ref="mb_veto_oil"/>',
        '      <physvol name="pv_mb_barrier"><volumeref ref="vol_mb_barrier"/></physvol>',
        '    </volume>',
        '    <volume name="vol_mb_portal_gas"><materialref ref="MB_NITROGEN"/><solidref ref="mb_portal_gas"/></volume>',
        '    <volume name="vol_mb_tank"><materialref ref="MB_CARBON_STEEL"/><solidref ref="mb_tank"/>',
        '      <physvol name="pv_mb_veto_oil"><volumeref ref="vol_mb_veto_oil"/></physvol>',
        '      <physvol name="pv_mb_portal_gas"><volumeref ref="vol_mb_portal_gas"/>',
        f'        <position unit="m" x="0" y="{gas_centre:.4f}" z="0"/>{upright}',
        '      </physvol>',
        '    </volume>',
        *leg_volumes,
        '    <volume name="vol_mb_hall_air"><materialref ref="MB_AIR"/><solidref ref="mb_hall_air"/>',
        *leg_placements,
        '      <physvol name="pv_mb_tank"><volumeref ref="vol_mb_tank"/><rotation unit="deg" x="-90" y="0" z="0"/></physvol>',
        '    </volume>',
        '    <volume name="vol_mb_enclosure"><materialref ref="MB_CONCRETE"/><solidref ref="mb_enclosure"/>',
        '      <physvol name="pv_mb_hall_air"><volumeref ref="vol_mb_hall_air"/></physvol>',
        '    </volume>',
        '    <volume name="vol_mb_overburden"><materialref ref="MB_DIRT"/><solidref ref="mb_overburden"/></volume>',
        '    <volume name="vol_mb_corridor_air"><materialref ref="MB_AIR"/><solidref ref="mb_corridor_air"/></volume>',
        '    <volume name="vol_mb_corridor"><materialref ref="MB_CONCRETE"/><solidref ref="mb_corridor"/>',
        f'      <physvol name="pv_mb_corridor_air"><volumeref ref="vol_mb_corridor_air"/>'
        f'<position unit="m" {xyz(corridor_air_centre - corridor_centre)}/></physvol>',
        '    </volume>',
        '    <volume name="vol_mb_pit_air"><materialref ref="MB_AIR"/><solidref ref="mb_pit_air"/></volume>',
        '    <volume name="vol_mb_utility_pit"><materialref ref="MB_CONCRETE"/><solidref ref="mb_utility_pit"/>',
        f'      <physvol name="pv_mb_pit_air"><volumeref ref="vol_mb_pit_air"/>'
        f'<position unit="m" {xyz(pit_air_centre - pit_centre)}/></physvol>',
        '    </volume>',
    ])

    return f"""<?xml version="1.0" encoding="UTF-8"?>
<gdml>
  <define/>
  <materials>
    <isotope N="1" Z="1" name="mb_H1"><atom unit="g/mole" value="1.008"/></isotope>
    <element name="mb_H"><fraction n="1.0" ref="mb_H1"/></element>
    <isotope N="12" Z="6" name="mb_C12"><atom unit="g/mole" value="12.0"/></isotope>
    <element name="mb_C"><fraction n="1.0" ref="mb_C12"/></element>
    <isotope N="14" Z="7" name="mb_N14"><atom unit="g/mole" value="14.0"/></isotope>
    <element name="mb_N"><fraction n="1.0" ref="mb_N14"/></element>
    <isotope N="16" Z="8" name="mb_O16"><atom unit="g/mole" value="16.0"/></isotope>
    <element name="mb_O"><fraction n="1.0" ref="mb_O16"/></element>
    <isotope N="23" Z="11" name="mb_Na23"><atom unit="g/mole" value="22.99"/></isotope>
    <element name="mb_Na"><fraction n="1.0" ref="mb_Na23"/></element>
    <isotope N="24" Z="12" name="mb_Mg24"><atom unit="g/mole" value="24.0"/></isotope>
    <element name="mb_Mg"><fraction n="1.0" ref="mb_Mg24"/></element>
    <isotope N="27" Z="13" name="mb_Al27"><atom unit="g/mole" value="26.98"/></isotope>
    <element name="mb_Al"><fraction n="1.0" ref="mb_Al27"/></element>
    <isotope N="28" Z="14" name="mb_Si28"><atom unit="g/mole" value="28.09"/></isotope>
    <element name="mb_Si"><fraction n="1.0" ref="mb_Si28"/></element>
    <isotope N="39" Z="19" name="mb_K39"><atom unit="g/mole" value="39.098"/></isotope>
    <element name="mb_K"><fraction n="1.0" ref="mb_K39"/></element>
    <isotope N="40" Z="20" name="mb_Ca40"><atom unit="g/mole" value="40.08"/></isotope>
    <element name="mb_Ca"><fraction n="1.0" ref="mb_Ca40"/></element>
    <isotope N="52" Z="24" name="mb_Cr52"><atom unit="g/mole" value="51.996"/></isotope>
    <element name="mb_Cr"><fraction n="1.0" ref="mb_Cr52"/></element>
    <isotope N="55" Z="25" name="mb_Mn55"><atom unit="g/mole" value="54.938"/></isotope>
    <element name="mb_Mn"><fraction n="1.0" ref="mb_Mn55"/></element>
    <isotope N="56" Z="26" name="mb_Fe56"><atom unit="g/mole" value="55.845"/></isotope>
    <element name="mb_Fe"><fraction n="1.0" ref="mb_Fe56"/></element>
    <material name="MINERAL_OIL" state="liquid">
      <D unit="g/cm3" value="{_MB_OIL_DENSITY}"/>
      <fraction n="0.1437" ref="mb_H"/>
      <fraction n="0.8563" ref="mb_C"/>
    </material>
    <material name="MB_CARBON_STEEL" state="solid">
      <D unit="g/cm3" value="7.85"/>
      <fraction n="0.9874" ref="mb_Fe"/>
      <fraction n="0.0100" ref="mb_Mn"/>
      <fraction n="0.0026" ref="mb_C"/>
    </material>
    <material name="MB_ALUMINIUM" state="solid">
      <D unit="g/cm3" value="2.68"/>
      <fraction n="0.9725" ref="mb_Al"/>
      <fraction n="0.0250" ref="mb_Mg"/>
      <fraction n="0.0025" ref="mb_Cr"/>
    </material>
    <material name="MB_AIR" state="gas">
      <D unit="g/cm3" value="0.001225"/>
      <fraction n="0.7562" ref="mb_N"/>
      <fraction n="0.2438" ref="mb_O"/>
    </material>
    <material name="MB_NITROGEN" state="gas">
      <D unit="g/cm3" value="0.001165"/>
      <fraction n="1.0" ref="mb_N"/>
    </material>
    <material name="MB_CONCRETE" state="solid">
      <D unit="g/cm3" value="2.40"/>
      <fraction n="0.52" ref="mb_O"/>
      <fraction n="0.325" ref="mb_Si"/>
      <fraction n="0.06" ref="mb_Ca"/>
      <fraction n="0.015" ref="mb_Na"/>
      <fraction n="0.04" ref="mb_Fe"/>
      <fraction n="0.04" ref="mb_Al"/>
    </material>
    <material name="MB_DIRT" state="solid">
      <D unit="g/cm3" value="2.15"/>
      <fraction n="0.5717" ref="mb_O"/>
      <fraction n="0.2075" ref="mb_Si"/>
      <fraction n="0.0700" ref="mb_Ca"/>
      <fraction n="0.0512" ref="mb_C"/>
      <fraction n="0.0379" ref="mb_Mg"/>
      <fraction n="0.0244" ref="mb_Al"/>
      <fraction n="0.0147" ref="mb_H"/>
      <fraction n="0.0111" ref="mb_Fe"/>
      <fraction n="0.0081" ref="mb_K"/>
      <fraction n="0.0034" ref="mb_Na"/>
    </material>
  </materials>
  <solids>
{solids}
  </solids>
  <structure>
{volumes}
    <volume name="vol_mb_world">
      <materialref ref="MB_AIR"/>
      <solidref ref="mb_world"/>
      <physvol name="pv_mb_overburden"><volumeref ref="vol_mb_overburden"/>{upright}</physvol>
      <physvol name="pv_mb_enclosure"><volumeref ref="vol_mb_enclosure"/>{upright}</physvol>
{entrance_placements}
    </volume>
  </structure>
  <setup name="Default" version="1.0">
    <world ref="vol_mb_world"/>
  </setup>
</gdml>
"""


_MINIBOONE_GDML = _build_miniboone_gdml()


def ensure_miniboone_gdml(abs_dir: str,
                          filename: str = "gdml/miniboone_enclosure.gdml") -> str:
    """Write the MiniBooNE detector and enclosure GDML if not already present.

    The file is generated locally (there is no remote URL), so this must
    run before ``_ensure_gdml_files`` sees the MiniBooNE source spec.
    Returns the relative *filename* (matching the _DETECTOR_SPECS entry).
    """
    from siren.download import atomic_output_path

    path = os.path.join(abs_dir, filename)
    if not os.path.isfile(path):
        with atomic_output_path(path) as tmp:
            with open(tmp, "w", encoding="utf-8") as f:
                f.write(_MINIBOONE_GDML)
    return filename


# MicroBooNE detector and LArTF building, from the uboonecode microboonev12
# `_nowires` export. SIREN-data hosts the byte-identical upstream file
# (uboone/ubcore 03c0bb06, tag v10_26_00); the URL pins an immutable revision
# and the SHA-256 fixes the contents.
#
# The SIREN copy drops one placement: volVacuumSpace, a 1483 x 512 x 1483 m
# vacuum box above grade (a cosmic-generation convenience) that would
# otherwise replace the composite's atmosphere over the whole site.
_UB_DATA_COMMIT = "df2d5a77fedfacafca0a913203609d17b8521f4e"
_MICROBOONE_SOURCE = {
    "file": "gdml/microboonev12_nowires.gdml",
    "url": ("https://raw.githubusercontent.com/SIREN-Generator/SIREN-data/"
            f"{_UB_DATA_COMMIT}/detectors/SBN/v1/MicroBooNE/microboonev12_nowires.gdml"),
    "sha256": "a33e1d1d17b148bd2ecffe5fd79e7fdbb4b904f7b4e636258fa562caa7d0215c",
}
_UB_DROPPED_VOLUMES = ("volVacuumSpace",)
_UB_PHYSVOL = re.compile(
    r'\s*<physvol[^>]*>(?:(?!</physvol>).)*?<volumeref\s+ref="(?P<ref>[^"]+)"'
    r'(?:(?!</physvol>).)*?</physvol>', re.S)


def _strip_physvols(gdml_text: str, dropped: tuple[str, ...]) -> tuple[str, int]:
    """Remove every <physvol> placing one of *dropped* volumes.

    Returns the edited text and the number of placements removed. Volume
    definitions are untouched, so an unplaced volume simply stays unused.
    """
    count = 0

    def _replace(match):
        nonlocal count
        if match.group("ref") in dropped:
            count += 1
            return ""
        return match.group(0)

    return _UB_PHYSVOL.sub(_replace, gdml_text), count


def ensure_microboone_gdml(abs_dir: str,
                           filename: str = "gdml/microboonev12_nowires_siren.gdml") -> str:
    """Fetch the uboonecode geometry and write the SIREN copy.

    Downloads ``microboonev12_nowires.gdml`` if absent and checks its SHA-256
    on every call, then rebuilds the copy without the LArSoft vacuum box and
    rewrites *filename* if it differs. Must run before ``_ensure_gdml_files``
    sees the MicroBooNE spec, which has no URL. Returns the relative
    *filename*.
    """
    from siren.download import ensure_files, atomic_output_path

    raw_path = os.path.join(abs_dir, _MICROBOONE_SOURCE["file"])
    ensure_files([{"path": raw_path, "url": _MICROBOONE_SOURCE["url"],
                   "sha256": _MICROBOONE_SOURCE["sha256"]}])

    # ensure_files checks the digest only when it downloads, so check it here:
    # a stale or corrupt cached file must not be composed.
    expected = _MICROBOONE_SOURCE["sha256"]
    with open(raw_path, "rb") as f:
        raw = f.read()
    digest = hashlib.sha256(raw).hexdigest()
    if digest != expected:
        raise RuntimeError(
            f"SHA-256 mismatch for {raw_path}:\n"
            f"  expected: {expected}\n  got:      {digest}")

    text, removed = _strip_physvols(raw.decode("utf-8"), _UB_DROPPED_VOLUMES)
    if removed > len(_UB_DROPPED_VOLUMES):
        raise ValueError(
            f"{raw_path}: expected at most one placement of each of "
            f"{_UB_DROPPED_VOLUMES}, removed {removed}")
    # Apache-2.0 asks that modified copies be marked: say so in the file.
    marker = ("<!-- Derived by SIREN from " + _MICROBOONE_SOURCE["file"].split("/")[-1]
              + " (uboone/ubcore microboonev12, sha256 " + expected
              + "): the placements of " + ", ".join(_UB_DROPPED_VOLUMES)
              + " were removed. -->\n")
    head, sep, tail = text.partition("?>\n")
    derived = (head + sep + marker + tail if sep else marker + text).encode("utf-8")

    # Rebuilt on every call (about 25 ms), so an edited or stale copy is never
    # reused; the atomic replace means concurrent callers never find it missing.
    path = os.path.join(abs_dir, filename)
    try:
        with open(path, "rb") as f:
            current = f.read()
    except FileNotFoundError:
        current = None
    if current != derived:
        with atomic_output_path(path) as tmp:
            with open(tmp, "wb") as f:
                f.write(derived)
    return filename

def build_composite(
    abs_dir: str,
    sources: list[dict[str, Any]],
    cache_name: str = "composite.gdml",
) -> str:
    """Build a stub GDML that references source files via <file> elements.

    Each source dict has keys:
      file     : relative path to GDML file
      prefix   : name prefix (used for physvol naming only)
      position : (x, y, z) in meters (BNB frame)
      rotation : (rx, ry, rz) GDML Euler angles in radians, or None
      unwrap   : if True, set as_assembly="true" on the <file> element

    Returns the path to the written stub GDML. Its filename adds a digest of
    the generated contents to cache_name, so different compositions cannot
    replace one another between generation and loading. Identical contents
    share a path and are published atomically. Older compositions are retained
    because other readers may still use them.
    """
    from siren.download import atomic_output_path

    _ensure_gdml_files(abs_dir, sources)

    physvols = []
    for spec in sources:
        if not spec.get("file"):
            continue
        prefix = spec["prefix"]
        pos = spec["position"]
        rot = spec.get("rotation")
        as_asm = ' as_assembly="true"' if spec.get("unwrap", False) else ""

        pv = []
        pv.append(f'      <physvol name="pv_{prefix}">')
        pv.append(f'        <file name="{spec["file"]}"{as_asm}/>')
        pv.append(f'        <position unit="m" x="{pos[0]:.6f}" y="{pos[1]:.6f}" z="{pos[2]:.6f}"/>')
        if rot is not None:
            pv.append(f'        <rotation unit="rad" x="{rot[0]:.10f}" y="{rot[1]:.10f}" z="{rot[2]:.10f}"/>')
        pv.append('      </physvol>')
        physvols.append("\n".join(pv))

    source_physvols = "\n".join(physvols)

    # GDML <box> x/y/z are FULL widths (GDMLSolidParser ParseBox); these are
    # the full site-volume dimensions, and the slab heights below are full
    # heights derived from top/bottom coordinates.
    box_x = 1800.0
    box_y = 400.0
    box_z = 2600.0

    atmo_height = box_y
    # atmo_center_y = 0

    till_top_y = _FNAL_SITE_GRADE_Y
    till_bottom_y = till_top_y - _TILL_THICKNESS
    till_height = till_top_y - till_bottom_y
    till_center_y = 0.5 * (till_top_y + till_bottom_y)

    bedrock_top_y = till_bottom_y
    bedrock_bottom_y = -box_y / 2.0
    bedrock_height = bedrock_top_y - bedrock_bottom_y
    bedrock_center_y = 0.5 * (bedrock_top_y + bedrock_bottom_y)

    bnb_berm_length = 110.9408
    bnb_berm_width = 16.0
    bnb_berm_height = _BNB_BERM_Y * 2.0
    bnb_berm_center_y = 0

    materials_xml = _build_materials_xml()

    stub = f"""\
<?xml version="1.0"?>
<gdml>
  <define/>
  <materials>
{materials_xml}
  </materials>
  <solids>
    <box name="sol_atmosphere" lunit="m" x="{box_x}" y="{atmo_height}" z="{box_z}"/>
    <box name="sol_glacial_till" lunit="m" x="{box_x}" y="{till_height}" z="{box_z}"/>
    <box name="sol_dolomite_bedrock" lunit="m" x="{box_x}" y="{bedrock_height}" z="{box_z}"/>
    <box name="sol_bnb_berm" lunit="m" x="{bnb_berm_width}" y="{bnb_berm_height}" z="{bnb_berm_length}"/>
  </solids>
  <structure>
    <volume name="vol_glacial_till">
      <materialref ref="env_GlacialTill"/>
      <solidref ref="sol_glacial_till"/>
    </volume>
    <volume name="vol_dolomite_bedrock">
      <materialref ref="env_Dolomite"/>
      <solidref ref="sol_dolomite_bedrock"/>
    </volume>
    <volume name="vol_bnb_berm">
        <materialref ref="env_GlacialTill"/>
        <solidref ref="sol_bnb_berm"/>
    </volume>
    <volume name="vol_atmosphere">
      <materialref ref="env_Air"/>
      <solidref ref="sol_atmosphere"/>
      <physvol name="pv_glacial_till">
        <volumeref ref="vol_glacial_till"/>
        <position unit="m" x="0" y="{till_center_y + _MB_Y_BNB:.4f}" z="0"/>
      </physvol>
      <physvol name="pv_dolomite_bedrock">
        <volumeref ref="vol_dolomite_bedrock"/>
        <position unit="m" x="0" y="{bedrock_center_y + _MB_Y_BNB:.4f}" z="0"/>
      </physvol>
      <physvol name="pv_bnb_berm">
          <volumeref ref="vol_bnb_berm"/>
          <position unit="m" x="0" y="{bnb_berm_center_y + _MB_Y_BNB:.4f}" z="0"/>
      </physvol>
{source_physvols}
    </volume>
  </structure>
  <setup name="Default" version="1.0">
    <world ref="vol_atmosphere"/>
  </setup>
</gdml>
"""

    digest = hashlib.sha256(stub.encode("utf-8")).hexdigest()
    stem, extension = os.path.splitext(cache_name)
    cache_path = os.path.join(abs_dir, f"{stem}_{digest}{extension}")
    with atomic_output_path(cache_path) as tmp_path:
        with open(tmp_path, "w", encoding="utf-8") as f:
            f.write(stub)

    return cache_path
