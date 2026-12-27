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
    # Glacial till at Fermilab (FERMILAB-TM-2083, Tables 1 and 2), with the
    # mean moisture of 13.15%. The measured oxygen exceeds what minerals and
    # water can bind; the unexplained 13.4% of the mass is assumed to be quartz.
    ("env_GlacialTill", "solid", 2.15, {
        (8, 16): 0.5717, (14, 28): 0.2075, (20, 40): 0.0700, (6, 12): 0.0512,
        (12, 24): 0.0379, (13, 27): 0.0244, (1, 1): 0.0147, (26, 56): 0.0111,
        (19, 39): 0.0081, (11, 23): 0.0034,
    }),
    # Silurian dolomite, CaMg(CO3)2.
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


# Top of the glacial till for all detectors, in meters above the center of the
# MiniBooNE tank. The LBNF origin in sbn_geometry.py must be at the same level.
_FNAL_SITE_GRADE_Y = 6.4733
_MB_Y_BNB = 1.89614  # m, tank center above the BNB beam axis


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

    Where two sources overlap, the later one replaces the earlier one.

    Each source dict has keys:
      file     : relative path to GDML file
      volume   : name of the volume to place, by default the world volume
      air_box  : full widths (x, y, z) in meters of a box of air, which is
                 placed instead of a file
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
    air_box_solids = []
    air_box_volumes = []
    for spec in sources:
        air_box = spec.get("air_box")
        if not spec.get("file") and air_box is None:
            continue
        prefix = spec["prefix"]
        pos = spec["position"]
        rot = spec.get("rotation")
        volname = f' volname="{spec["volume"]}"' if spec.get("volume") else ""
        as_asm = ' as_assembly="true"' if spec.get("unwrap", False) else ""

        pv = []
        pv.append(f'      <physvol name="pv_{prefix}">')
        if air_box is not None:
            air_box_solids.append(
                f'    <box name="sol_{prefix}" lunit="m" x="{air_box[0]}" y="{air_box[1]}" z="{air_box[2]}"/>\n')
            air_box_volumes.append(
                f'    <volume name="vol_{prefix}">\n'
                f'      <materialref ref="env_Air"/>\n'
                f'      <solidref ref="sol_{prefix}"/>\n'
                f'    </volume>\n')
            pv.append(f'        <volumeref ref="vol_{prefix}"/>')
        else:
            pv.append(f'        <file name="{spec["file"]}"{volname}{as_asm}/>')
        pv.append(f'        <position unit="m" x="{pos[0]:.6f}" y="{pos[1]:.6f}" z="{pos[2]:.6f}"/>')
        if rot is not None:
            pv.append(f'        <rotation unit="rad" x="{rot[0]:.10f}" y="{rot[1]:.10f}" z="{rot[2]:.10f}"/>')
        pv.append('      </physvol>')
        physvols.append("\n".join(pv))

    source_physvols = "\n".join(physvols)
    air_solids_xml = "".join(air_box_solids)
    air_volumes_xml = "".join(air_box_volumes)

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
{air_solids_xml}  </solids>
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
{air_volumes_xml}    <volume name="vol_atmosphere">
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
