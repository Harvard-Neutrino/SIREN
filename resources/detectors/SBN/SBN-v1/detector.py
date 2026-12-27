"""
SBN detector loader.

Composes BNB beamline + NuMI beamline + detector GDML files into a single
composite geometry in BNB-frame coordinates, then loads via the SIREN GDML
parser. Missing GDML files are downloaded automatically.

Usage:
    from siren._util import load_detector

    # Local-only (default): just the GDML site geology (~500 m around
    # detectors). Use for beam neutrino studies where all interactions
    # are near the beamline and detector.
    model = load_detector("SBN", detector="ICARUS")

    # Full Earth model (PREM + atmosphere + local Moho correction).
    # Use for atmospheric neutrinos or BSM searches with interactions
    # far from the detector.
    model = load_detector("SBN", detector="ICARUS", earth_model=True)
"""

import importlib.util
import os
import sys

_THIS_DIR = os.path.dirname(os.path.realpath(__file__))


def _load_sibling(name, filename):
    fqn = f"siren._sbn.{name}"
    if fqn in sys.modules:
        return sys.modules[fqn]
    spec = importlib.util.spec_from_file_location(
        fqn, os.path.join(_THIS_DIR, filename))
    mod = importlib.util.module_from_spec(spec)
    sys.modules[fqn] = mod
    try:
        spec.loader.exec_module(mod)
    except Exception:
        del sys.modules[fqn]
        raise
    return mod


geo = _load_sibling("sbn_geometry", "sbn_geometry.py")
sbn_loader = _load_sibling("sbn_loader", "sbn_loader.py")

from siren.download import writable_data_dir
_ABS_DIR = writable_data_dir(_THIS_DIR)

_DATA_BASE = (
    "https://raw.githubusercontent.com/SIREN-Generator/SIREN-data/"
    "main/detectors/SBN/v1"
)


_NUMI_CONFIGS = {
    "ME": {
        "file": "gdml/numi_ME_g4export_2026-09-17.gdml",
        # Immutable data revision, usable before or after the data PR merges.
        "url": ("https://raw.githubusercontent.com/SIREN-Generator/SIREN-data/"
                "328413f691b33052a77b1955c7de0820a17cb7a4/"
                "detectors/SBN/v1/NuMI/numi_ME_g4export_2026-09-17.gdml"),
        "sha256": "730466f287196d65a7fee074203014471faee6be0fbfa3da4769046d92355ed7",
    },
}


def _beamline_sources(lbnf=False, numi_config="ME"):
    """Beamline GDML sources placed in the BNB world.

    Always includes the BNB and NuMI beamlines. The DUNE LBNF beam (g4lbnf)
    is appended only when ``lbnf=True`` -- it is the DUNE beamline (~700 KB /
    911 volumes), off by default so SBN-only loads stay lean.
    """
    numi_config = str(numi_config).upper()
    if numi_config not in _NUMI_CONFIGS:
        raise ValueError(
            f'Unsupported NuMI configuration "{numi_config}". '
            f'Supported configurations: {", ".join(_NUMI_CONFIGS)}')
    numi_spec = _NUMI_CONFIGS[numi_config]
    T_numi = geo.transform("NuMI", "BNB")
    numi_origin_bnb = T_numi.apply([0.0, 0.0, 0.0])
    numi_rx, numi_ry, numi_rz = geo.gdml_rotation_angles(T_numi.R.T)
    sources = [
        {
            "file": "gdml/BooNE_50m.gdml",
            "prefix": "bnb",
            "position": (0.0, 0.0, geo.SAND_CENTER_Z_BNB_M),
            "rotation": None,
            "unwrap": False,
            "url": f"{_DATA_BASE}/BNB/BooNE_50m.gdml",
            "sha256": "70d3a5ef55062b8bfc3c94cc7ddc559dce09dec03d670dddd5286518d80f12da",
        },
        {
            **numi_spec,
            "prefix": "numi",
            "position": tuple(numi_origin_bnb),
            "rotation": (numi_rx, numi_ry, numi_rz),
            "unwrap": False,
        },
    ]
    if lbnf:
        # DUNE LBNF beamline (g4lbnf export, OptEngDesignJul2020). Placed via
        # the LBNF->BNB edge in sbn_geometry (MI-10/MI-60 FSCS survey bridged
        # through NuMI; horizontal ~10-15 m; vertical y_up=8.369 m, MCZero at
        # site grade = MiniBooNE room floor). Provenance: the LBNF/ README in
        # SIREN-data.
        T_lbnf = geo.transform("LBNF", "BNB")
        lbnf_origin_bnb = T_lbnf.apply([0.0, 0.0, 0.0])
        lbnf_rx, lbnf_ry, lbnf_rz = geo.gdml_rotation_angles(T_lbnf.R.T)
        sources.append({
            "file": "gdml/g4lbnf.gdml",
            "prefix": "lbnf",
            "position": tuple(lbnf_origin_bnb),
            "rotation": (lbnf_rx, lbnf_ry, lbnf_rz),
            "unwrap": False,
            "url": f"{_DATA_BASE}/LBNF/g4lbnf.gdml",
            "sha256": "f0e0f32cc3cf45fb1a783d84d470a5d2caa06b7ba667648482f8e4137d507cdc",
        })
    return sources

# The ICARUS and SBND files describe part of the air in their buildings only by
# their world box. unwrap=True drops that box, and the glacial till of the site
# would fill these rooms. "indoor_air" gives a box of air, with its center and
# full widths in meters in the frame of the detector file. It is placed after
# the till and before the detector, so walls, floors and the detector replace
# it wherever they are.
_DETECTOR_SPECS = {
    "ICARUS": {
        "file": "gdml/icarus_refactored_nounderscore_20230918_nowires.gdml",
        "prefix": "icarus",
        "unwrap": True,
        # Inside of the building walls (AirBuilding_int), from the top of the
        # hall floor at y = -3.5528 m to the roof at y = 18.0200 m.
        "indoor_air": {
            "center": (0.0, 7.2336, 4.281),
            "size": (18.7476, 21.5728, 38.5476),
        },
        "url": f"{_DATA_BASE}/ICARUS/icarus_refactored_nounderscore_20230918_nowires.gdml",
        "sha256": "3f68961a21fa037d3278c3235e48920cfc85a306adc5437f296dd7c09f095cd1",
    },
    "SBND": {
        "file": "gdml/sbnd_v02_06.gdml",
        "prefix": "sbnd",
        "unwrap": True,
        # Inside of the building walls (boxBuldingInner), from the building
        # base to the ceiling. The detector pit below is complete in the file.
        "indoor_air": {
            "center": (0.0, 11.2735, 2.2),
            "size": (12.8016, 9.906, 27.6352),
        },
        "url": f"{_DATA_BASE}/SBND/sbnd_v02_06.gdml",
        "sha256": "224a0efa55e66b1fb3b527937e4a899854c2bbab367db3659e55466c4e7f013a",
    },
    # MiniBooNE: spherical mineral-oil tank (inner oil + veto shell + steel
    # shell, in an air vault), generated locally by
    # sbn_loader.ensure_miniboone_gdml (no remote URL). Placed at the G4BNB
    # bsim::Location (0, 1.896, 541.34) m via the MiniBooNE_local frame.
    # unwrap=True: the MB_AIR bounding world box is dropped (as_assembly) so
    # the enclosure volumes sit directly in the site geology; keeping it as a
    # real sector would carve an air box out of the surrounding glacial till.
    "MiniBooNE": {
        "file": "gdml/miniboone_tank.gdml",
        "prefix": "miniboone",
        "unwrap": True,
        "url": None,
        "sha256": "",
    },
    # MicroBooNE: the uboonecode production geometry without wires, derived by
    # sbn_loader.ensure_microboone_gdml, which drops the LArSoft vacuum box;
    # the entry therefore has no URL. Its frame puts the TPC centre 468.55 m
    # from the target, the published baseline.
    # unwrap=True: the LArSoft Air world box is dropped (as_assembly) so the
    # building and its ground sit directly in the site geology.
    "MicroBooNE": {
        "file": "gdml/microboonev12_nowires_siren.gdml",
        "prefix": "microboone",
        "unwrap": True,
        "url": None,
        "sha256": "",
    },
    # DUNE near-detector hall (ND-LAr + TMS + SAND), material-aggregated from
    # dunendggd @ TDR_Production_geometry_v_1.2.0 with DUNENDGGD_AGGREGATE=1
    # (fine readout/straws/slabs collapsed to homogenized blocks; active LAr
    # volTPCActive preserved). Placed via the DUNE_ND -> LBNF -> BNB edges in
    # sbn_geometry (~555 m downstream of the LBNF target, on the beam axis).
    # unwrap=True: place the hall+rock contents, not the dunendggd world box.
    # Provenance: the DUNE_ND/ README in SIREN-data.
    "DUNE_ND": {
        "file": "gdml/nd_hall_with_lar_tms_sand.gdml",
        "prefix": "dune_nd",
        "unwrap": True,
        "url": f"{_DATA_BASE}/DUNE_ND/nd_hall_with_lar_tms_sand.gdml",
        "sha256": "b277cb887dba1dae1a3d6358eccdd7338e4e07c51b022b519eb70491d36ba243",
    },
}


# Detectors whose GDML is produced locally by sbn_loader (generated for
# MiniBooNE, derived from the pinned uboonecode download for MicroBooNE)
# rather than downloaded through the spec entry.
_GENERATED_GDML = {
    "MiniBooNE": sbn_loader.ensure_miniboone_gdml,
    "MicroBooNE": sbn_loader.ensure_microboone_gdml,
}


def fetch_data():
    """Download GDML files for all detectors (called by siren-download --fetch)."""
    # The MiniBooNE and MicroBooNE spec entries carry no URL; produce their
    # files first so _ensure_gdml_files finds them present rather than
    # failing to download.
    for ensure_gdml in _GENERATED_GDML.values():
        ensure_gdml(_ABS_DIR)
    all_sources = list(_beamline_sources(lbnf=True))
    for spec in _DETECTOR_SPECS.values():
        if spec.get("file"):
            all_sources.append(spec)
    sbn_loader._ensure_gdml_files(_ABS_DIR, all_sources)


def load_detector(detector=None, earth_model=False, lbnf=False, numi_config="ME"):
    """Load an SBN detector model.

    Parameters
    ----------
    detector : str
        Which detector to load: "ICARUS", "SBND", "MicroBooNE", "MiniBooNE",
        or "DUNE_ND" (the aggregated DUNE near-detector hall, placed on the
        LBNF beam axis ~555 m downstream of the LBNF target; pair with
        lbnf=True to also place the LBNF beamline).
    earth_model : bool, optional
        If *False* (default), only load the GDML site-geology volume
        (beamlines, detector, local stratigraphy within ~500 m).
        Use this for beam-neutrino studies where all interactions
        are near the beamline.

        If *True*, embed the GDML geometry in a full PREM Earth
        model with a multi-shell atmosphere and a local Moho
        correction for the Midwest crust.  Use this for atmospheric
        neutrino studies or BSM searches where interactions can occur
        far from the detector.
    lbnf : bool, optional
        If *True*, also place the DUNE LBNF beamline (g4lbnf) in the
        BNB world via the LBNF->BNB transform (MCZero at site grade,
        ~263 m west of the BNB target).  Off by default: it is the DUNE
        beam (~700 KB / 911 volumes), not part of an SBN-only model.

    numi_config : str, optional
        NuMI beamline geometry configuration, case-insensitive. Only "ME"
        (medium energy / NOvA) is currently supported and is the default.
        Other values raise ValueError before downloading or composing geometry.
        This selects mechanical geometry, not a neutrino flux or horn polarity.

    Returns
    -------
    DetectorModel
    """
    if detector is None:
        raise TypeError(
            '"detector" is a required argument. '
            'Choose from: ' + ", ".join(_DETECTOR_SPECS.keys()))

    detector = str(detector)
    if detector not in _DETECTOR_SPECS:
        raise ValueError(
            f'Unknown detector "{detector}". '
            f'Choose from: {", ".join(_DETECTOR_SPECS.keys())}')

    spec = _DETECTOR_SPECS[detector]
    # Reject unsupported configurations before generating files or downloading.
    sources = list(_beamline_sources(lbnf=lbnf, numi_config=numi_config))

    # The MiniBooNE tank is generated and the MicroBooNE geometry is derived
    # from its pinned download before the composite is built.
    if detector in _GENERATED_GDML:
        _GENERATED_GDML[detector](_ABS_DIR)

    from siren.detector import DetectorModel, GeometryPosition
    from siren.math import Vector3D, Quaternion, Matrix3D

    T_det_to_bnb = geo.detector_transform(detector, "BNB")
    origin_bnb = T_det_to_bnb.t

    # DetectorRotation is an active rotation (r_geo = R @ r_det + origin),
    # so it uses the det-to-bnb rotation directly.
    R = T_det_to_bnb.R
    det_quat = Quaternion()
    det_quat.SetMatrix(Matrix3D(
        R[0, 0], R[0, 1], R[0, 2],
        R[1, 0], R[1, 1], R[1, 2],
        R[2, 0], R[2, 1], R[2, 2]))

    # GDML <physvol> rotation is passive (SIREN applies M^T), so we need
    # M = R_det_to_bnb^T (the inverse rotation). None when identity.
    det_rotation = None
    is_rotated = (abs(det_quat.X) > 1e-12
                  or abs(det_quat.Y) > 1e-12
                  or abs(det_quat.Z) > 1e-12)
    if is_rotated:
        rx, ry, rz = geo.gdml_rotation_angles(T_det_to_bnb.R.T)
        det_rotation = (rx, ry, rz)

    indoor_air = spec.get("indoor_air")
    if indoor_air is not None:
        sources.append({
            "air_box": indoor_air["size"],
            "prefix": f"{spec['prefix']}_indoor_air",
            "position": tuple(T_det_to_bnb.apply(indoor_air["center"])),
            "rotation": det_rotation,
        })

    if spec["file"] is not None:
        sources.append({
            "file": spec["file"],
            "prefix": spec["prefix"],
            "position": tuple(origin_bnb),
            "rotation": det_rotation,
            "unwrap": spec["unwrap"],
            "url": spec.get("url"),
            "sha256": spec.get("sha256", ""),
        })

    cache_name = f"composite_{detector.lower()}.gdml"
    cache_path = sbn_loader.build_composite(_ABS_DIR, sources, cache_name)

    model = DetectorModel()
    model.LoadGDML(cache_path)

    if earth_model:
        earth = _load_sibling("earth_model", "earth_model.py")
        earth.add_earth_model(model, sbn_loader._FNAL_SITE_GRADE_Y + geo.T_MiniBooNE_local[1])

    # DetectorOrigin is the point in BNB (geometry) coordinates that
    # corresponds to (0,0,0) in DetectorCoordinates. We place it at
    # the geometric center of the LAr volume (from the Detector entry
    # in sbn_geometry) so that injectors aiming at the detector origin
    # hit the middle of the active volume, not e.g. the cathode plane.
    #
    # DetectorRotation is the active rotation from detector-local axes
    # to geometry (BNB) axes: r_geo = R @ r_det + DetectorOrigin.
    det_info = geo.DETECTORS[detector]
    det_center_bnb = T_det_to_bnb.apply(det_info.center_native)
    model.DetectorOrigin = GeometryPosition(
        Vector3D(det_center_bnb[0], det_center_bnb[1], det_center_bnb[2]))
    model.DetectorRotation = det_quat

    return model
