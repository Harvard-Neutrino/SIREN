import os
from typing import Tuple, List, Any, Optional
import siren
import collections
from siren.download import ensure_zenodo_archive, ensure_zenodo_files, writable_data_dir, resolve_data_path

base_path = os.path.dirname(os.path.abspath(__file__))

_ZENODO_RECORD = "20129082"
_ZENODO_FILE = "processes.zip"
_ZENODO_PREFIX = "processes/CSMSDISSplines/CSMSDISSplines-v1.0"

_RESOURCES_ROOT = None
_DOWNLOAD_DIR = None

def _get_dirs():
    global _RESOURCES_ROOT, _DOWNLOAD_DIR
    if _RESOURCES_ROOT is None:
        _RESOURCES_ROOT = writable_data_dir(os.path.normpath(os.path.join(base_path, "..", "..", "..")))
        _DOWNLOAD_DIR = os.path.join(_RESOURCES_ROOT, _ZENODO_PREFIX)
    return _RESOURCES_ROOT, _DOWNLOAD_DIR


def fetch_data():
    """Download data files from Zenodo (called by siren-download --fetch)."""
    resources_root, _ = _get_dirs()
    ensure_zenodo_archive(_ZENODO_RECORD, _ZENODO_FILE, resources_root,
                          prefix=_ZENODO_PREFIX)


# Shower model of GammaDISFromSpline (https://doi.org/10.5281/zenodo.25897500)
_SHOWER_RECORD = "25897500"
_SHOWER_FILE = "shower_model.json"
_SHOWER_SHA256 = "5b1ab6a94ddec43de8ce36623a0cf7a73fd9b698c28413aa9e3ef8f07688d063"
_SHOWER_DIR = os.path.normpath(os.path.join(base_path, "..", "..", "..", "showers", "GammaShowerModel-v1.0"))


def fetch_shower_model():
    """Download the GammaDISFromSpline shower model from Zenodo if needed; return its path."""
    download_dir = writable_data_dir(_SHOWER_DIR)
    path = resolve_data_path(_SHOWER_DIR, download_dir, _SHOWER_FILE)
    if not os.path.isfile(path):
        ensure_zenodo_files(_SHOWER_RECORD, [{"name": _SHOWER_FILE, "sha256": _SHOWER_SHA256}],
                            download_dir)
        path = os.path.join(download_dir, _SHOWER_FILE)
    return path

neutrinos = [
        siren.dataclasses.Particle.ParticleType.NuE,
        siren.dataclasses.Particle.ParticleType.NuMu,
        siren.dataclasses.Particle.ParticleType.NuTau,
]
antineutrinos = [
        siren.dataclasses.Particle.ParticleType.NuEBar,
        siren.dataclasses.Particle.ParticleType.NuMuBar,
        siren.dataclasses.Particle.ParticleType.NuTauBar,
]
processes = ["CC", "NC"]


def _get_primary_types(primary_types):
    if primary_types is None:
        primary_types = [
                siren.dataclasses.Particle.ParticleType.NuE,
                siren.dataclasses.Particle.ParticleType.NuMu,
                siren.dataclasses.Particle.ParticleType.NuTau,
                siren.dataclasses.Particle.ParticleType.NuEBar,
                siren.dataclasses.Particle.ParticleType.NuMuBar,
                siren.dataclasses.Particle.ParticleType.NuTauBar,
        ]

    supported_primaries = neutrinos + antineutrinos
    for i, p in enumerate(primary_types):
        if p not in supported_primaries:
            raise ValueError(f"primary_types[{i}] \"{p}\" not supported")

    if len(primary_types) == 0:
        print("Warning: len(primary_types) == 0")

    return primary_types

def _get_isoscalar(isoscalar):
    if isoscalar is None:
        isoscalar = True

    if not isoscalar:
        raise ValueError("Non-isoscalar splines are not supported for CSMSDISSplines-v1.0")

    return isoscalar


def _get_target_types(isoscalar, target_types):
    if target_types is None:
        if isoscalar:
            target_types = [siren.dataclasses.Particle.ParticleType.Nucleon]
        else:
            target_types = [siren.dataclasses.Particle.ParticleType.PPlus, siren.dataclasses.Particle.ParticleType.Neutron]

    if len(target_types) == 0:
        print("Warning: len(target_types) == 0")

    return target_types

def _get_process_types(process_types):
    if process_types is None:
        process_types = ["CC", "NC"]

    for i, p in enumerate(process_types):
        if p not in processes:
            raise ValueError(f"process_types[{i}] \"{p}\" not supported. Allowed proccesses are {processes}")

    if len(process_types) == 0:
        print("Warning: len(process_types) == 0")

    return process_types


def load_processes(
    primary_types: Optional[List[siren.dataclasses.Particle.ParticleType]] = None,
    target_types: Optional[List[siren.dataclasses.Particle.ParticleType]] = None,
    isoscalar: Optional[bool] = None,
    process_types: Optional[List[str]] = None,
    gamma_showers: bool = False,
    shower_model_path: Optional[str] = None,
    pythia_data_path: Optional[str] = None,
    pdf_set: Optional[str] = None,
    ):
    """gamma_showers=True uses GammaDISFromSpline instead of DISFromSpline, with the
    shower model downloaded from Zenodo; shower_model_path selects another model file."""

    fetch_data()
    if gamma_showers and shower_model_path is None:
        shower_model_path = fetch_shower_model()

    primary_types = _get_primary_types(primary_types)
    isoscalar = _get_isoscalar(isoscalar)
    target_types = _get_target_types(isoscalar, target_types)
    process_types = _get_process_types(process_types)

    neutrino_types = [t for t in primary_types if t in neutrinos]
    antineutrino_types = [t for t in primary_types if t in antineutrinos]

    primary_processes = []
    primary_processes_dict = collections.defaultdict(list)

    _, download_dir = _get_dirs()
    for process_type in process_types:
        for primaries, nunubar in [[neutrinos, "nu"], [antineutrinos, "nubar"]]:
            if isoscalar:
                dxs_file = resolve_data_path(base_path, download_dir, f"dsdxdy_{nunubar}_{process_type}_iso.fits")
                xs_file = resolve_data_path(base_path, download_dir, f"sigma_{nunubar}_{process_type}_iso.fits")
                if gamma_showers or shower_model_path is not None:
                    if not hasattr(siren.interactions, "GammaDISFromSpline"):
                        raise RuntimeError("GammaDISFromSpline requires SIREN built with SIREN_WITH_PYTHIA8=ON")
                    xs = siren.interactions.GammaDISFromSpline(
                        dxs_file, xs_file, primaries, target_types,
                        shower_model_path, pythia_data_path or "",
                        pdf_set if pdf_set is not None else "LHAPDF6:HERAPDF20_NLO_EIG", "m")
                else:
                    xs = siren.interactions.DISFromSpline(dxs_file, xs_file, primaries, target_types, "m")
                primary_processes.append(xs)
                for primary_type in primaries:
                    primary_processes_dict[primary_type].append(xs)
            else:
                pass

    return dict(primary_processes_dict), {}

