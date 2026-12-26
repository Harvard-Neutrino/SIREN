"""
Particle type aliases auto-generated from the C++ ``ParticleType`` enum.

Usage::

    import siren
    siren.particles.NuMu
    siren.particles.Electron   # convenience alias for EMinus

All members of the C++ enum are available as module-level attributes.
Human-friendly aliases (``Electron`` for ``EMinus``, etc.) are added
on top.  The full enum remains available at
``siren.dataclasses.ParticleType``.
"""

import math
import warnings

from .errors import ConfigurationError

from . import dataclasses as _dc

_PT = _dc.ParticleType

# ------------------------------------------------------------------ #
#  Auto-export every enum member as a module-level attribute           #
# ------------------------------------------------------------------ #

_name_to_type = {}
_sentinel = _PT.NuMu  # known member to identify the enum type

for _name in dir(_PT):
    if _name.startswith("_"):
        continue
    _val = getattr(_PT, _name)
    if isinstance(_val, type(_sentinel)):
        globals()[_name] = _val
        _name_to_type[_name] = _val

# ------------------------------------------------------------------ #
#  Human-friendly aliases                                              #
# ------------------------------------------------------------------ #

_aliases = {
    "Electron": "EMinus",
    "Positron": "EPlus",
    "Muon": "MuMinus",
    "Proton": "PPlus",
}

for _alias, _canonical in _aliases.items():
    if _canonical in _name_to_type:
        globals()[_alias] = _name_to_type[_canonical]
        _name_to_type[_alias] = _name_to_type[_canonical]

# Clean up loop variables from module namespace
del _name, _val, _alias, _canonical, _sentinel


def resolve(name_or_type):
    """Resolve a particle name, a ParticleType or a PDG code to a ParticleType.

    Parameters
    ----------
    name_or_type : str, ParticleType or int
        A name such as ``"NuMu"``, a ``ParticleType``, or a PDG code such as 14.

    Raises
    ------
    ValueError
        If the name or the PDG code is not a known particle.
    TypeError
        If the argument is none of these types.
    """
    if isinstance(name_or_type, type(_PT.NuMu)):
        return name_or_type
    if isinstance(name_or_type, str):
        if name_or_type in _name_to_type:
            return _name_to_type[name_or_type]
        raise ValueError(
            f"Unknown particle type: {name_or_type!r}. "
            f"Available: {', '.join(sorted(_name_to_type.keys()))}"
        )
    if isinstance(name_or_type, int) and not isinstance(name_or_type, bool):
        ptype = _PT(name_or_type)
        if ptype.name == "???" and ptype not in _defined_mass:
            raise ValueError(f"Unknown PDG code: {name_or_type}")
        return ptype
    raise TypeError(
        f"Expected a particle name, a ParticleType or a PDG code, got {type(name_or_type).__name__}"
    )


# ------------------------------------------------------------------ #
#  Particles and masses added by the user                              #
# ------------------------------------------------------------------ #

# Masses given through define() [GeV], by ParticleType.
_defined_mass = {}


def mass(name_or_type):
    """Mass in GeV: the one given to ``define()``, else the one built into SIREN."""
    ptype = resolve(name_or_type)
    if ptype in _defined_mass:
        return _defined_mass[ptype]
    try:
        return _dc.GetParticleMass(ptype)
    except ValueError as exc:
        raise ConfigurationError(
            f"No mass for particle {ptype} (PDG {int(ptype)}); register it "
            "with particles.define() or override SecondaryMasses().") from exc


def define(name, pdg, mass):
    """Add a particle, or change the mass of one added before.

    name: becomes ``siren.particles.<name>`` and a name that ``resolve`` accepts.
    pdg: the PDG code. The particle is ``ParticleType(pdg)``.
    mass: the mass [GeV] that the Python models and Vertex use for it.

    Repeating a definition changes nothing. A new mass for a particle that
    was defined before replaces the old one and gives a UserWarning.

    Raises ConfigurationError for a name that belongs to another code, for a
    code that has another name, and for a new mass of a particle whose mass
    is built into SIREN, because the C++ models keep the built-in one.

    Returns the ParticleType.
    """
    if not isinstance(name, str):
        raise TypeError("particle name must be a string, got {}".format(type(name).__name__))
    if (not name.isidentifier() or name.startswith("_")
            or (name in globals() and name not in _name_to_type)):
        raise ValueError("particle name must be an unreserved public identifier")
    pdg = int(pdg)
    mass = float(mass)
    if not math.isfinite(mass) or mass < 0:
        raise ValueError("particle mass must be finite and non-negative")
    ptype = _PT(pdg)

    # One name has one code, and a code gets no second name here.
    if name in _name_to_type and _name_to_type[name] != ptype:
        raise ConfigurationError(
            f"particle name {name!r} is already registered with "
            f"pdg={int(_name_to_type[name])} (requested pdg={pdg})")
    if name not in _name_to_type:
        other_names = sorted(n for n, t in _name_to_type.items() if t == ptype)
        if other_names:
            raise ConfigurationError(
                f"pdg={pdg} is already registered under name {other_names[0]!r} "
                f"(requested name {name!r})")

    try:
        builtin_mass = _dc.GetParticleMass(ptype)
    except ValueError:
        builtin_mass = None
    if builtin_mass is not None and not math.isclose(mass, builtin_mass, rel_tol=1e-12):
        raise ConfigurationError(
            f"{name!r} is a built-in particle with mass={builtin_mass}, which "
            f"the C++ processes use; define() cannot change it (requested mass={mass})")
    previous = _defined_mass.get(ptype)
    if previous is not None and previous != mass:
        warnings.warn(
            f"the mass of {name} (PDG {pdg}) changes from {previous} to {mass} GeV. "
            "Models and injectors made before this call may keep the old mass.",
            UserWarning, stacklevel=2)

    _name_to_type[name] = ptype
    _defined_mass[ptype] = mass
    globals()[name] = ptype
    return ptype
