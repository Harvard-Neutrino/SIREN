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
        if ptype.name == "???" and name_or_type not in _name_to_pdg.values():
            raise ValueError(f"Unknown PDG code: {name_or_type}")
        return ptype
    raise TypeError(
        f"Expected a particle name, a ParticleType or a PDG code, got {type(name_or_type).__name__}"
    )


# ------------------------------------------------------------------ #
#  User-defined (BSM) particle registration                            #
# ------------------------------------------------------------------ #

# name -> pdg code and name -> mass (GeV) for particles added via define().
_name_to_pdg = {}
_name_to_mass = {}


def mass(name_or_type):
    """Mass in GeV from ``define()``, falling back to SIREN's built-in masses."""
    ptype = resolve(name_or_type)
    for name, value in _name_to_mass.items():
        if _name_to_type[name] == ptype:
            return value
    try:
        return _dc.GetParticleMass(ptype)
    except ValueError as exc:
        raise ConfigurationError(
            f"No mass for particle {ptype} (PDG {int(ptype)}); register it "
            "with particles.define() or override SecondaryMasses().") from exc


def define(name, pdg, mass):
    """Register a named particle so ``resolve(name)`` returns a ParticleType.

    The C++ ``ParticleType`` enum is PDG-coded (its members are the PDG
    integers themselves, e.g. ``N4 = 5914``), so a new BSM particle is
    represented by constructing ``ParticleType(pdg)`` from its PDG code --
    no new enum member is created. ``mass`` (GeV) supplies the default
    daughter mass in Python authoring models. The C++ mass table is unchanged,
    so a built-in particle keeps its built-in mass: define() refuses another.

    Registering ``name``/``pdg`` with the values already on file (the exact
    same pdg and mass) is a no-op.  Registering ``name`` or ``pdg`` with a
    DIFFERENT pdg/mass than already registered raises ConfigurationError --
    this catches accidental redefinition rather than silently rebinding a
    name or code already in use.

    Parameters
    ----------
    name : str
        The identifier to register (becomes ``siren.particles.<name>`` and
        resolvable via ``resolve(name)``).
    pdg : int
        The PDG code identifying this particle's ParticleType.
    mass : float
        Mass in GeV, recorded in ``_name_to_mass``.

    Returns
    -------
    ParticleType
        The resolved (constructed-from-pdg) ParticleType, also stored at
        ``siren.particles.<name>``.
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

    for other_name, other_mass in _name_to_mass.items():
        if _name_to_type[other_name] == ptype and other_mass != mass:
            raise ConfigurationError(
                f"pdg={pdg} already has mass={other_mass} under {other_name!r} "
                f"(requested mass={mass})")

    if name in _name_to_type:
        existing = _name_to_type[name]
        existing_pdg = _name_to_pdg.get(name, int(existing))
        if name in _name_to_mass:
            # A name carrying both pdg and mass: both must match for the
            # re-registration to be an idempotent no-op.
            same = existing_pdg == pdg and _name_to_mass[name] == mass
        else:
            # A built-in enum member's own name collides here on its first
            # define(): its pdg (the bare enum value) must match. The supplied
            # mass is recorded so a later mismatched mass is rejected.
            same = existing_pdg == pdg
        if not same:
            raise ConfigurationError(
                f"particle name {name!r} is already registered with "
                f"pdg={existing_pdg}, mass={_name_to_mass.get(name)} "
                f"(requested pdg={pdg}, mass={mass})")
        if name not in _name_to_mass:
            # The C++ processes keep their own mass of a built-in particle, so
            # a different mass here would hold in Python models only.
            try:
                builtin_mass = _dc.GetParticleMass(existing)
            except ValueError:
                builtin_mass = None
            if builtin_mass is not None and not math.isclose(mass, builtin_mass, rel_tol=1e-12):
                raise ConfigurationError(
                    f"{name!r} is a built-in particle with mass={builtin_mass}, which "
                    f"the C++ processes use; define() cannot change it (requested mass={mass})")
            _name_to_mass[name] = mass
        return existing

    # A pdg code already in use -- under a different define()d name or a
    # built-in enum member -- is a conflict.
    for other_name, other_type in _name_to_type.items():
        other_pdg = _name_to_pdg.get(other_name, int(other_type))
        if other_pdg == pdg and other_name != name:
            raise ConfigurationError(
                f"pdg={pdg} is already registered under name {other_name!r} "
                f"(requested name {name!r})")

    _name_to_type[name] = ptype
    _name_to_pdg[name] = pdg
    _name_to_mass[name] = mass
    globals()[name] = ptype
    return ptype
