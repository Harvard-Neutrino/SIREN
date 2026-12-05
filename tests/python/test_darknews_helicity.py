"""The helicity case of DarkNews upscattering follows the event into its weight.

DarkNews has one upscattering case per helicity of the upscattered fermion
(h_upscattered = -1 conserving, +1 flipping), with different dsigma/dQ2. The
sampled case is stored as the fermion's helicity, its decay uses the matching
decay case, and the production density of the record is that of the same case.
"""

import math
import os
from types import SimpleNamespace

import numpy as np
import pytest

siren = pytest.importorskip("siren")
pytest.importorskip("DarkNews")

from siren import _util

ParticleType = siren.dataclasses.Particle.ParticleType

DARKNEWS_DIR = os.path.join(
    os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))),
    "resources",
    "processes",
    "DarkNewsTables",
)
M_UPS = 0.1  # GeV, the upscattered fermion
M_TARGET = 37.2155  # GeV, Ar40


class _Particle:
    """Compares equal to its PDG code, like DarkNews particle objects."""

    def __init__(self, pdgid):
        self.pdgid = pdgid

    def __eq__(self, other):
        return int(other) == self.pdgid if isinstance(other, int) else other is self

    __hash__ = object.__hash__


def _cross_section(h_upscattered, scale, projectile=14):
    """PyDarkNewsCrossSection of a stand-in DarkNews case: `projectile` (PDG code)
    + Ar40 -> N4 + Ar40, coherent, in the helicity case h_upscattered, with
    dsigma/dQ2 = scale / (1 + Q2 / 0.01 GeV^2)^2 and sigma = scale * E."""
    path = os.path.join(DARKNEWS_DIR, "DarkNewsCrossSection.py")
    if not os.path.isfile(path):
        pytest.skip("DarkNewsCrossSection.py not present")
    module = _util.load_module("siren_test_darknews_cross_section_helicity", path)
    ups_case = SimpleNamespace(
        TheoryModel=SimpleNamespace(HNLtype="dirac"),
        nuclear_target=SimpleNamespace(pdgid=1000180400, name="Ar40"),
        target=SimpleNamespace(pdgid=1000180400, name="Ar40", is_nucleus=False),  # no form factor to divide out
        nu_projectile=_Particle(projectile),
        nu_upscattered=_Particle(int(ParticleType.N4)),
        scattering_regime="coherent",
        h_upscattered=h_upscattered,
        Ethreshold=0.12,
        MA=M_TARGET,
        m_ups=M_UPS,
        diff_xsec_Q2=lambda energy, q2: np.atleast_1d(scale / (1.0 + np.asarray(q2) / 0.01) ** 2),
        total_xsec=lambda energy: scale * energy,
    )
    cross_section = module.PyDarkNewsCrossSection(ups_case, always_interpolate=False)
    # The class evaluates the DarkNews amplitude itself; the stand-in has none.
    cross_section._dxsec_dQ2 = lambda energy, q2: np.squeeze(ups_case.diff_xsec_Q2(energy, q2))[()]
    return cross_section


def _upscattering_record(cross_section, stored_helicity, beam_helicity=-0.5, energy=0.3, q2=1e-3):
    """nu + target (at rest) -> fermion + target at momentum transfer q2 (GeV^2),
    with stored_helicity on the fermion (0: none stored)."""
    e3 = energy - q2 / (2.0 * M_TARGET)
    p3 = math.sqrt(e3**2 - M_UPS**2)
    cos = (energy * e3 - 0.5 * (q2 + M_UPS**2)) / (energy * p3)
    fermion = np.array([e3, p3 * math.sqrt(1.0 - cos**2), 0.0, p3 * cos])
    record = siren.dataclasses.InteractionRecord()
    record.signature = cross_section.GetPossibleSignatures()[0]
    record.primary_mass = 0.0
    record.primary_momentum = [energy, 0.0, 0.0, energy]
    record.primary_helicity = beam_helicity
    record.target_mass = M_TARGET
    record.secondary_momenta = [list(fermion), list(np.array([energy + M_TARGET, 0.0, 0.0, energy]) - fermion)]
    record.secondary_masses = [M_UPS, M_TARGET]
    record.secondary_helicities = [stored_helicity, 0.0]
    return record


@pytest.mark.parametrize("beam,hnl", [(14, ParticleType.N4), (-14, ParticleType.N4Bar)])
def test_signature_lists_the_secondaries(beam, hnl):
    """The secondaries are the HNL the beam makes (N4 from a neutrino, N4Bar from
    an antineutrino, N4 from either for a Majorana HNL) and the recoiling nucleus."""
    xs = _cross_section(-1, 1e-40, beam)
    signature = xs.GetPossibleSignatures()[0]
    assert list(signature.secondary_types) == [hnl, ParticleType.Ar40Nucleus]
    assert xs.GetPossibleSignaturesFromParents(ParticleType(beam), ParticleType.Ar40Nucleus) == [signature]
    xs.ups_case.TheoryModel.HNLtype = "majorana"
    assert xs.GetPossibleSignatures()[0].secondary_types[0] == ParticleType.N4


def test_hydrogen_target_preserves_outgoing_proton():
    """On hydrogen the target is the H nucleus and the recoil a proton."""
    xs = _cross_section(-1, 1e-40)
    proton = SimpleNamespace(pdgid=2212, name="proton")
    xs.ups_case.nuclear_target = proton
    xs.ups_case.target = proton
    signature = xs.GetPossibleSignatures()[0]
    assert signature.target_type == ParticleType.HNucleus
    assert list(signature.secondary_types) == [ParticleType.N4, ParticleType.PPlus]


def test_unsigned_antineutrino_record_requires_legacy_model():
    """An antineutrino record whose HNL is N4 has density zero for a cross section
    that makes N4Bar, and is accepted with signed_hnl=False, the convention in
    which the HNL is N4 from either beam."""
    xs = _cross_section(-1, 1e-40, projectile=-14)
    record = _upscattering_record(xs, stored_helicity=0.5, beam_helicity=0.5)
    assert xs.DifferentialCrossSection(record) > 0
    signature = record.signature
    signature.secondary_types = [ParticleType.N4, ParticleType.Ar40Nucleus]
    record.signature = signature
    assert xs.DifferentialCrossSection(record) == 0
    xs.signed_hnl = False
    assert xs.DifferentialCrossSection(record) > 0


# Physical helicity of the upscattered fermion, as DarkNews's event writer
# assigns it: the beam's helicity (-1/2 neutrino, +1/2 antineutrino) for
# helicity-conserving production (h_upscattered = -1), the opposite one for
# helicity-flipping production (h_upscattered = +1).
PHYSICAL_HELICITY = {
    (14, -1): -0.5,
    (14, +1): +0.5,
    (-14, -1): +0.5,
    (-14, +1): -0.5,
}


@pytest.mark.parametrize("projectile,h_upscattered", sorted(PHYSICAL_HELICITY))
@pytest.mark.parametrize("beam_record_has_helicity", [True, False])
def test_stored_helicity_is_the_physical_one(projectile, h_upscattered, beam_record_has_helicity):
    """For both beam signs, and also when the beam record carries no helicity (0)."""
    cross_section = _cross_section(h_upscattered, 1e-40, projectile)
    record = siren.dataclasses.InteractionRecord()
    beam_helicity = -0.5 if projectile > 0 else +0.5
    record.primary_helicity = beam_helicity if beam_record_has_helicity else 0.0
    assert cross_section.SecondaryHelicities(record)[0] == PHYSICAL_HELICITY[projectile, h_upscattered]


@pytest.mark.parametrize("projectile", [14, -14])
@pytest.mark.parametrize("beam_record_has_helicity", [True, False])
def test_production_density_follows_the_stored_case(projectile, beam_record_has_helicity):
    """A record labelled with the physical helicity gets the density of the case that made it."""
    conserving, flipping = _cross_section(-1, 1e-40, projectile), _cross_section(+1, 5.5e-39, projectile)
    q2 = 1e-3
    # dsigma/dQ2 of each case at q2, by h_upscattered
    density = {-1: 1e-40 / (1.0 + q2 / 0.01) ** 2, +1: 5.5e-39 / (1.0 + q2 / 0.01) ** 2}
    beam_helicity = (-0.5 if projectile > 0 else +0.5) if beam_record_has_helicity else 0.0
    for sampled, other in ((conserving, flipping), (flipping, conserving)):
        h = sampled.ups_case.h_upscattered
        record = _upscattering_record(
            sampled, stored_helicity=PHYSICAL_HELICITY[projectile, h], beam_helicity=beam_helicity, q2=q2)
        assert sampled.DifferentialCrossSection(record) == pytest.approx(density[h], rel=1e-6, abs=0)
        assert other.DifferentialCrossSection(record) == 0
        # the native density of the final state, dsigma/dQ2 over sigma
        assert sampled.FinalStateProbability(record) == pytest.approx(
            density[h] / sampled.TotalCrossSection(record), rel=1e-6, abs=0)
        assert other.FinalStateProbability(record) == 0

    # A record without a stored helicity is not conditioned
    record = _upscattering_record(conserving, stored_helicity=0.0, q2=q2)
    assert conserving.DifferentialCrossSection(record) > 0 and flipping.DifferentialCrossSection(record) > 0
