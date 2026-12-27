"""check_closure in every measure that has a reference sampler.

Each model samples the direction of its first daughter uniformly in the rest
frame (decay) or in the centre-of-mass frame (scattering), and states the
density of that distribution in its own measure. A correct density passes. A
density that leaves out the Jacobian of its measure fails the normalization.
"""

import math

import pytest

siren = pytest.importorskip("siren")
from siren import closure

PROTON_MASS = siren.particles.mass("PPlus")
NEUTRINO_ENERGY = 1.0  # GeV, on a proton at rest
HNL_MASS = 0.02        # GeV
HNL_BOOST = 3.0        # Lorentz factor of the decaying HNL


def write_isotropic_final_state(record, total, random):
    """Draw the first daughter uniformly in the rest frame of `total`."""
    masses = list(record.record.secondary_masses)
    momenta = closure._isotropic_two_body(total, masses, random)
    for secondary, momentum, mass in zip(record.get_secondary_particle_records(), momenta, masses):
        secondary.four_momentum = momentum
        secondary.mass = mass


# ------------------------------------------------------------------ #
#  Two-body decay of a heavy neutral lepton into two massless          #
#  particles, in its three measures                                    #
# ------------------------------------------------------------------ #

class IsotropicDecay(siren.DecayModel):
    primary = "N4"
    secondaries = ("NuLight", "Gamma")
    measure = siren.Measure.SolidAngleRest()
    jacobian = True

    def SecondaryMasses(self, types):
        return [0.0, 0.0]

    def partial_width(self):
        return 1.0

    def differential_width(self, record):
        name = self.measure.type.name
        if name == "SolidAngleRest":
            return 1.0 / (4 * math.pi)
        if name == "CosThetaRest":
            return 0.5 if self.jacobian else 1.0 / (4 * math.pi)
        # SolidAngleLab: dOmega_rest / dOmega_lab = (E_lab / E_rest)^2 for a
        # massless daughter, with E_rest = M / 2.
        ratio = record.secondary_momenta[0][0] / (HNL_MASS / 2)
        return (ratio**2 if self.jacobian else 1.0) / (4 * math.pi)

    def sample(self, record, random):
        write_isotropic_final_state(record, list(record.record.primary_momentum), random)


def decay_record(model):
    record = siren.dataclasses.InteractionRecord()
    record.signature = model.GetPossibleSignatures()[0]
    record.primary_mass = HNL_MASS
    record.primary_momentum = [HNL_MASS * HNL_BOOST, 0, 0, HNL_MASS * math.sqrt(HNL_BOOST**2 - 1)]
    record.secondary_masses = [0.0, 0.0]
    return record


# ------------------------------------------------------------------ #
#  Elastic scattering of a muon neutrino on a proton at rest, in its  #
#  five measures                                                       #
# ------------------------------------------------------------------ #

class IsotropicScattering(siren.CrossSectionModel):
    primary = "NuMu"
    target = "PPlus"
    secondaries = ("NuMu", "PPlus")
    measure = siren.Measure.SolidAngleRest()
    jacobian = True

    def total_cross_section(self, record):
        return 1.0

    def differential_cross_section(self, record):
        s = PROTON_MASS**2 + 2 * NEUTRINO_ENERGY * PROTON_MASS
        p_cm = (s - PROTON_MASS**2) / (2 * math.sqrt(s))
        # For a direction uniform in the centre-of-mass frame, Q^2 and y are
        # uniform: dQ^2 / dcos(theta) = 2 p_cm^2 and
        # dy / dcos(theta) = p_cm / sqrt(s) (massless neutrino on a proton).
        by_measure = {
            "SolidAngleRest": 1.0 / (4 * math.pi),
            "Q2": 1.0 / (4 * p_cm**2),
            "Q2Phi": 1.0 / (8 * math.pi * p_cm**2),
            "FixedMassY": math.sqrt(s) / (2 * p_cm),
            "FixedMassYPhi": math.sqrt(s) / (4 * math.pi * p_cm),
        }
        name = self.measure.type.name
        if not self.jacobian:
            # Leave out the factor 1 / (2 pi) of the azimuth.
            return by_measure[name.replace("Phi", "")]
        return by_measure[name]

    def sample(self, record, random):
        total = list(record.record.primary_momentum)
        total[0] += record.record.target_mass
        write_isotropic_final_state(record, total, random)


def scattering_record(model):
    record = siren.dataclasses.InteractionRecord()
    record.signature = model.GetPossibleSignatures()[0]
    record.primary_mass = 0.0
    record.primary_momentum = [NEUTRINO_ENERGY, 0, 0, NEUTRINO_ENERGY]
    record.target_mass = PROTON_MASS
    record.secondary_masses = [0.0, PROTON_MASS]
    return record


DECAY_MEASURES = ["SolidAngleRest", "CosThetaRest", "SolidAngleLab"]
SCATTERING_MEASURES = ["SolidAngleRest", "Q2", "Q2Phi", "FixedMassY", "FixedMassYPhi"]


@pytest.mark.parametrize("name", DECAY_MEASURES)
def test_decay_with_the_right_density_passes(name):
    model = IsotropicDecay()
    model.measure = getattr(siren.Measure, name)()
    report = siren.closure.check_closure(model, decay_record(model), samples=4000, seed=3)
    assert report.ok, str(report)
    assert set(report.moment_z) == {"costheta_secondary0_rest", "cosphi_secondary0_rest",
                                    "sinphi_secondary0_rest"}


@pytest.mark.parametrize("name,failed_check", [("CosThetaRest", "normalization"),
                                               ("SolidAngleLab", "shape")])
def test_decay_without_the_jacobian_fails(name, failed_check):
    # Without the Jacobian a density in SolidAngleLab is still normalized,
    # since the laboratory solid angle also covers 4 pi; its shape is wrong.
    model = IsotropicDecay()
    model.measure = getattr(siren.Measure, name)()
    model.jacobian = False
    report = siren.closure.check_closure(model, decay_record(model), samples=4000, seed=3)
    assert report.checks[failed_check] == "failed", str(report)


@pytest.mark.parametrize("name", SCATTERING_MEASURES)
def test_scattering_with_the_right_density_passes(name):
    model = IsotropicScattering()
    model.measure = getattr(siren.Measure, name)()
    report = siren.closure.check_closure(model, scattering_record(model), samples=4000, seed=5)
    assert report.ok, str(report)
    assert "costheta_secondary0_cm" in report.moment_z


@pytest.mark.parametrize("name", ["Q2Phi", "FixedMassYPhi"])
def test_scattering_without_the_azimuth_factor_fails(name):
    model = IsotropicScattering()
    model.measure = getattr(siren.Measure, name)()
    model.jacobian = False
    report = siren.closure.check_closure(model, scattering_record(model), samples=4000, seed=5)
    assert report.checks["normalization"] == "failed", str(report)
    assert report.normalization[0] == pytest.approx(2 * math.pi, rel=0.01)


def test_deep_inelastic_measures_have_no_reference():
    class InBjorkenXY(IsotropicScattering):
        measure = siren.Measure.BjorkenXY()

        def differential_cross_section(self, record):
            return 1.0

    model = InBjorkenXY()
    report = siren.closure.check_closure(model, scattering_record(model), samples=200)
    assert report.status == "incomplete"
    assert any("No reference sampler" in note and "BjorkenXY" in note for note in report.notes)
