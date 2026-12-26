"""The measures that the C++ cross section models declare.

A model states the variables of its FinalStateProbability with a measure.
Each test checks that the differential cross section, taken per unit of that
measure, integrates to the total cross section. The C++ test
ModelMeasures_TEST.cxx does the same for ElasticScattering, which has no
Python class.
"""

import math
import os

import numpy as np
import pytest

siren = pytest.importorskip("siren")

ParticleType = siren.dataclasses.Particle.ParticleType


# ------------------------------------------------------------------ #
#  DarkNewsCrossSection: dsigma/dQ^2                                   #
# ------------------------------------------------------------------ #

PROTON_MASS = 0.938272  # GeV
HNL_MASS = 0.1          # GeV
LAMBDA2 = 0.1           # GeV^2, scale of the dipole form of the test model
NEUTRINO_ENERGY = 3.0   # GeV


class DipoleUpscattering(siren.interactions.DarkNewsCrossSection):
    """nu_mu p -> N4 p with dsigma/dQ^2 = 1 / (1 + Q^2 / LAMBDA2)^2 cm^2 GeV^-2
    between the kinematic limits of Q^2."""

    def __init__(self):
        siren.interactions.DarkNewsCrossSection.__init__(self)

    def GetPossiblePrimaries(self):
        return [ParticleType.NuMu]

    def GetPossibleTargets(self):
        return [ParticleType.PPlus]

    def GetPossibleTargetsFromPrimary(self, primary_type):
        return [ParticleType.PPlus] if primary_type == ParticleType.NuMu else []

    def GetPossibleSignatures(self):
        signature = siren.dataclasses.InteractionSignature()
        signature.primary_type = ParticleType.NuMu
        signature.target_type = ParticleType.PPlus
        signature.secondary_types = [ParticleType.N4, ParticleType.PPlus]
        return [signature]

    def GetPossibleSignaturesFromParents(self, primary_type, target_type):
        if (primary_type, target_type) == (ParticleType.NuMu, ParticleType.PPlus):
            return self.GetPossibleSignatures()
        return []

    def InteractionThreshold(self, record):
        return HNL_MASS + HNL_MASS**2 / (2 * PROTON_MASS)

    def q2_limits(self, energy):
        # From the momenta in the centre-of-mass frame of a massless neutrino
        # and a proton at rest.
        s = PROTON_MASS**2 + 2 * PROTON_MASS * energy
        p1 = (s - PROTON_MASS**2) / (2 * math.sqrt(s))
        e3 = (s + HNL_MASS**2 - PROTON_MASS**2) / (2 * math.sqrt(s))
        p3 = math.sqrt(e3**2 - HNL_MASS**2)
        return 2 * p1 * (e3 - p3) - HNL_MASS**2, 2 * p1 * (e3 + p3) - HNL_MASS**2

    def Q2Min(self, record):
        return self.q2_limits(record.primary_momentum[0])[0]

    def Q2Max(self, record):
        return self.q2_limits(record.primary_momentum[0])[1]

    def TargetMass(self, target_type):
        return PROTON_MASS

    def SecondaryMasses(self, secondary_types):
        return [HNL_MASS, PROTON_MASS]

    def SecondaryHelicities(self, record):
        return [record.primary_helicity, record.target_helicity]

    def DifferentialCrossSection(self, arg1, target=None, energy=None, Q2=None):
        if Q2 is None:
            # Called with a record: Q^2 = -(p1 - p3)^2.
            p1 = np.array(arg1.primary_momentum)
            p3 = np.array(arg1.secondary_momenta[0])
            q = p1 - p3
            Q2 = -(q[0]**2 - q[1:] @ q[1:])
            energy = p1[0]
        low, high = self.q2_limits(energy)
        if Q2 < low or Q2 > high:
            return 0.0
        return 1.0 / (1.0 + Q2 / LAMBDA2)**2

    def TotalCrossSection(self, arg1, energy=None, target=None):
        if energy is None:
            energy = arg1.primary_momentum[0]
        low, high = self.q2_limits(energy)
        return LAMBDA2 * (1.0 / (1.0 + low / LAMBDA2) - 1.0 / (1.0 + high / LAMBDA2))


def upscattering_record(model):
    record = siren.dataclasses.InteractionRecord()
    record.signature = model.GetPossibleSignatures()[0]
    record.primary_mass = 0.0
    record.primary_momentum = [NEUTRINO_ENERGY, 0, 0, NEUTRINO_ENERGY]
    record.primary_helicity = -0.5
    record.target_mass = PROTON_MASS
    record.secondary_masses = [HNL_MASS, PROTON_MASS]
    return record


def test_darknews_cross_section_declares_q2():
    model = DipoleUpscattering()
    signature = model.GetPossibleSignatures()[0]
    assert model.MeasureForSignature(signature) == siren.Measure.Q2()
    assert model.DifferentialCrossSectionUnit(signature) == "cm^2 GeV^-2"


def test_darknews_cross_section_closes_in_q2():
    model = DipoleUpscattering()
    report = siren.closure.check_closure(model, upscattering_record(model), samples=4000, seed=17)
    assert report.ok, str(report)


class PerLogQ2(DipoleUpscattering):
    """The same total, with a differential per ln(Q^2) and not per Q^2."""

    def DifferentialCrossSection(self, arg1, target=None, energy=None, Q2=None):
        if Q2 is None:
            q = np.array(arg1.primary_momentum) - np.array(arg1.secondary_momenta[0])
            Q2 = -(q[0]**2 - q[1:] @ q[1:])
            energy = arg1.primary_momentum[0]
        return Q2 * DipoleUpscattering.DifferentialCrossSection(self, None, target, energy, Q2)


def test_a_density_in_another_variable_does_not_close_in_q2():
    model = PerLogQ2()
    report = siren.closure.check_closure(model, upscattering_record(model), samples=4000, seed=18)
    assert not report.ok, str(report)
    assert report.checks["normalization"] == "failed", str(report)


# ------------------------------------------------------------------ #
#  DISFromSpline and HNLDISFromSpline: d^2sigma/dx dy                  #
# ------------------------------------------------------------------ #

def integral_over_x_and_y(differential, points=200):
    """Integral of differential(x, y) over 1e-6 < x, y < 1, by the midpoint
    rule in log10(x) and log10(y): dx dy = x y ln(10)^2 dlog10(x) dlog10(y)."""
    edges = np.linspace(-6.0, 0.0, points + 1)
    centers = 10**(0.5 * (edges[1:] + edges[:-1]))
    step = edges[1] - edges[0]
    total = 0.0
    for x in centers:
        for y in centers:
            total += differential(x, y) * x * y
    return total * (math.log(10) * step)**2


def csms_splines(name):
    """Path of a CSMS spline file inside the installed package. The test is
    skipped where the files have not been downloaded."""
    path = os.path.join(siren._util.resource_package_dir(), "processes", "CSMSDISSplines",
                        "CSMSDISSplines-v1.0", name)
    if not os.path.isfile(path):
        pytest.skip("the CSMS spline files are not installed: %s" % path)
    return path


def test_dis_from_spline_is_normalized_per_x_and_y():
    model = siren.interactions.DISFromSpline(
        csms_splines("dsdxdy_nu_CC_iso.fits"), csms_splines("sigma_nu_CC_iso.fits"),
        [ParticleType.NuMu], [ParticleType.Nucleon], "m")
    signature = model.GetPossibleSignatures()[0]
    assert model.MeasureForSignature(signature) == siren.Measure.BjorkenXY()
    # x and y carry no unit.
    assert model.DifferentialCrossSectionUnit(signature) == "cm^2"

    energy = 1e4  # GeV
    muon_mass = siren.particles.mass("MuMinus")
    integral = integral_over_x_and_y(
        lambda x, y: model.DifferentialCrossSection(energy, x, y, muon_mass, float("nan")))
    assert integral == pytest.approx(model.TotalCrossSection(ParticleType.NuMu, energy), rel=0.01)


def test_hnl_dis_from_spline_declares_x_and_y():
    # The model is built without spline files: the measure does not depend on them.
    model = siren.interactions.HNLDISFromSpline()
    signature = siren.dataclasses.InteractionSignature()
    signature.primary_type = ParticleType.NuMu
    signature.target_type = ParticleType.Nucleon
    signature.secondary_types = [ParticleType.N4, ParticleType.Hadrons]
    assert model.MeasureForSignature(signature) == siren.Measure.BjorkenXY()
    assert model.DifferentialCrossSectionUnit(signature) == "cm^2"
