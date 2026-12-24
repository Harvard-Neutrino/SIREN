// The measure that a model declares must be the one in which its
// FinalStateProbability is a density. Here the density is converted from the
// declared measure to the solid angle in the centre-of-mass frame and
// integrated over all directions. The result is 1 only for the right measure.

#include <cmath>

#include <gtest/gtest.h>

#include "SIREN/dataclasses/InteractionRecord.h"
#include "SIREN/dataclasses/Particle.h"
#include "SIREN/dataclasses/PhaseSpaceConvention.h"
#include "SIREN/injection/PhaseSpaceDensity.h"
#include "SIREN/interactions/ElasticScattering.h"
#include "SIREN/utilities/Constants.h"

using siren::dataclasses::InteractionRecord;
using siren::dataclasses::ParticleType;
using siren::dataclasses::PhaseSpaceMeasure;
using siren::dataclasses::PhaseSpaceTopology;

namespace {

// A muon neutrino of `energy` [GeV] along +z scatters on an electron at rest.
// The outgoing neutrino leaves at `cos_theta` in the centre-of-mass frame, in
// the x-z plane.
InteractionRecord NeutrinoElectronRecord(double energy, double cos_theta) {
    double m = siren::utilities::Constants::electronMass;
    double s = m * m + 2.0 * m * energy;
    double p_cm = (s - m * m) / (2.0 * std::sqrt(s));
    // Boost from the centre-of-mass frame to the laboratory.
    double gamma = (energy + m) / std::sqrt(s);
    double beta = energy / (energy + m);
    double nu_energy = gamma * p_cm * (1.0 + beta * cos_theta);
    double nu_px = p_cm * std::sqrt(1.0 - cos_theta * cos_theta);
    double nu_pz = gamma * p_cm * (cos_theta + beta);

    InteractionRecord record;
    record.signature.primary_type = ParticleType::NuMu;
    record.signature.target_type = ParticleType::EMinus;
    record.signature.secondary_types = {ParticleType::NuMu, ParticleType::EMinus};
    record.primary_mass = 0.0;
    record.primary_momentum = {energy, 0.0, 0.0, energy};
    record.target_mass = m;
    record.secondary_masses = {0.0, m};
    record.secondary_momenta = {
        {nu_energy, nu_px, 0.0, nu_pz},
        {energy + m - nu_energy, -nu_px, 0.0, energy - nu_pz}};
    return record;
}

} // namespace

TEST(ModelMeasures, ElasticScatteringIsNormalizedPerY) {
    siren::interactions::ElasticScattering model;
    const double energy = 1.0; // GeV
    PhaseSpaceMeasure declared = model.MeasureForSignature(
        NeutrinoElectronRecord(energy, 0.0).signature);
    EXPECT_EQ(declared, PhaseSpaceMeasure::FixedMassY());
    EXPECT_EQ(model.DifferentialCrossSectionUnit(
        NeutrinoElectronRecord(energy, 0.0).signature), "cm^2");

    // Midpoint rule in cos(theta). The density does not depend on the azimuth.
    const int steps = 2000;
    double integral = 0.0;
    for (int i = 0; i < steps; ++i) {
        double cos_theta = -1.0 + (i + 0.5) * 2.0 / steps;
        InteractionRecord record = NeutrinoElectronRecord(energy, cos_theta);
        double per_solid_angle = siren::injection::ConvertPhaseSpaceDensity(
            model.FinalStateProbability(record), declared,
            PhaseSpaceMeasure::SolidAngleRest(),
            PhaseSpaceTopology::Scatter2to2, record);
        integral += per_solid_angle * 2.0 * M_PI * (2.0 / steps);
    }
    EXPECT_NEAR(integral, 1.0, 1e-3);
}
