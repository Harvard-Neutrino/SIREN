#include <gtest/gtest.h>

#include "PhaseSpaceTestFixtures.h"
#include "../PhaseSpaceJacobian.h"
#include "SIREN/dataclasses/InteractionRecord.h"
#include "SIREN/dataclasses/ParticleType.h"
#include "SIREN/detector/ConstantDensityDistribution.h"
#include "SIREN/detector/DetectorModel.h"
#include "SIREN/geometry/Sphere.h"
#include "SIREN/injection/FinalStateProbability.h"
#include "SIREN/injection/MixtureProposal.h"
#include "SIREN/injection/PhaseSpaceDensity.h"
#include "SIREN/injection/Process.h"
#include "SIREN/interactions/CrossSection.h"
#include "SIREN/interactions/InteractionCollection.h"
#include "SIREN/math/TwoBodyKinematics.h"
#include "SIREN/utilities/Errors.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>
#include <memory>
#include <optional>
#include <random>
#include <string>
#include <utility>
#include <vector>

// Tests of PhaseSpaceDensity.cxx: the table of allowed conversions, the
// conversion of a density between measures and the choice of a common measure.

using siren::dataclasses::InteractionRecord;
using siren::injection::MixtureProposal;
using siren::injection::PhaseSpaceMeasure;
using siren::injection::PhaseSpaceTopology;
using siren::injection::test::ConstantProposal;
using siren::injection::test::TwoBodyDecayRecord;
using siren::dataclasses::ParticleType;
using siren::geometry::Sphere;
using siren::math::TwoBodyRestMomentum;
using siren::math::TwoBodyRestEnergy;
using siren::injection::test::ScatteringRecord;
using siren::injection::test::SignatureWithSecondaries;
using siren::injection::test::MixedSignatureCrossSection;
using siren::injection::test::ConfigurableProposal;

namespace {

InteractionRecord BoostedAsymmetricTwoBodyDecayRecord() {
    constexpr double parent_mass = 4.0;
    constexpr double daughter_0_mass = 0.4;
    constexpr double daughter_1_mass = 1.7;
    constexpr double gamma = 1.5;
    double beta = std::sqrt(1.0 - 1.0 / (gamma * gamma));
    constexpr double daughter_1_cos_rest = 0.35;

    double p_rest = siren::math::TwoBodyRestMomentum(
        parent_mass, daughter_1_mass, daughter_0_mass);
    double sin_rest = std::sqrt(
        1.0 - daughter_1_cos_rest * daughter_1_cos_rest);
    double px_1_rest = p_rest * sin_rest;
    double pz_1_rest = p_rest * daughter_1_cos_rest;
    double E_1_rest = siren::math::TwoBodyRestEnergy(
        parent_mass, daughter_1_mass, daughter_0_mass);
    double E_0_rest = siren::math::TwoBodyRestEnergy(
        parent_mass, daughter_0_mass, daughter_1_mass);

    auto boost = [beta](double E_rest, double px_rest, double pz_rest) {
        constexpr double gamma = 1.5;
        return std::array<double, 4>{
            gamma * (E_rest + beta * pz_rest),
            px_rest,
            0.0,
            gamma * (pz_rest + beta * E_rest)};
    };

    InteractionRecord record;
    record.signature.secondary_types = {
        siren::dataclasses::ParticleType::unknown,
        siren::dataclasses::ParticleType::unknown};
    record.primary_mass = parent_mass;
    record.primary_momentum = {
        gamma * parent_mass, 0.0, 0.0, gamma * beta * parent_mass};
    record.secondary_masses = {daughter_0_mass, daughter_1_mass};
    record.secondary_momenta = {
        boost(E_0_rest, -px_1_rest, -pz_1_rest),
        boost(E_1_rest, px_1_rest, pz_1_rest)};
    return record;
}

double DecayLabJacobian(
    InteractionRecord const & record,
    int daughter_index,
    double expected_cos_rest)
{
    int other_index = 1 - daughter_index;
    double parent_p = record.primary_momentum[3];
    double parent_E = record.primary_momentum[0];
    double beta = parent_p / parent_E;
    double gamma = parent_E / record.primary_mass;
    double daughter_mass = record.secondary_masses[daughter_index];
    double other_mass = record.secondary_masses[other_index];
    double p_rest = siren::math::TwoBodyRestMomentum(
        record.primary_mass, daughter_mass, other_mass);
    double E_rest = siren::math::TwoBodyRestEnergy(
        record.primary_mass, daughter_mass, other_mass);
    auto const & momentum = record.secondary_momenta[daughter_index];
    double p_lab = std::sqrt(
        momentum[1] * momentum[1] +
        momentum[2] * momentum[2] +
        momentum[3] * momentum[3]);
    double cos_lab = momentum[3] / p_lab;

    auto solutions = siren::math::SolveLabAngle(
        beta, gamma, p_rest, E_rest, daughter_mass, cos_lab);
    double best_jacobian = 0.0;
    double best_distance = std::numeric_limits<double>::infinity();
    for (auto const & solution : solutions) {
        if (!solution.valid) continue;
        double distance = std::abs(
            solution.cos_theta_rest - expected_cos_rest);
        if (distance < best_distance) {
            best_distance = distance;
            best_jacobian = solution.jacobian;
        }
    }
    return best_jacobian;
}

InteractionRecord AsymmetricThreeBodyDecayRecord() {
    InteractionRecord record;
    record.signature.secondary_types = {
        siren::dataclasses::ParticleType::unknown,
        siren::dataclasses::ParticleType::unknown,
        siren::dataclasses::ParticleType::unknown};
    record.secondary_masses = {0.5, 1.0, 1.5};
    record.secondary_momenta = {
        {std::sqrt(0.5 * 0.5 + 0.7 * 0.7), 0.7, 0.0, 0.0},
        {std::sqrt(1.0 * 1.0 + 0.2 * 0.2 + 0.5 * 0.5),
         -0.2, 0.5, 0.0},
        {std::sqrt(1.5 * 1.5 + 0.5 * 0.5 + 0.5 * 0.5),
         -0.5, -0.5, 0.0}};
    record.primary_mass =
        record.secondary_momenta[0][0] +
        record.secondary_momenta[1][0] +
        record.secondary_momenta[2][0];
    record.primary_momentum = {record.primary_mass, 0.0, 0.0, 0.0};
    return record;
}

// Every measure type, with two index choices where the indices matter.
std::vector<PhaseSpaceMeasure> EveryMeasure() {
    return {
        PhaseSpaceMeasure::CosThetaRest(),
        PhaseSpaceMeasure::SolidAngleRest(),
        PhaseSpaceMeasure::SolidAngleLab(0),
        PhaseSpaceMeasure::SolidAngleLab(1),
        PhaseSpaceMeasure::Recursive2Body(0, 1, 2),
        PhaseSpaceMeasure::Recursive2Body(1, 0, 2),
        PhaseSpaceMeasure::DalitzPair(0, 1, 2),
        PhaseSpaceMeasure::DalitzPair(1, 0, 2),
        PhaseSpaceMeasure::HelicityAngles(0, 1, 2),
        PhaseSpaceMeasure::HelicityAngles(1, 0, 2),
        PhaseSpaceMeasure::MandelstamQ2(),
        PhaseSpaceMeasure::MandelstamQ2Phi(),
        PhaseSpaceMeasure::FixedMassY(),
        PhaseSpaceMeasure::FixedMassYPhi(),
        PhaseSpaceMeasure::BjorkenXY(),
        PhaseSpaceMeasure::BjorkenXYPhi(),
        PhaseSpaceMeasure::MandelstamQ2Y(),
        PhaseSpaceMeasure::MandelstamQ2YPhi(),
        PhaseSpaceMeasure::Unspecified(),
    };
}

MixtureProposal RestPlusLabMixture(PhaseSpaceMeasure lab_measure) {
    MixtureProposal mixture({
        std::make_shared<ConstantProposal>(
            3.0, PhaseSpaceTopology::Decay2Body,
            PhaseSpaceMeasure::SolidAngleRest()),
        std::make_shared<ConstantProposal>(
            5.0, PhaseSpaceTopology::Decay2Body, lab_measure)}, {0.5, 0.5});
    return mixture;
}

} // namespace

// ================================================================== //
//  Category 6: Convertibility group table                             //
// ================================================================== //

TEST(ConvertibilityGroups, ExhaustiveTable) {
    using siren::dataclasses::PhaseSpaceTopology;
    using siren::dataclasses::PhaseSpaceMeasure;
    using siren::injection::MeasureConvertibilityGroup;

    // Decay2Body
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Decay2Body,
              PhaseSpaceMeasure::SolidAngleRest()), 0);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Decay2Body,
              PhaseSpaceMeasure::SolidAngleLab()), 0);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Decay2Body,
              PhaseSpaceMeasure::Recursive2Body()), -1);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Decay2Body,
              PhaseSpaceMeasure::DalitzPair()), -1);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Decay2Body,
              PhaseSpaceMeasure::HelicityAngles()), -1);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Decay2Body,
              PhaseSpaceMeasure::MandelstamQ2()), -1);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Decay2Body,
              PhaseSpaceMeasure::BjorkenXY()), -1);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Decay2Body,
              PhaseSpaceMeasure::Unspecified()), -1);

    // Decay3Body
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Decay3Body,
              PhaseSpaceMeasure::Recursive2Body()), 0);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Decay3Body,
              PhaseSpaceMeasure::DalitzPair()), 0);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Decay3Body,
              PhaseSpaceMeasure::HelicityAngles()), 0);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Decay3Body,
              PhaseSpaceMeasure::SolidAngleRest()), 1);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Decay3Body,
              PhaseSpaceMeasure::SolidAngleLab()), -1);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Decay3Body,
              PhaseSpaceMeasure::MandelstamQ2()), -1);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Decay3Body,
              PhaseSpaceMeasure::BjorkenXY()), -1);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Decay3Body,
              PhaseSpaceMeasure::Unspecified()), -1);

    // DecayNBody
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::DecayNBody,
              PhaseSpaceMeasure::SolidAngleRest()), 0);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::DecayNBody,
              PhaseSpaceMeasure::SolidAngleLab()), -1);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::DecayNBody,
              PhaseSpaceMeasure::Recursive2Body()), -1);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::DecayNBody,
              PhaseSpaceMeasure::DalitzPair()), -1);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::DecayNBody,
              PhaseSpaceMeasure::HelicityAngles()), -1);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::DecayNBody,
              PhaseSpaceMeasure::MandelstamQ2()), -1);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::DecayNBody,
              PhaseSpaceMeasure::BjorkenXY()), -1);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::DecayNBody,
              PhaseSpaceMeasure::Unspecified()), -1);

    // Scatter2to2. SolidAngleLab is not in the group: ConvertPhaseSpaceDensity only
    // implements the rest<->lab boost for Decay2Body, so validation must not
    // report it as auto-convertible here.
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Scatter2to2,
              PhaseSpaceMeasure::SolidAngleRest()), 0);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Scatter2to2,
              PhaseSpaceMeasure::SolidAngleLab()), -1);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Scatter2to2,
              PhaseSpaceMeasure::MandelstamQ2()), 0);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Scatter2to2,
              PhaseSpaceMeasure::MandelstamQ2Phi()), 0);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Scatter2to2,
              PhaseSpaceMeasure::FixedMassY()), 0);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Scatter2to2,
              PhaseSpaceMeasure::FixedMassYPhi()), 0);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Scatter2to2,
              PhaseSpaceMeasure::BjorkenXY()), 1);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Scatter2to2,
              PhaseSpaceMeasure::BjorkenXYPhi()), 1);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Scatter2to2,
              PhaseSpaceMeasure::MandelstamQ2Y()), 1);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Scatter2to2,
              PhaseSpaceMeasure::MandelstamQ2YPhi()), 1);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Scatter2to2,
              PhaseSpaceMeasure::Recursive2Body()), -1);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Scatter2to2,
              PhaseSpaceMeasure::DalitzPair()), -1);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Scatter2to2,
              PhaseSpaceMeasure::HelicityAngles()), -1);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Scatter2to2,
              PhaseSpaceMeasure::Unspecified()), -1);

    // Scatter2to3
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Scatter2to3,
              PhaseSpaceMeasure::Recursive2Body()), 0);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Scatter2to3,
              PhaseSpaceMeasure::DalitzPair()), 0);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Scatter2to3,
              PhaseSpaceMeasure::SolidAngleRest()), 1);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Scatter2to3,
              PhaseSpaceMeasure::SolidAngleLab()), -1);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Scatter2to3,
              PhaseSpaceMeasure::HelicityAngles()), -1);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Scatter2to3,
              PhaseSpaceMeasure::MandelstamQ2()), -1);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Scatter2to3,
              PhaseSpaceMeasure::BjorkenXY()), -1);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Scatter2to3,
              PhaseSpaceMeasure::Unspecified()), -1);

    // Unspecified topology: all measures give -1
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Unspecified,
              PhaseSpaceMeasure::SolidAngleRest()), -1);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Unspecified,
              PhaseSpaceMeasure::SolidAngleLab()), -1);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Unspecified,
              PhaseSpaceMeasure::Recursive2Body()), -1);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Unspecified,
              PhaseSpaceMeasure::DalitzPair()), -1);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Unspecified,
              PhaseSpaceMeasure::HelicityAngles()), -1);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Unspecified,
              PhaseSpaceMeasure::MandelstamQ2()), -1);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Unspecified,
              PhaseSpaceMeasure::BjorkenXY()), -1);
    EXPECT_EQ(MeasureConvertibilityGroup(PhaseSpaceTopology::Unspecified,
              PhaseSpaceMeasure::Unspecified()), -1);
}

TEST(ConvertibilityGroups, DensityConversionIsDirectional) {
    using siren::dataclasses::PhaseSpaceTopology;
    using siren::dataclasses::PhaseSpaceMeasure;
    using siren::injection::PhaseSpaceDensityConvertible;

    EXPECT_TRUE(PhaseSpaceDensityConvertible(
        PhaseSpaceTopology::Scatter2to2,
        PhaseSpaceMeasure::FixedMassY(),
        PhaseSpaceMeasure::FixedMassYPhi()));
    EXPECT_FALSE(PhaseSpaceDensityConvertible(
        PhaseSpaceTopology::Scatter2to2,
        PhaseSpaceMeasure::FixedMassYPhi(),
        PhaseSpaceMeasure::FixedMassY()));
    EXPECT_TRUE(PhaseSpaceDensityConvertible(
        PhaseSpaceTopology::Scatter2to2,
        PhaseSpaceMeasure::FixedMassYPhi(),
        PhaseSpaceMeasure::MandelstamQ2Phi()));
    EXPECT_FALSE(PhaseSpaceDensityConvertible(
        PhaseSpaceTopology::Scatter2to2,
        PhaseSpaceMeasure::FixedMassY(),
        PhaseSpaceMeasure::BjorkenXYPhi()));
    EXPECT_TRUE(PhaseSpaceDensityConvertible(
        PhaseSpaceTopology::Unspecified,
        PhaseSpaceMeasure::Unspecified(),
        PhaseSpaceMeasure::Unspecified()));
}

TEST(AzimuthTaxonomy, PredicatesAndCompletionsAgree) {
    using siren::injection::MeasureHasExplicitAzimuth;
    using siren::injection::MeasureIntegratesAzimuth;
    using siren::injection::MeasureWithExplicitAzimuth;

    std::pair<PhaseSpaceMeasure, PhaseSpaceMeasure> lifts[] = {
        {PhaseSpaceMeasure::MandelstamQ2(), PhaseSpaceMeasure::MandelstamQ2Phi()},
        {PhaseSpaceMeasure::FixedMassY(), PhaseSpaceMeasure::FixedMassYPhi()},
        {PhaseSpaceMeasure::BjorkenXY(), PhaseSpaceMeasure::BjorkenXYPhi()},
        {PhaseSpaceMeasure::MandelstamQ2Y(), PhaseSpaceMeasure::MandelstamQ2YPhi()},
    };
    for (auto const & [marginal, joint] : lifts) {
        EXPECT_TRUE(MeasureIntegratesAzimuth(marginal));
        EXPECT_FALSE(MeasureHasExplicitAzimuth(marginal));
        EXPECT_TRUE(MeasureHasExplicitAzimuth(joint));
        EXPECT_FALSE(MeasureIntegratesAzimuth(joint));
        EXPECT_EQ(MeasureWithExplicitAzimuth(marginal), joint);
        EXPECT_EQ(MeasureWithExplicitAzimuth(joint), joint);
    }
    EXPECT_TRUE(MeasureIntegratesAzimuth(PhaseSpaceMeasure::CosThetaRest()));
    EXPECT_EQ(MeasureWithExplicitAzimuth(PhaseSpaceMeasure::CosThetaRest()),
              PhaseSpaceMeasure::SolidAngleRest());
    for (auto const & solid_angle :
         {PhaseSpaceMeasure::SolidAngleRest(), PhaseSpaceMeasure::SolidAngleLab()}) {
        EXPECT_TRUE(MeasureHasExplicitAzimuth(solid_angle));
        EXPECT_FALSE(MeasureIntegratesAzimuth(solid_angle));
        EXPECT_EQ(MeasureWithExplicitAzimuth(solid_angle), solid_angle);
        EXPECT_FALSE(siren::injection::PhaseSpaceDensityConvertible(
            PhaseSpaceTopology::Decay2Body, solid_angle, PhaseSpaceMeasure::CosThetaRest()));
    }
    EXPECT_FALSE(MeasureHasExplicitAzimuth(PhaseSpaceMeasure::Unspecified()));
    EXPECT_FALSE(MeasureIntegratesAzimuth(PhaseSpaceMeasure::Unspecified()));
}

// Every pair of measures that the table of allowed conversions accepts must
// have a formula in ConvertPhaseSpaceDensity. The records hold physical
// kinematics, so each conversion must return a finite positive density.
TEST(ConversionTable, EveryAllowedPairConverts) {
    using siren::injection::ConvertPhaseSpaceDensity;
    using siren::injection::PhaseSpaceDensityConvertible;

    // Scatter2to2: massless beam of 10 GeV on a 1 GeV target at rest.
    InteractionRecord scatter_2to2 = ScatteringRecord(10.0, 1.0, 0.1, 1.2);
    scatter_2to2.interaction_parameters["bjorken_y"] = 0.3;

    // Scatter2to3: the three-body state of the decay record, boosted along z
    // from the centre-of-mass frame of a massless beam and a 1 GeV target.
    InteractionRecord scatter_2to3 = AsymmetricThreeBodyDecayRecord();
    {
        double sqrt_s = scatter_2to3.primary_mass;
        double target_mass = 1.0;
        double beam_energy =
            (sqrt_s * sqrt_s - target_mass * target_mass) / (2.0 * target_mass);
        double gamma = (beam_energy + target_mass) / sqrt_s;
        double beta = beam_energy / (beam_energy + target_mass);
        for (auto & momentum : scatter_2to3.secondary_momenta) {
            double energy = momentum[0];
            double pz = momentum[3];
            momentum[0] = gamma * (energy + beta * pz);
            momentum[3] = gamma * (pz + beta * energy);
        }
        scatter_2to3.primary_mass = 0.0;
        scatter_2to3.primary_momentum = {beam_energy, 0.0, 0.0, beam_energy};
        scatter_2to3.target_mass = target_mass;
    }

    std::vector<std::pair<PhaseSpaceTopology, InteractionRecord>> cases = {
        {PhaseSpaceTopology::Decay2Body, BoostedAsymmetricTwoBodyDecayRecord()},
        {PhaseSpaceTopology::Decay3Body, AsymmetricThreeBodyDecayRecord()},
        {PhaseSpaceTopology::DecayNBody, AsymmetricThreeBodyDecayRecord()},
        {PhaseSpaceTopology::Scatter2to2, scatter_2to2},
        {PhaseSpaceTopology::Scatter2to3, scatter_2to3},
        {PhaseSpaceTopology::Unspecified, TwoBodyDecayRecord()},
    };

    std::vector<PhaseSpaceMeasure> measures = EveryMeasure();

    int allowed_pairs = 0;
    for (auto const & topology_and_record : cases) {
        PhaseSpaceTopology topology = topology_and_record.first;
        InteractionRecord const & record = topology_and_record.second;
        for (auto const & from : measures) {
            for (auto const & to : measures) {
                if (!PhaseSpaceDensityConvertible(topology, from, to)) continue;
                ++allowed_pairs;
                SCOPED_TRACE(
                    siren::dataclasses::PhaseSpaceTopologyName(topology)
                    + ": " + siren::dataclasses::PhaseSpaceMeasureName(from)
                    + "[" + std::to_string(from.spectator) + "] -> "
                    + siren::dataclasses::PhaseSpaceMeasureName(to)
                    + "[" + std::to_string(to.spectator) + "]");
                double converted = 0.0;
                EXPECT_NO_THROW(converted = ConvertPhaseSpaceDensity(
                    1.0, from, to, topology, record));
                EXPECT_TRUE(std::isfinite(converted));
                EXPECT_GT(converted, 0.0);
            }
        }
    }
    // The diagonal alone gives 19 pairs for each of the six topologies.
    EXPECT_GT(allowed_pairs, 6 * 19);
}

TEST(ConvertPhaseSpaceDensity, ThrowsOnUnsupportedMeasurePair) {
    InteractionRecord record;
    EXPECT_THROW(
        siren::injection::ConvertPhaseSpaceDensity(
            1.0, PhaseSpaceMeasure::SolidAngleRest(),
            PhaseSpaceMeasure::MandelstamQ2(), PhaseSpaceTopology::Decay2Body, record),
        siren::utilities::MeasureCompatibilityError);
}

TEST(ConvertPhaseSpaceDensity, SameMeasureMixtureDoesNotConvertOrThrow) {
    // When every proposal shares the measure, no conversion is attempted, so
    // Density() simply sums the weighted proposal densities.
    MixtureProposal mc({
        std::make_shared<ConfigurableProposal>(
            PhaseSpaceTopology::Decay2Body, PhaseSpaceMeasure::SolidAngleRest()),
        std::make_shared<ConfigurableProposal>(
            PhaseSpaceTopology::Decay2Body, PhaseSpaceMeasure::SolidAngleRest())
    }, {0.5, 0.5});

    InteractionRecord record;
    double d = 0.0;
    EXPECT_NO_THROW(d = mc.Density(nullptr, record));
    EXPECT_NEAR(d, 1.0, 1e-12);
}

TEST(ConvertDensityTopology, SolidAngleRestToMandelstamQ2PhiHonorsScatterTopology) {
    using siren::injection::ConvertPhaseSpaceDensity;
    namespace J = siren::injection::phase_space_jacobian;

    double m_beam = 0.1;
    double m_target = 1.0;
    double E_beam = 2.0;
    double s = m_beam * m_beam + m_target * m_target + 2.0 * m_target * E_beam;
    double p_cm_sq = siren::math::Kallen(
        s, m_beam * m_beam, m_target * m_target) / (4.0 * s);
    ASSERT_GT(p_cm_sq, 0.0);

    InteractionRecord record;
    record.signature.primary_type = ParticleType::N4;
    record.signature.target_type = ParticleType::PPlus;
    record.signature.secondary_types = {ParticleType::N4, ParticleType::PPlus};
    record.primary_mass = m_beam;
    record.primary_momentum = {E_beam, 0.0, 0.0,
                               std::sqrt(E_beam * E_beam - m_beam * m_beam)};
    record.target_mass = m_target;
    record.interaction_vertex = {0.0, 0.0, 0.0};
    record.secondary_masses = {m_beam, m_target};
    record.secondary_momenta.resize(2);

    double density_rest = 1.0 / (4.0 * M_PI);      // isotropic per dOmega_rest

    // Expected Scatter2to2 conversion value, computed from the kinematics.
    double expected_Q2 = J::SolidAngleRestDensityToMandelstamQ2PhiDensity(
        density_rest, s, m_beam, m_target);
    double closed_form = density_rest / (2.0 * p_cm_sq);
    ASSERT_NEAR(expected_Q2, closed_form, 1e-12);

    // Under Scatter2to2 the conversion is defined and matches the analytic value.
    double got_scatter = ConvertPhaseSpaceDensity(
        density_rest,
        PhaseSpaceMeasure::SolidAngleRest(),
        PhaseSpaceMeasure::MandelstamQ2Phi(),
        PhaseSpaceTopology::Scatter2to2,
        record);
    EXPECT_TRUE(std::isfinite(got_scatter));
    EXPECT_NEAR(got_scatter, expected_Q2, 1e-9)
        << "Scatter2to2 SolidAngleRest->MandelstamQ2Phi must equal "
        << expected_Q2 << " but got " << got_scatter;

    // Under Decay2Body the SAME measure pair is unconvertible -- proving the
    // topology argument is load-bearing (not ignored / not hardcoded).
    EXPECT_THROW(
        ConvertPhaseSpaceDensity(
            density_rest,
            PhaseSpaceMeasure::SolidAngleRest(),
            PhaseSpaceMeasure::MandelstamQ2Phi(),
            PhaseSpaceTopology::Decay2Body,
            record),
        std::runtime_error);
}

// Companion pin: the reverse direction (MandelstamQ2Phi -> SolidAngleRest) is the
// exact inverse under Scatter2to2, and round-trips to the input.
TEST(ConvertDensityTopology, MandelstamQ2PhiRoundTripUnderScatterTopology) {
    using siren::injection::ConvertPhaseSpaceDensity;

    double m_beam = 0.1, m_target = 1.0, E_beam = 2.0;
    InteractionRecord record;
    record.signature.primary_type = ParticleType::N4;
    record.signature.target_type = ParticleType::PPlus;
    record.signature.secondary_types = {ParticleType::N4, ParticleType::PPlus};
    record.primary_mass = m_beam;
    record.primary_momentum = {E_beam, 0.0, 0.0,
                               std::sqrt(E_beam * E_beam - m_beam * m_beam)};
    record.target_mass = m_target;
    record.interaction_vertex = {0.0, 0.0, 0.0};
    record.secondary_masses = {m_beam, m_target};
    record.secondary_momenta.resize(2);

    double density_rest = 0.037;
    double to_q2 = ConvertPhaseSpaceDensity(
        density_rest,
        PhaseSpaceMeasure::SolidAngleRest(),
        PhaseSpaceMeasure::MandelstamQ2Phi(),
        PhaseSpaceTopology::Scatter2to2, record);
    double back = ConvertPhaseSpaceDensity(
        to_q2,
        PhaseSpaceMeasure::MandelstamQ2Phi(),
        PhaseSpaceMeasure::SolidAngleRest(),
        PhaseSpaceTopology::Scatter2to2, record);

    ASSERT_TRUE(std::isfinite(to_q2));
    ASSERT_TRUE(std::isfinite(back));
    EXPECT_NEAR(back, density_rest, 1e-9 * std::max(1.0, density_rest));
}

TEST(ConvertDensityTopology, Scatter2to2SolidAngleLabThrowsUnconvertible) {
    using siren::injection::ConvertPhaseSpaceDensity;

    double m_beam = 0.1;
    double m_target = 1.0;
    double E_beam = 2.0;

    InteractionRecord record;
    record.signature.primary_type = ParticleType::N4;
    record.signature.target_type = ParticleType::PPlus;
    record.signature.secondary_types = {ParticleType::N4, ParticleType::PPlus};
    record.primary_mass = m_beam;
    record.primary_momentum = {E_beam, 0.0, 0.0, 0.0};   // spatial part == 0
    record.target_mass = m_target;
    record.interaction_vertex = {0.0, 0.0, 0.0};
    record.secondary_masses = {m_beam, m_target};
    double p_sec = 0.3;
    record.secondary_momenta = {
        {std::sqrt(p_sec * p_sec + m_beam * m_beam), 0.0, 0.0, p_sec},
        {std::sqrt(p_sec * p_sec + m_target * m_target), 0.0, 0.0, -p_sec},
    };

    double density_lab = 1.0 / (4.0 * M_PI);

    // Non-Decay2Body SolidAngleLab boost conversions are unconvertible: the call
    // must throw (and must NOT recurse into a stack overflow).
    try {
        ConvertPhaseSpaceDensity(
            density_lab,
            PhaseSpaceMeasure::SolidAngleLab(),
            PhaseSpaceMeasure::MandelstamQ2(),
            PhaseSpaceTopology::Scatter2to2,
            record);
        FAIL() << "Scatter2to2 SolidAngleLab->MandelstamQ2 must throw as "
                  "unconvertible, not return a value";
    } catch (std::runtime_error const & e) {
        std::string msg = e.what();
        EXPECT_TRUE(msg.find("Decay2Body") != std::string::npos ||
                    msg.find("SolidAngleLab") != std::string::npos)
            << "expected an unconvertible message naming Decay2Body or "
               "SolidAngleLab, got: " << msg;
    }
}

TEST(CoreMeasure, RestCosThetaLiftsUniformAzimuthButCannotMarginalize) {
    auto integrated = PhaseSpaceMeasure::CosThetaRest();
    auto joint = PhaseSpaceMeasure::SolidAngleRest();
    auto topology = PhaseSpaceTopology::Decay2Body;
    auto record = TwoBodyDecayRecord();
    EXPECT_NEAR(siren::injection::ConvertPhaseSpaceDensity(0.5, integrated, joint, topology, record),
                1.0 / (4.0 * M_PI), 1e-16);
    EXPECT_TRUE(siren::injection::PhaseSpaceDensityConvertible(topology, integrated, joint));
    EXPECT_FALSE(siren::injection::PhaseSpaceDensityConvertible(topology, joint, integrated));
    EXPECT_THROW(siren::injection::ConvertPhaseSpaceDensity(0.5, joint, integrated, topology, record),
                 siren::utilities::MeasureCompatibilityError);
}

TEST(DecayMeasureConversion, UsesLabMeasureDaughterIndexInBothDirections) {
    InteractionRecord record = BoostedAsymmetricTwoBodyDecayRecord();
    PhaseSpaceMeasure lab_0 = PhaseSpaceMeasure::SolidAngleLab(0);
    PhaseSpaceMeasure lab_1 = PhaseSpaceMeasure::SolidAngleLab(1);
    EXPECT_NE(lab_0, lab_1);

    double jacobian_0 = DecayLabJacobian(record, 0, -0.35);
    double jacobian_1 = DecayLabJacobian(record, 1, 0.35);
    ASSERT_GT(jacobian_0, 0.0);
    ASSERT_GT(jacobian_1, 0.0);
    ASSERT_GT(std::abs(jacobian_1 - jacobian_0), 1e-3);

    MixtureProposal lab_to_rest({
        std::make_shared<ConstantProposal>(
            3.0, PhaseSpaceTopology::Decay2Body,
            PhaseSpaceMeasure::SolidAngleRest()),
        std::make_shared<ConstantProposal>(
            5.0, PhaseSpaceTopology::Decay2Body, lab_1)}, {0.5, 0.5});
    EXPECT_EQ(
        lab_to_rest.Measure(), PhaseSpaceMeasure::SolidAngleRest());
    EXPECT_NEAR(
        lab_to_rest.Density(nullptr, record),
        0.5 * 3.0 + 0.5 * 5.0 * jacobian_1, 1e-13);

    MixtureProposal rest_to_lab({
        std::make_shared<ConstantProposal>(
            4.0, PhaseSpaceTopology::Decay2Body, lab_1),
        std::make_shared<ConstantProposal>(
            6.0, PhaseSpaceTopology::Decay2Body, lab_1),
        std::make_shared<ConstantProposal>(
            3.0, PhaseSpaceTopology::Decay2Body,
            PhaseSpaceMeasure::SolidAngleRest())}, {0.25, 0.25, 0.5});
    // The common measure follows the order of preference, not the number of
    // proposals that use a measure.
    EXPECT_EQ(rest_to_lab.Measure(), PhaseSpaceMeasure::SolidAngleRest());
    EXPECT_NEAR(
        rest_to_lab.Density(nullptr, record),
        (0.25 * 4.0 + 0.25 * 6.0) * jacobian_1 + 0.5 * 3.0,
        1e-13);
    EXPECT_NEAR(
        siren::injection::ConvertPhaseSpaceDensity(
            3.0, PhaseSpaceMeasure::SolidAngleRest(), lab_1,
            PhaseSpaceTopology::Decay2Body, record),
        3.0 / jacobian_1, 1e-13);

    MixtureProposal lab_daughter_conversion({
        std::make_shared<ConstantProposal>(
            7.0, PhaseSpaceTopology::Decay2Body, lab_0),
        std::make_shared<ConstantProposal>(
            5.0, PhaseSpaceTopology::Decay2Body, lab_1)}, {0.5, 0.5});
    EXPECT_EQ(lab_daughter_conversion.Measure(), lab_0);
    EXPECT_NEAR(
        lab_daughter_conversion.Density(nullptr, record),
        0.5 * 7.0 + 0.5 * 5.0 * jacobian_1 / jacobian_0,
        1e-13);
}

TEST(DecayMeasureConversion, RejectsMissingMomentaAndInvalidDaughterIndex) {
    auto make_mixture = [](PhaseSpaceMeasure lab_measure) {
        MixtureProposal mixture({
            std::make_shared<ConstantProposal>(
                3.0, PhaseSpaceTopology::Decay2Body,
                PhaseSpaceMeasure::SolidAngleRest()),
            std::make_shared<ConstantProposal>(
                5.0, PhaseSpaceTopology::Decay2Body, lab_measure)}, {0.5, 0.5});
        return mixture;
    };

    InteractionRecord missing_momentum =
        BoostedAsymmetricTwoBodyDecayRecord();
    missing_momentum.secondary_momenta.resize(1);
    EXPECT_THROW(
        make_mixture(PhaseSpaceMeasure::SolidAngleLab(1)).Density(
            nullptr, missing_momentum),
        std::runtime_error);

    InteractionRecord missing_mass = BoostedAsymmetricTwoBodyDecayRecord();
    missing_mass.secondary_masses.resize(1);
    EXPECT_THROW(
        make_mixture(PhaseSpaceMeasure::SolidAngleLab(1)).Density(
            nullptr, missing_mass),
        std::runtime_error);

    InteractionRecord complete = BoostedAsymmetricTwoBodyDecayRecord();
    EXPECT_THROW(
        make_mixture(PhaseSpaceMeasure::SolidAngleLab(2)).Density(
            nullptr, complete),
        std::runtime_error);
}

TEST(DecayMeasureConversion, ThrowsWhenLabAngleOutsideAllowedCone) {
    // Heavy daughters on a fast parent are confined to a narrow forward
    // cone; a backward daughter direction is kinematically impossible
    // for these masses, and the conversion must fail loudly.
    constexpr double parent_mass = 1.0;
    constexpr double daughter_mass = 0.45;
    constexpr double beta = 0.9;
    const double gamma = 1.0 / std::sqrt(1.0 - beta * beta);
    constexpr double p_backward = 0.3;
    const double E_backward = std::sqrt(
        p_backward * p_backward + daughter_mass * daughter_mass);

    InteractionRecord record;
    record.signature.secondary_types = {
        siren::dataclasses::ParticleType::unknown,
        siren::dataclasses::ParticleType::unknown};
    record.primary_mass = parent_mass;
    record.primary_momentum = {
        gamma * parent_mass, 0.0, 0.0, gamma * beta * parent_mass};
    record.secondary_masses = {daughter_mass, daughter_mass};
    record.secondary_momenta = {
        {E_backward, 0.0, 0.0, -p_backward},
        {0.0, 0.0, 0.0, 0.0}};

    EXPECT_THROW(
        RestPlusLabMixture(PhaseSpaceMeasure::SolidAngleLab(0)).Density(
            nullptr, record),
        std::runtime_error);
}

TEST(DecayMeasureConversion, ThrowsOnDegenerateDaughterMomentum) {
    InteractionRecord record = BoostedAsymmetricTwoBodyDecayRecord();
    record.secondary_momenta[1] = {record.secondary_masses[1], 0.0, 0.0, 0.0};
    EXPECT_THROW(
        RestPlusLabMixture(PhaseSpaceMeasure::SolidAngleLab(1)).Density(
            nullptr, record),
        std::runtime_error);
}

TEST(DecayMeasureConversion, ThrowsOnSubThresholdRecordMasses) {
    InteractionRecord record = BoostedAsymmetricTwoBodyDecayRecord();
    record.primary_mass = 0.99 * (record.secondary_masses[0] +
                                  record.secondary_masses[1]);
    EXPECT_THROW(
        RestPlusLabMixture(PhaseSpaceMeasure::SolidAngleLab(1)).Density(
            nullptr, record),
        std::runtime_error);
}

TEST(DecayMeasureConversion, ParentAtRestConvertsAsIdentity) {
    InteractionRecord record = BoostedAsymmetricTwoBodyDecayRecord();
    record.primary_momentum = {record.primary_mass, 0.0, 0.0, 0.0};
    EXPECT_DOUBLE_EQ(
        RestPlusLabMixture(PhaseSpaceMeasure::SolidAngleLab(1)).Density(
            nullptr, record),
        0.5 * 3.0 + 0.5 * 5.0);
}

TEST(ThreeBodyMeasureConversion, DalitzCrossFactorizationHasUnitJacobian) {
    namespace J = siren::injection::phase_space_jacobian;
    InteractionRecord record = AsymmetricThreeBodyDecayRecord();
    PhaseSpaceMeasure common = PhaseSpaceMeasure::DalitzPair(0, 1, 2);
    PhaseSpaceMeasure alternate = PhaseSpaceMeasure::DalitzPair(1, 0, 2);
    ASSERT_NE(common, alternate);

    auto pair_mass_squared = [&record](int first, int second) {
        auto const & p1 = record.secondary_momenta[first];
        auto const & p2 = record.secondary_momenta[second];
        double E = p1[0] + p2[0];
        double px = p1[1] + p2[1];
        double py = p1[2] + p2[2];
        double pz = p1[3] + p2[3];
        return E * E - px * px - py * py - pz * pz;
    };

    constexpr double alternate_density = 7.0;
    double old_intermediate = J::Recursive2BodyDensityToDalitzDensity(
        alternate_density, record.primary_mass,
        record.secondary_masses[alternate.spectator],
        record.secondary_masses[alternate.pair_first],
        record.secondary_masses[alternate.pair_second],
        pair_mass_squared(alternate.pair_first, alternate.pair_second));
    double old_converted = J::DalitzDensityToRecursive2BodyDensity(
        old_intermediate, record.primary_mass,
        record.secondary_masses[common.spectator],
        record.secondary_masses[common.pair_first],
        record.secondary_masses[common.pair_second],
        pair_mass_squared(common.pair_first, common.pair_second));
    ASSERT_GT(std::abs(old_converted - alternate_density), 1e-3);

    for (PhaseSpaceTopology topology : {
             PhaseSpaceTopology::Decay3Body,
             PhaseSpaceTopology::Scatter2to3}) {
        SCOPED_TRACE(siren::dataclasses::PhaseSpaceTopologyName(topology));
        MixtureProposal mixture({
            std::make_shared<ConstantProposal>(2.0, topology, common),
            std::make_shared<ConstantProposal>(
                alternate_density, topology, alternate)}, {0.25, 0.75});

        EXPECT_EQ(mixture.Measure(), common);
        EXPECT_DOUBLE_EQ(mixture.Density(nullptr, record), 5.75);
        auto contributions = mixture.DensityBreakdown(nullptr, record);
        ASSERT_EQ(contributions.size(), 2u);
        EXPECT_DOUBLE_EQ(contributions[0], 0.5);
        EXPECT_DOUBLE_EQ(contributions[1], 5.25);
    }
}

// The spectator and pair indices must name three distinct secondaries of the
// record, in either measure of the conversion.
TEST(ThreeBodyMeasureConversion, RejectsIndicesOutsideTheRecordOrRepeated) {
    InteractionRecord record = AsymmetricThreeBodyDecayRecord();
    PhaseSpaceMeasure const good = PhaseSpaceMeasure::Recursive2Body(0, 1, 2);
    for (PhaseSpaceMeasure const & bad : {
             PhaseSpaceMeasure::Recursive2Body(5, 1, 2),
             PhaseSpaceMeasure::Recursive2Body(0, -1, 2),
             PhaseSpaceMeasure::HelicityAngles(0, 1, 3),
             PhaseSpaceMeasure::Recursive2Body(1, 1, 2),
             PhaseSpaceMeasure::HelicityAngles(2, 0, 2)}) {
        EXPECT_THROW(siren::injection::ConvertPhaseSpaceDensity(1.0, bad, good,
                         PhaseSpaceTopology::Decay3Body, record),
                     siren::utilities::MeasureCompatibilityError);
        EXPECT_THROW(siren::injection::ConvertPhaseSpaceDensity(1.0, good, bad,
                         PhaseSpaceTopology::Decay3Body, record),
                     siren::utilities::MeasureCompatibilityError);
    }
}

TEST(ScatteringMeasureConversion, UsesIncomingAndOutgoingCmMomenta) {
    namespace J = siren::injection::phase_space_jacobian;
    constexpr double s = 25.0;
    constexpr double m_beam = 0.5;
    constexpr double m_target = 1.0;
    constexpr double m_outgoing = 2.0;
    constexpr double m_recoil = 0.75;

    double p_in_sq = siren::math::Kallen(
        s, m_beam * m_beam, m_target * m_target) / (4.0 * s);
    double p_out_sq = siren::math::Kallen(
        s, m_outgoing * m_outgoing, m_recoil * m_recoil) / (4.0 * s);
    double expected = 2.0 * std::sqrt(p_in_sq * p_out_sq);

    EXPECT_DOUBLE_EQ(J::SolidAngleRestToMandelstamQ2AbsJacobian(
        s, m_beam, m_target, m_outgoing, m_recoil), expected);
    EXPECT_NE(J::SolidAngleRestToMandelstamQ2AbsJacobian(
        s, m_beam, m_target), expected);
}

TEST(ScatteringMeasureConversion, MixtureProposalUsesInelasticJacobian) {
    MixtureProposal mixture({
        std::make_shared<ConstantProposal>(
            3.0, PhaseSpaceTopology::Scatter2to2,
            PhaseSpaceMeasure::SolidAngleRest()),
        std::make_shared<ConstantProposal>(
            5.0, PhaseSpaceTopology::Scatter2to2,
            PhaseSpaceMeasure::MandelstamQ2())}, {0.5, 0.5});

    InteractionRecord record;
    record.primary_mass = 0.5;
    record.target_mass = 1.0;
    record.primary_momentum = {12.0, 0.0, 0.0, 0.0};
    record.secondary_masses = {2.0, 0.75};
    double s = record.primary_mass * record.primary_mass
             + record.target_mass * record.target_mass
             + 2.0 * record.target_mass * record.primary_momentum[0];
    double jacobian = siren::injection::phase_space_jacobian::
        SolidAngleRestToMandelstamQ2AbsJacobian(
            s, record.primary_mass, record.target_mass,
            record.secondary_masses[0], record.secondary_masses[1]);

    double expected = 0.5 * 3.0 + 0.5 * 5.0 * jacobian / (2.0 * M_PI);
    EXPECT_NEAR(mixture.Density(nullptr, record), expected, 1e-14);
}

TEST(ScatteringMeasureConversion, MixedFixedMassYAndQ2HasNoInverseYInflation) {
    constexpr double target_mass = 0.020;
    constexpr double incident_energy = 0.300;
    constexpr double y_density = 3.0;
    constexpr double q2_density = 5.0;
    double jacobian = 2.0 * target_mass * incident_energy;

    MixtureProposal mixture({
        std::make_shared<ConstantProposal>(
            y_density, PhaseSpaceTopology::Scatter2to2,
            PhaseSpaceMeasure::FixedMassY()),
        std::make_shared<ConstantProposal>(
            q2_density, PhaseSpaceTopology::Scatter2to2,
            PhaseSpaceMeasure::MandelstamQ2())}, {0.5, 0.5});

    InteractionRecord record;
    record.target_mass = target_mass;
    record.primary_momentum = {incident_energy, 0.0, 0.0, incident_energy};
    double expected = 0.5 * y_density / jacobian + 0.5 * q2_density;

    record.interaction_parameters["bjorken_y"] = 0.2;
    EXPECT_DOUBLE_EQ(mixture.Density(nullptr, record), expected);
    record.interaction_parameters["bjorken_y"] = 0.8;
    EXPECT_DOUBLE_EQ(mixture.Density(nullptr, record), expected);
}

TEST(ScatteringMeasureConversion, ExplicitAzimuthWinsAndLiftsMarginal) {
    constexpr double marginal_density = 6.0;
    constexpr double joint_density = 2.0;

    MixtureProposal mixture({
        std::make_shared<ConstantProposal>(
            marginal_density, PhaseSpaceTopology::Scatter2to2,
            PhaseSpaceMeasure::MandelstamQ2()),
        std::make_shared<ConstantProposal>(
            marginal_density, PhaseSpaceTopology::Scatter2to2,
            PhaseSpaceMeasure::MandelstamQ2()),
        std::make_shared<ConstantProposal>(
            joint_density, PhaseSpaceTopology::Scatter2to2,
            PhaseSpaceMeasure::MandelstamQ2Phi())}, {0.25, 0.25, 0.5});

    InteractionRecord record;
    EXPECT_EQ(mixture.Measure(),
              PhaseSpaceMeasure::MandelstamQ2Phi());
    EXPECT_NEAR(
        mixture.Density(nullptr, record),
        0.5 * marginal_density / (2.0 * M_PI) + 0.5 * joint_density,
        1e-14);

    siren::injection::PhaseSpaceConvention common = mixture.Convention();
    EXPECT_EQ(common.topology, PhaseSpaceTopology::Scatter2to2);
    EXPECT_EQ(common.measure, PhaseSpaceMeasure::MandelstamQ2Phi());
    EXPECT_DOUBLE_EQ(mixture.DensityIn(nullptr, record, common),
                     mixture.Density(nullptr, record));

    siren::injection::PhaseSpaceConvention wrong_topology = common;
    wrong_topology.topology = PhaseSpaceTopology::Decay2Body;
    EXPECT_THROW(
        mixture.DensityIn(nullptr, record, wrong_topology),
        siren::utilities::MeasureCompatibilityError);
}

TEST(ScatteringMeasureConversion, ExplicitAzimuthCannotBeMarginalizedPointwise) {
    InteractionRecord record;
    EXPECT_THROW(
        siren::injection::ConvertPhaseSpaceDensity(
            1.0,
            PhaseSpaceMeasure::FixedMassYPhi(),
            PhaseSpaceMeasure::FixedMassY(),
            PhaseSpaceTopology::Scatter2to2,
            record),
        siren::utilities::MeasureCompatibilityError);
    EXPECT_THROW(
        siren::injection::ConvertPhaseSpaceDensity(
            0.0,
            PhaseSpaceMeasure::FixedMassYPhi(),
            PhaseSpaceMeasure::FixedMassY(),
            PhaseSpaceTopology::Scatter2to2,
            record),
        siren::utilities::MeasureCompatibilityError);
}

TEST(ScatteringMeasureConversion, BjorkenXYConvertsOnlyToQ2Y) {
    InteractionRecord record;
    record.target_mass = 0.938;
    record.primary_momentum = {5.0, 0.0, 0.0, 5.0};
    record.interaction_parameters["bjorken_y"] = 0.4;

    double converted = siren::injection::ConvertPhaseSpaceDensity(
        3.0,
        PhaseSpaceMeasure::BjorkenXY(),
        PhaseSpaceMeasure::MandelstamQ2Y(),
        PhaseSpaceTopology::Scatter2to2,
        record);
    EXPECT_GT(converted, 0.0);
    EXPECT_THROW(
        siren::injection::ConvertPhaseSpaceDensity(
            3.0,
            PhaseSpaceMeasure::BjorkenXY(),
            PhaseSpaceMeasure::MandelstamQ2(),
            PhaseSpaceTopology::Scatter2to2,
            record),
        siren::utilities::MeasureCompatibilityError);
}

TEST(ScatteringMeasureConversion, RejectsDecayStyleLabBoost) {
    EXPECT_THROW(
        MixtureProposal({
            std::make_shared<ConstantProposal>(
                1.0, PhaseSpaceTopology::Scatter2to2,
                PhaseSpaceMeasure::SolidAngleRest()),
            std::make_shared<ConstantProposal>(
                1.0, PhaseSpaceTopology::Scatter2to2,
                PhaseSpaceMeasure::SolidAngleLab())}),
        siren::utilities::MeasureCompatibilityError);
}

TEST(CommonMeasure, FollowsTheOrderOfPreferenceInAnyListOrder) {
    using siren::injection::CommonMeasure;
    auto rest = PhaseSpaceMeasure::SolidAngleRest();
    auto lab_0 = PhaseSpaceMeasure::SolidAngleLab(0);
    auto lab_1 = PhaseSpaceMeasure::SolidAngleLab(1);
    auto cos_theta = PhaseSpaceMeasure::CosThetaRest();
    auto decay = PhaseSpaceTopology::Decay2Body;

    // One measure is its own common measure, also when it is Unspecified.
    EXPECT_EQ(CommonMeasure(decay, {lab_1, lab_1}), lab_1);
    EXPECT_EQ(CommonMeasure(decay, {PhaseSpaceMeasure::Unspecified()}),
              PhaseSpaceMeasure::Unspecified());
    EXPECT_FALSE(CommonMeasure(decay, {}));

    // The rest-frame solid angle is preferred over the lab-frame one, however
    // many entries use the lab frame and in whichever order.
    EXPECT_EQ(CommonMeasure(decay, {lab_1, lab_1, rest}), rest);
    EXPECT_EQ(CommonMeasure(decay, {rest, lab_1, lab_1}), rest);

    // An azimuth-integrated measure cannot receive an explicit one.
    EXPECT_EQ(CommonMeasure(decay, {cos_theta, lab_1}), lab_1);
    EXPECT_EQ(CommonMeasure(decay, {lab_1, cos_theta}), lab_1);

    // The same type with different particle indices: the smaller index.
    EXPECT_EQ(CommonMeasure(decay, {lab_1, lab_0}), lab_0);
    EXPECT_EQ(CommonMeasure(decay, {lab_0, lab_1}), lab_0);

    // No common measure: different groups, or a measure with no conversion.
    auto scatter = PhaseSpaceTopology::Scatter2to2;
    EXPECT_FALSE(CommonMeasure(scatter, {
        PhaseSpaceMeasure::MandelstamQ2Phi(), PhaseSpaceMeasure::BjorkenXYPhi()}));
    EXPECT_FALSE(CommonMeasure(decay, {rest, PhaseSpaceMeasure::Unspecified()}));
}

TEST(CommonMeasure, UnspecifiedProposalsHaveNoCommonMeasureWithSpecifiedOne) {
    auto first = std::make_shared<ConstantProposal>(2.0);
    auto second = std::make_shared<ConstantProposal>(4.0);
    auto third = std::make_shared<ConstantProposal>(8.0);
    MixtureProposal mixture({first, second, third}, {0.25, 0.25, 0.5});
    first->SetConvention(PhaseSpaceTopology::Decay2Body, PhaseSpaceMeasure::Unspecified());
    second->SetConvention(PhaseSpaceTopology::Decay2Body, PhaseSpaceMeasure::Unspecified());

    auto diagnostics = mixture.MeasureDiagnostics();
    ASSERT_EQ(diagnostics.size(), 1u);
    EXPECT_EQ(diagnostics[0].severity,
              MixtureProposal::MeasureDiagnostic::Severity::Fatal);
    EXPECT_NE(diagnostics[0].message.find("uses Unspecified"),
              std::string::npos);
    InteractionRecord record;
    EXPECT_THROW(mixture.Density(nullptr, record), siren::utilities::MeasureCompatibilityError);
    EXPECT_THROW(mixture.DensityBreakdown(nullptr, record), siren::utilities::MeasureCompatibilityError);
}

TEST(CommonMeasure, ZeroUnspecifiedDensityCannotBypassMixedMeasureRejection) {
    auto first = std::make_shared<ConstantProposal>(8.0);
    auto second = std::make_shared<ConstantProposal>(0.0);
    MixtureProposal mixture({first, second});
    second->SetConvention(PhaseSpaceTopology::Decay2Body, PhaseSpaceMeasure::Unspecified());

    InteractionRecord record;
    EXPECT_THROW(mixture.Density(nullptr, record), siren::utilities::MeasureCompatibilityError);
}

TEST(CommonMeasure, AllUnspecifiedProposalsRemainUnspecified) {
    MixtureProposal mixture({
        std::make_shared<ConstantProposal>(
            2.0, PhaseSpaceTopology::Decay2Body,
            PhaseSpaceMeasure::Unspecified()),
        std::make_shared<ConstantProposal>(
            4.0, PhaseSpaceTopology::Decay2Body,
            PhaseSpaceMeasure::Unspecified())}, {0.25, 0.75});

    InteractionRecord record;
    EXPECT_EQ(mixture.Measure(), PhaseSpaceMeasure::Unspecified());
    EXPECT_DOUBLE_EQ(mixture.Density(nullptr, record), 3.5);
}

TEST(WeightingConvention, ElectsOneCommonConventionForBothDirections) {
    siren::injection::PhaseSpaceConvention marginal{
        PhaseSpaceTopology::Scatter2to2,
        PhaseSpaceMeasure::MandelstamQ2()};
    siren::injection::PhaseSpaceConvention joint{
        PhaseSpaceTopology::Scatter2to2,
        PhaseSpaceMeasure::MandelstamQ2Phi()};

    EXPECT_EQ(
        siren::injection::CommonConvention({marginal, joint}),
        joint);
    EXPECT_EQ(
        siren::injection::CommonConvention({joint, marginal}),
        joint);

    siren::injection::PhaseSpaceConvention different_family{
        PhaseSpaceTopology::Scatter2to2,
        PhaseSpaceMeasure::BjorkenXYPhi()};
    EXPECT_THROW(
        siren::injection::CommonConvention(
            {marginal, different_family}),
        siren::utilities::MeasureCompatibilityError);

    siren::injection::PhaseSpaceConvention different_topology{
        PhaseSpaceTopology::Decay2Body,
        PhaseSpaceMeasure::SolidAngleRest()};
    EXPECT_THROW(
        siren::injection::CommonConvention(
            {joint, different_topology}),
        siren::utilities::MeasureCompatibilityError);
}

TEST(WeightingConvention, LiftsNaturalFixedMassYIntoJointProposalMeasure) {
    auto signature = SignatureWithSecondaries(2);
    auto cross_section = std::make_shared<MixedSignatureCrossSection>(
        PhaseSpaceMeasure::FixedMassY());
    auto interactions =
        std::make_shared<siren::interactions::InteractionCollection>(
            siren::dataclasses::ParticleType::unknown,
            std::vector<std::shared_ptr<siren::interactions::CrossSection>>{
                cross_section});

    InteractionRecord record;
    record.signature = signature;
    record.primary_momentum = {1.0, 0.0, 0.0, 1.0};
    // The vertex lies in material, so the cross section is a candidate there.
    auto detector = std::make_shared<siren::detector::DetectorModel>();
    detector->ClearSectors();
    siren::detector::DetectorSector world;
    world.name = "world";
    world.material_id = 0;
    world.level = 0;
    world.geo = siren::geometry::Sphere(100.0, 0.0).create();
    world.density = siren::detector::ConstantDensityDistribution(1.0).create();
    detector->AddSector(world);
    siren::injection::PhysicalProcess process(
        siren::dataclasses::ParticleType::unknown, interactions);
    process.SetWeightingMode(siren::injection::VertexWeightingMode::Fixed());
    siren::injection::PhaseSpaceConvention joint_convention;
    joint_convention.topology = PhaseSpaceTopology::Scatter2to2;
    joint_convention.measure = PhaseSpaceMeasure::FixedMassYPhi();

    // The model's two signatures have equal cross sections, so
    // P(signature) = 1/2. Its density is 1 per unit y, which is 1 / (2 pi)
    // per unit y and phi.
    EXPECT_NEAR(
        siren::injection::PhysicalSignatureAndFinalStateProbability(
            detector, process, record, joint_convention),
        0.5 / (2.0 * M_PI), 1e-14);
}

// ================================================================== //
//  Conversion factors against finite-difference Jacobians             //
// ================================================================== //
//
// ConvertPhaseSpaceDensity(1, from, to) must equal |det d(from)/d(to)|, the
// Jacobian of the coordinates of `from` with respect to those of `to`. For
// each measure the test writes out, with plain relativistic kinematics, one
// function that reads the measure's coordinates from a record and one that
// builds a record from them. The Jacobian is the determinant of central
// differences of from.read(to.build(v)). No library Jacobian is used.
//
// Units are GeV. Four-vectors are (E, px, py, pz). Angles are a cos(theta)
// and an azimuth phi in (-pi, pi].

namespace conversion_check {

using FourVector = std::array<double, 4>;
using ThreeVector = std::array<double, 3>;
using Coordinates = std::vector<double>;

// ---- Four-vector arithmetic ----

double Dot(ThreeVector const & a, ThreeVector const & b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}
ThreeVector Scaled(ThreeVector const & v, double c) {
    return {c * v[0], c * v[1], c * v[2]};
}
ThreeVector Spatial(FourVector const & p) { return {p[1], p[2], p[3]}; }
ThreeVector Velocity(FourVector const & p) { return Scaled(Spatial(p), 1.0 / p[0]); }
FourVector Sum(FourVector const & a, FourVector const & b) {
    return {a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3]};
}
FourVector Difference(FourVector const & a, FourVector const & b) {
    return {a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3]};
}
double Minkowski(FourVector const & a, FourVector const & b) {
    return a[0] * b[0] - Dot(Spatial(a), Spatial(b));
}
double MassSquared(FourVector const & p) { return Minkowski(p, p); }
FourVector OnShell(double mass, ThreeVector const & p) {
    return {std::sqrt(mass * mass + Dot(p, p)), p[0], p[1], p[2]};
}

// The four-vector p of a body boosted by velocity beta: p as seen from a
// frame in which its original frame moves with velocity beta.
FourVector Boost(FourVector const & p, ThreeVector const & beta) {
    double beta_squared = Dot(beta, beta);
    if (beta_squared == 0.0) return p;
    double gamma = 1.0 / std::sqrt(1.0 - beta_squared);
    double beta_dot_p = Dot(beta, Spatial(p));
    double along = (gamma - 1.0) * beta_dot_p / beta_squared + gamma * p[0];
    return {gamma * (p[0] + beta_dot_p),
            p[1] + along * beta[0], p[2] + along * beta[1], p[3] + along * beta[2]};
}

// Momentum of either daughter in the rest frame of a parent of mass M.
double TwoBodyMomentum(double M, double m1, double m2) {
    double product = (M * M - (m1 + m2) * (m1 + m2)) * (M * M - (m1 - m2) * (m1 - m2));
    return std::sqrt(product) / (2.0 * M);
}

// ---- Polar angles ----

// Right-handed axes. AxesAlong(n) has z along n, and x and y obtained by
// rotating the fixed x and y by the polar and azimuthal angles of n.
struct Axes {
    ThreeVector x, y, z;
};
Axes FixedAxes() { return {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}; }
Axes AxesAlong(ThreeVector const & n) {
    double length = std::sqrt(Dot(n, n));
    double cos_theta = n[2] / length;
    double sin_theta = std::hypot(n[0], n[1]) / length;
    double phi = std::atan2(n[1], n[0]);
    return {{cos_theta * std::cos(phi), cos_theta * std::sin(phi), -sin_theta},
            {-std::sin(phi), std::cos(phi), 0.0},
            Scaled(n, 1.0 / length)};
}
ThreeVector Direction(Axes const & axes, double cos_theta, double phi) {
    double sin_theta = std::sqrt(1.0 - cos_theta * cos_theta);
    ThreeVector d;
    for (int i = 0; i < 3; ++i) {
        d[i] = cos_theta * axes.z[i]
             + sin_theta * (std::cos(phi) * axes.x[i] + std::sin(phi) * axes.y[i]);
    }
    return d;
}
// (cos theta, phi) of v in the given axes.
std::array<double, 2> Angles(Axes const & axes, ThreeVector const & v) {
    return {Dot(v, axes.z) / std::sqrt(Dot(v, v)),
            std::atan2(Dot(v, axes.y), Dot(v, axes.x))};
}

// ---- One coordinate map per measure ----

struct CoordinateMap {
    PhaseSpaceMeasure measure;
    // True for a measure that integrates the azimuth with a declared uniform
    // conditional. Its coordinates are those of its explicit-azimuth partner.
    bool integrates_azimuth;
    // Positions of the cos(theta) coordinates. The azimuth about a polar
    // axis is singular at its poles, so test points stay away from them.
    std::vector<std::size_t> polar_cosines;
    std::function<Coordinates(InteractionRecord const &)> read;
    std::function<InteractionRecord(Coordinates const &)> build;
};

// A kinematic setting and the maps of the measures that the conversion
// table relates in it. `draw` returns a record at a random point of phase
// space, or nothing if the point lies too close to an edge.
struct KinematicCase {
    std::string name;
    PhaseSpaceTopology topology;
    std::vector<CoordinateMap> maps;
    std::function<std::optional<InteractionRecord>(std::mt19937_64 &)> draw;
};

// Uniform in [low, high), built from the raw engine output so that the
// points do not depend on the standard library's distributions.
double Uniform(std::mt19937_64 & engine, double low, double high) {
    return low + (high - low) * static_cast<double>(engine() >> 11) * 0x1.0p-53;
}

InteractionRecord RecordWithSecondaries(
    std::vector<double> const & masses, std::vector<FourVector> const & momenta)
{
    InteractionRecord record;
    record.signature.secondary_types.assign(
        masses.size(), siren::dataclasses::ParticleType::unknown);
    record.secondary_masses = masses;
    record.secondary_momenta = momenta;
    return record;
}

// ------------------------------------------------------------------ //
//  Decay2Body                                                         //
// ------------------------------------------------------------------ //
//
// A 4 GeV parent with lab momentum 3 GeV (beta = 0.6) along (0.48, 0.6, 0.64)
// decays to daughters of 0.4 and 1.2 GeV. Both daughters move faster in the
// parent rest frame than the parent in the lab, so each lab direction has
// one rest-frame direction. Angles are measured from the parent direction in
// both frames.

constexpr double kTwoBodyParentMass = 4.0;
const ThreeVector kTwoBodyParentMomentum = {1.44, 1.8, 1.92};
const std::array<double, 2> kTwoBodyMasses = {0.4, 1.2};

FourVector TwoBodyParent() { return OnShell(kTwoBodyParentMass, kTwoBodyParentMomentum); }
Axes TwoBodyAxes() { return AxesAlong(kTwoBodyParentMomentum); }

InteractionRecord TwoBodyDecayRecord(FourVector const & daughter_0, FourVector const & daughter_1) {
    InteractionRecord record = RecordWithSecondaries(
        {kTwoBodyMasses[0], kTwoBodyMasses[1]}, {daughter_0, daughter_1});
    record.primary_mass = kTwoBodyParentMass;
    record.primary_momentum = TwoBodyParent();
    return record;
}

// SolidAngleRest: (cos theta, phi) of daughter 0 in the parent rest frame.
InteractionRecord TwoBodyFromRestAngles(Coordinates const & v) {
    double p = TwoBodyMomentum(kTwoBodyParentMass, kTwoBodyMasses[0], kTwoBodyMasses[1]);
    ThreeVector u = Direction(TwoBodyAxes(), v[0], v[1]);
    ThreeVector beta = Velocity(TwoBodyParent());
    return TwoBodyDecayRecord(
        Boost(OnShell(kTwoBodyMasses[0], Scaled(u, p)), beta),
        Boost(OnShell(kTwoBodyMasses[1], Scaled(u, -p)), beta));
}
Coordinates TwoBodyRestAngles(InteractionRecord const & record) {
    ThreeVector to_rest = Scaled(Velocity(TwoBodyParent()), -1.0);
    auto angles = Angles(TwoBodyAxes(), Spatial(Boost(record.secondary_momenta[0], to_rest)));
    return {angles[0], angles[1]};
}

// SolidAngleLab(k): (cos theta, phi) of daughter k in the lab. Its lab
// momentum p solves E_rest = gamma (E - beta p c) with E = sqrt(p^2 + m^2)
// and c the cosine to the parent direction:
//   (1 - beta^2 c^2) p^2 - 2 a beta c p + m^2 - a^2 = 0,  a = E_rest / gamma.
// The daughter is faster than the parent, so a > m and one root is positive.
InteractionRecord TwoBodyFromLabAngles(int k, Coordinates const & v) {
    double M = kTwoBodyParentMass;
    double m = kTwoBodyMasses[k];
    double m_other = kTwoBodyMasses[1 - k];
    double rest_energy = (M * M + m * m - m_other * m_other) / (2.0 * M);
    FourVector parent = TwoBodyParent();
    double beta = std::sqrt(Dot(Spatial(parent), Spatial(parent))) / parent[0];
    double a = rest_energy * M / parent[0];
    double c = v[0];
    double quadratic = 1.0 - beta * beta * c * c;
    double p = (a * beta * c + std::sqrt(a * a * beta * beta * c * c
                                         - quadratic * (m * m - a * a))) / quadratic;
    FourVector daughter = OnShell(m, Scaled(Direction(TwoBodyAxes(), v[0], v[1]), p));
    FourVector other = Difference(parent, daughter);
    return k == 0 ? TwoBodyDecayRecord(daughter, other) : TwoBodyDecayRecord(other, daughter);
}
Coordinates TwoBodyLabAngles(int k, InteractionRecord const & record) {
    auto angles = Angles(TwoBodyAxes(), Spatial(record.secondary_momenta[k]));
    return {angles[0], angles[1]};
}

KinematicCase TwoBodyDecayCase() {
    auto lab = [](int k) {
        return CoordinateMap{PhaseSpaceMeasure::SolidAngleLab(k), false, {0},
            [k](InteractionRecord const & r) { return TwoBodyLabAngles(k, r); },
            [k](Coordinates const & v) { return TwoBodyFromLabAngles(k, v); }};
    };
    return {"Decay2Body", PhaseSpaceTopology::Decay2Body,
        {{PhaseSpaceMeasure::CosThetaRest(), true, {0}, TwoBodyRestAngles, TwoBodyFromRestAngles},
         {PhaseSpaceMeasure::SolidAngleRest(), false, {0}, TwoBodyRestAngles, TwoBodyFromRestAngles},
         lab(0), lab(1)},
        [](std::mt19937_64 & engine) -> std::optional<InteractionRecord> {
            return TwoBodyFromRestAngles(
                {Uniform(engine, -0.9, 0.9), Uniform(engine, -M_PI, M_PI)});
        }};
}

// ------------------------------------------------------------------ //
//  Scatter2to2                                                        //
// ------------------------------------------------------------------ //
//
// A 0.1 GeV beam of 10 GeV energy along z hits a 1 GeV target at rest. The
// azimuth phi of the outgoing particle (secondary 0) about z is the same in
// the lab and in the centre-of-mass frame.

constexpr double kBeamMass = 0.1;
constexpr double kBeamEnergy = 10.0;
constexpr double kTargetMass = 1.0;

FourVector Beam() {
    return {kBeamEnergy, 0.0, 0.0, std::sqrt(kBeamEnergy * kBeamEnergy - kBeamMass * kBeamMass)};
}
FourVector Target() { return {kTargetMass, 0.0, 0.0, 0.0}; }
ThreeVector CentreOfMassVelocity() { return Velocity(Sum(Beam(), Target())); }

InteractionRecord ScatterRecord(std::vector<double> const & masses,
                                std::vector<FourVector> const & momenta) {
    InteractionRecord record = RecordWithSecondaries(masses, momenta);
    record.primary_mass = kBeamMass;
    record.primary_momentum = Beam();
    record.target_mass = kTargetMass;
    return record;
}

// ---- Fixed final masses: 0.3 GeV outgoing particle, 1.2 GeV recoil ----

constexpr double kOutgoingMass = 0.3;
constexpr double kRecoilMass = 1.2;

// SolidAngleRest: (cos theta, phi) of the outgoing particle in the
// centre-of-mass frame, theta measured from the beam.
InteractionRecord FixedMassFromCmAngles(Coordinates const & v) {
    double sqrt_s = std::sqrt(MassSquared(Sum(Beam(), Target())));
    double p = TwoBodyMomentum(sqrt_s, kOutgoingMass, kRecoilMass);
    ThreeVector u = Direction(FixedAxes(), v[0], v[1]);
    ThreeVector beta = CentreOfMassVelocity();
    return ScatterRecord({kOutgoingMass, kRecoilMass},
        {Boost(OnShell(kOutgoingMass, Scaled(u, p)), beta),
         Boost(OnShell(kRecoilMass, Scaled(u, -p)), beta)});
}
Coordinates FixedMassCmAngles(InteractionRecord const & record) {
    FourVector outgoing = Boost(record.secondary_momenta[0], Scaled(CentreOfMassVelocity(), -1.0));
    auto angles = Angles(FixedAxes(), Spatial(outgoing));
    return {angles[0], angles[1]};
}

// MandelstamQ2Phi: (Q^2, phi) with Q^2 = -(k - k')^2. In the centre-of-mass
// frame Q^2 = 2 E_b E_o - m_b^2 - m_o^2 - 2 p_in p_out cos theta.
InteractionRecord FixedMassFromQ2(Coordinates const & v) {
    FourVector beam_cm = Boost(Beam(), Scaled(CentreOfMassVelocity(), -1.0));
    double sqrt_s = std::sqrt(MassSquared(Sum(Beam(), Target())));
    double p_in = std::sqrt(Dot(Spatial(beam_cm), Spatial(beam_cm)));
    double p_out = TwoBodyMomentum(sqrt_s, kOutgoingMass, kRecoilMass);
    double E_out = std::sqrt(kOutgoingMass * kOutgoingMass + p_out * p_out);
    double cos_theta = (2.0 * beam_cm[0] * E_out - kBeamMass * kBeamMass
                        - kOutgoingMass * kOutgoingMass - v[0]) / (2.0 * p_in * p_out);
    return FixedMassFromCmAngles({cos_theta, v[1]});
}
Coordinates FixedMassQ2(InteractionRecord const & record) {
    FourVector q = Difference(Beam(), record.secondary_momenta[0]);
    return {-MassSquared(q), Angles(FixedAxes(), Spatial(record.secondary_momenta[0]))[1]};
}

// FixedMassYPhi: (y, phi) with y = P.(k - k') / P.k, the fractional energy
// loss in the target rest frame. The lab energy of the outgoing particle is
// E' = gamma (E_o + beta p_out cos theta) in terms of its CM angle.
InteractionRecord FixedMassFromY(Coordinates const & v) {
    double sqrt_s = std::sqrt(MassSquared(Sum(Beam(), Target())));
    double p_out = TwoBodyMomentum(sqrt_s, kOutgoingMass, kRecoilMass);
    double E_out = std::sqrt(kOutgoingMass * kOutgoingMass + p_out * p_out);
    double beta = CentreOfMassVelocity()[2];
    double gamma = 1.0 / std::sqrt(1.0 - beta * beta);
    double lab_energy = kBeamEnergy * (1.0 - v[0]);
    double cos_theta = (lab_energy / gamma - E_out) / (beta * p_out);
    return FixedMassFromCmAngles({cos_theta, v[1]});
}
Coordinates FixedMassY(InteractionRecord const & record) {
    FourVector q = Difference(Beam(), record.secondary_momenta[0]);
    return {Minkowski(Target(), q) / Minkowski(Target(), Beam()),
            Angles(FixedAxes(), Spatial(record.secondary_momenta[0]))[1]};
}

KinematicCase FixedMassScatterCase() {
    return {"Scatter2to2, fixed final masses", PhaseSpaceTopology::Scatter2to2,
        {{PhaseSpaceMeasure::SolidAngleRest(), false, {0}, FixedMassCmAngles, FixedMassFromCmAngles},
         {PhaseSpaceMeasure::MandelstamQ2(), true, {}, FixedMassQ2, FixedMassFromQ2},
         {PhaseSpaceMeasure::MandelstamQ2Phi(), false, {}, FixedMassQ2, FixedMassFromQ2},
         {PhaseSpaceMeasure::FixedMassY(), true, {}, FixedMassY, FixedMassFromY},
         {PhaseSpaceMeasure::FixedMassYPhi(), false, {}, FixedMassY, FixedMassFromY}},
        [](std::mt19937_64 & engine) -> std::optional<InteractionRecord> {
            return FixedMassFromCmAngles(
                {Uniform(engine, -0.9, 0.9), Uniform(engine, -M_PI, M_PI)});
        }};
}

// ---- Hadronic final state of variable mass: 0.1 GeV outgoing lepton ----

constexpr double kLeptonMass = 0.1;

// BjorkenXYPhi: (x, y, phi) with nu = y E, Q^2 = 2 M nu x. The lepton's lab
// angle follows from Q^2 = 2 E E' - m_b^2 - m_l^2 - 2 |k| |k'| cos theta, and
// the hadronic system takes the rest of the four-momentum.
InteractionRecord InclusiveFromXY(Coordinates const & v) {
    double x = v[0], y = v[1];
    double nu = y * kBeamEnergy;
    double q2 = 2.0 * kTargetMass * nu * x;
    double lepton_energy = kBeamEnergy - nu;
    double k_in = Beam()[3];
    double k_out = std::sqrt(lepton_energy * lepton_energy - kLeptonMass * kLeptonMass);
    double cos_theta = (2.0 * kBeamEnergy * lepton_energy - kBeamMass * kBeamMass
                        - kLeptonMass * kLeptonMass - q2) / (2.0 * k_in * k_out);
    FourVector lepton = OnShell(kLeptonMass, Scaled(Direction(FixedAxes(), cos_theta, v[2]), k_out));
    FourVector hadrons = Difference(Sum(Beam(), Target()), lepton);
    InteractionRecord record = ScatterRecord(
        {kLeptonMass, std::sqrt(MassSquared(hadrons))}, {lepton, hadrons});
    record.interaction_parameters["bjorken_y"] = y;
    return record;
}
Coordinates InclusiveXY(InteractionRecord const & record) {
    FourVector q = Difference(Beam(), record.secondary_momenta[0]);
    double p_dot_q = Minkowski(Target(), q);
    return {-MassSquared(q) / (2.0 * p_dot_q), p_dot_q / Minkowski(Target(), Beam()),
            Angles(FixedAxes(), Spatial(record.secondary_momenta[0]))[1]};
}

// MandelstamQ2YPhi: (Q^2, y, phi), with x = Q^2 / (2 M nu).
InteractionRecord InclusiveFromQ2Y(Coordinates const & v) {
    return InclusiveFromXY({v[0] / (2.0 * kTargetMass * kBeamEnergy * v[1]), v[1], v[2]});
}
Coordinates InclusiveQ2Y(InteractionRecord const & record) {
    FourVector q = Difference(Beam(), record.secondary_momenta[0]);
    return {-MassSquared(q), Minkowski(Target(), q) / Minkowski(Target(), Beam()),
            Angles(FixedAxes(), Spatial(record.secondary_momenta[0]))[1]};
}

KinematicCase InclusiveScatterCase() {
    return {"Scatter2to2, variable hadronic mass", PhaseSpaceTopology::Scatter2to2,
        {{PhaseSpaceMeasure::BjorkenXY(), true, {}, InclusiveXY, InclusiveFromXY},
         {PhaseSpaceMeasure::BjorkenXYPhi(), false, {}, InclusiveXY, InclusiveFromXY},
         {PhaseSpaceMeasure::MandelstamQ2Y(), true, {}, InclusiveQ2Y, InclusiveFromQ2Y},
         {PhaseSpaceMeasure::MandelstamQ2YPhi(), false, {}, InclusiveQ2Y, InclusiveFromQ2Y}},
        [](std::mt19937_64 & engine) -> std::optional<InteractionRecord> {
            InteractionRecord record = InclusiveFromXY({Uniform(engine, 0.1, 0.9),
                Uniform(engine, 0.1, 0.9), Uniform(engine, -M_PI, M_PI)});
            // Keep the lepton's lab angle inside the physical region.
            double cos_theta = Angles(FixedAxes(), Spatial(record.secondary_momenta[0]))[0];
            if (!(std::abs(cos_theta) < 0.95)) return std::nullopt;
            return record;
        }};
}

// ------------------------------------------------------------------ //
//  Decay3Body and Scatter2to3                                         //
// ------------------------------------------------------------------ //
//
// Three particles of 0.5, 1.0 and 1.5 GeV. For Decay3Body a 4 GeV parent
// moves with momentum 2 GeV along (0, 0.6, 0.8). For Scatter2to3 they come
// from the beam and target above (sqrt(s) = 4.58 GeV). Coordinates are
// defined in the rest frame of the system (parent or centre of mass),
// reached from the lab by a boost without rotation.
//
// A factorization (spectator s, first a, second b) pairs a with b. The pair
// direction n is that of a + b in the system rest frame; the pair rest frame
// is reached from there by a boost along n.

const std::array<double, 3> kThreeBodyMasses = {0.5, 1.0, 1.5};
constexpr double kThreeBodyParentMass = 4.0;
const ThreeVector kThreeBodyParentMomentum = {0.0, 1.2, 1.6};

struct Factorization {
    int spectator, first, second;
};

FourVector ThreeBodySystem(PhaseSpaceTopology topology) {
    return topology == PhaseSpaceTopology::Decay3Body
        ? OnShell(kThreeBodyParentMass, kThreeBodyParentMomentum)
        : Sum(Beam(), Target());
}

InteractionRecord ThreeBodyRecord(PhaseSpaceTopology topology,
                                  std::vector<FourVector> const & momenta) {
    std::vector<double> masses(kThreeBodyMasses.begin(), kThreeBodyMasses.end());
    if (topology == PhaseSpaceTopology::Scatter2to3) return ScatterRecord(masses, momenta);
    InteractionRecord record = RecordWithSecondaries(masses, momenta);
    record.primary_mass = kThreeBodyParentMass;
    record.primary_momentum = ThreeBodySystem(topology);
    return record;
}

// Builds the state from the pair invariant mass squared s_ab, the pair
// direction n and the direction u of a in the pair rest frame.
InteractionRecord ThreeBodyFromPair(PhaseSpaceTopology topology, Factorization f,
                                    double s_ab, ThreeVector const & n,
                                    ThreeVector const & u) {
    FourVector system = ThreeBodySystem(topology);
    double W = std::sqrt(MassSquared(system));
    double m_ab = std::sqrt(s_ab);
    double m_s = kThreeBodyMasses[f.spectator];
    double m_a = kThreeBodyMasses[f.first];
    double m_b = kThreeBodyMasses[f.second];
    double P = TwoBodyMomentum(W, m_s, m_ab);
    double q = TwoBodyMomentum(m_ab, m_a, m_b);
    FourVector pair = OnShell(m_ab, Scaled(n, P));
    std::vector<FourVector> momenta(3);
    momenta[f.spectator] = OnShell(m_s, Scaled(n, -P));
    momenta[f.first] = Boost(OnShell(m_a, Scaled(u, q)), Velocity(pair));
    momenta[f.second] = Boost(OnShell(m_b, Scaled(u, -q)), Velocity(pair));
    for (auto & p : momenta) p = Boost(p, Velocity(system));
    return ThreeBodyRecord(topology, momenta);
}

// What the three-body coordinates are read from.
struct PairView {
    double s_ab;       // pair invariant mass squared
    double s_sa;       // spectator-first invariant mass squared
    ThreeVector n;     // pair momentum in the system rest frame
    ThreeVector a;     // momentum of the first particle in the pair rest frame
};
PairView ViewPair(PhaseSpaceTopology topology, Factorization f, InteractionRecord const & record) {
    auto const & p = record.secondary_momenta;
    ThreeVector to_rest = Scaled(Velocity(ThreeBodySystem(topology)), -1.0);
    FourVector a = Boost(p[f.first], to_rest);
    FourVector pair = Sum(a, Boost(p[f.second], to_rest));
    return {MassSquared(Sum(p[f.first], p[f.second])),
            MassSquared(Sum(p[f.spectator], p[f.first])),
            Spatial(pair),
            Spatial(Boost(a, Scaled(Velocity(pair), -1.0)))};
}

// Recursive2Body: (s_ab, cos theta_n, phi_n, cos theta_a, phi_a), with the
// angles of a in the pair rest frame measured in the fixed axes.
Coordinates RecursiveCoordinates(PhaseSpaceTopology topology, Factorization f,
                                 InteractionRecord const & record) {
    PairView view = ViewPair(topology, f, record);
    auto pair_angles = Angles(FixedAxes(), view.n);
    auto a_angles = Angles(FixedAxes(), view.a);
    return {view.s_ab, pair_angles[0], pair_angles[1], a_angles[0], a_angles[1]};
}
InteractionRecord ThreeBodyFromRecursive(PhaseSpaceTopology topology, Factorization f,
                                         Coordinates const & v) {
    return ThreeBodyFromPair(topology, f, v[0], Direction(FixedAxes(), v[1], v[2]),
                             Direction(FixedAxes(), v[3], v[4]));
}

// HelicityAngles: the same, with the angles of a measured in AxesAlong(n).
Coordinates HelicityCoordinates(PhaseSpaceTopology topology, Factorization f,
                                InteractionRecord const & record) {
    PairView view = ViewPair(topology, f, record);
    auto pair_angles = Angles(FixedAxes(), view.n);
    auto a_angles = Angles(AxesAlong(view.n), view.a);
    return {view.s_ab, pair_angles[0], pair_angles[1], a_angles[0], a_angles[1]};
}
InteractionRecord ThreeBodyFromHelicity(PhaseSpaceTopology topology, Factorization f,
                                        Coordinates const & v) {
    ThreeVector n = Direction(FixedAxes(), v[1], v[2]);
    return ThreeBodyFromPair(topology, f, v[0], n, Direction(AxesAlong(n), v[3], v[4]));
}

// DalitzPair: (s_ab, s_sa, cos theta_n, phi_n, phi_a). The orientation is
// the pair direction and the helicity azimuth of a. In the pair rest frame
// the spectator moves along -n with energy E_s and momentum P_s, so
//   s_sa = m_s^2 + m_a^2 + 2 E_s E_a + 2 P_s q cos theta_a.
Coordinates DalitzCoordinates(PhaseSpaceTopology topology, Factorization f,
                              InteractionRecord const & record) {
    PairView view = ViewPair(topology, f, record);
    auto pair_angles = Angles(FixedAxes(), view.n);
    return {view.s_ab, view.s_sa, pair_angles[0], pair_angles[1],
            Angles(AxesAlong(view.n), view.a)[1]};
}
InteractionRecord ThreeBodyFromDalitz(PhaseSpaceTopology topology, Factorization f,
                                      Coordinates const & v) {
    double W = std::sqrt(MassSquared(ThreeBodySystem(topology)));
    double s_ab = v[0];
    double m_ab = std::sqrt(s_ab);
    double m_s = kThreeBodyMasses[f.spectator];
    double m_a = kThreeBodyMasses[f.first];
    double m_b = kThreeBodyMasses[f.second];
    double E_s = (W * W - m_s * m_s - s_ab) / (2.0 * m_ab);
    double P_s = std::sqrt(E_s * E_s - m_s * m_s);
    double E_a = (s_ab + m_a * m_a - m_b * m_b) / (2.0 * m_ab);
    double q = TwoBodyMomentum(m_ab, m_a, m_b);
    double cos_theta_a = (v[1] - m_s * m_s - m_a * m_a - 2.0 * E_s * E_a) / (2.0 * P_s * q);
    return ThreeBodyFromHelicity(topology, f, {s_ab, v[2], v[3], cos_theta_a, v[4]});
}

KinematicCase ThreeBodyCase(PhaseSpaceTopology topology) {
    std::vector<CoordinateMap> maps;
    for (Factorization f : {Factorization{0, 1, 2}, Factorization{1, 0, 2}}) {
        maps.push_back({PhaseSpaceMeasure::Recursive2Body(f.spectator, f.first, f.second),
            false, {1, 3},
            [=](InteractionRecord const & r) { return RecursiveCoordinates(topology, f, r); },
            [=](Coordinates const & v) { return ThreeBodyFromRecursive(topology, f, v); }});
        maps.push_back({PhaseSpaceMeasure::DalitzPair(f.spectator, f.first, f.second),
            false, {2},
            [=](InteractionRecord const & r) { return DalitzCoordinates(topology, f, r); },
            [=](Coordinates const & v) { return ThreeBodyFromDalitz(topology, f, v); }});
        if (topology == PhaseSpaceTopology::Decay3Body) {
            maps.push_back({PhaseSpaceMeasure::HelicityAngles(f.spectator, f.first, f.second),
                false, {1, 3},
                [=](InteractionRecord const & r) { return HelicityCoordinates(topology, f, r); },
                [=](Coordinates const & v) { return ThreeBodyFromHelicity(topology, f, v); }});
        }
    }
    auto draw = [topology](std::mt19937_64 & engine) -> std::optional<InteractionRecord> {
        Factorization f{0, 1, 2};
        double W = std::sqrt(MassSquared(ThreeBodySystem(topology)));
        double low = std::pow(kThreeBodyMasses[1] + kThreeBodyMasses[2], 2);
        double high = std::pow(W - kThreeBodyMasses[0], 2);
        InteractionRecord record = ThreeBodyFromHelicity(topology, f,
            {low + Uniform(engine, 0.1, 0.9) * (high - low),
             Uniform(engine, -0.9, 0.9), Uniform(engine, -M_PI, M_PI),
             Uniform(engine, -0.9, 0.9), Uniform(engine, -M_PI, M_PI)});
        // The edge of the Dalitz region is where the three momenta are
        // collinear, so the helicity angle of every pair is 0 or pi there.
        for (Factorization g : {Factorization{0, 1, 2}, Factorization{1, 0, 2},
                                Factorization{2, 0, 1}}) {
            if (!(std::abs(HelicityCoordinates(topology, g, record)[3]) < 0.95))
                return std::nullopt;
        }
        return record;
    };
    return {siren::dataclasses::PhaseSpaceTopologyName(topology), topology, maps, draw};
}

// ------------------------------------------------------------------ //
//  The comparison                                                     //
// ------------------------------------------------------------------ //

std::vector<KinematicCase> AllCases() {
    return {TwoBodyDecayCase(), FixedMassScatterCase(), InclusiveScatterCase(),
            ThreeBodyCase(PhaseSpaceTopology::Decay3Body),
            ThreeBodyCase(PhaseSpaceTopology::Scatter2to3)};
}

constexpr std::size_t kPointsPerCase = 10;

// Points away from the edges of phase space and from the poles of every
// polar angle (|cos theta| < 0.95). The seed is fixed.
std::vector<InteractionRecord> InteriorPoints(KinematicCase const & kinematic_case) {
    std::mt19937_64 engine(20261212);
    std::vector<InteractionRecord> points;
    for (int attempt = 0; attempt < 1000 && points.size() < kPointsPerCase; ++attempt) {
        std::optional<InteractionRecord> record = kinematic_case.draw(engine);
        if (!record) continue;
        bool interior = true;
        for (CoordinateMap const & map : kinematic_case.maps) {
            Coordinates v = map.read(*record);
            for (std::size_t i : map.polar_cosines)
                interior = interior && std::abs(v[i]) < 0.95;
        }
        if (interior) points.push_back(*record);
    }
    return points;
}

// An azimuth is returned in (-pi, pi]. Reducing a coordinate difference
// modulo 2 pi removes the jump at pi and leaves small differences unchanged.
double CoordinateDifference(double a, double b) {
    return std::remainder(a - b, 2.0 * M_PI);
}

double AbsDeterminant(std::vector<std::vector<double>> m) {
    std::size_t n = m.size();
    double determinant = 1.0;
    for (std::size_t col = 0; col < n; ++col) {
        std::size_t pivot = col;
        for (std::size_t row = col + 1; row < n; ++row)
            if (std::abs(m[row][col]) > std::abs(m[pivot][col])) pivot = row;
        std::swap(m[col], m[pivot]);
        determinant *= m[col][col];
        if (m[col][col] == 0.0) return 0.0;
        for (std::size_t row = col + 1; row < n; ++row) {
            double factor = m[row][col] / m[col][col];
            for (std::size_t k = col; k < n; ++k) m[row][k] -= factor * m[col][k];
        }
    }
    return std::abs(determinant);
}

// Central differences with step h = 1e-6 max(|v_i|, 1) in each coordinate
// of `to`. The truncation error is of relative order h^2 ~ 1e-12 and the
// rounding error of order 1e-16 / 1e-6 = 1e-10 times the conditioning of
// the kinematics, so a relative tolerance of 1e-6 is safe.
constexpr double kRelativeStep = 1e-6;
constexpr double kRelativeTolerance = 1e-6;

double FiniteDifferenceJacobian(CoordinateMap const & from, CoordinateMap const & to,
                                InteractionRecord const & point) {
    Coordinates v = to.read(point);
    std::size_t n = v.size();
    std::vector<std::vector<double>> derivative(n, std::vector<double>(n));
    for (std::size_t j = 0; j < n; ++j) {
        double h = kRelativeStep * std::max(std::abs(v[j]), 1.0);
        Coordinates plus = v, minus = v;
        plus[j] += h;
        minus[j] -= h;
        Coordinates from_plus = from.read(to.build(plus));
        Coordinates from_minus = from.read(to.build(minus));
        for (std::size_t i = 0; i < n; ++i)
            derivative[i][j] = CoordinateDifference(from_plus[i], from_minus[i]) / (2.0 * h);
    }
    return AbsDeterminant(derivative);
}

std::string PairName(PhaseSpaceTopology topology, PhaseSpaceMeasure const & from,
                     PhaseSpaceMeasure const & to) {
    auto name = [](PhaseSpaceMeasure const & m) {
        return siren::dataclasses::PhaseSpaceMeasureName(m) + "(" + std::to_string(m.spectator)
             + "," + std::to_string(m.pair_first) + "," + std::to_string(m.pair_second) + ")";
    };
    return siren::dataclasses::PhaseSpaceTopologyName(topology) + ": " + name(from)
         + " -> " + name(to);
}

} // namespace conversion_check

// Each map must invert the other: read(build(v)) returns v. Otherwise the
// comparison below would test the maps rather than the library.
TEST(ConversionJacobian, CoordinateMapsInvertEachOther) {
    using namespace conversion_check;
    for (KinematicCase const & kinematic_case : AllCases()) {
        std::vector<InteractionRecord> points = InteriorPoints(kinematic_case);
        ASSERT_EQ(points.size(), kPointsPerCase) << kinematic_case.name;
        for (CoordinateMap const & map : kinematic_case.maps) {
            for (InteractionRecord const & point : points) {
                Coordinates v = map.read(point);
                Coordinates again = map.read(map.build(v));
                ASSERT_EQ(again.size(), v.size());
                for (std::size_t i = 0; i < v.size(); ++i) {
                    EXPECT_NEAR(CoordinateDifference(again[i], v[i]), 0.0,
                                1e-10 * std::max(std::abs(v[i]), 1.0))
                        << kinematic_case.name << ", "
                        << siren::dataclasses::PhaseSpaceMeasureName(map.measure)
                        << ", coordinate " << i;
                }
            }
        }
    }
}

// For every pair of distinct measures that the conversion table allows, the
// conversion factor equals |det d(from)/d(to)| by finite differences. When
// `from` integrates the azimuth with a declared uniform conditional and `to`
// keeps it, the factor also carries 1/(2 pi): this is the declared lift of
// the azimuth, not a change of variables. A pair that the table allows but
// that has no coordinate maps here fails the test.
TEST(ConversionJacobian, MatchesFiniteDifferenceForEveryAllowedPair) {
    using namespace conversion_check;
    using siren::injection::ConvertPhaseSpaceDensity;
    using siren::injection::PhaseSpaceDensityConvertible;

    std::vector<KinematicCase> cases = AllCases();
    std::vector<std::vector<InteractionRecord>> points;
    for (KinematicCase const & kinematic_case : cases)
        points.push_back(InteriorPoints(kinematic_case));

    int checked_pairs = 0;
    for (PhaseSpaceTopology topology : {
            PhaseSpaceTopology::Decay2Body, PhaseSpaceTopology::Decay3Body,
            PhaseSpaceTopology::DecayNBody, PhaseSpaceTopology::Scatter2to2,
            PhaseSpaceTopology::Scatter2to3, PhaseSpaceTopology::Unspecified}) {
        for (PhaseSpaceMeasure const & from : EveryMeasure()) {
            for (PhaseSpaceMeasure const & to : EveryMeasure()) {
                if (from == to || !PhaseSpaceDensityConvertible(topology, from, to)) continue;
                std::string pair = PairName(topology, from, to);

                // The kinematic case that has maps for both measures.
                CoordinateMap const * from_map = nullptr;
                CoordinateMap const * to_map = nullptr;
                std::size_t case_index = 0;
                for (std::size_t c = 0; c < cases.size() && !from_map; ++c) {
                    if (cases[c].topology != topology) continue;
                    CoordinateMap const * f = nullptr;
                    CoordinateMap const * t = nullptr;
                    for (CoordinateMap const & map : cases[c].maps) {
                        if (map.measure == from) f = &map;
                        if (map.measure == to) t = &map;
                    }
                    if (f && t) {
                        from_map = f;
                        to_map = t;
                        case_index = c;
                    }
                }
                if (!from_map) {
                    ADD_FAILURE() << "no coordinate maps for the allowed pair " << pair;
                    continue;
                }

                ++checked_pairs;
                for (InteractionRecord const & point : points[case_index]) {
                    double expected = FiniteDifferenceJacobian(*from_map, *to_map, point);
                    if (from_map->integrates_azimuth && !to_map->integrates_azimuth)
                        expected /= 2.0 * M_PI;
                    double factor = ConvertPhaseSpaceDensity(1.0, from, to, topology, point);
                    double difference = std::abs(factor / expected - 1.0);
                    EXPECT_LT(difference, kRelativeTolerance)
                        << pair << ": conversion factor " << factor
                        << ", finite-difference Jacobian " << expected
                        << ", ratio " << factor / expected
                        << ", point (to coordinates):"
                        << ::testing::PrintToString(to_map->read(point));
                }
            }
        }
    }
    // Decay2Body 9, Decay3Body 30, Scatter2to2 14 + 8, Scatter2to3 12.
    EXPECT_EQ(checked_pairs, 73);
}
