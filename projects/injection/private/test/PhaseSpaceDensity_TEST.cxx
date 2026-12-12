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
#include <limits>
#include <memory>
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

    // Every measure type, with two index choices where the indices matter.
    std::vector<PhaseSpaceMeasure> measures = {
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
