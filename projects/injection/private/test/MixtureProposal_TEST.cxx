#include <gtest/gtest.h>

#include "PhaseSpaceTestFixtures.h"
#include "SIREN/dataclasses/InteractionRecord.h"
#include "SIREN/dataclasses/ParticleType.h"
#include "SIREN/detector/DetectorModel.h"
#include "SIREN/injection/FinalStateProposal.h"
#include "SIREN/injection/Isotropic2BodyProposal.h"
#include "SIREN/injection/MixtureProposal.h"
#include "SIREN/injection/PhaseSpaceDensity.h"
#include "SIREN/injection/Process.h"
#include "SIREN/injection/Weighter.h"
#include "SIREN/interactions/CrossSection.h"
#include "SIREN/interactions/Decay.h"
#include "SIREN/interactions/InteractionCollection.h"
#include "SIREN/math/TwoBodyKinematics.h"
#include "SIREN/utilities/Errors.h"
#include "SIREN/utilities/Random.h"

#include <cmath>
#include <limits>
#include <memory>
#include <string>
#include <utility>
#include <vector>

// Tests of MixtureProposal.cxx, and of a mixture set on an injection process.

using siren::dataclasses::InteractionRecord;
using siren::injection::MixtureProposal;
using siren::injection::FinalStateProposal;
using siren::injection::PhaseSpaceMeasure;
using siren::injection::PhaseSpaceTopology;
using siren::injection::test::ConstantProposal;
using siren::injection::test::TwoBodyDecayRecord;
using siren::dataclasses::ParticleType;
using siren::injection::Isotropic2BodyProposal;
using siren::math::TwoBodyRestMomentum;
using siren::math::TwoBodyRestEnergy;
using siren::injection::test::ScatteringRecord;
using siren::injection::test::SignatureWithSecondaries;
using siren::injection::test::MixedSignatureDecay;
using siren::injection::test::MixedSignatureCrossSection;
using siren::injection::test::ConfigurableProposal;

namespace {

MixtureProposal TwoProposalMixture(std::vector<double> weights) {
    return MixtureProposal(
        {std::make_shared<ConstantProposal>(), std::make_shared<ConstantProposal>()},
        std::move(weights));
}

std::shared_ptr<siren::interactions::InteractionCollection> CollectionOf(
    std::shared_ptr<siren::interactions::CrossSection> cross_section) {
    return std::make_shared<siren::interactions::InteractionCollection>(
        siren::dataclasses::ParticleType::unknown,
        std::vector<std::shared_ptr<siren::interactions::CrossSection>>{cross_section});
}

std::shared_ptr<MixtureProposal> ConstantMixture(
    PhaseSpaceTopology topology, PhaseSpaceMeasure measure) {
    auto mixture = std::make_shared<MixtureProposal>(
        std::vector<std::shared_ptr<FinalStateProposal>>{std::make_shared<ConstantProposal>(1.0, topology, measure)});
    return mixture;
}

class CustomTestProposal : public siren::injection::FinalStateProposal {
public:
    void Sample(
        std::shared_ptr<siren::utilities::SIREN_random>,
        std::shared_ptr<siren::detector::DetectorModel const>,
        InteractionRecord &) const override {}

    double Density(
        std::shared_ptr<siren::detector::DetectorModel const>,
        InteractionRecord const &) const override {
        return 1.0;
    }

    std::string Name() const override {
        return "CustomTest";
    }

    PhaseSpaceTopology Topology() const override {
        return PhaseSpaceTopology::Unspecified;
    }

    PhaseSpaceMeasure Measure() const override {
        return PhaseSpaceMeasure::Unspecified();
    }
};

// Helper: build a 2-body decay record for a boosted parent.
InteractionRecord Make2BodyRecord(
    double M, double m_A, double m_B, double E_parent)
{
    InteractionRecord record;
    record.signature.primary_type = ParticleType::N4;
    record.signature.target_type = ParticleType::Decay;
    record.signature.secondary_types = {ParticleType::NuLight, ParticleType::Gamma};
    record.primary_mass = M;
    double p_parent = std::sqrt(E_parent * E_parent - M * M);
    record.primary_momentum = {E_parent, 0.0, 0.0, p_parent};
    record.primary_initial_position = {0.0, 0.0, 0.0};
    record.interaction_vertex = {0.0, 0.0, 0.0};
    record.secondary_masses = {m_A, m_B};
    record.secondary_momenta = {{0, 0, 0, 0}, {0, 0, 0, 0}};
    record.secondary_helicities = {0, 0};
    return record;
}

// A test proposal that wraps Isotropic2BodyProposal but reports
// SolidAngleLab and evaluates its density in lab-frame measure.
class LabFrameIsotropicProposal : public siren::injection::FinalStateProposal {
public:
    LabFrameIsotropicProposal() = default;

    void Sample(
        std::shared_ptr<siren::utilities::SIREN_random> random,
        std::shared_ptr<siren::detector::DetectorModel const> dm,
        InteractionRecord & record) const override
    {
        iso_.Sample(random, dm, record);
    }

    double Density(
        std::shared_ptr<siren::detector::DetectorModel const>,
        InteractionRecord const & record) const override
    {
        // Isotropic in rest frame means 1/(4*pi) per dOmega_rest.
        // Convert to density per dOmega_lab using the Jacobian.
        double rest_density = 1.0 / (4.0 * M_PI);

        double M = record.primary_mass;
        double m_A = record.secondary_masses[0];
        double m_B = record.secondary_masses[1];
        double p_rest = TwoBodyRestMomentum(M, m_A, m_B);
        double E_rest = TwoBodyRestEnergy(M, m_A, m_B);

        double E_parent = record.primary_momentum[0];
        double px = record.primary_momentum[1];
        double py = record.primary_momentum[2];
        double pz = record.primary_momentum[3];
        double p_parent = std::sqrt(px*px + py*py + pz*pz);
        if (p_parent < 1e-15) return rest_density;

        double beta = p_parent / E_parent;
        double gamma = E_parent / M;

        double px_A = record.secondary_momenta[0][1];
        double py_A = record.secondary_momenta[0][2];
        double pz_A = record.secondary_momenta[0][3];
        double p_A = std::sqrt(px_A*px_A + py_A*py_A + pz_A*pz_A);
        if (p_A < 1e-15) return rest_density;

        double cos_theta_lab = (px_A*px + py_A*py + pz_A*pz) / (p_A * p_parent);

        // Find the matching Lorentz boost solution
        double E_A_lab = record.secondary_momenta[0][0];
        double p_par_lab = p_A * cos_theta_lab;
        double p_par_rest = gamma * (p_par_lab - beta * E_A_lab);
        double cos_rest_actual = (p_rest > 0) ? p_par_rest / p_rest : 0.0;

        auto solutions = siren::math::SolveLabAngle(
            beta, gamma, p_rest, E_rest, m_A, cos_theta_lab);

        // |dOmega_lab/dOmega_rest| for the correct solution
        double J = 0.0;
        double best_dist = 1e30;
        for (auto const & sol : solutions) {
            if (!sol.valid) continue;
            double dist = std::abs(sol.cos_theta_rest - cos_rest_actual);
            if (dist < best_dist) {
                best_dist = dist;
                J = sol.jacobian;
            }
        }
        if (J <= 0.0 || !std::isfinite(J)) return 0.0;

        // rest_density / J converts from per-dOmega_rest to per-dOmega_lab
        return rest_density / J;
    }

    std::string Name() const override { return "LabFrameIsotropic"; }
    PhaseSpaceTopology Topology() const override { return PhaseSpaceTopology::Decay2Body; }
    PhaseSpaceMeasure Measure() const override { return PhaseSpaceMeasure::SolidAngleLab(); }

private:
    Isotropic2BodyProposal iso_;
};

// Two isotropic 2-body proposals (Decay2Body, SolidAngleRest) -- a compatible,
// trivially convertible mixture that exercises the ctor's weight handling.
std::vector<std::shared_ptr<siren::injection::FinalStateProposal>>
TwoCompatibleProposals() {
    return {
        std::make_shared<Isotropic2BodyProposal>(),
        std::make_shared<Isotropic2BodyProposal>(),
    };
}

} // namespace

// Empty weights -> uniform 1/N.
TEST(MixtureProposalWeights, EmptyWeightsGivesUniform) {
    MixtureProposal mc(TwoCompatibleProposals());
    ASSERT_EQ(mc.Weights().size(), 2u);
    EXPECT_NEAR(mc.Weights()[0], 0.5, 1e-15);
    EXPECT_NEAR(mc.Weights()[1], 0.5, 1e-15);
}

// Non-unit weight sums are normalized to sum 1 while preserving ratios.
TEST(MixtureProposalWeights, NonUnitWeightsAreNormalized) {
    MixtureProposal mc(TwoCompatibleProposals(), {3.0, 1.0});
    ASSERT_EQ(mc.Weights().size(), 2u);
    double sum = mc.Weights()[0] + mc.Weights()[1];
    EXPECT_NEAR(sum, 1.0, 1e-12);
    EXPECT_NEAR(mc.Weights()[0], 0.75, 1e-12);
    EXPECT_NEAR(mc.Weights()[1], 0.25, 1e-12);
}

// An empty mixture is rejected with the "has no proposals" message rather
// than a misleading weight-sum diagnostic.
TEST(MixtureProposalCtor, EmptyProposalsThrowsConfigurationError) {
    try {
        MixtureProposal({}, {});
        FAIL() << "expected ConfigurationError for an empty mixture";
    } catch (siren::utilities::ConfigurationError const & err) {
        EXPECT_NE(std::string(err.what()).find("has no proposals"),
                  std::string::npos);
    }
}

// A proposals/weights length mismatch is a ConfigurationError.
TEST(MixtureProposalWeights, LengthMismatchThrowsConfigurationError) {
    EXPECT_THROW(
        MixtureProposal(TwoCompatibleProposals(), {1.0}),
        siren::utilities::ConfigurationError);
    // ConfigurationError is a runtime_error (backward-compat contract).
    EXPECT_THROW(
        MixtureProposal(TwoCompatibleProposals(), {1.0, 2.0, 3.0}),
        std::runtime_error);
}

// A non-positive weight sum is a ConfigurationError.
TEST(MixtureProposalWeights, NonPositiveWeightSumThrowsConfigurationError) {
    EXPECT_THROW(
        MixtureProposal(TwoCompatibleProposals(), {0.0, 0.0}),
        siren::utilities::ConfigurationError);
    EXPECT_THROW(
        MixtureProposal(TwoCompatibleProposals(), {1.0, -1.0}),
        siren::utilities::ConfigurationError);
}

TEST(MixtureProposalWeights, RejectsNegativeAndNonFiniteWeights) {
    EXPECT_THROW(TwoProposalMixture({-0.1, 1.1}),
                 siren::utilities::ConfigurationError);
    EXPECT_THROW(TwoProposalMixture({
        std::numeric_limits<double>::quiet_NaN(), 1.0}),
        siren::utilities::ConfigurationError);
    EXPECT_THROW(TwoProposalMixture({
        std::numeric_limits<double>::infinity(), 0.0}),
        siren::utilities::ConfigurationError);
}

TEST(MixtureProposalWeights, AcceptsNormalizedWeights) {
    auto mixture = TwoProposalMixture({0.25, 0.75});
    auto random = std::make_shared<siren::utilities::SIREN_random>(1);
    InteractionRecord record;

    EXPECT_NO_THROW(mixture.Sample(random, nullptr, record));
    EXPECT_DOUBLE_EQ(mixture.Density(nullptr, record), 1.0);
}

TEST(MixtureProposalWeights, InvalidUpdatesPreserveSamplingWeights) {
    MixtureProposal mc(TwoCompatibleProposals(), {0.75, 0.25});
    auto weights = mc.Weights();
    for (auto const & invalid : std::vector<std::vector<double>>{
            {1.0}, {-0.1, 1.1}, {0.0, 0.0},
            {std::numeric_limits<double>::quiet_NaN(), 1.0}, {1e308, 1e308}}) {
        EXPECT_THROW(mc.SetWeights(invalid), siren::utilities::ConfigurationError);
        EXPECT_EQ(mc.Weights(), weights);
    }
    mc.SetWeights({1.0, 3.0});
    EXPECT_EQ(mc.Weights(), (std::vector<double>{0.25, 0.75}));
    mc.SetWeights({});
    EXPECT_EQ(mc.Weights(), (std::vector<double>{0.5, 0.5}));
}

TEST(MixtureProposalConventions, ScatteringLabAngleMixtureIsNotConvertible) {
    EXPECT_THROW(
        MixtureProposal({
            std::make_shared<ConstantProposal>(
                1.0, PhaseSpaceTopology::Scatter2to2, PhaseSpaceMeasure::Q2()),
            std::make_shared<ConstantProposal>(
                1.0, PhaseSpaceTopology::Scatter2to2, PhaseSpaceMeasure::SolidAngleLab())}),
        siren::utilities::MeasureCompatibilityError);
}

TEST(MixtureProposalCompat, UnspecifiedTopologyMismatchDetected) {
    EXPECT_THROW(
        MixtureProposal({std::make_shared<Isotropic2BodyProposal>(),
                                std::make_shared<CustomTestProposal>()}),
        siren::utilities::MeasureCompatibilityError);
}

TEST(MixtureProposalCompat, NonConvertibleMeasuresThrow) {
    EXPECT_THROW(
        MixtureProposal({
            std::make_shared<ConfigurableProposal>(
                PhaseSpaceTopology::Decay2Body, PhaseSpaceMeasure::SolidAngleRest()),
            std::make_shared<ConfigurableProposal>(
                PhaseSpaceTopology::Decay2Body, PhaseSpaceMeasure::Q2())}),
        siren::utilities::MeasureCompatibilityError);
}

TEST(MixtureProposalCompat, ConvertibleMixedMeasureSamplesWithoutThrowing) {
    auto rest_proposal = std::make_shared<Isotropic2BodyProposal>();
    auto lab_proposal = std::make_shared<LabFrameIsotropicProposal>();
    ASSERT_EQ(rest_proposal->Measure(), PhaseSpaceMeasure::SolidAngleRest());
    ASSERT_EQ(lab_proposal->Measure(), PhaseSpaceMeasure::SolidAngleLab());

    std::vector<std::shared_ptr<siren::injection::FinalStateProposal>> proposals = {
        rest_proposal, lab_proposal};

    // Validating ctor must not throw (auto-conversion is supported behavior).
    std::shared_ptr<MixtureProposal> mc;
    ASSERT_NO_THROW(
        mc = std::make_shared<MixtureProposal>(proposals, std::vector<double>{0.5, 0.5}));

    // Sampling and density evaluation must also proceed without throwing.
    auto random = std::make_shared<siren::utilities::SIREN_random>(42);
    InteractionRecord record = Make2BodyRecord(1.0, 0.1, 0.2, 5.0);
    EXPECT_NO_THROW(mc->Sample(random, nullptr, record));
    double d = 0.0;
    EXPECT_NO_THROW(d = mc->Density(nullptr, record));
    EXPECT_TRUE(std::isfinite(d));
    EXPECT_GT(d, 0.0);
}

TEST(CoreMixture, InvalidComponentCannotBeMaskedByPositivePeer) {
    for (double bad : {-1.0, std::numeric_limits<double>::infinity(),
                       std::numeric_limits<double>::quiet_NaN()}) {
        MixtureProposal mixture({std::make_shared<ConstantProposal>(bad),
                                       std::make_shared<ConstantProposal>(10.0)});
        EXPECT_THROW(mixture.Density(nullptr, TwoBodyDecayRecord()),
                     siren::utilities::WeightCalculationError);
    }
    EXPECT_THROW(MixtureProposal({nullptr}), siren::utilities::ConfigurationError);
    EXPECT_THROW(MixtureProposal({std::make_shared<ConstantProposal>(),
        std::make_shared<ConstantProposal>()}, {1e308, 1e308}), siren::utilities::ConfigurationError);
}

TEST(AutoConversion, Decay2BodyRestPlusLabDensityAgreesWithPureRest) {

    auto rest_proposal = std::make_shared<Isotropic2BodyProposal>();
    auto lab_proposal = std::make_shared<LabFrameIsotropicProposal>();

    // Verify they report different measures
    ASSERT_EQ(rest_proposal->Measure(), PhaseSpaceMeasure::SolidAngleRest());
    ASSERT_EQ(lab_proposal->Measure(), PhaseSpaceMeasure::SolidAngleLab());

    // Same topology
    ASSERT_EQ(rest_proposal->Topology(), lab_proposal->Topology());

    MixtureProposal mc({rest_proposal, lab_proposal}, {0.5, 0.5});

    // The mixture's measure should be SolidAngleRest (higher priority)
    EXPECT_EQ(mc.Measure(), PhaseSpaceMeasure::SolidAngleRest());

    // Sample many events and verify the combined density equals 1/(4*pi)
    // for each event (since both proposals sample isotropically).
    double M = 1.0, m_A = 0.1, m_B = 0.2, E = 5.0;
    InteractionRecord record = Make2BodyRecord(M, m_A, m_B, E);
    auto random = std::make_shared<siren::utilities::SIREN_random>(42);

    int N = 500;
    double max_deviation = 0.0;
    for (int i = 0; i < N; ++i) {
        InteractionRecord r = record;
        mc.Sample(random, nullptr, r);
        double combined = mc.Density(nullptr, r);
        double expected = 1.0 / (4.0 * M_PI);
        double deviation = std::abs(combined - expected) / expected;
        if (deviation > max_deviation) max_deviation = deviation;
    }

    EXPECT_LT(max_deviation, 1e-8)
        << "Combined rest+lab density deviates from 1/(4*pi) by "
        << max_deviation * 100 << "%";
}

TEST(AutoConversion, Decay2BodyMixedWeightsClosure) {
    // Closure test: sample from the mixture with unequal weights,
    // compute the mixture density, compute the physical density
    // (1/(4*pi)), and verify the ratio is stable (constant).

    auto rest_proposal = std::make_shared<Isotropic2BodyProposal>();
    auto lab_proposal = std::make_shared<LabFrameIsotropicProposal>();

    MixtureProposal mc({rest_proposal, lab_proposal}, {0.1, 0.9});

    double M = 0.5, m_A = 0.05, m_B = 0.1, E = 3.0;
    InteractionRecord record = Make2BodyRecord(M, m_A, m_B, E);
    auto random = std::make_shared<siren::utilities::SIREN_random>(123);

    double physical = 1.0 / (4.0 * M_PI);
    int N = 2000;
    double sum_w = 0.0;
    int n_valid = 0;

    for (int i = 0; i < N; ++i) {
        InteractionRecord r = record;
        mc.Sample(random, nullptr, r);
        double gen = mc.Density(nullptr, r);
        if (gen <= 0 || !std::isfinite(gen)) continue;
        double w = physical / gen;
        sum_w += w;
        ++n_valid;
    }

    ASSERT_GT(n_valid, N / 2) << "Too many invalid samples";

    // The average weight should be close to 1.0 (unbiased estimator
    // of the integral of the physical density, which is 1.0).
    double mean_w = sum_w / n_valid;
    EXPECT_NEAR(mean_w, 1.0, 0.05)
        << "Closure test: mean weight = " << mean_w
        << " (expected 1.0 for unbiased sampling)";
}

TEST(ProcessProposalValidation, SetFinalStateProposalChecksOnlyTheMixture) {
    // Registration cannot know which process the proposal will be weighted
    // against, so it accepts any internally consistent mixture.
    auto signature = SignatureWithSecondaries(2);
    siren::injection::PrimaryInjectionProcess process(
        siren::dataclasses::ParticleType::unknown,
        CollectionOf(std::make_shared<MixedSignatureCrossSection>(
            PhaseSpaceMeasure::FixedMassYPhi())));
    EXPECT_NO_THROW(process.SetFinalStateProposal(signature, ConstantMixture(
        PhaseSpaceTopology::Scatter2to2, PhaseSpaceMeasure::FixedMassY())));
    EXPECT_NO_THROW(process.SetFinalStateProposal(signature, ConstantMixture(
        PhaseSpaceTopology::Decay2Body, PhaseSpaceMeasure::SolidAngleRest())));

}

TEST(ProcessProposalValidation, WeighterRejectsProposalWithoutCommonMeasure) {
    // A (Q2, phi) proposal cannot be compared with a Bjorken (x, y) density.
    auto signature = SignatureWithSecondaries(2);
    auto interactions = CollectionOf(
        std::make_shared<MixedSignatureCrossSection>(PhaseSpaceMeasure::BjorkenXY()));
    auto injection = std::make_shared<siren::injection::PrimaryInjectionProcess>(
        siren::dataclasses::ParticleType::unknown, interactions);
    auto physical = std::make_shared<siren::injection::PhysicalProcess>(
        siren::dataclasses::ParticleType::unknown, interactions);
    injection->SetFinalStateProposal(signature, ConstantMixture(
        PhaseSpaceTopology::Scatter2to2, PhaseSpaceMeasure::Q2Phi()));
    EXPECT_THROW(siren::injection::PrimaryProcessWeighter(physical, injection, nullptr),
                 siren::utilities::MeasureCompatibilityError);
}

TEST(ProcessProposalValidation, WeighterLiftsPerCosThetaProposal) {
    // A per-cos(theta) proposal is compared with a solid-angle model density
    // by lifting the proposal's declared uniform azimuth.
    auto signature = SignatureWithSecondaries(2);
    auto interactions = std::make_shared<siren::interactions::InteractionCollection>(
        siren::dataclasses::ParticleType::unknown,
        std::vector<std::shared_ptr<siren::interactions::Decay>>{
            std::make_shared<MixedSignatureDecay>()});
    auto injection = std::make_shared<siren::injection::PrimaryInjectionProcess>(
        siren::dataclasses::ParticleType::unknown, interactions);
    auto physical = std::make_shared<siren::injection::PhysicalProcess>(
        siren::dataclasses::ParticleType::unknown, interactions);
    injection->SetFinalStateProposal(signature, ConstantMixture(
        PhaseSpaceTopology::Decay2Body, PhaseSpaceMeasure::CosThetaRest()));
    EXPECT_NO_THROW(siren::injection::PrimaryProcessWeighter(physical, injection, nullptr));
}
