#include <gtest/gtest.h>

#include "PhaseSpaceTestFixtures.h"
#include "../PhaseSpaceJacobian.h"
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

#include <array>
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

class CountingConventionProposal final : public FinalStateProposal {
public:
    mutable int topology_calls = 0;
    mutable int measure_calls = 0;

    void Sample(
        std::shared_ptr<siren::utilities::SIREN_random>,
        std::shared_ptr<siren::detector::DetectorModel const>,
        InteractionRecord &) const override {}

    double Density(
        std::shared_ptr<siren::detector::DetectorModel const>,
        InteractionRecord const &) const override
    {
        return 1.0;
    }

    std::string Name() const override { return "CountingConvention"; }
    PhaseSpaceTopology Topology() const override {
        ++topology_calls;
        return PhaseSpaceTopology::Decay2Body;
    }
    PhaseSpaceMeasure Measure() const override {
        ++measure_calls;
        return PhaseSpaceMeasure::SolidAngleRest();
    }
};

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
    LabFrameIsotropicProposal() : iso_(0) {}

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
        std::make_shared<Isotropic2BodyProposal>(0),
        std::make_shared<Isotropic2BodyProposal>(0),
    };
}

} // namespace

// Empty weights -> uniform 1/N.
TEST(MixtureProposalCtor, EmptyWeightsGivesUniform) {
    MixtureProposal mc(TwoCompatibleProposals());
    ASSERT_EQ(mc.Weights().size(), 2u);
    EXPECT_NEAR(mc.Weights()[0], 0.5, 1e-15);
    EXPECT_NEAR(mc.Weights()[1], 0.5, 1e-15);
}

// Non-unit weight sums are normalized to sum 1 while preserving ratios.
TEST(MixtureProposalCtor, NonUnitWeightsAreNormalized) {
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
TEST(MixtureProposalCtor, LengthMismatchThrowsConfigurationError) {
    EXPECT_THROW(
        MixtureProposal(TwoCompatibleProposals(), {1.0}),
        siren::utilities::ConfigurationError);
    // ConfigurationError is a runtime_error (backward-compat contract).
    EXPECT_THROW(
        MixtureProposal(TwoCompatibleProposals(), {1.0, 2.0, 3.0}),
        std::runtime_error);
}

// A non-positive weight sum is a ConfigurationError.
TEST(MixtureProposalCtor, NonPositiveWeightSumThrowsConfigurationError) {
    EXPECT_THROW(
        MixtureProposal(TwoCompatibleProposals(), {0.0, 0.0}),
        siren::utilities::ConfigurationError);
    EXPECT_THROW(
        MixtureProposal(TwoCompatibleProposals(), {1.0, -1.0}),
        siren::utilities::ConfigurationError);
}

// A negative weight that still leaves the sum at 1 is a ConfigurationError:
// {-0.1, 1.1} sums to 1 but would yield a negative sampling probability.
TEST(MixtureProposalCtor, NegativeWeightWithUnitSumThrowsConfigurationError) {
    EXPECT_THROW(
        MixtureProposal(TwoCompatibleProposals(), {-0.1, 1.1}),
        siren::utilities::ConfigurationError);
}

// A non-finite weight is a ConfigurationError.
TEST(MixtureProposalCtor, NonFiniteWeightThrowsConfigurationError) {
    EXPECT_THROW(
        MixtureProposal(TwoCompatibleProposals(),
                               {std::numeric_limits<double>::quiet_NaN(), 1.0}),
        siren::utilities::ConfigurationError);
}

TEST(MixtureProposalWeights, RejectsSizeMismatch) {
    EXPECT_THROW(TwoProposalMixture({1.0}), siren::utilities::ConfigurationError);
}

TEST(MixtureProposalWeights, NormalizesPositiveWeightSum) {
    auto mixture = TwoProposalMixture({0.2, 0.2});
    EXPECT_EQ(mixture.Weights(), (std::vector<double>{0.5, 0.5}));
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

TEST(MixtureProposalConventions, DensityEvaluatesEachConventionOnce) {
    auto first = std::make_shared<CountingConventionProposal>();
    auto second = std::make_shared<CountingConventionProposal>();
    MixtureProposal mixture({first, second});
    InteractionRecord record;

    for (int i = 0; i < 100; ++i) {
        EXPECT_DOUBLE_EQ(mixture.Density(nullptr, record), 1.0);
    }
    // One observation per proposal at construction and for every evaluation.
    EXPECT_EQ(first->topology_calls, 101);
    EXPECT_EQ(first->measure_calls, 101);
    EXPECT_EQ(second->topology_calls, 101);
    EXPECT_EQ(second->measure_calls, 101);
}

TEST(MixtureProposalConventions, DensityUsesChangedConvention) {
    auto proposal = std::make_shared<ConstantProposal>(
        2.0, PhaseSpaceTopology::Scatter2to2, PhaseSpaceMeasure::MandelstamQ2());
    MixtureProposal mixture({proposal});
    InteractionRecord record;

    EXPECT_DOUBLE_EQ(mixture.Density(nullptr, record), 2.0);
    EXPECT_EQ(mixture.Measure(), PhaseSpaceMeasure::MandelstamQ2());

    proposal->SetConvention(PhaseSpaceTopology::Scatter2to2, PhaseSpaceMeasure::FixedMassY());
    EXPECT_EQ(mixture.Measure(), PhaseSpaceMeasure::FixedMassY());
    EXPECT_DOUBLE_EQ(mixture.Density(nullptr, record), 2.0);
}

TEST(MixtureProposalConventions, ScatteringLabAngleMixtureIsFatalNotConvertible) {
    auto first = std::make_shared<ConstantProposal>(
        1.0, PhaseSpaceTopology::Scatter2to2, PhaseSpaceMeasure::MandelstamQ2());
    auto second = std::make_shared<ConstantProposal>(
        1.0, PhaseSpaceTopology::Scatter2to2, PhaseSpaceMeasure::MandelstamQ2());
    MixtureProposal mixture({first, second});
    second->SetConvention(PhaseSpaceTopology::Scatter2to2, PhaseSpaceMeasure::SolidAngleLab());

    auto diagnostics = mixture.MeasureDiagnostics();
    ASSERT_EQ(diagnostics.size(), 1u);
    EXPECT_EQ(diagnostics[0].severity,
              MixtureProposal::MeasureDiagnostic::Severity::Fatal);
    EXPECT_NE(diagnostics[0].message.find("Measure incompatibility"),
              std::string::npos);

    InteractionRecord record = ScatteringRecord(10.0, 1.0, 0.1, 1.0);
    auto random = std::make_shared<siren::utilities::SIREN_random>(8675309);
    EXPECT_THROW(mixture.Density(nullptr, record),
                 siren::utilities::MeasureCompatibilityError);
    EXPECT_THROW(mixture.Sample(random, nullptr, record),
                 siren::utilities::MeasureCompatibilityError);
}

TEST(MixtureProposalCompat, UnspecifiedTopologyMismatchDetected) {
    EXPECT_THROW(
        MixtureProposal({std::make_shared<Isotropic2BodyProposal>(0),
                                std::make_shared<CustomTestProposal>()}),
        siren::utilities::MeasureCompatibilityError);
}

TEST(MixtureProposalCompat, NonConvertibleMeasuresThrow) {
    EXPECT_THROW(
        MixtureProposal({
            std::make_shared<ConfigurableProposal>(
                PhaseSpaceTopology::Decay2Body, PhaseSpaceMeasure::SolidAngleRest()),
            std::make_shared<ConfigurableProposal>(
                PhaseSpaceTopology::Decay2Body, PhaseSpaceMeasure::MandelstamQ2())}),
        siren::utilities::MeasureCompatibilityError);
}

TEST(MixtureProposalCompat, RejectsChangedConventionsThroughInnerMixture) {
    auto changing = std::make_shared<ConfigurableProposal>(
        PhaseSpaceTopology::Decay2Body, PhaseSpaceMeasure::SolidAngleRest());
    auto peer = std::make_shared<Isotropic2BodyProposal>(0);
    auto inner = std::make_shared<MixtureProposal>(
        std::vector<std::shared_ptr<siren::injection::FinalStateProposal>>{changing, peer});
    MixtureProposal outer({inner, peer});
    auto random = std::make_shared<siren::utilities::SIREN_random>(42);
    InteractionRecord record = Make2BodyRecord(1.0, 0.1, 0.2, 5.0);
    auto expect_incompatible = [&] {
        EXPECT_THROW(outer.Sample(random, nullptr, record),
                     siren::utilities::MeasureCompatibilityError);
        EXPECT_THROW(outer.Density(nullptr, record),
                     siren::utilities::MeasureCompatibilityError);
        EXPECT_THROW(outer.DensityBreakdown(nullptr, record),
                     siren::utilities::MeasureCompatibilityError);
    };

    changing->SetConvention(PhaseSpaceTopology::Decay2Body, PhaseSpaceMeasure::MandelstamQ2());
    expect_incompatible();
    changing->SetConvention(PhaseSpaceTopology::Scatter2to2, PhaseSpaceMeasure::MandelstamQ2());
    expect_incompatible();
    changing->SetConvention(PhaseSpaceTopology::Decay2Body, PhaseSpaceMeasure::SolidAngleRest());
    EXPECT_NO_THROW(outer.Sample(random, nullptr, record));
    EXPECT_NO_THROW(outer.Density(nullptr, record));
}

TEST(MixtureProposalCompat, ConvertibleMixedMeasureSamplesWithoutThrowing) {
    auto rest_proposal = std::make_shared<Isotropic2BodyProposal>(0);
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

    auto rest_proposal = std::make_shared<Isotropic2BodyProposal>(0);
    auto lab_proposal = std::make_shared<LabFrameIsotropicProposal>();

    // Verify they report different measures
    ASSERT_EQ(rest_proposal->Measure(), PhaseSpaceMeasure::SolidAngleRest());
    ASSERT_EQ(lab_proposal->Measure(), PhaseSpaceMeasure::SolidAngleLab());

    // Same topology
    ASSERT_EQ(rest_proposal->Topology(), lab_proposal->Topology());

    MixtureProposal mc({rest_proposal, lab_proposal}, {0.5, 0.5});

    // The mixture's measure should be SolidAngleRest (higher priority)
    EXPECT_EQ(mc.Measure(), PhaseSpaceMeasure::SolidAngleRest());

    // Validation should pass (same topology, compatible measures)
    // Should have an info diagnostic about auto-conversion, not an error
    for (auto const & d : mc.MeasureDiagnostics()) {
        EXPECT_EQ(d.severity, MixtureProposal::MeasureDiagnostic::Severity::Info)
            << "Unexpected incompatibility: " << d.message;
    }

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

    auto rest_proposal = std::make_shared<Isotropic2BodyProposal>(0);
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

TEST(AutoConversion, Scatter2to2Q2PlusSolidAngleClosure) {

    // Simple 2->2 scattering: m_beam=0.1, m_target=1.0 at E_lab=2.0
    double m_beam = 0.1;
    double m_target = 1.0;
    double E_lab = 2.0;
    double s = m_beam*m_beam + m_target*m_target + 2.0*m_target*E_lab;
    double p_CM_sq = siren::math::Kallen(s, m_beam*m_beam, m_target*m_target) / (4.0 * s);
    double Q2_max = 4.0 * p_CM_sq;


    double density_rest = 1.0 / (4.0 * M_PI);
    double density_Q2 = density_rest * 2.0 * M_PI / (2.0 * p_CM_sq);

    // We can verify the densities integrate to 1:
    // rest: integral of 1/(4pi) dOmega = 1
    // Q2:   integral of density_Q2 dQ2 from 0 to Q2_max = density_Q2 * 4*p_CM^2 = 1
    EXPECT_NEAR(density_Q2 * Q2_max, 1.0, 1e-10);


    // We test this by computing the conversion manually and checking
    // it matches:
    namespace J = siren::injection::phase_space_jacobian;
    double converted_back = J::MandelstamQ2PhiDensityToSolidAngleRestDensity(
        density_Q2 / (2.0 * M_PI), s, m_beam, m_target);

    EXPECT_NEAR(converted_back, density_rest, 1e-10)
        << "Manual Q2->rest conversion: got " << converted_back
        << ", expected " << density_rest;
}

TEST(AutoConversion, CrossFactorizationRecursive2Body) {

    namespace J = siren::injection::phase_space_jacobian;

    double M = 1.0;
    double m0 = 0.1;
    double m1 = 0.15;
    double m2 = 0.2;

    // Create a phase-space point in the parent rest frame.
    // Factorization A: pair = (1,2), sample pair invariant mass
    // and isotropic decay angles.
    double s12_min = (m1 + m2) * (m1 + m2);
    double s12_max = (M - m0) * (M - m0);
    double s12 = 0.5 * (s12_min + s12_max);
    double sqrt_s12 = std::sqrt(s12);

    // Momenta in the pair rest frame
    double p_pair = TwoBodyRestMomentum(sqrt_s12, m1, m2);
    double p_spectator = TwoBodyRestMomentum(M, m0, sqrt_s12);

    double E_pair = std::sqrt(p_spectator * p_spectator + s12);
    double E0 = std::sqrt(p_spectator * p_spectator + m0 * m0);
    double beta_pair = p_spectator / E_pair;
    double gamma_pair = E_pair / sqrt_s12;
    double E1_prf = std::sqrt(p_pair * p_pair + m1 * m1);
    double E2_prf = std::sqrt(p_pair * p_pair + m2 * m2);

    auto momenta_at = [&](double cos_sub) {
        double sin_sub = std::sqrt(1.0 - cos_sub * cos_sub);
        double p1x_prf = p_pair * sin_sub;
        double p1z_prf = p_pair * cos_sub;
        double E1_lab = gamma_pair * (E1_prf - beta_pair * p1z_prf);
        double p1z_lab = gamma_pair * (p1z_prf - beta_pair * E1_prf);
        double E2_lab = gamma_pair * (E2_prf - beta_pair * (-p1z_prf));
        double p2z_lab = gamma_pair * ((-p1z_prf) - beta_pair * E2_prf);
        std::array<std::array<double, 4>, 3> out = {{
            {E0, 0.0, 0.0, p_spectator},
            {E1_lab, p1x_prf, 0.0, p1z_lab},
            {E2_lab, -p1x_prf, 0.0, p2z_lab}}};
        return out;
    };

    // Invariant s_{01} = (p0 + p1)^2 at a given helicity angle.
    auto s01_at = [&](double cos_sub) {
        auto m = momenta_at(cos_sub);
        double e = m[0][0] + m[1][0];
        double px = m[0][1] + m[1][1];
        double py = m[0][2] + m[1][2];
        double pz = m[0][3] + m[1][3];
        return e * e - px * px - py * py - pz * pz;
    };

    double cos_sub = 0.3;
    auto base = momenta_at(cos_sub);
    std::array<double, 4> p0 = base[0];
    std::array<double, 4> p1 = base[1];
    std::array<double, 4> p2 = base[2];

    // Verify 4-momentum conservation
    for (int i = 0; i < 4; ++i) {
        double sum = p0[i] + p1[i] + p2[i];
        double expected = (i == 0) ? M : 0.0;
        EXPECT_NEAR(sum, expected, 1e-10)
            << "4-momentum not conserved in component " << i;
    }

    // Build the InteractionRecord
    InteractionRecord record;
    record.primary_mass = M;
    record.primary_momentum = {M, 0.0, 0.0, 0.0};
    record.secondary_masses = {m0, m1, m2};
    record.secondary_momenta = {p0, p1, p2};

    // Factorization A (spectator=0, pair=(1,2)) Jacobian |d s_{01} / d cos_1|.
    double jac_A = J::Recursive2BodyToDalitzAbsJacobian(M, m0, m1, m2, s12);

    // Independent reference: the Dalitz slope is d s_{01} / d cos(theta_1),
    // measured by finite difference of the reconstructed momenta rather than
    // reusing the library's closed form.  A wrong Jacobian fails here.
    double h = 1e-6;
    double jac_A_fd = std::abs((s01_at(cos_sub + h) - s01_at(cos_sub - h)) / (2.0 * h));
    EXPECT_GT(jac_A_fd, 0.0);
    EXPECT_NEAR(jac_A, jac_A_fd, 1e-6 * jac_A_fd)
        << "Recursive2Body->Dalitz Jacobian disagrees with the measured "
        << "d s_{01}/d cos(theta_1) slope: closed form " << jac_A
        << " vs finite difference " << jac_A_fd;

    // For factorization B: spectator=2, pair=(0,1).
    // Compute s_01 from the base-point momenta.
    double E01 = p0[0] + p1[0];
    double px01 = p0[1] + p1[1];
    double py01 = p0[2] + p1[2];
    double pz01 = p0[3] + p1[3];
    double s01 = E01*E01 - px01*px01 - py01*py01 - pz01*pz01;

    double jac_B = J::Recursive2BodyToDalitzAbsJacobian(M, m2, m0, m1, s01);

    double density_A = 1.0;
    double expected_B = density_A / jac_A_fd * jac_B;

    EXPECT_GT(jac_A, 0.0);
    EXPECT_GT(jac_B, 0.0);
    EXPECT_GT(expected_B, 0.0);

    // Now test through ConvertPhaseSpaceDensity
    PhaseSpaceMeasure meas_A = PhaseSpaceMeasure::Recursive2Body(0, 1, 2);
    PhaseSpaceMeasure meas_B = PhaseSpaceMeasure::Recursive2Body(2, 0, 1);

    EXPECT_NE(meas_A, meas_B);
    EXPECT_TRUE(siren::injection::PhaseSpaceDensityConvertible(
        PhaseSpaceTopology::Decay3Body, meas_A, meas_B));


    // Direct Jacobian ratio
    double ratio_direct = jac_B / jac_A;

    // Through the two-step conversion:
    // Step 1: Recursive2Body(0,1,2) -> Dalitz(0,1,2)
    double dalitz_d = J::Recursive2BodyDensityToDalitzDensity(
        density_A, M, m0, m1, m2, s12);
    // Step 2: Dalitz -> Recursive2Body(2,0,1)
    double converted_B = J::DalitzDensityToRecursive2BodyDensity(
        dalitz_d, M, m2, m0, m1, s01);

    // Tolerance reflects the finite-difference precision of the A-side anchor.
    EXPECT_NEAR(converted_B, expected_B, 1e-5 * expected_B)
        << "Cross-factorization conversion: got " << converted_B
        << ", expected " << expected_B
        << " (ratio jac_B/jac_A = " << ratio_direct << ")";

    if (std::abs(m0 - m2) > 1e-6) {
        EXPECT_NE(jac_A, jac_B)
            << "Jacobians should differ for asymmetric masses";
    }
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

    auto first = std::make_shared<ConstantProposal>();
    auto second = std::make_shared<ConstantProposal>();
    auto inconsistent = std::make_shared<MixtureProposal>(
        std::vector<std::shared_ptr<FinalStateProposal>>{first, second});
    second->SetConvention(PhaseSpaceTopology::Scatter2to2, PhaseSpaceMeasure::MandelstamQ2Phi());
    EXPECT_THROW(process.SetFinalStateProposal(signature, inconsistent),
                 siren::utilities::MeasureCompatibilityError);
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
        PhaseSpaceTopology::Scatter2to2, PhaseSpaceMeasure::MandelstamQ2Phi()));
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
