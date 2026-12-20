#include <cmath>
#include <algorithm>
#include <limits>
#include <memory>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "SIREN/dataclasses/InteractionRecord.h"
#include "SIREN/dataclasses/InteractionTree.h"
#include "SIREN/dataclasses/Particle.h"
#include "SIREN/injection/VertexWeightingMode.h"
#include "SIREN/detector/ConstantDensityDistribution.h"
#include "SIREN/detector/DetectorModel.h"
#include "SIREN/distributions/Distributions.h"
#include "SIREN/distributions/primary/vertex/SphereVolumePositionDistribution.h"
#include "SIREN/geometry/Sphere.h"
#include "SIREN/injection/Injector.h"
#include "SIREN/injection/Process.h"
#include "SIREN/injection/Weighter.h"
#include "SIREN/interactions/CrossSection.h"
#include "SIREN/interactions/DummyCrossSection.h"
#include "SIREN/interactions/InteractionCollection.h"
#include "SIREN/utilities/Errors.h"
#include "SIREN/utilities/Random.h"

using namespace siren::injection;

// ---------------------------------------------------------------------------
// one_minus_exp_of_negative
// ---------------------------------------------------------------------------

TEST(WeighterHelpers, OneMinusExpSmallX) {
    double x = 1e-5;
    double result = one_minus_exp_of_negative(x);
    double exact = 1.0 - std::exp(-x);
    EXPECT_NEAR(result, exact, 1e-15);
}

TEST(WeighterHelpers, OneMinusExpMediumX) {
    double x = 0.5;
    double result = one_minus_exp_of_negative(x);
    double exact = 1.0 - std::exp(-x);
    EXPECT_NEAR(result, exact, 1e-12);
}

TEST(WeighterHelpers, OneMinusExpLargeX) {
    double x = 5.0;
    double result = one_minus_exp_of_negative(x);
    double exact = 1.0 - std::exp(-x);
    EXPECT_NEAR(result, exact, 1e-12);
}

TEST(WeighterHelpers, OneMinusExpVerySmallX) {
    // Exercises the Taylor expansion branch
    double x = 1e-8;
    double result = one_minus_exp_of_negative(x);
    double exact = 1.0 - std::exp(-x);
    EXPECT_NEAR(result, exact, 1e-15);
}

TEST(WeighterHelpers, OneMinusExpAtBranchPoint) {
    // Near the 0.1 branch boundary
    double x = 0.099;
    double result = one_minus_exp_of_negative(x);
    double exact = 1.0 - std::exp(-x);
    EXPECT_NEAR(result, exact, 1e-12);

    x = 0.101;
    result = one_minus_exp_of_negative(x);
    exact = 1.0 - std::exp(-x);
    EXPECT_NEAR(result, exact, 1e-12);
}

TEST(WeighterHelpers, OneMinusExpResultBounded) {
    // Result should always be in [0, 1) for non-negative x
    for(double x = 0.0; x <= 20.0; x += 0.1) {
        double result = one_minus_exp_of_negative(x);
        EXPECT_GE(result, 0.0) << "Failed at x=" << x;
        EXPECT_LT(result, 1.0) << "Failed at x=" << x;
    }
}

// ---------------------------------------------------------------------------
// log_one_minus_exp_of_negative
// ---------------------------------------------------------------------------

TEST(WeighterHelpers, LogOneMinusExpSmallX) {
    double x = 1e-5;
    double result = log_one_minus_exp_of_negative(x);
    double exact = std::log(1.0 - std::exp(-x));
    EXPECT_NEAR(result, exact, 1e-10);
}

TEST(WeighterHelpers, LogOneMinusExpMidX) {
    double x = 1.5;
    double result = log_one_minus_exp_of_negative(x);
    double exact = std::log(1.0 - std::exp(-x));
    EXPECT_NEAR(result, exact, 1e-12);
}

TEST(WeighterHelpers, LogOneMinusExpLargeX) {
    // Exercises the exp-series branch (x > 3)
    double x = 5.0;
    double result = log_one_minus_exp_of_negative(x);
    double exact = std::log(1.0 - std::exp(-x));
    EXPECT_NEAR(result, exact, 1e-12);
}

TEST(WeighterHelpers, LogOneMinusExpAtBranchPoints) {
    // Test near the 0.1 and 3.0 branch boundaries
    for(double x : {0.09, 0.11, 2.99, 3.01}) {
        double result = log_one_minus_exp_of_negative(x);
        double exact = std::log(1.0 - std::exp(-x));
        EXPECT_NEAR(result, exact, 1e-9) << "Failed at x=" << x;
    }
}

TEST(WeighterHelpers, LogOneMinusExpIsNegative) {
    // log(1 - exp(-x)) is always negative for x > 0
    for(double x = 0.001; x <= 20.0; x += 0.1) {
        double result = log_one_minus_exp_of_negative(x);
        EXPECT_LT(result, 0.0) << "Failed at x=" << x;
    }
}


namespace {

class GuardPositionDistribution : public siren::distributions::SphereVolumePositionDistribution {
    double density;
    double max_z;
public:
    explicit GuardPositionDistribution(double density,
            double max_z = std::numeric_limits<double>::infinity())
        : SphereVolumePositionDistribution(siren::geometry::Sphere(50.0, 0.0)),
          density(density), max_z(max_z) {}

    double GenerationProbability(
            std::shared_ptr<siren::detector::DetectorModel const>,
            std::shared_ptr<siren::interactions::InteractionCollection const>,
            siren::dataclasses::InteractionRecord const & record) const override {
        return record.interaction_vertex[2] >= max_z ? 0.0 : density;
    }
};

class AttemptCountInjector : public Injector {
public:
    using Injector::Injector;
    void SetPlan(siren::injection::RunPlan const & plan) { plan_ = plan; }
    void SetCounts(unsigned int attempts, unsigned int successes) {
        progress_.attempts = attempts;
        progress_.events = successes;
        progress_.failures = attempts - successes;
    }
};

struct WeighterGuardFixture {
    std::shared_ptr<siren::injection::Injector> injector;
    std::shared_ptr<siren::injection::Weighter> weighter;
    siren::dataclasses::InteractionTree tree;
};

WeighterGuardFixture BuildWeighterGuardFixture(unsigned int events_to_inject,
                                                double physical_normalization = 1.0,
                                                double generation_density = 1.0) {
    siren::dataclasses::ParticleType primary_type = siren::dataclasses::ParticleType::NuMu;
    siren::dataclasses::ParticleType target_type = siren::dataclasses::ParticleType::Nucleon;

    std::shared_ptr<siren::detector::DetectorModel> detector_model =
        std::make_shared<siren::detector::DetectorModel>();
    detector_model->ClearSectors();
    siren::detector::DetectorSector world;
    world.name = "world";
    world.material_id = 0;  // default "VACUUM" material (real nucleon content)
    world.level = 0;
    world.geo = siren::geometry::Sphere(100.0, 0.0).create();
    world.density = siren::detector::ConstantDensityDistribution(1.0).create();
    detector_model->AddSector(world);

    std::shared_ptr<siren::interactions::DummyCrossSection> xs =
        std::make_shared<siren::interactions::DummyCrossSection>();
    std::vector<std::shared_ptr<siren::interactions::CrossSection>> xs_vec = {xs};
    std::shared_ptr<siren::interactions::InteractionCollection> int_col =
        std::make_shared<siren::interactions::InteractionCollection>(primary_type, xs_vec);

    std::shared_ptr<siren::injection::PrimaryInjectionProcess> primary_inj =
        std::make_shared<siren::injection::PrimaryInjectionProcess>(primary_type, int_col);
    primary_inj->AddPrimaryInjectionDistribution(
        std::make_shared<GuardPositionDistribution>(generation_density));
    primary_inj->SetWeightingMode(siren::injection::VertexWeightingMode::Fixed());

    std::shared_ptr<siren::injection::PhysicalProcess> primary_phys =
        std::make_shared<siren::injection::PhysicalProcess>(primary_type, int_col);
    primary_phys->AddPhysicalDistribution(
        std::make_shared<siren::distributions::NormalizationConstant>(physical_normalization));

    std::shared_ptr<siren::utilities::SIREN_random> random =
        std::make_shared<siren::utilities::SIREN_random>(1234);
    std::shared_ptr<siren::injection::Injector> injector =
        std::make_shared<AttemptCountInjector>(
            events_to_inject, detector_model, primary_inj,
            std::vector<std::shared_ptr<siren::injection::SecondaryInjectionProcess>>{},
            random);
    // The weight is normalized by attempts, so stand in for a finished run.
    std::static_pointer_cast<AttemptCountInjector>(injector)->SetCounts(
        events_to_inject, events_to_inject);

    std::shared_ptr<siren::injection::Weighter> weighter =
        std::make_shared<siren::injection::Weighter>(
            std::vector<std::shared_ptr<siren::injection::Injector>>{injector},
            detector_model, primary_phys,
            std::vector<std::shared_ptr<siren::injection::PhysicalProcess>>{});

    siren::dataclasses::InteractionRecord record;
    record.signature.primary_type = primary_type;
    record.signature.target_type = target_type;
    record.signature.secondary_types = {primary_type, target_type};
    record.primary_mass = 0.0;
    record.primary_momentum = {2.0, 0.0, 0.0, 2.0};
    record.interaction_vertex = {0.0, 0.0, 10.0};

    siren::dataclasses::InteractionTree tree;
    tree.add_entry(record);

    return WeighterGuardFixture{injector, weighter, tree};
}

} // namespace

// An injector that has made no attempt gives no normalization.
TEST(WeighterGuards, GenerationProbabilityNonpositiveThrowsWeightCalculationError) {
    WeighterGuardFixture fixture = BuildWeighterGuardFixture(
        /*events_to_inject=*/0);
    EXPECT_EQ(fixture.injector->InjectedEvents(), 0u);
    EXPECT_EQ(fixture.injector->EventsToInject(), 0u);
    EXPECT_THROW(fixture.weighter->EventWeight(fixture.tree),
                 siren::utilities::WeightCalculationError);
}

TEST(WeighterGuards, PhysicalProbabilityZeroGivesZeroWeightWithoutThrowing) {
    WeighterGuardFixture fixture = BuildWeighterGuardFixture(
        /*events_to_inject=*/100, /*physical_normalization=*/0.0);
    double weight = 0.0;
    EXPECT_NO_THROW(weight = fixture.weighter->EventWeight(fixture.tree));
    EXPECT_EQ(weight, 0.0);
}

TEST(WeighterGuards, InvalidPhysicalProbabilityThrows) {
    for(double probability : {-1.0, std::numeric_limits<double>::infinity(),
                              -std::numeric_limits<double>::infinity(),
                              std::numeric_limits<double>::quiet_NaN()}) {
        SCOPED_TRACE(probability);
        auto fixture = BuildWeighterGuardFixture(1, probability);
        EXPECT_THROW(fixture.weighter->EventWeight(fixture.tree),
                     siren::utilities::WeightCalculationError);
    }
}

TEST(WeighterGuards, InvalidGenerationProbabilityThrowsEvenWithZeroPhysicalProbability) {
    for(double probability : {0.0, -1.0, std::numeric_limits<double>::infinity(),
                              -std::numeric_limits<double>::infinity(),
                              std::numeric_limits<double>::quiet_NaN()}) {
        SCOPED_TRACE(probability);
        for(double physical : {0.0, 1.0}) {
            auto fixture = BuildWeighterGuardFixture(1, physical, probability);
            EXPECT_THROW(fixture.weighter->EventWeight(fixture.tree),
                         siren::utilities::WeightCalculationError);
        }
    }
}

TEST(WeighterGuards, FinitePositiveProbabilitiesGiveExpectedWeight) {
    auto fixture = BuildWeighterGuardFixture(100, 2.0, 0.25);
    EXPECT_DOUBLE_EQ(fixture.weighter->EventWeight(fixture.tree), 2.0 / 25.0);
}

// With positive finite factors, an inverse weight above the largest double
// means a weight below the smallest double: the weight is zero.
TEST(WeighterGuards, InverseWeightOverflowOfPositiveFactorsGivesZero) {
    auto fixture = BuildWeighterGuardFixture(1, 1e-308, 1e100);
    double weight = -1.0;
    EXPECT_NO_THROW(weight = fixture.weighter->EventWeight(fixture.tree));
    EXPECT_EQ(weight, 0.0);
    auto breakdown = fixture.weighter->EventWeightWithBreakdown(fixture.tree);
    EXPECT_EQ(breakdown.total, 0.0);
}

// The same overflow with a NaN physical density or a zero generation density
// stays an error.
TEST(WeighterGuards, InverseWeightOverflowWithAnInvalidFactorThrows) {
    auto nan_physical = BuildWeighterGuardFixture(
        1, std::numeric_limits<double>::quiet_NaN(), 1e100);
    EXPECT_THROW(nan_physical.weighter->EventWeight(nan_physical.tree),
                 siren::utilities::WeightCalculationError);
    auto zero_generation = BuildWeighterGuardFixture(1, 1e-308, 0.0);
    EXPECT_THROW(zero_generation.weighter->EventWeight(zero_generation.tree),
                 siren::utilities::WeightCalculationError);
}

TEST(WeighterGuards, WeightOverflowThrows) {
    // The inverse weight N p_gen / p_phys is subnormal in the first case and
    // zero in the second; either way the weight overflows.
    for(double generation : {1.0, 1e-100}) {
        auto fixture = BuildWeighterGuardFixture(1, 1e308, generation * 0.01);
        EXPECT_THROW(fixture.weighter->EventWeight(fixture.tree),
                     siren::utilities::WeightCalculationError);
    }
}

// Two injectors whose inverse weights sum above the largest double: the
// pooled weight is below the smallest double and is zero.
TEST(WeighterGuards, PooledInverseWeightOverflowGivesZero) {
    auto first = BuildWeighterGuardFixture(1, 1.0, 1e308);
    auto second = BuildWeighterGuardFixture(1, 1.0, 1e308);
    EXPECT_GT(first.weighter->EventWeight(first.tree), 0.0);
    Weighter pooled({first.injector, second.injector},
                    first.weighter->GetDetectorModel(),
                    first.weighter->GetPrimaryPhysicalProcess());
    EXPECT_EQ(pooled.EventWeight(first.tree), 0.0);
}

TEST(WeighterGuards, PooledInjectorThatCannotProduceTheEventContributesNothing) {
    auto first = BuildWeighterGuardFixture(100, 2.0, 0.25);
    auto second = BuildWeighterGuardFixture(100, 2.0, 0.0);
    Weighter pooled({first.injector, second.injector},
                    first.weighter->GetDetectorModel(),
                    first.weighter->GetPrimaryPhysicalProcess());
    double alone = first.weighter->EventWeight(first.tree);
    EXPECT_DOUBLE_EQ(pooled.EventWeight(first.tree), alone);

    auto breakdown = pooled.EventWeightWithBreakdown(first.tree);
    EXPECT_DOUBLE_EQ(breakdown.total, alone);
    ASSERT_EQ(breakdown.vertices.size(), 2u);
    auto const & flags = breakdown.vertices.back().flags;
    EXPECT_NE(std::find(flags.begin(), flags.end(), "generation density zero"), flags.end());
}

TEST(WeighterGuards, WholeEventSupportIsCheckedBeforePhysicalFactors) {
    for(double density : {1.0, std::numeric_limits<double>::quiet_NaN()}) {
        auto fixture = BuildWeighterGuardFixture(1, std::numeric_limits<double>::quiet_NaN());
        fixture.injector->GetPrimaryProcess()->SetPrimaryInjectionDistributions(
            {std::make_shared<GuardPositionDistribution>(density, 20.0)});
        Weighter weighter({fixture.injector}, fixture.weighter->GetDetectorModel(),
                          fixture.weighter->GetPrimaryPhysicalProcess());
        auto record = fixture.tree.tree.front()->record;
        record.interaction_vertex[2] = 30.0;
        fixture.tree.add_entry(record);
        auto breakdown = weighter.EventWeightWithBreakdown(fixture.tree);
        EXPECT_TRUE(std::isnan(breakdown.total));
        ASSERT_EQ(breakdown.vertices.size(), 2u);
        for(auto const & vertex : breakdown.vertices) {
            EXPECT_FALSE(vertex.physical.has_value());
            EXPECT_FALSE(vertex.survival_from_creation.has_value());
            EXPECT_EQ(std::find(vertex.flags.begin(), vertex.flags.end(),
                                "physical density non-finite"), vertex.flags.end());
        }
        auto const & flags = breakdown.vertices.front().flags;
        EXPECT_EQ(std::find(flags.begin(), flags.end(), "generation density non-finite")
                  != flags.end(), std::isnan(density));
        EXPECT_THROW(weighter.EventWeight(fixture.tree), siren::utilities::WeightCalculationError);
    }
}

TEST(WeighterGuards, CancelledDistributionsRetainSupportAndValidation) {
    for(double density : {0.0, -1.0, std::numeric_limits<double>::infinity(),
                          std::numeric_limits<double>::quiet_NaN(), 2.0}) {
        SCOPED_TRACE(density);
        auto fixture = BuildWeighterGuardFixture(1, 1.0, density);
        auto physical = fixture.weighter->GetPrimaryPhysicalProcess();
        physical->AddPhysicalDistribution(
            fixture.injector->GetPrimaryProcess()->GetPrimaryInjectionDistributions().front());
        Weighter matched({fixture.injector}, fixture.weighter->GetDetectorModel(), physical);
        auto breakdown = matched.EventWeightWithBreakdown(fixture.tree);
        if(density == 2.0) {
            EXPECT_DOUBLE_EQ(matched.EventWeight(fixture.tree), 1.0);
            EXPECT_DOUBLE_EQ(breakdown.total, 1.0);
        } else {
            EXPECT_THROW(matched.EventWeight(fixture.tree),
                         siren::utilities::WeightCalculationError);
            EXPECT_TRUE(std::isnan(breakdown.total));
            ASSERT_EQ(breakdown.vertices.size(), 1u);
            EXPECT_FALSE(breakdown.vertices.front().flags.empty());
        }
    }
}

// A weighter refuses to weight once a process holds another interaction
// collection than at construction.
TEST(WeighterGuards, ChangedInteractionCollectionIsAConfigurationError) {
    auto fixture = BuildWeighterGuardFixture(1, 1.0, 2.0);
    EXPECT_DOUBLE_EQ(fixture.weighter->EventWeight(fixture.tree), 0.5);
    auto physical = fixture.weighter->GetPrimaryPhysicalProcess();
    physical->SetInteractions(std::make_shared<siren::interactions::InteractionCollection>(
        *physical->GetInteractions()));
    EXPECT_THROW(fixture.weighter->EventWeight(fixture.tree),
                 siren::utilities::ConfigurationError);
}

TEST(WeighterGuards, ZeroPhysicalProbabilityDoesNotHideInvalidPooledInjector) {
    auto first = BuildWeighterGuardFixture(1, 0.0);
    // The second injector reports a negative generation density.
    auto second = BuildWeighterGuardFixture(1, 0.0, -1.0);
    Weighter pooled({first.injector, second.injector},
                    first.weighter->GetDetectorModel(),
                    first.weighter->GetPrimaryPhysicalProcess());
    EXPECT_THROW(pooled.EventWeight(first.tree),
                 siren::utilities::WeightCalculationError);
}

TEST(WeighterGuards, EmptyInjectorPoolThrowsInsteadOfReturningInfinity) {
    auto fixture = BuildWeighterGuardFixture(1);
    Weighter empty({}, fixture.weighter->GetDetectorModel(),
                   fixture.weighter->GetPrimaryPhysicalProcess());
    EXPECT_THROW(empty.EventWeight(fixture.tree),
                 siren::utilities::WeightCalculationError);
}

TEST(WeighterGuards, ProcessWeightRejectsInvalidProbabilitiesAndOverflow) {
    for(auto const & probabilities : std::vector<std::pair<double, double>>{
            {-1.0, 1.0}, {1.0, -1.0}, {0.0, 0.0}, {1.0, 0.0},
            {std::numeric_limits<double>::infinity(), 1.0},
            {1.0, std::numeric_limits<double>::quiet_NaN()}, {1e308, 0.01}}) {
        auto fixture = BuildWeighterGuardFixture(1, probabilities.first, probabilities.second);
        PrimaryProcessWeighter process(fixture.weighter->GetPrimaryPhysicalProcess(),
                                       fixture.injector->GetPrimaryProcess(),
                                       fixture.weighter->GetDetectorModel());
        auto const & datum = *fixture.tree.tree.front();
        auto bounds = fixture.injector->PrimaryInjectionBounds(datum.record);
        EXPECT_THROW(process.EventWeight(bounds, datum),
                     siren::utilities::WeightCalculationError);
    }
}

TEST(WeighterGuards, ProcessWeightPreservesZeroAndPositiveWeights) {
    for(double physical : {0.0, 2.0}) {
        auto fixture = BuildWeighterGuardFixture(1, physical, 0.25);
        PrimaryProcessWeighter process(fixture.weighter->GetPrimaryPhysicalProcess(),
                                       fixture.injector->GetPrimaryProcess(),
                                       fixture.weighter->GetDetectorModel());
        auto const & datum = *fixture.tree.tree.front();
        auto bounds = fixture.injector->PrimaryInjectionBounds(datum.record);
        EXPECT_DOUBLE_EQ(process.EventWeight(bounds, datum), physical / 0.25);
    }
}

TEST(WeighterBreakdown, InvalidPhysicalProbabilityIsFlaggedAndTotalIsNaN) {
    for(double probability : {-1.0, std::numeric_limits<double>::infinity(),
                              std::numeric_limits<double>::quiet_NaN()}) {
        auto fixture = BuildWeighterGuardFixture(1, probability);
        auto breakdown = fixture.weighter->EventWeightWithBreakdown(fixture.tree);
        EXPECT_TRUE(std::isnan(breakdown.total));
        ASSERT_EQ(breakdown.vertices.size(), 1u);
        auto const & flags = breakdown.vertices.front().flags;
        std::string expected = probability < 0.0 ? "physical density negative"
                                               : "physical density non-finite";
        EXPECT_NE(std::find(flags.begin(), flags.end(), expected), flags.end());
    }
}

TEST(WeighterBreakdown, InvalidGenerationProbabilityIsFlaggedEvenWithZeroPhysicalSupport) {
    for(double probability : {0.0, -1.0, std::numeric_limits<double>::infinity(),
                              std::numeric_limits<double>::quiet_NaN()}) {
        auto fixture = BuildWeighterGuardFixture(1, 0.0, probability);
        auto breakdown = fixture.weighter->EventWeightWithBreakdown(fixture.tree);
        EXPECT_TRUE(std::isnan(breakdown.total));
        ASSERT_EQ(breakdown.vertices.size(), 1u);
        auto const & flags = breakdown.vertices.front().flags;
        std::string expected = probability == 0.0 ? "generation density zero"
                             : probability < 0.0 ? "generation density negative"
                                                 : "generation density non-finite";
        EXPECT_NE(std::find(flags.begin(), flags.end(), expected), flags.end());
    }
}

// A weight that overflows is unusable: NaN with a flag.
TEST(WeighterBreakdown, OverflowProducesNaNWithDiagnosticFlag) {
    for(auto const & probabilities : std::vector<std::pair<double, double>>{
            {1e308, 0.01}, {1e308, 1e-102}}) {
        auto fixture = BuildWeighterGuardFixture(1, probabilities.first, probabilities.second);
        auto breakdown = fixture.weighter->EventWeightWithBreakdown(fixture.tree);
        EXPECT_TRUE(std::isnan(breakdown.total));
        ASSERT_EQ(breakdown.vertices.size(), 1u);
        EXPECT_FALSE(breakdown.vertices.front().flags.empty());
    }
}

// A weight below the smallest double, alone or pooled, is zero with a flag,
// and the factors stay as computed.
TEST(WeighterBreakdown, InverseWeightOverflowGivesZeroWithFlag) {
    auto fixture = BuildWeighterGuardFixture(1, 1e-308, 1e100);
    auto breakdown = fixture.weighter->EventWeightWithBreakdown(fixture.tree);
    EXPECT_EQ(breakdown.total, 0.0);
    ASSERT_EQ(breakdown.vertices.size(), 1u);
    ASSERT_TRUE(breakdown.vertices.front().physical.has_value());
    EXPECT_DOUBLE_EQ(*breakdown.vertices.front().physical, 1e-308);
    EXPECT_FALSE(breakdown.vertices.front().flags.empty());

    auto first = BuildWeighterGuardFixture(1, 1.0, 1e308);
    auto second = BuildWeighterGuardFixture(1, 1.0, 1e308);
    Weighter pooled({first.injector, second.injector},
                    first.weighter->GetDetectorModel(),
                    first.weighter->GetPrimaryPhysicalProcess());
    auto pooled_breakdown = pooled.EventWeightWithBreakdown(first.tree);
    EXPECT_EQ(pooled_breakdown.total, 0.0);
    ASSERT_EQ(pooled_breakdown.vertices.size(), 2u);
    EXPECT_FALSE(pooled_breakdown.vertices.back().flags.empty());
}

TEST(WeighterBreakdown, ZeroSupportDoesNotHideInvalidPooledInjector) {
    auto first = BuildWeighterGuardFixture(1, 0.0);
    // The second injector reports a negative generation density.
    auto second = BuildWeighterGuardFixture(1, 0.0, -1.0);
    Weighter pooled({first.injector, second.injector},
                    first.weighter->GetDetectorModel(),
                    first.weighter->GetPrimaryPhysicalProcess());
    EXPECT_TRUE(std::isnan(pooled.EventWeightWithBreakdown(first.tree).total));
}

TEST(WeighterBreakdown, ValidZeroAndPositiveTotalsMatchScalarWeight) {
    for(double physical : {0.0, 2.0}) {
        auto fixture = BuildWeighterGuardFixture(100, physical, 0.25);
        auto breakdown = fixture.weighter->EventWeightWithBreakdown(fixture.tree);
        EXPECT_DOUBLE_EQ(breakdown.total, fixture.weighter->EventWeight(fixture.tree));
        ASSERT_EQ(breakdown.vertices.size(), 1u);
        if(physical == 0.0) {
            EXPECT_DOUBLE_EQ(breakdown.total, 0.0);
            EXPECT_FALSE(breakdown.vertices.front().flags.empty());
        } else {
            EXPECT_TRUE(breakdown.vertices.front().flags.empty());
        }
    }
}

TEST(WeighterBreakdown, EmptyPoolHasNaNTotal) {
    auto fixture = BuildWeighterGuardFixture(1);
    Weighter empty({}, fixture.weighter->GetDetectorModel(),
                   fixture.weighter->GetPrimaryPhysicalProcess());
    EXPECT_TRUE(std::isnan(empty.EventWeightWithBreakdown(fixture.tree).total));
}

// A plan of attempts divides by the planned attempts at any time.
TEST(WeighterNormalization, PlanOfAttemptsDividesByThePlannedAttempts) {
    auto fixture = BuildWeighterGuardFixture(20);
    auto injector = std::dynamic_pointer_cast<AttemptCountInjector>(fixture.injector);
    ASSERT_TRUE(injector);
    injector->SetCounts(8, 3);
    EXPECT_DOUBLE_EQ(fixture.weighter->EventWeight(fixture.tree), 1.0 / 20.0);
    EXPECT_DOUBLE_EQ(fixture.weighter->EventWeightWithBreakdown(fixture.tree).total, 1.0 / 20.0);
    EXPECT_TRUE(injector->RunRecorded());
}

// A plan of events divides by the attempts made, known only when it is complete.
TEST(WeighterNormalization, PlanOfEventsIsWeightedOnlyWhenComplete) {
    auto fixture = BuildWeighterGuardFixture(20);
    auto injector = std::dynamic_pointer_cast<AttemptCountInjector>(fixture.injector);
    ASSERT_TRUE(injector);
    injector->SetPlan(siren::injection::RunPlan::Events(3, 20));
    injector->SetCounts(8, 2);
    EXPECT_THROW(fixture.weighter->EventWeight(fixture.tree), siren::utilities::WeightCalculationError);
    EXPECT_TRUE(std::isnan(fixture.weighter->EventWeightWithBreakdown(fixture.tree).total));
    EXPECT_FALSE(injector->RunRecorded());
    injector->SetCounts(8, 3);
    EXPECT_DOUBLE_EQ(fixture.weighter->EventWeight(fixture.tree), 1.0 / 8.0);
    EXPECT_TRUE(injector->RunRecorded());
}

// An unfinished plan of attempts is weighted, with one warning per run.
TEST(WeighterNormalization, UnfinishedPlanOfAttemptsWarnsOncePerRun) {
    auto fixture = BuildWeighterGuardFixture(20);
    auto injector = std::dynamic_pointer_cast<AttemptCountInjector>(fixture.injector);
    ASSERT_TRUE(injector);
    injector->SetCounts(8, 3);
    testing::internal::CaptureStderr();
    EXPECT_DOUBLE_EQ(fixture.weighter->EventWeight(fixture.tree), 1.0 / 20.0);
    EXPECT_DOUBLE_EQ(fixture.weighter->EventWeight(fixture.tree), 1.0 / 20.0);
    std::string const output = testing::internal::GetCapturedStderr();
    EXPECT_NE(output.find("as if all 20 attempts had been made"), std::string::npos);
    EXPECT_EQ(output.find("attempts had been made"), output.rfind("attempts had been made"));

    injector->SetCounts(20, 3);
    testing::internal::CaptureStderr();
    fixture.weighter->EventWeight(fixture.tree);
    EXPECT_TRUE(testing::internal::GetCapturedStderr().empty());
}

TEST(WeighterNormalization, TreeOfAnEarlierRunIsRefused) {
    auto fixture = BuildWeighterGuardFixture(20);
    fixture.tree.header.run_id = fixture.injector->RunID();
    fixture.tree.header.run_index = fixture.injector->RunIndex();
    EXPECT_DOUBLE_EQ(fixture.weighter->EventWeight(fixture.tree), 1.0 / 20.0);
    fixture.injector->Reset(20, false);
    EXPECT_THROW(fixture.weighter->EventWeight(fixture.tree), siren::utilities::WeightCalculationError);
    EXPECT_TRUE(std::isnan(fixture.weighter->EventWeightWithBreakdown(fixture.tree).total));
    // A tree that no injector made carries no run number and is accepted.
    fixture.tree.header.run_id = 0;
    EXPECT_DOUBLE_EQ(fixture.weighter->EventWeight(fixture.tree), 1.0 / 20.0);
}

TEST(WeighterNormalization, EmptyFailedTreeCannotReceivePositiveWeight) {
    auto fixture = BuildWeighterGuardFixture(20);
    siren::dataclasses::InteractionTree empty;
    EXPECT_THROW(fixture.weighter->EventWeight(empty), siren::utilities::WeightCalculationError);
    EXPECT_TRUE(std::isnan(fixture.weighter->EventWeightWithBreakdown(empty).total));
}


namespace {
class SeparatePhysicalDensity : public GuardPositionDistribution {
    double physical;
public:
    explicit SeparatePhysicalDensity(double physical) : GuardPositionDistribution(1.0), physical(physical) {}
    double PhysicalDensity(std::shared_ptr<siren::detector::DetectorModel const>,
            std::shared_ptr<siren::interactions::InteractionCollection const>,
            siren::dataclasses::InteractionRecord const &) const override { return physical; }
    bool PhysicalDensityDiffers() const override { return true; }
};
}

TEST(WeighterGuards, SharedObjectWithSeparatePhysicalDensityDoesNotCancel) {
    for(double density : {0.0, 0.25, -1.0, std::numeric_limits<double>::infinity()}) {
        auto fixture = BuildWeighterGuardFixture(1);
        auto distribution = std::make_shared<SeparatePhysicalDensity>(density);
        fixture.injector->GetPrimaryProcess()->SetPrimaryInjectionDistributions({distribution});
        auto physical = fixture.weighter->GetPrimaryPhysicalProcess();
        physical->AddPhysicalDistribution(distribution);
        Weighter matched({fixture.injector}, fixture.weighter->GetDetectorModel(), physical);
        if(density >= 0.0 && std::isfinite(density)) {
            EXPECT_DOUBLE_EQ(matched.EventWeight(fixture.tree), density);
            EXPECT_DOUBLE_EQ(matched.EventWeightWithBreakdown(fixture.tree).total, density);
        } else {
            EXPECT_THROW(matched.EventWeight(fixture.tree), siren::utilities::WeightCalculationError);
            EXPECT_TRUE(std::isnan(matched.EventWeightWithBreakdown(fixture.tree).total));
        }
    }
}
