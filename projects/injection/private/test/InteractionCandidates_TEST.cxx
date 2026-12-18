#include <gtest/gtest.h>

#include "PhaseSpaceTestFixtures.h"
#include "SIREN/dataclasses/InteractionRecord.h"
#include "SIREN/detector/ConstantDensityDistribution.h"
#include "SIREN/detector/DetectorModel.h"
#include "SIREN/distributions/primary/vertex/VertexPositionDistribution.h"
#include "SIREN/distributions/secondary/vertex/SecondaryPhysicalVertexDistribution.h"
#include "SIREN/geometry/BooleanGeometry.h"
#include "SIREN/geometry/Box.h"
#include "SIREN/geometry/Cylinder.h"
#include "SIREN/geometry/Placement.h"
#include "SIREN/geometry/Sphere.h"
#include "SIREN/injection/Injector.h"
#include "SIREN/injection/FinalStateProposal.h"
#include "SIREN/injection/MixtureProposal.h"
#include "SIREN/injection/Process.h"
#include "SIREN/injection/FinalStateProbability.h"
#include "SIREN/utilities/Constants.h"
#include "SIREN/injection/Weighter.h"
#include "SIREN/interactions/CrossSection.h"
#include "SIREN/interactions/Decay.h"
#include "SIREN/interactions/DummyCrossSection.h"
#include "SIREN/interactions/InteractionCollection.h"
#include "SIREN/math/Vector3D.h"
#include "SIREN/utilities/Errors.h"
#include "SIREN/utilities/Random.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <memory>
#include <set>
#include <string>
#include <utility>

namespace {

using siren::dataclasses::InteractionRecord;
using siren::injection::MixtureProposal;
using siren::injection::FinalStateProposal;
using siren::injection::PhaseSpaceMeasure;
using siren::injection::PhaseSpaceTopology;
using siren::injection::test::ConstantProposal;

class CompletePrimaryDistribution final
    : public siren::distributions::VertexPositionDistribution {
private:
    std::tuple<siren::math::Vector3D, siren::math::Vector3D> SamplePosition(
        std::shared_ptr<siren::utilities::SIREN_random>,
        std::shared_ptr<siren::detector::DetectorModel const>,
        std::shared_ptr<siren::interactions::InteractionCollection const>,
        siren::dataclasses::PrimaryDistributionRecord &) const override
    {
        return {siren::math::Vector3D(0.0, 0.0, 0.0),
                siren::math::Vector3D(0.0, 0.0, 0.0)};
    }

public:
    void Sample(
        std::shared_ptr<siren::utilities::SIREN_random>,
        std::shared_ptr<siren::detector::DetectorModel const>,
        std::shared_ptr<siren::interactions::InteractionCollection const>,
        siren::dataclasses::PrimaryDistributionRecord & record) const override
    {
        record.SetMass(0.0);
        record.SetFourMomentum({1.0, 0.0, 0.0, 1.0});
        record.SetInitialPosition({0.0, 0.0, 0.0});
        record.SetInteractionVertex({0.0, 0.0, 0.0});
        record.SetHelicity(0.0);
        record.SetInitialTime(0.0);
        record.SetInteractionTime(0.0);
    }

    double GenerationProbability(
        std::shared_ptr<siren::detector::DetectorModel const>,
        std::shared_ptr<siren::interactions::InteractionCollection const>,
        InteractionRecord const &) const override
    {
        return 1.0;
    }

    std::string Name() const override { return "CompletePrimary"; }

    std::shared_ptr<siren::distributions::PrimaryInjectionDistribution>
    clone() const override
    {
        return std::make_shared<CompletePrimaryDistribution>();
    }

    std::tuple<siren::math::Vector3D, siren::math::Vector3D> InjectionBounds(
        std::shared_ptr<siren::detector::DetectorModel const>,
        std::shared_ptr<siren::interactions::InteractionCollection const>,
        InteractionRecord const &) const override
    {
        return {siren::math::Vector3D(0.0, 0.0, 0.0),
                siren::math::Vector3D(0.0, 0.0, 0.0)};
    }

protected:
    bool equal(
        siren::distributions::WeightableDistribution const & other) const override
    {
        return dynamic_cast<CompletePrimaryDistribution const *>(&other) != nullptr;
    }

    bool less(
        siren::distributions::WeightableDistribution const &) const override
    {
        return false;
    }
};

// An injector that reports one completed attempt, for weighting records
// built by hand.
class OneAttemptInjector final : public siren::injection::Injector {
public:
    template<typename... Args>
    explicit OneAttemptInjector(Args &&... args)
        : Injector(std::forward<Args>(args)...) {
        plan_ = siren::injection::RunPlan::Attempts(1);
        progress_.attempts = 1;
        progress_.events = 1;
    }
};

class RetryableFailureInjector final : public siren::injection::Injector {
public:
    RetryableFailureInjector(
        unsigned int attempts,
        std::shared_ptr<siren::injection::PrimaryInjectionProcess> process,
        std::shared_ptr<siren::utilities::SIREN_random> random)
        : Injector(attempts, nullptr, std::move(process), std::move(random)) {}

    std::shared_ptr<siren::interactions::Interaction> SelectCandidate(
        InteractionRecord &,
        siren::injection::InjectionProcess const &)
        const override
    {
        throw siren::utilities::InjectionFailure(
            "test event has no kinematically allowed phase space");
    }
};

siren::dataclasses::InteractionSignature SharedDecaySignature() {
    siren::dataclasses::InteractionSignature signature;
    signature.primary_type = siren::dataclasses::ParticleType::NuMu;
    signature.target_type = siren::dataclasses::ParticleType::Decay;
    signature.secondary_types = {
        siren::dataclasses::ParticleType::NuE,
        siren::dataclasses::ParticleType::NuEBar};
    return signature;
}

siren::dataclasses::InteractionSignature SharedCrossSectionSignature() {
    siren::dataclasses::InteractionSignature signature;
    signature.primary_type = siren::dataclasses::ParticleType::NuMu;
    signature.target_type = siren::dataclasses::ParticleType::Nucleon;
    signature.secondary_types = {
        siren::dataclasses::ParticleType::NuMu,
        siren::dataclasses::ParticleType::Nucleon};
    return signature;
}

class TaggedDecay : public siren::interactions::Decay {
public:
    // Total decay width. The decay length is (1 cm)/width, so the same number
    // is the interaction density in 1/cm.
    TaggedDecay(int tag, double width, double density)
        : tag_(tag), width_(width), density_(density) {}

    bool equal(siren::interactions::Decay const & other) const override {
        auto const * tagged = dynamic_cast<TaggedDecay const *>(&other);
        return tagged && tagged->tag_ == tag_ && tagged->width_ == width_
            && tagged->density_ == density_;
    }
    double TotalDecayWidthAllFinalStates(InteractionRecord const &) const override {
        return width_;
    }
    double TotalDecayWidth(siren::dataclasses::ParticleType) const override {
        return width_;
    }
    double TotalDecayWidth(InteractionRecord const &) const override {
        return width_;
    }
    double TotalDecayLengthAllFinalStates(InteractionRecord const &) const override {
        return siren::utilities::Constants::cm / width_;
    }
    double TotalDecayLength(InteractionRecord const &) const override {
        return siren::utilities::Constants::cm / width_;
    }
    double DifferentialDecayWidth(InteractionRecord const &) const override {
        return density_ * width_;
    }
    void SampleFinalState(
        siren::dataclasses::CrossSectionDistributionRecord & record,
        std::shared_ptr<siren::utilities::SIREN_random>) const override
    {
        record.SetInteractionParameter("selected_process", tag_);
        for (std::size_t i = 0;
             i < record.GetSecondaryParticleRecords().size(); ++i) {
            auto & secondary = record.GetSecondaryParticleRecord(i);
            secondary.SetMass(0.0);
            secondary.SetFourMomentum(
                i == 0 ? std::array<double, 4>{1.0, 0.0, 0.0, 1.0}
                       : std::array<double, 4>{1.0, 0.0, 0.0, -1.0});
            secondary.SetHelicity(static_cast<double>(tag_));
        }
    }
    double SampleDecayTime(
        siren::dataclasses::CrossSectionDistributionRecord const &,
        std::shared_ptr<siren::utilities::SIREN_random>) const override
    {
        return 100.0 + tag_;
    }
    std::vector<double> SecondaryMasses(
        std::vector<siren::dataclasses::ParticleType> const & types) const override
    {
        return std::vector<double>(types.size(), 0.0);
    }
    std::vector<double> SecondaryHelicities(
        InteractionRecord const & record) const override
    {
        return std::vector<double>(
            record.signature.secondary_types.size(),
            static_cast<double>(tag_));
    }
    std::vector<siren::dataclasses::InteractionSignature>
    GetPossibleSignatures() const override {
        return {SharedDecaySignature()};
    }
    std::vector<siren::dataclasses::InteractionSignature>
    GetPossibleSignaturesFromParent(
        siren::dataclasses::ParticleType primary) const override
    {
        return primary == SharedDecaySignature().primary_type
            ? std::vector<siren::dataclasses::InteractionSignature>{
                  SharedDecaySignature()}
            : std::vector<siren::dataclasses::InteractionSignature>{};
    }
    double FinalStateProbability(InteractionRecord const &) const override {
        return density_;
    }
    std::vector<std::string> DensityVariables() const override {
        return {"cos_theta"};
    }
    siren::dataclasses::PhaseSpaceMeasure MeasureForSignature(
        siren::dataclasses::InteractionSignature const &) const override {
        return siren::dataclasses::PhaseSpaceMeasure::SolidAngleRest();
    }
    int Tag() const { return tag_; }

private:
    int tag_;
    double width_;
    double density_;
};

class TaggedCrossSection final : public siren::interactions::CrossSection {
public:
    // Total cross section in cm^2.
    TaggedCrossSection(int tag, double cross_section, double density)
        : tag_(tag), cross_section_(cross_section), density_(density) {}

    bool equal(siren::interactions::CrossSection const & other) const override {
        auto const * tagged = dynamic_cast<TaggedCrossSection const *>(&other);
        return tagged && tagged->tag_ == tag_ && tagged->cross_section_ == cross_section_
            && tagged->density_ == density_;
    }
    double TotalCrossSection(InteractionRecord const &) const override {
        return cross_section_;
    }
    double DifferentialCrossSection(InteractionRecord const &) const override {
        return density_ * cross_section_;
    }
    double InteractionThreshold(InteractionRecord const &) const override {
        return 0.0;
    }
    void SampleFinalState(
        siren::dataclasses::CrossSectionDistributionRecord & record,
        std::shared_ptr<siren::utilities::SIREN_random>) const override
    {
        record.SetInteractionParameter("selected_process", tag_);
        for (std::size_t i = 0;
             i < record.GetSecondaryParticleRecords().size(); ++i) {
            auto & secondary = record.GetSecondaryParticleRecord(i);
            secondary.SetMass(0.0);
            secondary.SetFourMomentum(
                i == 0 ? std::array<double, 4>{1.0, 0.0, 0.0, 1.0}
                       : std::array<double, 4>{1.0, 0.0, 0.0, -1.0});
            secondary.SetHelicity(static_cast<double>(tag_));
        }
    }
    double SampleInteractionTime(
        siren::dataclasses::CrossSectionDistributionRecord const &,
        std::shared_ptr<siren::utilities::SIREN_random>) const override
    {
        return 100.0 + tag_;
    }
    std::vector<double> SecondaryMasses(
        std::vector<siren::dataclasses::ParticleType> const & types) const override
    {
        return std::vector<double>(types.size(), 0.0);
    }
    std::vector<double> SecondaryHelicities(
        InteractionRecord const & record) const override
    {
        return std::vector<double>(
            record.signature.secondary_types.size(),
            static_cast<double>(tag_));
    }
    std::vector<siren::dataclasses::ParticleType> GetPossibleTargets() const override {
        return {siren::dataclasses::ParticleType::Nucleon};
    }
    std::vector<siren::dataclasses::ParticleType> GetPossibleTargetsFromPrimary(
        siren::dataclasses::ParticleType primary) const override
    {
        return primary == SharedCrossSectionSignature().primary_type
            ? GetPossibleTargets()
            : std::vector<siren::dataclasses::ParticleType>{};
    }
    std::vector<siren::dataclasses::ParticleType> GetPossiblePrimaries() const override {
        return {siren::dataclasses::ParticleType::NuMu};
    }
    std::vector<siren::dataclasses::InteractionSignature>
    GetPossibleSignatures() const override {
        return {SharedCrossSectionSignature()};
    }
    std::vector<siren::dataclasses::InteractionSignature>
    GetPossibleSignaturesFromParents(
        siren::dataclasses::ParticleType primary,
        siren::dataclasses::ParticleType target) const override
    {
        auto signature = SharedCrossSectionSignature();
        return primary == signature.primary_type && target == signature.target_type
            ? std::vector<siren::dataclasses::InteractionSignature>{signature}
            : std::vector<siren::dataclasses::InteractionSignature>{};
    }
    double FinalStateProbability(InteractionRecord const &) const override {
        return density_;
    }
    std::vector<std::string> DensityVariables() const override {
        return {"Q2"};
    }
    siren::dataclasses::PhaseSpaceMeasure MeasureForSignature(
        siren::dataclasses::InteractionSignature const &) const override {
        return siren::dataclasses::PhaseSpaceMeasure::Q2();
    }
    int Tag() const { return tag_; }

private:
    int tag_;
    double cross_section_;
    double density_;
};

std::shared_ptr<siren::detector::DetectorModel> SelectionDetector() {
    auto detector = std::make_shared<siren::detector::DetectorModel>();
    detector->ClearSectors();
    siren::detector::DetectorSector world;
    world.name = "world";
    world.material_id = 0;
    world.level = 0;
    world.geo = siren::geometry::Sphere(100.0, 0.0).create();
    world.density = siren::detector::ConstantDensityDistribution(1.0).create();
    detector->AddSector(world);
    return detector;
}

InteractionRecord SelectionRecord() {
    InteractionRecord record;
    record.signature.primary_type = siren::dataclasses::ParticleType::NuMu;
    record.primary_mass = 0.0;
    record.primary_momentum = {2.0, 0.0, 0.0, 2.0};
    record.interaction_vertex = {0.0, 0.0, 0.0};
    record.interaction_time = 7.0;
    return record;
}

std::shared_ptr<siren::injection::PrimaryInjectionProcess> SelectionProcess(
    std::shared_ptr<siren::interactions::InteractionCollection> interactions)
{
    auto process = std::make_shared<siren::injection::PrimaryInjectionProcess>(
        siren::dataclasses::ParticleType::NuMu, std::move(interactions));
    process->AddPrimaryInjectionDistribution(
        std::make_shared<CompletePrimaryDistribution>());
    return process;
}

TEST(ConcreteInteractionSelection, SameSignatureDecaysAreChosenInProportionToWidth) {
    auto detector = SelectionDetector();
    for (bool reverse_order : {false, true}) {
        auto slow = std::make_shared<TaggedDecay>(1, 1.0, 2.0);
        auto fast = std::make_shared<TaggedDecay>(2, 3.0, 6.0);
        std::vector<std::shared_ptr<siren::interactions::Decay>> models =
            reverse_order
                ? std::vector<std::shared_ptr<siren::interactions::Decay>>{
                      fast, slow}
                : std::vector<std::shared_ptr<siren::interactions::Decay>>{
                      slow, fast};
        auto interactions =
            std::make_shared<siren::interactions::InteractionCollection>(
                siren::dataclasses::ParticleType::NuMu, models);
        auto random = std::make_shared<siren::utilities::SIREN_random>(8675309);
        siren::injection::Injector injector(
            1, detector, SelectionProcess(interactions), random);

        int slow_count = 0;
        for (int i = 0; i < 400; ++i) {
            InteractionRecord record = SelectionRecord();
            auto selected = injector.SelectCandidate(record, *injector.GetPrimaryProcess());
            ASSERT_TRUE(selected);
            slow_count += selected.get() == slow.get();
        }
        EXPECT_GT(slow_count, 60) << "reverse_order=" << reverse_order;
        EXPECT_LT(slow_count, 140) << "reverse_order=" << reverse_order;
    }
}

TEST(ConcreteInteractionSelection, PureDecaysNeedNoMaterialWorld) {
    auto detector = std::make_shared<siren::detector::DetectorModel>();
    detector->ClearSectors();
    auto decay = std::make_shared<TaggedDecay>(1, 1.0, 2.0);
    auto interactions =
        std::make_shared<siren::interactions::InteractionCollection>(
            siren::dataclasses::ParticleType::NuMu,
            std::vector<std::shared_ptr<siren::interactions::Decay>>{decay});
    auto random = std::make_shared<siren::utilities::SIREN_random>(831609);
    siren::injection::Injector injector(
        1, detector, SelectionProcess(interactions), random);

    for (double distance : {0.0, 1e6, 1e12, 1e18}) {
        auto record = SelectionRecord();
        record.interaction_vertex = {distance, distance, distance};
        auto selected = injector.SelectCandidate(record, *injector.GetPrimaryProcess());
        EXPECT_EQ(selected.get(), decay.get());
        EXPECT_EQ(record.signature, SharedDecaySignature());
    }
}

TEST(ConcreteInteractionSelection, OnlyCrossSectionsNavigateMaterial) {
    class CountingSphere : public siren::geometry::Sphere {
    public:
        CountingSphere() : Sphere(100.0, 0.0) {}
        mutable int intersection_calls = 0;
        std::vector<Intersection> ComputeIntersections(
            siren::math::Vector3D const & position,
            siren::math::Vector3D const & direction) const override
        {
            ++intersection_calls;
            return Sphere::ComputeIntersections(position, direction);
        }
    };

    auto geometry = std::make_shared<CountingSphere>();
    auto detector = std::make_shared<siren::detector::DetectorModel>();
    detector->ClearSectors();
    siren::detector::DetectorSector world;
    world.name = "world";
    world.material_id = 0;
    world.level = 0;
    world.geo = geometry;
    world.density = siren::detector::ConstantDensityDistribution(1.0).create();
    detector->AddSector(world);

    auto decay = std::make_shared<TaggedDecay>(1, 1.0, 2.0);
    auto cross_section = std::make_shared<TaggedCrossSection>(2, 1.0, 2.0);
    for (bool include_scattering : {false, true}) {
        std::vector<std::shared_ptr<siren::interactions::CrossSection>> scattering;
        if (include_scattering) scattering.push_back(cross_section);
        auto interactions =
            std::make_shared<siren::interactions::InteractionCollection>(
                siren::dataclasses::ParticleType::NuMu, scattering,
                std::vector<std::shared_ptr<siren::interactions::Decay>>{decay});
        auto random = std::make_shared<siren::utilities::SIREN_random>(831609);
        siren::injection::Injector injector(
            1, detector, SelectionProcess(interactions), random);
        auto record = SelectionRecord();
        geometry->intersection_calls = 0;
        auto selected = injector.SelectCandidate(record, *injector.GetPrimaryProcess());
        ASSERT_TRUE(selected);
        if (include_scattering) {
            EXPECT_GT(geometry->intersection_calls, 0);
        } else {
            EXPECT_EQ(geometry->intersection_calls, 0);
            EXPECT_EQ(selected.get(), decay.get());
        }
    }
}

TEST(ConcreteInteractionSelection, SameSignatureCrossSectionsAreChosenInProportionToCrossSection) {
    auto detector = SelectionDetector();
    for (bool reverse_order : {false, true}) {
        auto slow = std::make_shared<TaggedCrossSection>(1, 1.0, 2.0);
        auto fast = std::make_shared<TaggedCrossSection>(2, 3.0, 6.0);
        std::vector<std::shared_ptr<siren::interactions::CrossSection>> models =
            reverse_order
                ? std::vector<std::shared_ptr<siren::interactions::CrossSection>>{
                      fast, slow}
                : std::vector<std::shared_ptr<siren::interactions::CrossSection>>{
                      slow, fast};
        auto interactions =
            std::make_shared<siren::interactions::InteractionCollection>(
                siren::dataclasses::ParticleType::NuMu, models);
        auto random = std::make_shared<siren::utilities::SIREN_random>(314159);
        siren::injection::Injector injector(
            1, detector, SelectionProcess(interactions), random);

        int slow_count = 0;
        for (int i = 0; i < 400; ++i) {
            InteractionRecord record = SelectionRecord();
            auto selected = injector.SelectCandidate(record, *injector.GetPrimaryProcess());
            ASSERT_TRUE(selected);
            slow_count += selected.get() == slow.get();
        }
        EXPECT_GT(slow_count, 60) << "reverse_order=" << reverse_order;
        EXPECT_LT(slow_count, 140) << "reverse_order=" << reverse_order;
    }
}

TEST(ConcreteInteractionSelection, FailureReasonSeparatesMissingMaterialFromZeroCrossSection) {
    auto failure_reason = [&](double cross_section, double mass_density) {
        auto detector = std::make_shared<siren::detector::DetectorModel>();
        detector->ClearSectors();
        siren::detector::DetectorSector world;
        world.name = "world";
        world.material_id = 0;
        world.level = 0;
        world.geo = siren::geometry::Sphere(100.0, 0.0).create();
        world.density = siren::detector::ConstantDensityDistribution(mass_density).create();
        detector->AddSector(world);
        auto interactions =
            std::make_shared<siren::interactions::InteractionCollection>(
                siren::dataclasses::ParticleType::NuMu,
                std::vector<std::shared_ptr<siren::interactions::CrossSection>>{
                    std::make_shared<TaggedCrossSection>(1, cross_section, 2.0)});
        auto random = std::make_shared<siren::utilities::SIREN_random>(1);
        siren::injection::Injector injector(
            1, detector, SelectionProcess(interactions), random);
        InteractionRecord record = SelectionRecord();
        try {
            injector.SelectCandidate(record, *injector.GetPrimaryProcess());
        } catch (siren::utilities::InjectionFailure const & e) {
            return e.reason();
        }
        ADD_FAILURE() << "expected an InjectionFailure";
        return siren::utilities::FailureReason::Unspecified;
    };
    EXPECT_EQ(failure_reason(1.0, 0.0), siren::utilities::FailureReason::NoTargetsOnPath);
    EXPECT_EQ(failure_reason(0.0, 1.0), siren::utilities::FailureReason::KinematicallyForbidden);
}

std::pair<int, int> GenerateTaggedDecayCounts(bool use_proposal) {
    constexpr int sample_count = 240;
    auto detector = SelectionDetector();
    auto slow = std::make_shared<TaggedDecay>(1, 1.0, 2.0);
    auto fast = std::make_shared<TaggedDecay>(2, 3.0, 6.0);
    auto interactions =
        std::make_shared<siren::interactions::InteractionCollection>(
            siren::dataclasses::ParticleType::NuMu,
            std::vector<std::shared_ptr<siren::interactions::Decay>>{
                slow, fast});
    auto process = SelectionProcess(interactions);
    if (use_proposal) {
        auto proposal = std::make_shared<MixtureProposal>(
            std::vector<std::shared_ptr<FinalStateProposal>>{std::make_shared<ConstantProposal>()});
        process->SetFinalStateProposal(SharedDecaySignature(), proposal);
    }
    auto random = std::make_shared<siren::utilities::SIREN_random>(271828);
    siren::injection::Injector injector(
        sample_count, detector, process, random);

    int slow_count = 0;
    int fast_count = 0;
    for (int i = 0; i < sample_count; ++i) {
        siren::dataclasses::InteractionTree tree = injector.GenerateEvent();
        EXPECT_EQ(tree.tree.size(), 1u);
        if (tree.tree.empty()) continue;
        InteractionRecord const & record = tree.tree.front()->record;
        int tag = use_proposal
            ? static_cast<int>(record.secondary_helicities.at(0))
            : static_cast<int>(
                  record.interaction_parameters.at("selected_process"));
        EXPECT_DOUBLE_EQ(record.interaction_time, 100.0 + tag);
        EXPECT_EQ(record.secondary_times.size(), 2u);
        if (record.secondary_times.size() == 2u) {
            EXPECT_DOUBLE_EQ(record.secondary_times[0], record.interaction_time);
            EXPECT_DOUBLE_EQ(record.secondary_times[1], record.interaction_time);
        }
        slow_count += tag == 1;
        fast_count += tag == 2;
    }
    return {slow_count, fast_count};
}

TEST(ConcreteInteractionSelection, FallbackSamplesTheSelectedDecay) {
    auto [slow_count, fast_count] = GenerateTaggedDecayCounts(false);
    EXPECT_GT(slow_count, 30);
    EXPECT_LT(slow_count, 90);
    EXPECT_EQ(slow_count + fast_count, 240);
}

TEST(ConcreteInteractionSelection, ProposalUsesSelectedDecayMetadataAndTime) {
    auto [slow_count, fast_count] = GenerateTaggedDecayCounts(true);
    EXPECT_GT(slow_count, 30);
    EXPECT_LT(slow_count, 90);
    EXPECT_EQ(slow_count + fast_count, 240);
}

std::pair<int, int> GenerateTaggedCrossSectionCounts(bool use_proposal) {
    constexpr int sample_count = 240;
    auto detector = SelectionDetector();
    auto slow = std::make_shared<TaggedCrossSection>(1, 1.0, 2.0);
    auto fast = std::make_shared<TaggedCrossSection>(2, 3.0, 6.0);
    auto interactions =
        std::make_shared<siren::interactions::InteractionCollection>(
            siren::dataclasses::ParticleType::NuMu,
            std::vector<std::shared_ptr<siren::interactions::CrossSection>>{
                slow, fast});
    auto process = SelectionProcess(interactions);
    if (use_proposal) {
        auto proposal = std::make_shared<MixtureProposal>(
            std::vector<std::shared_ptr<FinalStateProposal>>{std::make_shared<ConstantProposal>(
            1.0, PhaseSpaceTopology::Scatter2to2,
            PhaseSpaceMeasure::Q2())});
        process->SetFinalStateProposal(SharedCrossSectionSignature(), proposal);
    }
    auto random = std::make_shared<siren::utilities::SIREN_random>(161803);
    siren::injection::Injector injector(
        sample_count, detector, process, random);

    int slow_count = 0;
    int fast_count = 0;
    for (int i = 0; i < sample_count; ++i) {
        siren::dataclasses::InteractionTree tree = injector.GenerateEvent();
        EXPECT_EQ(tree.tree.size(), 1u);
        if (tree.tree.empty()) continue;
        InteractionRecord const & record = tree.tree.front()->record;
        int tag = use_proposal
            ? static_cast<int>(record.secondary_helicities.at(0))
            : static_cast<int>(
                  record.interaction_parameters.at("selected_process"));
        EXPECT_DOUBLE_EQ(record.interaction_time, 100.0 + tag);
        slow_count += tag == 1;
        fast_count += tag == 2;
    }
    return {slow_count, fast_count};
}

TEST(ConcreteInteractionSelection, CrossSectionFallbackUsesSelectedModel) {
    auto [slow_count, fast_count] = GenerateTaggedCrossSectionCounts(false);
    EXPECT_GT(slow_count, 30);
    EXPECT_LT(slow_count, 90);
    EXPECT_EQ(slow_count + fast_count, 240);
}

TEST(ConcreteInteractionSelection, CrossSectionProposalUsesSelectedMetadata) {
    auto [slow_count, fast_count] = GenerateTaggedCrossSectionCounts(true);
    EXPECT_GT(slow_count, 30);
    EXPECT_LT(slow_count, 90);
    EXPECT_EQ(slow_count + fast_count, 240);
}

TEST(ConcreteInteractionSelection, InvalidSelectedInteractionFailsLoudly) {
    auto detector = SelectionDetector();
    auto model = std::make_shared<TaggedDecay>(1, 1.0, 2.0);
    auto interactions =
        std::make_shared<siren::interactions::InteractionCollection>(
            siren::dataclasses::ParticleType::NuMu,
            std::vector<std::shared_ptr<siren::interactions::Decay>>{model});
    auto random = std::make_shared<siren::utilities::SIREN_random>(42);
    siren::injection::Injector injector(
        1, detector, SelectionProcess(interactions), random);
    InteractionRecord record = SelectionRecord();
    record.signature = SharedDecaySignature();

    EXPECT_THROW(
        injector.SampleFinalStateFromModel(record, nullptr),
        siren::utilities::ConfigurationError);
    EXPECT_THROW(
        injector.SampleFinalStateFromModel(
            record,
            std::make_shared<siren::interactions::Interaction>()),
        siren::utilities::ConfigurationError);
}

TEST(ConcreteInteractionSelection, PhysicalFactorIsDensityWeightedMeanInBothModes) {
    // Interaction densities 1 and 3, final-state densities 2 and 6:
    // (1*2 + 3*6) / 4 = 5.
    auto detector = SelectionDetector();
    for (bool reverse_order : {false, true}) {
        auto slow = std::make_shared<TaggedDecay>(1, 1.0, 2.0);
        auto fast = std::make_shared<TaggedDecay>(2, 3.0, 6.0);
        std::vector<std::shared_ptr<siren::interactions::Decay>> models =
            reverse_order
                ? std::vector<std::shared_ptr<siren::interactions::Decay>>{
                      fast, slow}
                : std::vector<std::shared_ptr<siren::interactions::Decay>>{
                      slow, fast};
        auto interactions =
            std::make_shared<siren::interactions::InteractionCollection>(
                siren::dataclasses::ParticleType::NuMu, models);
        InteractionRecord record = SelectionRecord();
        record.signature = SharedDecaySignature();

        for (bool fixed : {false, true}) {
            siren::injection::PrimaryInjectionProcess process(
                siren::dataclasses::ParticleType::NuMu, interactions);
            process.SetWeightingMode(
                fixed ? siren::injection::VertexWeightingMode::Fixed()
                      : siren::injection::VertexWeightingMode::Propagated());
            double density = siren::injection::PhysicalSignatureAndFinalStateProbability(
                detector, process, record,
                siren::injection::PhaseSpaceConvention{
                    PhaseSpaceTopology::Decay2Body,
                    PhaseSpaceMeasure::SolidAngleRest()});
            EXPECT_DOUBLE_EQ(density, 5.0) << (fixed ? "fixed" : "propagated");
        }
        EXPECT_DOUBLE_EQ(
            siren::injection::SignatureProbability(
                detector, interactions, record),
            1.0);
    }
}

TEST(ConcreteInteractionSelection, SignatureWithoutCandidateGivesZero) {
    // The record's signature has a proposal but no model that produces it.
    auto detector = SelectionDetector();
    auto model = std::make_shared<TaggedDecay>(1, 1.0, 2.0);
    auto interactions =
        std::make_shared<siren::interactions::InteractionCollection>(
            siren::dataclasses::ParticleType::NuMu,
            std::vector<std::shared_ptr<siren::interactions::Decay>>{model});
    InteractionRecord record = SelectionRecord();
    record.signature = SharedDecaySignature();
    record.signature.secondary_types = {
        siren::dataclasses::ParticleType::EMinus,
        siren::dataclasses::ParticleType::EPlus};

    auto proposal = std::make_shared<ConstantProposal>();
    siren::injection::PrimaryInjectionProcess process(
        siren::dataclasses::ParticleType::NuMu, interactions);
    process.SetFinalStateProposal(record.signature, proposal);
    EXPECT_DOUBLE_EQ(
        siren::injection::GenerationSignatureAndFinalStateProbability(
            detector, process, record, proposal->Convention()),
        0.0);
    EXPECT_DOUBLE_EQ(
        siren::injection::SignatureProbability(
            detector, interactions, record),
        0.0);
}

TEST(ConcreteInteractionSelection, FinalStateFactorsAreZeroWithoutAnyCandidate) {
    // A zero-width model gives no candidate at the vertex.
    auto detector = SelectionDetector();
    auto model = std::make_shared<TaggedDecay>(1, 0.0, 2.0);
    auto interactions =
        std::make_shared<siren::interactions::InteractionCollection>(
            siren::dataclasses::ParticleType::NuMu,
            std::vector<std::shared_ptr<siren::interactions::Decay>>{model});
    InteractionRecord record = SelectionRecord();
    record.signature = SharedDecaySignature();

    auto proposal = std::make_shared<ConstantProposal>();
    for (bool fixed : {false, true}) {
        siren::injection::PrimaryInjectionProcess process(
            siren::dataclasses::ParticleType::NuMu, interactions);
        process.SetFinalStateProposal(record.signature, proposal);
        EXPECT_DOUBLE_EQ(
            siren::injection::GenerationSignatureAndFinalStateProbability(
                detector, process, record, proposal->Convention()),
            0.0) << (fixed ? "fixed" : "propagated");

        siren::injection::PrimaryInjectionProcess physical(
            siren::dataclasses::ParticleType::NuMu, interactions);
        physical.SetWeightingMode(
            fixed ? siren::injection::VertexWeightingMode::Fixed()
                  : siren::injection::VertexWeightingMode::Propagated());
        EXPECT_DOUBLE_EQ(
            siren::injection::PhysicalSignatureAndFinalStateProbability(
                detector, physical, record,
                siren::injection::PhysicalFinalStateConvention(physical, record)),
            0.0) << (fixed ? "fixed" : "propagated");
    }
}

TEST(KinematicInjectionFailure, InjectorCountsFailureAsAnAttempt) {
    auto process = std::make_shared<siren::injection::PrimaryInjectionProcess>(
        siren::dataclasses::ParticleType::unknown, nullptr);
    process->AddPrimaryInjectionDistribution(
        std::make_shared<CompletePrimaryDistribution>());
    auto random = std::make_shared<siren::utilities::SIREN_random>(244949);
    RetryableFailureInjector injector(2, process, random);

    siren::dataclasses::InteractionTree first;
    EXPECT_NO_THROW(first = injector.GenerateEvent());
    EXPECT_TRUE(first.tree.empty());
    EXPECT_EQ(injector.InjectionAttempts(), 1u);
    EXPECT_EQ(injector.InjectedEvents(), 0u);

    siren::dataclasses::InteractionTree second;
    EXPECT_NO_THROW(second = injector.GenerateEvent());
    EXPECT_TRUE(second.tree.empty());
    EXPECT_EQ(injector.InjectionAttempts(), 2u);
    EXPECT_EQ(injector.InjectedEvents(), 0u);

    // The attempt budget is still enforced after two rejected draws.
    EXPECT_THROW(injector.GenerateEvent(), std::runtime_error);
}

TEST(CoreAtRest, WidthRatiosRemainFiniteForTinyWidths) {
    class RestDecay : public TaggedDecay {
    public:
        using TaggedDecay::TaggedDecay;
        double TotalDecayLength(InteractionRecord const &) const override { return 0.0; }
    };
    auto detector = std::make_shared<siren::detector::DetectorModel>();
    detector->ClearSectors();
    auto slow = std::make_shared<RestDecay>(1, 1e-300, 2.0);
    auto fast = std::make_shared<RestDecay>(2, 3e-300, 6.0);
    auto interactions = std::make_shared<siren::interactions::InteractionCollection>(
        siren::dataclasses::ParticleType::NuMu,
        std::vector<std::shared_ptr<siren::interactions::Decay>>{slow, fast});
    auto random = std::make_shared<siren::utilities::SIREN_random>(4187);
    siren::injection::Injector injector(400, detector, SelectionProcess(interactions), random);
    auto record = SelectionRecord();
    record.primary_mass = 2.0;
    record.primary_momentum = {2.0, 0.0, 0.0, 0.0};
    int slow_count = 0;
    for (int i = 0; i < 400; ++i)
        slow_count += injector.SelectCandidate(record, *injector.GetPrimaryProcess()).get() == slow.get();
    EXPECT_GT(slow_count, 60);
    EXPECT_LT(slow_count, 140);
    EXPECT_DOUBLE_EQ(siren::injection::SignatureAndFinalStateProbability(detector, interactions, record), 5.0);
}

TEST(CoreAtRest, FixedWeightExplanationSkipsTransportQueries) {
    class CountingDecay final : public TaggedDecay {
    public:
        using TaggedDecay::TaggedDecay;
        mutable unsigned int transport_queries = 0;
        double TotalDecayLengthAllFinalStates(InteractionRecord const &) const override {
            ++transport_queries;
            return 1.0;
        }
    };

    using siren::dataclasses::ParticleType;
    using siren::injection::VertexWeightingMode;

    auto detector = SelectionDetector();
    auto decay = std::make_shared<CountingDecay>(1, 2.0, 5.0);
    auto interactions = std::make_shared<siren::interactions::InteractionCollection>(
        ParticleType::NuMu,
        std::vector<std::shared_ptr<siren::interactions::Decay>>{decay});
    auto process = SelectionProcess(interactions);
    process->SetWeightingMode(VertexWeightingMode::Fixed());
    auto injector = std::make_shared<OneAttemptInjector>(
        1, detector, process, std::make_shared<siren::utilities::SIREN_random>(71));
    auto physical = std::make_shared<siren::injection::PhysicalProcess>(
        ParticleType::NuMu, interactions);
    siren::injection::Weighter weighter({injector}, detector, physical);

    auto record = SelectionRecord();
    record.signature = SharedDecaySignature();
    record.primary_mass = 2.0;
    record.primary_momentum = {2.0, 0.0, 0.0, 0.0};
    siren::dataclasses::InteractionTree tree;
    tree.add_entry(record);

    double scalar = weighter.EventWeight(tree);
    EXPECT_DOUBLE_EQ(scalar, 1.0);
    EXPECT_EQ(decay->transport_queries, 0u);
    auto breakdown = weighter.EventWeightWithBreakdown(tree);
    EXPECT_DOUBLE_EQ(breakdown.total, scalar);
    ASSERT_EQ(breakdown.vertices.size(), 1u);
    EXPECT_FALSE(breakdown.vertices.front().interaction_prob.has_value());
    EXPECT_FALSE(breakdown.vertices.front().position_prob.has_value());
    EXPECT_EQ(decay->transport_queries, 0u);
}

TEST(ConcreteInteractionSelection, SecondaryExplanationUsesOnlyEnabledTransport) {
    using siren::dataclasses::ParticleType;
    using siren::injection::VertexWeightingMode;
    using siren::injection::PhysicalProcess;
    using siren::injection::SecondaryInjectionProcess;
    using siren::interactions::Decay;
    using siren::interactions::InteractionCollection;
    using siren::math::Vector3D;

    class SecondaryDecay final : public TaggedDecay {
    public:
        using TaggedDecay::TaggedDecay;
        mutable unsigned int transport_queries = 0;
        double TotalDecayLengthAllFinalStates(InteractionRecord const &) const override {
            ++transport_queries;
            return 3.0;
        }
        std::vector<siren::dataclasses::InteractionSignature>
        GetPossibleSignatures() const override {
            auto signature = SharedDecaySignature();
            signature.primary_type = ParticleType::NuE;
            signature.secondary_types = {ParticleType::NuMu, ParticleType::NuMuBar};
            return {signature};
        }
        std::vector<siren::dataclasses::InteractionSignature>
        GetPossibleSignaturesFromParent(ParticleType parent) const override {
            return parent == ParticleType::NuE ? GetPossibleSignatures()
                : std::vector<siren::dataclasses::InteractionSignature>{};
        }
    };

    // Constant density and bounds, which query no decay length, so the counter
    // sees only the Weighter's transport queries.
    class SecondaryPosition final
        : public siren::distributions::SecondaryPhysicalVertexDistribution {
    public:
        double GenerationProbability(
            std::shared_ptr<siren::detector::DetectorModel const>,
            std::shared_ptr<InteractionCollection const>,
            InteractionRecord const &) const override { return 1.0; }

        std::tuple<Vector3D, Vector3D> InjectionBounds(
            std::shared_ptr<siren::detector::DetectorModel const>,
            std::shared_ptr<InteractionCollection const>,
            InteractionRecord const &) const override {
            return {Vector3D(0.0, 0.0, 0.0), Vector3D(0.0, 0.0, 2.0)};
        }
    };

    auto detector = SelectionDetector();
    auto primary_decay = std::make_shared<TaggedDecay>(1, 2.0, 5.0);
    auto primary_interactions = std::make_shared<InteractionCollection>(
        ParticleType::NuMu, std::vector<std::shared_ptr<Decay>>{primary_decay});
    auto primary = SelectionProcess(primary_interactions);
    primary->SetWeightingMode(VertexWeightingMode::Fixed());
    auto primary_physical = std::make_shared<PhysicalProcess>(
        ParticleType::NuMu, primary_interactions);

    auto secondary_decay = std::make_shared<SecondaryDecay>(2, 1.0, 3.0);
    auto secondary_interactions = std::make_shared<InteractionCollection>(
        ParticleType::NuE, std::vector<std::shared_ptr<Decay>>{secondary_decay});
    auto secondary = std::make_shared<SecondaryInjectionProcess>(
        ParticleType::NuE, secondary_interactions);
    secondary->AddSecondaryInjectionDistribution(std::make_shared<SecondaryPosition>());

    auto injector = std::make_shared<OneAttemptInjector>(
        1, detector, primary,
        std::vector<std::shared_ptr<SecondaryInjectionProcess>>{secondary},
        std::make_shared<siren::utilities::SIREN_random>(71));

    auto primary_record = SelectionRecord();
    primary_record.signature = SharedDecaySignature();
    auto secondary_record = SelectionRecord();
    secondary_record.signature = secondary_decay->GetPossibleSignatures().front();
    secondary_record.primary_mass = 1.0;
    secondary_record.primary_momentum = {2.0, 0.0, 0.0, std::sqrt(3.0)};
    secondary_record.interaction_vertex = {0.0, 0.0, 0.75};
    siren::dataclasses::InteractionTree tree;
    auto root = tree.add_entry(primary_record);
    tree.add_entry(secondary_record, root);

    for (bool propagated : {false, true}) {
        SCOPED_TRACE(propagated);
        auto secondary_physical = std::make_shared<PhysicalProcess>(
            ParticleType::NuE, secondary_interactions);
        secondary->SetWeightingMode(propagated
            ? VertexWeightingMode::PropagatedFromCreation() : VertexWeightingMode::Fixed());
        siren::injection::Weighter weighter(
            {injector}, detector, primary_physical, {secondary_physical});

        double interaction = 1.0;
        double position = 1.0;
        if (propagated) {
            siren::injection::SecondaryProcessWeighter direct(
                secondary_physical, secondary, detector);
            auto bounds = injector->SecondaryInjectionBounds(secondary_record);
            interaction = direct.InteractionProbability(bounds, secondary_record);
            position = direct.NormalizedPositionProbability(bounds, secondary_record);
            ASSERT_GT(interaction, 0.0);
            ASSERT_LT(interaction, 1.0);
            ASSERT_GT(position, 0.0);
            ASSERT_NE(position, 1.0);
        }

        secondary_decay->transport_queries = 0;
        auto scalar = weighter.EventWeight(tree);
        auto scalar_queries = secondary_decay->transport_queries;
        // Both transport factors use one query of the decay length.
        EXPECT_EQ(scalar_queries, propagated ? 1u : 0u);
        secondary_decay->transport_queries = 0;
        auto breakdown = weighter.EventWeightWithBreakdown(tree);
        EXPECT_DOUBLE_EQ(breakdown.total, scalar);
        EXPECT_EQ(secondary_decay->transport_queries, scalar_queries);
        ASSERT_EQ(breakdown.vertices.size(), 2u);
        auto const & factors = breakdown.vertices.at(1);
        ASSERT_EQ(factors.depth, 1);
        // The transport factors hold a value only when the mode computes them.
        ASSERT_EQ(factors.interaction_prob.has_value(), propagated);
        ASSERT_EQ(factors.position_prob.has_value(), propagated);
        if (propagated) {
            EXPECT_DOUBLE_EQ(*factors.interaction_prob, interaction);
            EXPECT_DOUBLE_EQ(*factors.position_prob, position);
        }
    }
}

TEST(CoreAtRest, MaterialSelectionFailsBeforeGeometryNavigation) {
    auto detector = SelectionDetector();
    auto xs = std::make_shared<TaggedCrossSection>(1, 1.0, 1.0);
    auto interactions = std::make_shared<siren::interactions::InteractionCollection>(
        siren::dataclasses::ParticleType::NuMu,
        std::vector<std::shared_ptr<siren::interactions::CrossSection>>{xs});
    siren::injection::Injector injector(1, detector, SelectionProcess(interactions),
        std::make_shared<siren::utilities::SIREN_random>(1));
    auto record = SelectionRecord();
    record.primary_momentum = {2.0, 0.0, 0.0, 0.0};
    EXPECT_THROW(injector.SelectCandidate(record, *injector.GetPrimaryProcess()), siren::utilities::ConfigurationError);
}

TEST(CoreProbability, RecordOverloadUsesConfiguredProposal) {
    auto detector = std::make_shared<siren::detector::DetectorModel>();
    auto decay = std::make_shared<TaggedDecay>(1, 1.0, 2.0);
    auto interactions = std::make_shared<siren::interactions::InteractionCollection>(
        siren::dataclasses::ParticleType::NuMu,
        std::vector<std::shared_ptr<siren::interactions::Decay>>{decay});
    auto process = SelectionProcess(interactions);
    process->SetFinalStateProposal(SharedDecaySignature(), std::make_shared<MixtureProposal>(
        std::vector<std::shared_ptr<FinalStateProposal>>{std::make_shared<ConstantProposal>(0.25)}));
    siren::injection::Injector injector(5, detector, process,
        std::make_shared<siren::utilities::SIREN_random>(1));
    auto record = SelectionRecord();
    record.signature = SharedDecaySignature();
    EXPECT_DOUBLE_EQ(injector.GenerationProbability(record, process), 0.25);
    // The primary density carries the total attempts of the run, which a
    // plan of attempts fixes before the first attempt.
    EXPECT_DOUBLE_EQ(injector.GenerationProbability(record), 5 * 0.25);
    injector.GenerateEvent();
    injector.GenerateEvent();
    ASSERT_EQ(injector.InjectionAttempts(), 2u);
    EXPECT_DOUBLE_EQ(injector.GenerationProbability(record), 5 * 0.25);
}

TEST(GeneratedSignatures, RecordAndDatumGenerationDensitiesAgree) {
    auto detector = SelectionDetector();
    auto decay = std::make_shared<TaggedDecay>(1, 2.0, 5.0);
    for (bool selected : {false, true}) {
        for (bool biased : {false, true}) {
            auto interactions = std::make_shared<siren::interactions::InteractionCollection>(
                siren::dataclasses::ParticleType::NuMu,
                std::vector<std::shared_ptr<siren::interactions::Decay>>{decay});
            auto process = SelectionProcess(interactions);
            if (selected) {
                process->SetGeneratedSignatures(
                    std::vector<siren::dataclasses::InteractionSignature>{SharedDecaySignature()});
            }
            if (biased) {
                auto ps = std::make_shared<MixtureProposal>(
                    std::vector<std::shared_ptr<FinalStateProposal>>{
                        std::make_shared<ConstantProposal>(3.0)});
                process->SetFinalStateProposal(SharedDecaySignature(), ps);
            }
            siren::injection::Injector injector(7, detector, process,
                std::make_shared<siren::utilities::SIREN_random>(71));
            // Without an explicit process, the generation density is multiplied
            // by the number of attempts.
            for (int i = 0; i < 7; ++i) injector.GenerateEvent();
            ASSERT_EQ(injector.InjectionAttempts(), 7u);
            auto record = SelectionRecord();
            record.signature = SharedDecaySignature();
            auto datum = std::make_shared<siren::dataclasses::InteractionTreeDatum>(record);
            for (bool explicit_process : {false, true}) {
                auto requested = explicit_process ? process : nullptr;
                // 5.0 is the density of the decay model, 3.0 that of the proposal, and 7.0
                // the attempts. Generating the only signature must not change the density.
                double expected = (biased ? 3.0 : 5.0) * (explicit_process ? 1.0 : 7.0);
                EXPECT_DOUBLE_EQ(injector.GenerationProbability(record, requested), expected);
                EXPECT_DOUBLE_EQ(injector.GenerationProbability(datum, requested), expected);
            }
        }
    }
}

} // namespace
