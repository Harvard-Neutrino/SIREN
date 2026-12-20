#include <cstdio>
#include <fstream>
#include <memory>
#include <sstream>
#include <vector>

#include <gtest/gtest.h>
#include <cereal/archives/json.hpp>

#include "SIREN/utilities/Errors.h"
#include "SIREN/utilities/Random.h"
#include "SIREN/dataclasses/Particle.h"
#include "SIREN/dataclasses/InteractionTree.h"
#include "SIREN/detector/DetectorModel.h"
#include "SIREN/interactions/InteractionCollection.h"
#include "SIREN/interactions/CrossSection.h"
#include "SIREN/interactions/DummyCrossSection.h"
#include "SIREN/injection/FailureLedger.h"
#include "SIREN/injection/Injector.h"
#include "SIREN/injection/Process.h"
#include "SIREN/distributions/primary/vertex/VertexPositionDistribution.h"
#include "SIREN/distributions/primary/vertex/PointSourcePositionDistribution.h"
#include "SIREN/math/Vector3D.h"

using namespace siren::detector;
using namespace siren::injection;
using namespace siren::dataclasses;
using namespace siren::interactions;
using namespace siren::utilities;


namespace {

std::shared_ptr<PrimaryInjectionProcess> MakeVertexlessPrimaryProcess() {
    ParticleType primary = ParticleType::NuMu;
    std::shared_ptr<DummyCrossSection> xs = std::make_shared<DummyCrossSection>();
    std::vector<std::shared_ptr<CrossSection>> xs_vec = {xs};
    std::shared_ptr<InteractionCollection> interactions =
        std::make_shared<InteractionCollection>(primary, xs_vec);
    std::shared_ptr<PrimaryInjectionProcess> process =
        std::make_shared<PrimaryInjectionProcess>(primary, interactions);
    return process;
}

// A vertex distribution whose sampling always throws an InjectionFailure with
// the given reason.
class ThrowingVertexDistribution : public siren::distributions::VertexPositionDistribution {
    siren::utilities::FailureReason reason_;
public:
    explicit ThrowingVertexDistribution(
        siren::utilities::FailureReason reason = siren::utilities::FailureReason::NoTargetsOnPath)
        : reason_(reason) {}

    std::tuple<siren::math::Vector3D, siren::math::Vector3D> SamplePosition(
        std::shared_ptr<siren::utilities::SIREN_random> /*rand*/,
        std::shared_ptr<siren::detector::DetectorModel const> /*detector_model*/,
        std::shared_ptr<siren::interactions::InteractionCollection const> /*interactions*/,
        siren::dataclasses::PrimaryDistributionRecord & /*record*/) const override {
        throw siren::utilities::InjectionFailure(reason_, "forced no targets");
    }

    void Sample(
        std::shared_ptr<siren::utilities::SIREN_random> /*rand*/,
        std::shared_ptr<siren::detector::DetectorModel const> /*detector_model*/,
        std::shared_ptr<siren::interactions::InteractionCollection const> /*interactions*/,
        siren::dataclasses::PrimaryDistributionRecord & /*record*/) const override {
        throw siren::utilities::InjectionFailure(reason_, "forced no targets");
    }

    double GenerationProbability(
        std::shared_ptr<siren::detector::DetectorModel const> /*detector_model*/,
        std::shared_ptr<siren::interactions::InteractionCollection const> /*interactions*/,
        siren::dataclasses::InteractionRecord const & /*record*/) const override {
        return 0.0;
    }

    std::string Name() const override {
        return "ThrowingVertexDistribution";
    }

    std::shared_ptr<siren::distributions::PrimaryInjectionDistribution> clone() const override {
        return std::make_shared<ThrowingVertexDistribution>(*this);
    }

    std::tuple<siren::math::Vector3D, siren::math::Vector3D> InjectionBounds(
        std::shared_ptr<siren::detector::DetectorModel const> /*detector_model*/,
        std::shared_ptr<siren::interactions::InteractionCollection const> /*interactions*/,
        siren::dataclasses::InteractionRecord const & /*interaction*/) const override {
        return std::tuple<siren::math::Vector3D, siren::math::Vector3D>();
    }

protected:
    bool equal(siren::distributions::WeightableDistribution const & distribution) const override {
        return dynamic_cast<ThrowingVertexDistribution const *>(&distribution) != nullptr;
    }

    bool less(siren::distributions::WeightableDistribution const & /*distribution*/) const override {
        return false;
    }
};

std::shared_ptr<PrimaryInjectionProcess> MakeAlwaysFailingPrimaryProcess(
        siren::utilities::FailureReason reason = siren::utilities::FailureReason::NoTargetsOnPath) {
    ParticleType primary = ParticleType::NuMu;
    std::shared_ptr<DummyCrossSection> xs = std::make_shared<DummyCrossSection>();
    std::vector<std::shared_ptr<CrossSection>> xs_vec = {xs};
    std::shared_ptr<InteractionCollection> interactions =
        std::make_shared<InteractionCollection>(primary, xs_vec);
    std::shared_ptr<PrimaryInjectionProcess> process =
        std::make_shared<PrimaryInjectionProcess>(primary, interactions);
    process->AddPrimaryInjectionDistribution(std::make_shared<ThrowingVertexDistribution>(reason));
    return process;
}

} // namespace

TEST(InjectorHardening, SetPrimaryProcessWithoutVertexDistributionThrows) {
    std::shared_ptr<DetectorModel> detector_model = std::make_shared<DetectorModel>();
    std::shared_ptr<SIREN_random> random = std::make_shared<SIREN_random>(1234);

    Injector injector(10, detector_model, random);
    std::shared_ptr<PrimaryInjectionProcess> bad_process =
        MakeVertexlessPrimaryProcess();

    EXPECT_THROW(injector.SetPrimaryProcess(bad_process),
                 siren::utilities::AddProcessFailure);

    EXPECT_THROW(injector.SetPrimaryProcess(bad_process), std::runtime_error);
}

TEST(InjectorHardening, ConstructWithVertexlessPrimaryProcessThrows) {
    std::shared_ptr<DetectorModel> detector_model = std::make_shared<DetectorModel>();
    std::shared_ptr<SIREN_random> random = std::make_shared<SIREN_random>(1234);
    std::shared_ptr<PrimaryInjectionProcess> bad_process =
        MakeVertexlessPrimaryProcess();

    EXPECT_THROW(
        Injector(10, detector_model, bad_process, random),
        siren::utilities::AddProcessFailure);
}

TEST(InjectorHardening, ResetInjectedEventsZeroArgPreservesQuota) {
    std::shared_ptr<DetectorModel> detector_model = std::make_shared<DetectorModel>();
    std::shared_ptr<SIREN_random> random = std::make_shared<SIREN_random>(1234);
    Injector injector(0, detector_model, random);

    injector.ResetInjectedEvents(777);
    EXPECT_EQ(injector.EventsToInject(), 777u);
    EXPECT_EQ(injector.InjectionAttempts(), 0u);
    EXPECT_EQ(injector.InjectedEvents(), 0u);

    injector.ResetInjectedEvents();
    EXPECT_EQ(injector.EventsToInject(), 777u)
        << "zero-arg ResetInjectedEvents() must not change the quota";
    EXPECT_EQ(injector.InjectionAttempts(), 0u);
    EXPECT_EQ(injector.InjectedEvents(), 0u);

    injector.ResetInjectedEvents(3);
    EXPECT_EQ(injector.EventsToInject(), 3u);
    injector.ResetInjectedEvents();
    EXPECT_EQ(injector.EventsToInject(), 3u);
}

TEST(FailureLedgerUnit, RecordAggregatesByKeyAndKeepsFirstExemplar) {
    FailureLedger ledger;

    ledger.Record(0, 14, FailureReason::NoTargetsOnPath, "first message");
    ledger.Record(0, 14, FailureReason::NoTargetsOnPath, "second message");
    ledger.Record(1, 14, FailureReason::KinematicallyForbidden, "other reason");

    EXPECT_EQ(ledger.entries.size(), 2u);

    FailureLedger::Key repeated_key{0, 14, FailureReason::NoTargetsOnPath};
    ASSERT_EQ(ledger.entries.count(repeated_key), 1u);
    EXPECT_EQ(ledger.entries.at(repeated_key).count, 2u);
    EXPECT_EQ(ledger.entries.at(repeated_key).first_message, "first message");

    FailureLedger::Key distinct_key{1, 14, FailureReason::KinematicallyForbidden};
    ASSERT_EQ(ledger.entries.count(distinct_key), 1u);
    EXPECT_EQ(ledger.entries.at(distinct_key).count, 1u);
    EXPECT_EQ(ledger.entries.at(distinct_key).first_message, "other reason");

    ledger.Clear();
    EXPECT_TRUE(ledger.entries.empty());
}

TEST(FailureLedgerUnit, KeepsFirstExemplarWhenEmpty) {
    FailureLedger ledger;
    ledger.Record(1, 14, FailureReason::KinematicallyForbidden, "");
    ledger.Record(1, 14, FailureReason::KinematicallyForbidden, "later failure");

    FailureLedger::Key key{1, 14, FailureReason::KinematicallyForbidden};
    ASSERT_EQ(ledger.entries.size(), 1u);
    EXPECT_EQ(ledger.entries.at(key).count, 2u);
    EXPECT_TRUE(ledger.entries.at(key).first_message.empty());
}

TEST(InjectorHardening, UntaggedFailureStaysUnspecified) {
    std::shared_ptr<DetectorModel> detector_model = std::make_shared<DetectorModel>();
    std::shared_ptr<SIREN_random> random = std::make_shared<SIREN_random>(1234);
    Injector injector(1, detector_model,
        MakeAlwaysFailingPrimaryProcess(FailureReason::Unspecified), random);

    EXPECT_TRUE(injector.GenerateEvent().tree.empty());
    int primary_pdg = static_cast<int>(ParticleType::NuMu);
    FailureLedger::Key key{0, primary_pdg, FailureReason::Unspecified};
    ASSERT_EQ(injector.GetFailureLedger().entries.count(key), 1u);
    EXPECT_EQ(injector.GetLastFailureMessage(), "forced no targets");
}

TEST(InjectorHardening, PrimaryFailureRecordsLedgerAndPartialTree) {
    std::shared_ptr<DetectorModel> detector_model = std::make_shared<DetectorModel>();
    std::shared_ptr<SIREN_random> random = std::make_shared<SIREN_random>(1234);
    std::shared_ptr<PrimaryInjectionProcess> process = MakeAlwaysFailingPrimaryProcess();

    Injector injector(1, detector_model, process, random);

    siren::dataclasses::InteractionTree tree = injector.GenerateEvent();
    EXPECT_TRUE(tree.tree.empty());

    FailureLedger const & ledger = injector.GetFailureLedger();
    EXPECT_EQ(ledger.entries.size(), 1u);

    int primary_pdg = static_cast<int>(ParticleType::NuMu);
    FailureLedger::Key key{0, primary_pdg, FailureReason::NoTargetsOnPath};
    ASSERT_EQ(ledger.entries.count(key), 1u);
    EXPECT_EQ(ledger.entries.at(key).count, 1u);
    EXPECT_NE(ledger.entries.at(key).first_message.find("forced"), std::string::npos);

    EXPECT_GE(injector.GetLastFailedTree().tree.size(), 1u);

    injector.ResetInjectedEvents();
    EXPECT_TRUE(injector.GetFailureLedger().entries.empty());
}

TEST(InjectorRunPlan, PlanOfAttemptsEndsAfterThePlannedAttempts) {
    std::shared_ptr<DetectorModel> detector_model = std::make_shared<DetectorModel>();
    std::shared_ptr<SIREN_random> random = std::make_shared<SIREN_random>(1234);
    Injector injector(2, detector_model, MakeAlwaysFailingPrimaryProcess(), random);

    // The divisor of a plan of attempts is known before the first attempt.
    EXPECT_EQ(injector.TotalAttempts(), 2u);
    EXPECT_TRUE(injector);
    injector.GenerateEvent();
    injector.GenerateEvent();
    EXPECT_TRUE(injector.Finished());
    EXPECT_FALSE(injector);
    EXPECT_EQ(injector.Progress().attempts, 2u);
    EXPECT_EQ(injector.Progress().failures, 2u);
    EXPECT_EQ(injector.TotalAttempts(), 2u);
    EXPECT_THROW(injector.GenerateEvent(), std::runtime_error);
}

TEST(InjectorRunPlan, PlanOfEventsHasNoDivisorUntilComplete) {
    std::shared_ptr<DetectorModel> detector_model = std::make_shared<DetectorModel>();
    std::shared_ptr<SIREN_random> random = std::make_shared<SIREN_random>(1234);
    // Every attempt fails, so the run ends at the limit of three attempts.
    Injector injector(RunPlan::Events(1, 3), detector_model, MakeAlwaysFailingPrimaryProcess(), random);
    for(int i = 0; i < 3; ++i) {
        EXPECT_FALSE(injector.Finished());
        EXPECT_THROW(injector.TotalAttempts(), std::runtime_error);
        injector.GenerateEvent();
    }
    EXPECT_TRUE(injector.Finished());
    EXPECT_EQ(injector.TotalAttempts(), 3u);
    EXPECT_THROW(injector.GenerateEvent(), std::runtime_error);
}

TEST(InjectorRunPlan, PlanOfEventsNeedsALimitAtLeastAsLarge) {
    EXPECT_THROW(RunPlan::Events(0, 1), std::invalid_argument);
    EXPECT_THROW(RunPlan::Events(2, 1), std::invalid_argument);
    EXPECT_EQ(RunPlan::Events(2, 2).AttemptLimit(), 2u);
    EXPECT_EQ(RunPlan(5).AttemptLimit(), 5u);
}

TEST(InjectorRunPlan, PlanKeepsItsKindThroughAnArchive) {
    for(RunPlan const & written : {RunPlan::Events(5, 20), RunPlan::Attempts(7)}) {
        std::stringstream stream;
        {
            cereal::JSONOutputArchive archive(stream);
            archive(written);
        }
        cereal::JSONInputArchive archive(stream);
        RunPlan read;
        archive(read);
        EXPECT_EQ(read, written);
        EXPECT_EQ(read.CountsEvents(), written.CountsEvents());
    }
}

TEST(InjectorRunPlan, ResetStartsANewRunOfTheSameInjector) {
    std::shared_ptr<DetectorModel> detector_model = std::make_shared<DetectorModel>();
    std::shared_ptr<SIREN_random> random = std::make_shared<SIREN_random>(1234);
    Injector injector(2, detector_model, MakeAlwaysFailingPrimaryProcess(), random);
    std::uint64_t const id = injector.RunID();
    EXPECT_NE(id, 0u);
    EXPECT_EQ(injector.RunIndex(), 0u);

    // A run is recorded when it made no attempt, or was saved or weighted.
    EXPECT_TRUE(injector.RunRecorded());
    injector.GenerateEvent();
    EXPECT_FALSE(injector.RunRecorded());
    injector.MarkWeighted();
    EXPECT_TRUE(injector.RunRecorded());

    injector.Reset(RunPlan::Events(1, 4), false);
    EXPECT_EQ(injector.RunID(), id);
    EXPECT_EQ(injector.RunIndex(), 1u);
    EXPECT_EQ(injector.Plan(), RunPlan::Events(1, 4));
    EXPECT_EQ(injector.Progress().attempts, 0u);
    EXPECT_TRUE(injector.GetFailureLedger().entries.empty());
    injector.GenerateEvent();
    EXPECT_FALSE(injector.RunRecorded());
}

TEST(InjectorRunPlan, InjectorsWithOneSeedHaveDifferentRunIdentifiers) {
    std::shared_ptr<DetectorModel> detector_model = std::make_shared<DetectorModel>();
    Injector first(1, detector_model, std::make_shared<SIREN_random>(7));
    Injector second(1, detector_model, std::make_shared<SIREN_random>(7));
    EXPECT_NE(first.RunID(), second.RunID());
}

TEST(InjectorRunPlan, ACopyIsANewInjectorAndAMoveIsTheSame) {
    std::shared_ptr<DetectorModel> detector_model = std::make_shared<DetectorModel>();
    Injector injector(4, detector_model, MakeAlwaysFailingPrimaryProcess(), std::make_shared<SIREN_random>(3));
    injector.Reset(4, false);
    std::uint64_t const id = injector.RunID();

    Injector copy(injector);
    EXPECT_NE(copy.RunID(), id);
    EXPECT_EQ(copy.RunIndex(), 0u);
    EXPECT_EQ(copy.Plan(), injector.Plan());
    Injector assigned(1, detector_model, std::make_shared<SIREN_random>(3));
    std::uint64_t const assigned_id = assigned.RunID();
    assigned = injector;
    EXPECT_NE(assigned.RunID(), id);
    EXPECT_NE(assigned.RunID(), assigned_id);

    Injector moved(std::move(injector));
    EXPECT_EQ(moved.RunID(), id);
    EXPECT_EQ(moved.RunIndex(), 1u);
}

TEST(InjectorRunPlan, RenewRunIDOnlyBeforeTheFirstAttempt) {
    std::shared_ptr<DetectorModel> detector_model = std::make_shared<DetectorModel>();
    Injector injector(2, detector_model, MakeAlwaysFailingPrimaryProcess(), std::make_shared<SIREN_random>(5));
    std::uint64_t const id = injector.RunID();
    injector.Reset(2, false);
    injector.RenewRunID();
    EXPECT_NE(injector.RunID(), id);
    EXPECT_EQ(injector.RunIndex(), 0u);
    injector.GenerateEvent();
    EXPECT_THROW(injector.RenewRunID(), std::logic_error);
}

// The warning about an unfinished plan of attempts is given once per run, and
// a save before the first attempt stores a configuration without a warning.
TEST(InjectorRunPlan, UnfinishedPlanOfAttemptsIsClaimedOncePerRun) {
    std::shared_ptr<DetectorModel> detector_model = std::make_shared<DetectorModel>();
    Injector injector(3, detector_model, MakeAlwaysFailingPrimaryProcess(), std::make_shared<SIREN_random>(9));
    EXPECT_FALSE(injector.ClaimUnfinishedRunWarning(true));
    injector.GenerateEvent();
    EXPECT_NE(injector.UnfinishedRunWarning().find("as if all 3 attempts had been made"), std::string::npos);
    EXPECT_TRUE(injector.ClaimUnfinishedRunWarning(false));
    EXPECT_FALSE(injector.ClaimUnfinishedRunWarning(true));
    injector.Reset(3, false);
    injector.GenerateEvent();
    EXPECT_TRUE(injector.ClaimUnfinishedRunWarning(true));
    injector.GenerateEvent();
    injector.GenerateEvent();
    injector.Reset(3, false);
    for(int i = 0; i < 3; ++i)
        injector.GenerateEvent();
    EXPECT_FALSE(injector.ClaimUnfinishedRunWarning(false));

    // A plan of events is not weighted before it is complete: no warning.
    injector.Reset(RunPlan::Events(1, 2), false);
    injector.GenerateEvent();
    EXPECT_FALSE(injector.ClaimUnfinishedRunWarning(false));
}

// A save or a weight records a plan of events only when its divisor is known.
TEST(InjectorRunPlan, PlanOfEventsIsRecordedOnlyWhenComplete) {
    std::shared_ptr<DetectorModel> detector_model = std::make_shared<DetectorModel>();
    Injector injector(RunPlan::Events(1, 2), detector_model, MakeAlwaysFailingPrimaryProcess(),
                      std::make_shared<SIREN_random>(11));
    injector.GenerateEvent();
    injector.MarkSaved();
    injector.MarkWeighted();
    EXPECT_FALSE(injector.RunRecorded());
    injector.GenerateEvent();
    EXPECT_TRUE(injector.Finished());
    injector.MarkSaved();
    EXPECT_TRUE(injector.RunRecorded());
}

// An archive of version 1, as main wrote it: a count of attempts and no run
// number. It loads as a plan of attempts with the progress it stored.
TEST(InjectorArchive, VersionOneLoadsAsAPlanOfAttempts) {
    using siren::distributions::PointSourcePositionDistribution;
    std::shared_ptr<DetectorModel> detector_model = std::make_shared<DetectorModel>();
    std::shared_ptr<SIREN_random> random = std::make_shared<SIREN_random>(13);
    ParticleType primary = ParticleType::NuMu;
    std::vector<std::shared_ptr<CrossSection>> cross_sections = {std::make_shared<DummyCrossSection>()};
    auto process = std::make_shared<PrimaryInjectionProcess>(
        primary, std::make_shared<InteractionCollection>(primary, cross_sections));
    process->AddPrimaryInjectionDistribution(
        std::make_shared<PointSourcePositionDistribution>(siren::math::Vector3D(0, 0, 0), 100.0));
    std::vector<std::shared_ptr<SecondaryInjectionProcess>> secondaries;

    std::string const path = ::testing::TempDir() + "injector-archive-version-1";
    {
        std::ofstream os(path, std::ios::binary);
        cereal::BinaryOutputArchive archive(os);
        std::uint32_t const magic = 0x53494E4A;  // "SINJ"
        std::uint32_t const version = 1;
        unsigned int const events_to_inject = 10, attempts = 4, events = 3, failures = 1;
        archive(magic, version);
        archive(events_to_inject, attempts, events, failures, detector_model, random,
                process, secondaries);
    }
    Injector injector(1, detector_model, std::make_shared<SIREN_random>(13));
    injector.LoadInjector(path);
    std::remove(path.c_str());
    EXPECT_EQ(injector.Plan(), RunPlan::Attempts(10));
    EXPECT_EQ(injector.Progress().attempts, 4u);
    EXPECT_EQ(injector.Progress().events, 3u);
    EXPECT_EQ(injector.Progress().failures, 1u);
    EXPECT_NE(injector.RunID(), 0u);
    EXPECT_TRUE(injector.RunRecorded());
}
