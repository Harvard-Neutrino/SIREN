#pragma once
#ifndef SIREN_Injector_H
#define SIREN_Injector_H

#include <map>                                             // for map
#include <set>                                             // for set
#include <tuple>
#include <string>
#include <memory>
#include <vector>                                          // for vector
#include <atomic>
#include <cstdint>                                         // for uint32_t
#include <utility>
#include <stddef.h>                                        // for NULL
#include <stdexcept>                                       // for runtime_error
#include <functional>
#include <cereal/cereal.hpp>                               // for make_nvp

#include <cereal/cereal.hpp>
#include <cereal/access.hpp>
#include <cereal/archives/json.hpp>
#include <cereal/archives/binary.hpp>
#include <cereal/types/vector.hpp>
#include <cereal/types/array.hpp>
#include <cereal/types/set.hpp>
#include <cereal/types/memory.hpp>
#include <cereal/types/map.hpp>
#include <cereal/types/polymorphic.hpp>
#include <cereal/types/base_class.hpp>
#include <cereal/types/utility.hpp>

#include "SIREN/dataclasses/InteractionRecord.h"  // for Interactio...
#include "SIREN/dataclasses/InteractionTree.h"    // for Interactio...
#include "SIREN/dataclasses/Particle.h"           // for Particle
#include "SIREN/distributions/secondary/vertex/SecondaryVertexPositionDistribution.h" // for Secondary...
#include "SIREN/injection/FailureLedger.h"
#include "SIREN/injection/SecondaryExpansion.h"
#include "SIREN/interactions/pyDarkNewsCrossSection.h"

namespace siren { namespace interactions { class Interaction; } }
namespace siren { namespace interactions { class InteractionCollection; } }
namespace siren { namespace detector { class DetectorModel; } }
namespace siren { namespace distributions { class PrimaryInjectionDistribution; } }
namespace siren { namespace distributions { class VertexPositionDistribution; } }
namespace siren { namespace distributions { class SecondaryVertexPositionDistribution; } }
namespace siren { namespace geometry { class Geometry; } }
namespace siren { namespace injection { class PrimaryInjectionProcess; } }
namespace siren { namespace injection { class SecondaryInjectionProcess; } }
namespace siren { namespace injection { class InjectionProcess; } }
namespace siren { namespace math { class Vector3D; } }
namespace siren { namespace utilities { class SIREN_random; } }

namespace siren {
namespace injection {

// The plan of a run: attempt_limit attempts, or attempts until `events`
// events exist (at most attempt_limit). An event is an attempt that made a tree.
struct RunPlan {
    enum class Kind : std::uint32_t { Attempts = 0, Events = 1 };
    Kind kind = Kind::Attempts;
    unsigned int attempt_limit = 0;
    unsigned int events = 0;  // 0 for a plan of attempts

    RunPlan() = default;
    RunPlan(unsigned int attempts) : attempt_limit(attempts) {}
    static RunPlan Attempts(unsigned int attempts) { return RunPlan(attempts); }
    // Throws std::invalid_argument unless 0 < events <= max_attempts.
    static RunPlan Events(unsigned int events, unsigned int max_attempts);
    bool CountsEvents() const { return kind == Kind::Events; }
    unsigned int AttemptLimit() const { return attempt_limit; }
    bool operator==(RunPlan const & other) const {
        return kind == other.kind and attempt_limit == other.attempt_limit and events == other.events;
    }

    template<typename Archive>
    void serialize(Archive & archive, std::uint32_t const version) {
        if(version == 0) {
            archive(::cereal::make_nvp("Kind", kind));
            archive(::cereal::make_nvp("AttemptLimit", attempt_limit));
            archive(::cereal::make_nvp("Events", events));
        } else {
            throw std::runtime_error("RunPlan only supports version 0!");
        }
        if(CountsEvents() and (events == 0 or attempt_limit < events))
            throw std::runtime_error("RunPlan: a plan of events needs 0 < events <= attempt_limit");
    }
};

// The run number written into each tree. id comes from the operating system,
// not the seeded stream, so injectors with one seed differ; 0 marks trees no
// injector made. index counts resets. A copy draws a new id at index 0.
struct RunNumber {
    std::uint64_t id = NewID();
    std::uint32_t index = 0;

    RunNumber() = default;
    RunNumber(RunNumber const &) : id(NewID()), index(0) {}
    RunNumber & operator=(RunNumber const &) { id = NewID(); index = 0; return *this; }
    RunNumber(RunNumber &&) = default;
    RunNumber & operator=(RunNumber &&) = default;
    static std::uint64_t NewID();
};

// Whether the present run was saved or weighted once its divisor was known,
// and whether its unfinished-run warning was given. Atomic for threaded
// weighting.
struct RunRecord {
    std::atomic<bool> saved{false};
    std::atomic<bool> weighted{false};
    std::atomic<bool> unfinished_warned{false};

    RunRecord() = default;
    RunRecord(RunRecord const & other) { *this = other; }
    RunRecord & operator=(RunRecord const & other) {
        saved = other.saved.load();
        weighted = other.weighted.load();
        unfinished_warned = other.unfinished_warned.load();
        return *this;
    }
};

// What the present run has made: attempts = events + failures.
struct RunProgress {
    unsigned int attempts = 0;
    unsigned int events = 0;
    unsigned int failures = 0;
    // The run has reached its plan. Injector::Progress() works it out from
    // the plan; it is not archived.
    bool finished = false;

    bool operator==(RunProgress const & other) const {
        return attempts == other.attempts and events == other.events
            and failures == other.failures and finished == other.finished;
    }

    template<typename Archive>
    void serialize(Archive & archive, std::uint32_t const version) {
        if(version == 0) {
            archive(::cereal::make_nvp("Attempts", attempts));
            archive(::cereal::make_nvp("Events", events));
            archive(::cereal::make_nvp("Failures", failures));
        } else {
            throw std::runtime_error("RunProgress only supports version 0!");
        }
    }
};

class Injector {
friend cereal::access;
public:
    virtual ~Injector() {};
    Injector(Injector const &) = default;
    Injector & operator=(Injector const &) = default;
    Injector(Injector &&) = default;
    Injector & operator=(Injector &&) = default;
protected:
    RunPlan plan_;
    // The counters of the run. Read `finished` from Progress() or Finished().
    RunProgress progress_;
    RunNumber run_number_;
    mutable RunRecord run_record_;
    // Secondaries with no secondary process, which are left unsimulated.
    unsigned int unregistered_secondary_count_ = 0;
    FailureLedger failure_ledger_;
    std::string last_failure_message_;
    std::shared_ptr<SecondaryExpansion> secondary_expansion_;
    std::size_t stopping_condition_revision_ = 0;
    siren::dataclasses::InteractionTree last_failed_tree_;
    std::shared_ptr<siren::utilities::SIREN_random> random;
    std::shared_ptr<siren::detector::DetectorModel> detector_model;
    // Returns true when secondary i of datum should not be simulated. When
    // unset, no secondaries are simulated.
    std::function<bool(siren::dataclasses::InteractionTree const &,
        std::shared_ptr<siren::dataclasses::InteractionTreeDatum>, size_t)> stopping_condition;
    Injector();
private:
    std::shared_ptr<injection::PrimaryInjectionProcess> primary_process;
    std::shared_ptr<distributions::VertexPositionDistribution> primary_position_distribution;
    std::vector<std::shared_ptr<injection::SecondaryInjectionProcess>> secondary_processes;
    std::vector<std::shared_ptr<distributions::SecondaryVertexPositionDistribution>> secondary_position_distributions;
    std::map<siren::dataclasses::ParticleType,std::shared_ptr<siren::injection::SecondaryInjectionProcess>> secondary_process_map;
    std::map<siren::dataclasses::ParticleType,std::shared_ptr<distributions::SecondaryVertexPositionDistribution>> secondary_position_distribution_map;
    void SampleProcessFinalState(siren::dataclasses::InteractionRecord & record,
                                 siren::injection::InjectionProcess const & process) const;
public:
    // Loads an archive, which holds its own plan; `random` is used only for a
    // version-0 archive.
    Injector(RunPlan plan, std::string filename, std::shared_ptr<siren::utilities::SIREN_random> random);
    Injector(RunPlan plan, std::shared_ptr<siren::detector::DetectorModel> detector_model, std::shared_ptr<siren::utilities::SIREN_random> random);
    Injector(RunPlan plan, std::shared_ptr<siren::detector::DetectorModel> detector_model, std::shared_ptr<injection::PrimaryInjectionProcess> primary_process, std::shared_ptr<siren::utilities::SIREN_random> random);
    Injector(RunPlan plan, std::shared_ptr<siren::detector::DetectorModel> detector_model, std::shared_ptr<injection::PrimaryInjectionProcess> primary_process, std::vector<std::shared_ptr<injection::SecondaryInjectionProcess>> secondary_processes, std::shared_ptr<siren::utilities::SIREN_random> random);

    void SetStoppingCondition(std::function<bool(siren::dataclasses::InteractionTree const &, std::shared_ptr<siren::dataclasses::InteractionTreeDatum>, size_t)> f_in) {
        secondary_expansion_.reset();
        stopping_condition = std::move(f_in);
        ++stopping_condition_revision_;
    }
    void SetSecondaryExpansion(std::shared_ptr<SecondaryExpansion> rules) {
        stopping_condition = {};
        secondary_expansion_ = std::move(rules);
        ++stopping_condition_revision_;
    }
    bool HasStoppingCondition() const { return bool(stopping_condition); }
    // An archive cannot hold the stopping callback: take it out before and put
    // it back after. SecondaryExpansion rules are archived and stay in place.
    std::function<bool(siren::dataclasses::InteractionTree const &, std::shared_ptr<siren::dataclasses::InteractionTreeDatum>, size_t)> TakeStoppingCallback() {
        auto callback = std::move(stopping_condition);
        stopping_condition = {};
        return callback;
    }
    void PutStoppingCallback(std::function<bool(siren::dataclasses::InteractionTree const &, std::shared_ptr<siren::dataclasses::InteractionTreeDatum>, size_t)> callback) {
        stopping_condition = std::move(callback);
    }
    std::size_t GetStoppingConditionRevision() const { return stopping_condition_revision_; }
    std::shared_ptr<SecondaryExpansion> GetSecondaryExpansion() const { return secondary_expansion_; }
    std::function<bool(siren::dataclasses::InteractionTree const &, std::shared_ptr<siren::dataclasses::InteractionTreeDatum>, size_t)> GetStoppingCondition() {
        if (secondary_expansion_) {
            auto rules = secondary_expansion_;
            return [rules](siren::dataclasses::InteractionTree const & tree,
                std::shared_ptr<siren::dataclasses::InteractionTreeDatum> parent, size_t index) {
                return rules->ShouldStop(tree, parent, index);
            };
        }
        if (stopping_condition) return stopping_condition;
        return [](siren::dataclasses::InteractionTree const &,
                  std::shared_ptr<siren::dataclasses::InteractionTreeDatum>, size_t) { return true; };
    }
    std::shared_ptr<distributions::VertexPositionDistribution> FindPrimaryVertexDistribution(std::shared_ptr<siren::injection::PrimaryInjectionProcess> process);
    std::shared_ptr<distributions::SecondaryVertexPositionDistribution> FindSecondaryVertexDistribution(std::shared_ptr<siren::injection::SecondaryInjectionProcess> process);
    void SetPrimaryProcess(std::shared_ptr<siren::injection::PrimaryInjectionProcess> primary);
    std::shared_ptr<siren::injection::PrimaryInjectionProcess> GetPrimaryProcess() {return primary_process;}
    std::vector<std::shared_ptr<siren::injection::SecondaryInjectionProcess>> GetSecondaryProcesses() {return secondary_processes;}
    std::map<siren::dataclasses::ParticleType,std::shared_ptr<siren::injection::SecondaryInjectionProcess>> GetSecondaryProcessMap() {return secondary_process_map;}
    void AddSecondaryProcess(std::shared_ptr<siren::injection::SecondaryInjectionProcess> secondary);
    void SetSecondaryProcesses(std::vector<std::shared_ptr<siren::injection::SecondaryInjectionProcess>> secondary_processes);
    virtual siren::dataclasses::InteractionRecord NewRecord() const; // set primary type from primary process;
    void SetRandom(std::shared_ptr<siren::utilities::SIREN_random> random);
    std::shared_ptr<siren::utilities::SIREN_random> GetRandom() const;

    // Draws one candidate (interaction model and signature) in proportion to
    // its interaction density, sets record.signature and record.target_mass,
    // and returns the candidate's model. Only the signatures that the process
    // generates are candidates.
    virtual std::shared_ptr<siren::interactions::Interaction> SelectCandidate(
        siren::dataclasses::InteractionRecord & record,
        InjectionProcess const & process) const;

    // Samples the final state from the interaction model, for signatures
    // without a FinalStateProposal.
    virtual void SampleFinalStateFromModel(
        siren::dataclasses::InteractionRecord & record,
        std::shared_ptr<siren::interactions::Interaction> selected_interaction) const;

    siren::dataclasses::InteractionRecord SampleSecondaryProcess(siren::dataclasses::SecondaryDistributionRecord & secondary_record) const;
    // Returns an empty tree for a failed attempt.
    siren::dataclasses::InteractionTree GenerateEvent();
    virtual std::string Name() const;
    virtual double SecondaryGenerationProbability(std::shared_ptr<siren::dataclasses::InteractionTreeDatum> const & datum) const;
    virtual double SecondaryGenerationProbability(std::shared_ptr<siren::dataclasses::InteractionTreeDatum> const & datum, std::shared_ptr<siren::injection::SecondaryInjectionProcess> process) const;
    // Returns the generation density of an event, a vertex or a record, with
    // the final-state factor in the convention of the proposal. Without a
    // process argument the primary process is used, and the density of an
    // event includes the factor TotalAttempts() of its run.
    virtual double GenerationProbability(siren::dataclasses::InteractionTree const & tree) const;
    virtual double GenerationProbability(std::shared_ptr<siren::dataclasses::InteractionTreeDatum> const & datum, std::shared_ptr<siren::injection::PrimaryInjectionProcess> process = NULL) const;
    virtual double GenerationProbability(siren::dataclasses::InteractionRecord const & record, std::shared_ptr<siren::injection::PrimaryInjectionProcess> process = NULL) const;
    virtual std::set<std::vector<std::string>> DensityVariables() const;
    virtual std::tuple<siren::math::Vector3D, siren::math::Vector3D> PrimaryInjectionBounds(siren::dataclasses::InteractionRecord const & interaction) const;
    virtual std::tuple<siren::math::Vector3D, siren::math::Vector3D> SecondaryInjectionBounds(siren::dataclasses::InteractionRecord const & interaction) const;
    virtual std::vector<std::shared_ptr<siren::distributions::PrimaryInjectionDistribution>> GetPrimaryInjectionDistributions() const;
    virtual std::shared_ptr<siren::detector::DetectorModel> GetDetectorModel() const;
    virtual void SetDetectorModel(std::shared_ptr<siren::detector::DetectorModel> detector_model);
    virtual std::shared_ptr<siren::interactions::InteractionCollection> GetInteractions() const;

    RunPlan const & Plan() const { return plan_; }
    // The counters of the run, with `finished` from the plan.
    RunProgress Progress() const {
        RunProgress progress = progress_;
        progress.finished = Finished();
        return progress;
    }
    bool Finished() const;
    // The generation densities, cross sections and decay widths of this
    // injector that state no unit, by name. SIREN takes their values as given.
    // Throws ConfigurationError for a stated unit that SIREN does not work in
    // (see utilities/Unit.h).
    std::vector<std::string> UnstatedUnits() const;
    // The divisor of the weight. Throws for an incomplete plan of events.
    unsigned int TotalAttempts() const;
    std::uint64_t RunID() const { return run_number_.id; }
    std::uint32_t RunIndex() const { return run_number_.index; }
    // Draws a new run id at index 0, for a loaded injector whose sampling
    // changes before its run starts. Throws once the run has made attempts.
    void RenewRunID();
    // Starts a new run; the run index increases and the random stream
    // continues. With warn, warns about a run that was neither saved nor weighted.
    void Reset(RunPlan const & plan, bool warn = true);
    bool RunRecorded() const {
        return progress_.attempts == 0 or run_record_.saved or run_record_.weighted;
    }
    void MarkWeighted() const;
    void MarkSaved() const;
    // True once per run for an unfinished plan of attempts, which is weighted
    // as if complete; the caller then gives UnfinishedRunWarning().
    bool ClaimUnfinishedRunWarning(bool saving) const;
    std::string UnfinishedRunWarning() const;

    // Older names of the counts of the present run.
    unsigned int InjectedEvents() const { return progress_.events; }
    unsigned int InjectionAttempts() const { return progress_.attempts; }
    unsigned int FailedEvents() const { return progress_.failures; }
    unsigned int EventsToInject() const { return plan_.AttemptLimit(); }
    void ResetInjectedEvents(unsigned int attempts) { Reset(RunPlan::Attempts(attempts)); }
    void ResetInjectedEvents() { Reset(plan_); }

    unsigned int UnregisteredSecondaryCount() const;
    std::string GetLastFailureMessage() const;
    siren::dataclasses::InteractionTree const & GetLastFailedTree() const;
    FailureLedger const & GetFailureLedger() const;

    operator bool() const { return not Finished(); }
    void SaveInjector(std::string const & filename) const;
    void LoadInjector(std::string const & filename);

    template<typename Archive>
    void save(Archive & archive, std::uint32_t const version) const {
        if (stopping_condition) {
            throw std::runtime_error(
                "Injector archives cannot preserve a stopping-condition callback");
        }
        if(version == 2) {
            archive(::cereal::make_nvp("RunPlan", plan_));
            archive(::cereal::make_nvp("RunProgress", progress_));
            archive(::cereal::make_nvp("RunID", run_number_.id));
            archive(::cereal::make_nvp("RunIndex", run_number_.index));
            archive(::cereal::make_nvp("DetectorModel", detector_model));
            archive(::cereal::make_nvp("SIRENRandom", random));
            archive(::cereal::make_nvp("PrimaryProcess", primary_process));
            archive(::cereal::make_nvp("SecondaryProcesses", secondary_processes));
            archive(::cereal::make_nvp("SecondaryExpansion", secondary_expansion_));
        } else {
            throw std::runtime_error("Injector only saves version 2!");
        }
    }

    // Throws AddProcessFailure if the archived processes are incompatible.
    template<typename Archive>
    void load(Archive & archive, std::uint32_t const version) {
        std::shared_ptr<injection::PrimaryInjectionProcess> _primary_process;
        std::vector<std::shared_ptr<injection::SecondaryInjectionProcess>> _secondary_processes;
        if(version == 2) {
            archive(::cereal::make_nvp("RunPlan", plan_));
            archive(::cereal::make_nvp("RunProgress", progress_));
            archive(::cereal::make_nvp("RunID", run_number_.id));
            archive(::cereal::make_nvp("RunIndex", run_number_.index));
            archive(::cereal::make_nvp("DetectorModel", detector_model));
            archive(::cereal::make_nvp("SIRENRandom", random));
        } else if(version <= 1) {
            // A plan of attempts, with a new run number.
            unsigned int attempt_limit = 0;
            archive(::cereal::make_nvp("EventsToInject", attempt_limit));
            plan_ = RunPlan::Attempts(attempt_limit);
            archive(::cereal::make_nvp("InjectionAttempts", progress_.attempts));
            archive(::cereal::make_nvp("InjectedEvents", progress_.events));
            progress_.failures = progress_.attempts - progress_.events;
            // Version 0 has no failed-event count and no RNG state.
            if(version >= 1) {
                archive(::cereal::make_nvp("FailedEvents", progress_.failures));
            }
            archive(::cereal::make_nvp("DetectorModel", detector_model));
            if(version >= 1) {
                archive(::cereal::make_nvp("SIRENRandom", random));
            }
        } else {
            throw std::runtime_error("Injector only supports version <= 2!");
        }
        archive(::cereal::make_nvp("PrimaryProcess", _primary_process));
        archive(::cereal::make_nvp("SecondaryProcesses", _secondary_processes));
        secondary_expansion_.reset();
        if(version >= 2)
            archive(::cereal::make_nvp("SecondaryExpansion", secondary_expansion_));
        stopping_condition = {};
        ++stopping_condition_revision_;
        SetPrimaryProcess(_primary_process);
        SetSecondaryProcesses(_secondary_processes);
        run_record_.saved = true;
    }
};

} // namespace injection
} // namespace siren

CEREAL_CLASS_VERSION(siren::injection::RunPlan, 0);
CEREAL_CLASS_VERSION(siren::injection::RunProgress, 0);
CEREAL_CLASS_VERSION(siren::injection::Injector, 2);

#endif // SIREN_Injector_H
