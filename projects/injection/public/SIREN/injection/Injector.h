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

// The plan of a run, fixed when the run starts. A plan of attempts makes
// exactly attempt_limit attempts. A plan of events makes attempts until
// `events` events exist, or until attempt_limit attempts were made. An attempt
// is one call of GenerateEvent; an event is an attempt that returned a tree.
struct RunPlan {
    enum class Kind : std::uint32_t { Attempts = 0, Events = 1 };
    Kind kind = Kind::Attempts;
    unsigned int attempt_limit = 0;  // the attempts after which the run is complete in any case
    unsigned int events = 0;         // the events of a plan of events; 0 for a plan of attempts

    RunPlan() = default;
    // A bare number is a plan of that many attempts.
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

// The run number of an injector, written into the header of each tree. id is
// drawn from the entropy source of the operating system, not from the seeded
// stream, so that two injectors with the same seed differ; zero is kept for
// trees that no injector made. index counts the resets of the injector.
// A copy of an injector is a new injector: it draws a new id and starts at
// index 0. An archive restores both numbers, because it restores the same
// injector; a move keeps them.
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

// What happened to the present run, cleared by each reset. saved and weighted
// are set only when the number of attempts that divides the weights is known:
// for a plan of attempts at any time, for a plan of events once it is complete.
// unfinished_warned records that the warning about an unfinished plan of
// attempts was given. The flags are atomic because a weighter may run in
// several threads; a copy takes their values.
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
    // A copy draws a new run number (see RunNumber); a move keeps it.
    Injector(Injector const &) = default;
    Injector & operator=(Injector const &) = default;
    Injector(Injector &&) = default;
    Injector & operator=(Injector &&) = default;
protected:
    RunPlan plan_;
    RunProgress progress_;
    RunNumber run_number_;
    mutable RunRecord run_record_;
    // Secondaries with no secondary process, which are left unsimulated.
    unsigned int unregistered_secondary_count_ = 0;
    FailureLedger failure_ledger_;
    std::string last_failure_message_;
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
    // Constructors. The first argument is the plan of the first run; a bare
    // number is a plan of that many attempts.
    // Loads an injector archive, which holds its own plan; `plan` is unused.
    // `random` is used only for a version-0 archive, which stores no RNG state.
    Injector(RunPlan plan, std::string filename, std::shared_ptr<siren::utilities::SIREN_random> random);
    Injector(RunPlan plan, std::shared_ptr<siren::detector::DetectorModel> detector_model, std::shared_ptr<siren::utilities::SIREN_random> random);
    Injector(RunPlan plan, std::shared_ptr<siren::detector::DetectorModel> detector_model, std::shared_ptr<injection::PrimaryInjectionProcess> primary_process, std::shared_ptr<siren::utilities::SIREN_random> random);
    Injector(RunPlan plan, std::shared_ptr<siren::detector::DetectorModel> detector_model, std::shared_ptr<injection::PrimaryInjectionProcess> primary_process, std::vector<std::shared_ptr<injection::SecondaryInjectionProcess>> secondary_processes, std::shared_ptr<siren::utilities::SIREN_random> random);

    void SetStoppingCondition(std::function<bool(siren::dataclasses::InteractionTree const &, std::shared_ptr<siren::dataclasses::InteractionTreeDatum>, size_t)> f_in) {stopping_condition = f_in;}
    std::function<bool(siren::dataclasses::InteractionTree const &, std::shared_ptr<siren::dataclasses::InteractionTreeDatum>, size_t)> GetStoppingCondition() {return stopping_condition;}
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
    // Makes one attempt and returns its tree, or an empty tree when the
    // attempt failed. Throws when the run is complete.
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

    // The run. The weight of an event divides by the total number of attempts
    // of its run, so a weight never changes once it is computed.
    RunPlan const & Plan() const { return plan_; }
    RunProgress const & Progress() const { return progress_; }
    bool Finished() const;
    // The divisor of the weight: the planned attempts of a plan of attempts,
    // at any time, or the attempts made by a complete plan of events. Throws
    // for a plan of events that is not complete.
    unsigned int TotalAttempts() const;
    std::uint64_t RunID() const { return run_number_.id; }
    std::uint32_t RunIndex() const { return run_number_.index; }
    // Draws a new run identifier and sets the run index to zero, as for a
    // copy. For an injector restored from an archive whose sampling law is
    // changed before its run starts, so that its trees never share an
    // identifier with trees of the earlier law. Throws std::logic_error when
    // the run has made attempts.
    void RenewRunID();
    // Starts a new run with a new plan: the progress and the failure record
    // return to zero, the run index increases by one, and the random stream
    // continues. With warn, writes a warning to std::cerr when the run that
    // ends made attempts and was neither saved nor used by a weighter.
    void Reset(RunPlan const & plan, bool warn = true);
    // True when the present run made no attempt, or was saved or weighted
    // when its divisor was known.
    bool RunRecorded() const {
        return progress_.attempts == 0 or run_record_.saved or run_record_.weighted;
    }
    // Called after a weight that divides by TotalAttempts(), and after a save.
    void MarkWeighted() const;
    void MarkSaved() const;
    // A plan of attempts that is not complete is weighted as if all planned
    // attempts had been made. Returns true once per run when the run is such
    // a plan, so that the caller gives UnfinishedRunWarning(). A save of a run
    // that made no attempt stores a configuration and is not warned about.
    bool ClaimUnfinishedRunWarning(bool saving) const;
    std::string UnfinishedRunWarning() const;

    // The older names of the counts, kept for existing scripts. The counts
    // are those of the present run.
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

    // True while the run is not complete.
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
            // Versions 0 and 1 have a count of attempts as their plan and no
            // run number, so the loaded injector has a new run number.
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
        SetPrimaryProcess(_primary_process);
        for(auto secondary_process : _secondary_processes) {
            AddSecondaryProcess(secondary_process);
        }
        // The run read from a file is recorded in that file.
        run_record_.saved = true;
    }
};

} // namespace injection
} // namespace siren

CEREAL_CLASS_VERSION(siren::injection::RunPlan, 0);
CEREAL_CLASS_VERSION(siren::injection::RunProgress, 0);
CEREAL_CLASS_VERSION(siren::injection::Injector, 2);

#endif // SIREN_Injector_H
