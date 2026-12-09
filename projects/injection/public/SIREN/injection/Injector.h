#pragma once
#ifndef SIREN_Injector_H
#define SIREN_Injector_H

#include <map>                                             // for map
#include <set>                                             // for set
#include <tuple>
#include <string>
#include <memory>
#include <optional>
#include <vector>                                          // for vector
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
namespace siren { namespace injection { class MultiChannelPhaseSpace; } }
namespace siren { namespace injection { class PhysicalProcess; } }
namespace siren { namespace math { class Vector3D; } }
namespace siren { namespace utilities { class SIREN_random; } }

namespace siren {
namespace injection {

class Injector {
friend cereal::access;
public:
    virtual ~Injector() {};
    // Replace the attempt limit for one generation run; an empty value
    // restores the configured limit.
    void SetRunAttemptLimit(std::optional<unsigned int> limit) { run_attempt_limit = limit; }
protected:
    // Counters of this injector. An attempt is one call of GenerateEvent. An
    // event is an attempt that returned a tree. A failure is an attempt that
    // returned an empty tree. So attempts = events + failures.
    unsigned int attempt_limit = 0; // GenerateEvent throws once attempts reaches this
    std::optional<unsigned int> run_attempt_limit; // replaces attempt_limit while set
    unsigned int attempts = 0;
    unsigned int events = 0;
    unsigned int failures = 0;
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
                                 siren::injection::PhysicalProcess const & process) const;
public:
    // Constructors
    // Loads an injector archive. An archive that stores RNG state continues
    // that stream; `random` is used only for archives written before then.
    Injector(unsigned int attempt_limit, std::string filename, std::shared_ptr<siren::utilities::SIREN_random> random);
    Injector(unsigned int attempt_limit, std::shared_ptr<siren::detector::DetectorModel> detector_model, std::shared_ptr<siren::utilities::SIREN_random> random);
    Injector(unsigned int attempt_limit, std::shared_ptr<siren::detector::DetectorModel> detector_model, std::shared_ptr<injection::PrimaryInjectionProcess> primary_process, std::shared_ptr<siren::utilities::SIREN_random> random);
    Injector(unsigned int attempt_limit, std::shared_ptr<siren::detector::DetectorModel> detector_model, std::shared_ptr<injection::PrimaryInjectionProcess> primary_process, std::vector<std::shared_ptr<injection::SecondaryInjectionProcess>> secondary_processes, std::shared_ptr<siren::utilities::SIREN_random> random);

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
    virtual void SampleCrossSection(siren::dataclasses::InteractionRecord & record) const;
    virtual void SampleCrossSection(siren::dataclasses::InteractionRecord & record,
                                    std::shared_ptr<siren::interactions::InteractionCollection> interactions) const;

    // Select one concrete (interaction model, signature) entry proportional
    // to its rate. Sets record.signature and record.target_mass and returns
    // the selected model for exact downstream dispatch.
    virtual std::shared_ptr<siren::interactions::Interaction> SelectChannel(
        siren::dataclasses::InteractionRecord & record,
        std::shared_ptr<siren::interactions::InteractionCollection> interactions) const;

    // Sample from the concrete model returned by SelectChannel. Used as the
    // fallback when no PhaseSpaceChannel is registered for the signature.
    virtual void SampleMatchingFinalState(
        siren::dataclasses::InteractionRecord & record,
        std::shared_ptr<siren::interactions::Interaction> selected_interaction) const;

    siren::dataclasses::InteractionRecord SampleSecondaryProcess(siren::dataclasses::SecondaryDistributionRecord & secondary_record) const;
    siren::dataclasses::InteractionTree GenerateEvent();
    virtual std::string Name() const;
    virtual double SecondaryGenerationProbability(std::shared_ptr<siren::dataclasses::InteractionTreeDatum> const & datum) const;
    virtual double SecondaryGenerationProbability(std::shared_ptr<siren::dataclasses::InteractionTreeDatum> const & datum, std::shared_ptr<siren::injection::SecondaryInjectionProcess> process) const;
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
    unsigned int Attempts() const { return attempts; }
    unsigned int Events() const { return events; }
    unsigned int Failures() const { return failures; }
    unsigned int AttemptLimit() const { return attempt_limit; }
    // Deprecated names of the four counters above.
    unsigned int InjectionAttempts() const { return attempts; }
    unsigned int InjectedEvents() const { return events; }
    unsigned int FailedEvents() const { return failures; }
    unsigned int EventsToInject() const { return attempt_limit; }
    unsigned int UnregisteredSecondaryCount() const;
    std::string GetLastFailureMessage() const;
    siren::dataclasses::InteractionTree const & GetLastFailedTree() const;
    FailureLedger const & GetFailureLedger() const;
    // Set the counters and the failure record to zero. The first form also
    // sets a new attempt limit.
    void ResetCounters(unsigned int attempt_limit);
    void ResetCounters();
    // Deprecated names of ResetCounters.
    void ResetInjectedEvents(unsigned int attempt_limit) { ResetCounters(attempt_limit); }
    void ResetInjectedEvents() { ResetCounters(); }

    // True while another attempt is allowed.
    operator bool() const;
    void SaveInjector(std::string const & filename) const;
    void LoadInjector(std::string const & filename);

    template<typename Archive>
    void save(Archive & archive, std::uint32_t const version) const {
        if (stopping_condition) {
            throw std::runtime_error(
                "Injector archives cannot preserve a stopping-condition callback");
        }
        if(version <= 2) {
            archive(::cereal::make_nvp("EventsToInject", attempt_limit));
            archive(::cereal::make_nvp("InjectionAttempts", attempts));
            archive(::cereal::make_nvp("InjectedEvents", events));
            if(version >= 1) {
                archive(::cereal::make_nvp("FailedEvents", failures));
            }
            archive(::cereal::make_nvp("DetectorModel", detector_model));
            if(version >= 1) {
                archive(::cereal::make_nvp("SIRENRandom", random));
            }
            archive(::cereal::make_nvp("PrimaryProcess", primary_process));
            archive(::cereal::make_nvp("SecondaryProcesses", secondary_processes));
            if(version >= 2) archive(::cereal::make_nvp("SecondaryExpansion", secondary_expansion_));
        } else {
            throw std::runtime_error("Injector only supports version <= 2!");
        }
    }

    // Rebuilds processes through SetPrimaryProcess/AddSecondaryProcess, so an
    // incompatible archive raises AddProcessFailure.
    template<typename Archive>
    void load(Archive & archive, std::uint32_t const version) {
        if(version <= 2) {
            std::shared_ptr<injection::PrimaryInjectionProcess> _primary_process;
            std::vector<std::shared_ptr<injection::SecondaryInjectionProcess>> _secondary_processes;

            archive(::cereal::make_nvp("EventsToInject", attempt_limit));
            archive(::cereal::make_nvp("InjectionAttempts", attempts));
            archive(::cereal::make_nvp("InjectedEvents", events));
            // Version 0 archives have no failed-event count or RNG state;
            // LoadInjector then keeps the caller's engine.
            if(version >= 1) {
                archive(::cereal::make_nvp("FailedEvents", failures));
            }
            archive(::cereal::make_nvp("DetectorModel", detector_model));
            if(version >= 1) {
                archive(::cereal::make_nvp("SIRENRandom", random));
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
        } else {
            throw std::runtime_error("Injector only supports version <= 2!");
        }
    }
};

} // namespace injection
} // namespace siren

CEREAL_CLASS_VERSION(siren::injection::Injector, 2);

#endif // SIREN_Injector_H
