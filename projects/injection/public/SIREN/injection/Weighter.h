#pragma once
#ifndef SIREN_Weighter_H
#define SIREN_Weighter_H

#include <map>                                           // for map
#include <optional>
#include <string>                                        // for string
#include <tuple>
#include <memory>                                        // for shared_ptr
#include <vector>                                        // for vector

#include <cereal/cereal.hpp>
#include <cereal/access.hpp>
#include <cereal/archives/json.hpp>
#include <cereal/archives/binary.hpp>
#include <cereal/types/vector.hpp>
#include <cereal/types/array.hpp>
#include <cereal/types/set.hpp>
#include <cereal/types/map.hpp>
#include <cereal/types/polymorphic.hpp>
#include <cereal/types/base_class.hpp>
#include <cereal/types/utility.hpp>

#include "SIREN/dataclasses/InteractionTree.h"  // for InteractionT...
#include "SIREN/dataclasses/Particle.h"         // for Particle
#include "SIREN/dataclasses/PhaseSpaceConvention.h"

namespace siren { namespace dataclasses { class InteractionRecord; } }
namespace siren { namespace detector { class DetectorModel; } }
namespace siren { namespace distributions { class PrimaryInjectionDistribution; } }
namespace siren { namespace distributions { class SecondaryInjectionDistribution; } }
namespace siren { namespace distributions { class WeightableDistribution; } }
namespace siren { namespace injection { class Injector; } }
namespace siren { namespace injection { class PrimaryInjectionProcess; } }
namespace siren { namespace injection { class SecondaryInjectionProcess; } }
namespace siren { namespace injection { class PhysicalProcess; } }
namespace siren { namespace interactions { class InteractionCollection; } }
namespace siren { namespace math { class Vector3D; } }

namespace siren {
namespace injection {

struct VertexWeightFactors;

// Class handling weight calculation for a single pair of injection and physical processes.
// Initialize compares the distributions of the two processes and their
// interaction collections. The processes must keep those collections
// afterwards: a weight is refused with ConfigurationError if either process
// holds another collection than at Initialize.
template<typename ProcessType>
class ProcessWeighter {
private:
    friend class Weighter;
    std::shared_ptr<siren::injection::PhysicalProcess> phys_process;
    std::shared_ptr<ProcessType> inj_process;
    std::vector<std::shared_ptr<typename ProcessType::InjectionType>> unique_gen_distributions;
    std::vector<std::shared_ptr<siren::distributions::WeightableDistribution>> unique_phys_distributions;
    // Distribution objects listed by both processes, with equal interactions.
    // Their density is left out of both products but still constrains support.
    std::vector<std::shared_ptr<typename ProcessType::InjectionType>> shared_distributions;
    // Names of the shared distributions, for the weight breakdown.
    std::vector<std::string> cancelled_distribution_names;
    // Interaction collections of the two processes at Initialize.
    std::shared_ptr<siren::interactions::InteractionCollection> initial_gen_interactions;
    std::shared_ptr<siren::interactions::InteractionCollection> initial_phys_interactions;
    void RequireInitialInteractions() const;
    std::shared_ptr<siren::detector::DetectorModel> detector_model;
    std::vector<std::shared_ptr<typename ProcessType::InjectionType>> const & GetInjectionDistributions();
    void Initialize();
    struct TransportInputs;
    TransportInputs BuildTransportInputs(
        siren::dataclasses::InteractionRecord const & record) const;
    double InteractionDepthFromInputs(
        std::tuple<siren::math::Vector3D, siren::math::Vector3D> const & bounds,
        TransportInputs const & inputs) const;
    double NormalizedPositionProbabilityFromInputs(
        std::tuple<siren::math::Vector3D, siren::math::Vector3D> const & bounds,
        TransportInputs const & inputs,
        double total_interaction_depth) const;
    siren::dataclasses::PhaseSpaceConvention WeightingConvention(
        siren::dataclasses::InteractionRecord const & record) const;
    double PhysicalProbability(
        std::tuple<siren::math::Vector3D, siren::math::Vector3D> const & bounds,
        siren::dataclasses::InteractionRecord const & record,
        siren::dataclasses::PhaseSpaceConvention const & convention,
        VertexWeightFactors * factors = nullptr) const;
    double GenerationProbability(
        siren::dataclasses::InteractionTreeDatum const & datum,
        siren::dataclasses::PhaseSpaceConvention const & convention) const;
    void ListWeightTerms(
        siren::dataclasses::InteractionRecord const & record,
        VertexWeightFactors & factors) const;
    double normalization;
public:
    double InteractionProbability(std::tuple<siren::math::Vector3D, siren::math::Vector3D> const & bounds, siren::dataclasses::InteractionRecord const & record) const;
    double InteractionDepth(std::tuple<siren::math::Vector3D, siren::math::Vector3D> const & bounds, siren::dataclasses::InteractionRecord const & record) const;
    double SurvivalProbability(std::tuple<siren::math::Vector3D, siren::math::Vector3D> const & bounds, siren::dataclasses::InteractionRecord const & record) const;
    double NormalizedPositionProbability(std::tuple<siren::math::Vector3D, siren::math::Vector3D> const & bounds, siren::dataclasses::InteractionRecord const & record) const;
    double PhysicalProbability(std::tuple<siren::math::Vector3D, siren::math::Vector3D> const & bounds, siren::dataclasses::InteractionRecord const & record) const;
    double GenerationProbability(siren::dataclasses::InteractionTreeDatum const & datum) const;
    double EventWeight(std::tuple<siren::math::Vector3D, siren::math::Vector3D> const & bounds, siren::dataclasses::InteractionTreeDatum const & datum) const;
    std::vector<std::string> const & GetCancelledDistributionNames() const {
        return cancelled_distribution_names;
    }
    std::shared_ptr<ProcessType> GetInjectionProcess() const { return inj_process; }
    ProcessWeighter(std::shared_ptr<siren::injection::PhysicalProcess> phys_process, std::shared_ptr<ProcessType> inj_process, std::shared_ptr<siren::detector::DetectorModel> detector_model);

}; // ProcessWeighter

typedef ProcessWeighter<siren::injection::PrimaryInjectionProcess> PrimaryProcessWeighter;
typedef ProcessWeighter<siren::injection::SecondaryInjectionProcess> SecondaryProcessWeighter;

// One proposal of an injector's final-state proposal, evaluated at the event.
struct ProposalDensity {
    std::string name;
    double mixture_weight = 1.0;  // 1 for a proposal outside a mixture
    siren::dataclasses::PhaseSpaceConvention convention;  // the proposal's own
    double density = 0.0;         // in `convention`
    // The same density in the vertex's weighting convention. Empty if that
    // conversion is not allowed.
    std::optional<double> density_in_weighting;
};

// One factor of generation or physical. value is empty when the factor was
// not evaluated. unit is empty when the distribution declares none.
struct WeightTerm {
    std::string name;
    std::optional<double> value;
    std::string unit;
};

// One tree vertex's weight factors for one injector, recorded for
// diagnostics. The weight uses generation / physical. An empty value was not
// evaluated, and flags say why.
struct VertexWeightFactors {
    int injector_index = 0;
    int depth = 0;
    // pdg of the particle at this vertex, not the event's primary.
    int vertex_pdg = 0;
    // Convention of the final-state density inside generation and physical.
    siren::dataclasses::PhaseSpaceConvention weighting_convention;
    double generation = 1.0;
    std::optional<double> physical;
    // Transport factors inside physical. Empty also when the weighting mode
    // does not compute them.
    std::optional<double> interaction_prob;  // 1 - exp(-tau) between the bounds
    std::optional<double> position_prob;     // vertex density along the path, m^-1
    // The factors whose products are generation and physical, in the order
    // they are multiplied.
    std::vector<WeightTerm> generation_terms;
    std::vector<WeightTerm> physical_terms;
    // The injector's final-state proposal for this signature: its convention,
    // and the density of each of its proposals.
    siren::dataclasses::PhaseSpaceConvention proposal_convention;
    std::optional<std::vector<ProposalDensity>> proposal_densities;
    // Distributions equal on both sides, left out of both.
    std::vector<std::string> cancelled;
    std::vector<std::string> flags;

    // Every value with its unit and convention.
    std::string Print() const;
};

// Per-vertex factors, for every pooled injector, and the total. Invalid
// probabilities, overflow, or an event no injector can produce give flags and
// a NaN total; zero physical support gives a zero total.
struct EventWeightBreakdown {
    double total = 0.0;
    std::vector<VertexWeightFactors> vertices;

    std::string Print() const;
};

// Parent class for calculating event weights
// Assumes there is a unique secondary physical process for each particle type
class Weighter {
private:
    // LoadWeighter builds and initializes a temporary, so a failed load leaves
    // the live weighter unchanged.
    Weighter() = default;

    // Supplied by constructor
    std::vector<std::shared_ptr<Injector>> injectors;
    std::shared_ptr<siren::detector::DetectorModel> detector_model;
    std::shared_ptr<siren::injection::PhysicalProcess> primary_physical_process;
    std::vector<std::shared_ptr<siren::injection::PhysicalProcess>> secondary_physical_processes;

    // Calculated upon initialization
    std::vector<std::shared_ptr<PrimaryProcessWeighter>> primary_process_weighters;
    std::vector<
      std::map<
        siren::dataclasses::ParticleType,
        std::shared_ptr<SecondaryProcessWeighter>
      >
    > secondary_process_weighter_maps;

    void Initialize();
    double ComputeGenerationProbability(unsigned int idx,
        std::shared_ptr<siren::dataclasses::InteractionTreeDatum> const & datum) const;
    void RecordVertexDiagnostics(unsigned int idx,
        std::shared_ptr<siren::dataclasses::InteractionTreeDatum> const & datum,
        VertexWeightFactors & factors, bool evaluate_densities = true) const;
    // Physical factors are evaluated only after establishing injector support.
    VertexWeightFactors ComputeVertexFactors(unsigned int idx,
        std::shared_ptr<siren::dataclasses::InteractionTreeDatum> const & datum,
        bool with_diagnostics = false) const;
    // EventWeight and EventWeightWithBreakdown share this pooling. An unusable
    // event gets a NaN total, and problem (when given) receives its first cause.
    EventWeightBreakdown PoolEventWeight(siren::dataclasses::InteractionTree const & tree,
        bool with_diagnostics, std::string * problem) const;
public:
    double EventWeight(siren::dataclasses::InteractionTree const & tree) const;
    EventWeightBreakdown EventWeightWithBreakdown(siren::dataclasses::InteractionTree const & tree) const;
    std::vector<std::shared_ptr<Injector>> const & GetInjectors() const;
    std::shared_ptr<siren::detector::DetectorModel> GetDetectorModel() const;
    std::shared_ptr<siren::injection::PhysicalProcess> GetPrimaryPhysicalProcess() const;
    std::vector<std::shared_ptr<siren::injection::PhysicalProcess>> const & GetSecondaryPhysicalProcesses() const;
    std::vector<double> GetInteractionProbabilities(siren::dataclasses::InteractionTree const & tree, int i_inj = 0) const;
    std::vector<double> GetSurvivalProbabilities(siren::dataclasses::InteractionTree const & tree, int i_inj = 0) const;
    Weighter(std::vector<std::shared_ptr<Injector>> injectors, std::shared_ptr<siren::detector::DetectorModel> detector_model, std::shared_ptr<siren::injection::PhysicalProcess> primary_physical_process, std::vector<std::shared_ptr<siren::injection::PhysicalProcess>> secondary_physical_processes);
    Weighter(std::vector<std::shared_ptr<Injector>> injectors, std::shared_ptr<siren::detector::DetectorModel> detector_model, std::shared_ptr<siren::injection::PhysicalProcess> primary_physical_process);
    Weighter(std::vector<std::shared_ptr<Injector>> injectors, std::string filename);
    void SaveWeighter(std::string const & filename) const;
    void LoadWeighter(std::string const & filename);

    template<typename Archive>
    void save(Archive & archive, std::uint32_t const version) const {
        if(version == 0) {
            archive(::cereal::make_nvp("Injectors", injectors));
            archive(::cereal::make_nvp("DetectorModel", detector_model));
            archive(::cereal::make_nvp("PrimaryPhysicalProcess", primary_physical_process));
            archive(::cereal::make_nvp("SecondaryPhysicalProcesses", secondary_physical_processes));
        } else {
            throw std::runtime_error("Weighter only supports version <= 0!");
        }
    }

    template<typename Archive>
    void load(Archive & archive, std::uint32_t const version) {
        if(version == 0) {
            archive(::cereal::make_nvp("Injectors", injectors));
            archive(::cereal::make_nvp("DetectorModel", detector_model));
            archive(::cereal::make_nvp("PrimaryPhysicalProcess", primary_physical_process));
            archive(::cereal::make_nvp("SecondaryPhysicalProcesses", secondary_physical_processes));
        } else {
            throw std::runtime_error("Weighter only supports version <= 0!");
        }
    }

    template<typename Archive>
    static void load_and_construct(Archive & archive, cereal::construct<Weighter> & construct, std::uint32_t const version) {
        if(version == 0) {
            std::vector<std::shared_ptr<Injector>> injectors;
            std::shared_ptr<siren::detector::DetectorModel> detector_model;
            std::shared_ptr<siren::injection::PhysicalProcess> primary_physical_process;
            std::vector<std::shared_ptr<siren::injection::PhysicalProcess>> secondary_physical_processes;
            archive(::cereal::make_nvp("Injectors", injectors));
            archive(::cereal::make_nvp("DetectorModel", detector_model));
            archive(::cereal::make_nvp("PrimaryPhysicalProcess", primary_physical_process));
            archive(::cereal::make_nvp("SecondaryPhysicalProcesses", secondary_physical_processes));
            construct(injectors, detector_model, primary_physical_process, secondary_physical_processes);
        } else {
            throw std::runtime_error("Weighter only supports version <= 0!");
        }
    }

}; // Weighter


} //namespace injection
} //namespace siren

#include "Weighter.tcc"

CEREAL_CLASS_VERSION(siren::injection::Weighter, 0);


#endif // SIREN_Weighter_H
