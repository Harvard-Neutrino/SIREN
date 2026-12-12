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

// Class handling weight calculation for a single pair of injection and physical processes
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
    // Interaction collections of the two processes when the shared
    // distributions were found.
    std::shared_ptr<siren::interactions::InteractionCollection> shared_gen_interactions;
    std::shared_ptr<siren::interactions::InteractionCollection> shared_phys_interactions;
    bool SharedDistributionsApply() const;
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
        siren::dataclasses::PhaseSpaceConvention const & convention,
        VertexWeightFactors * factors = nullptr) const;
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
        static std::vector<std::string> const none;
        return SharedDistributionsApply() ? cancelled_distribution_names : none;
    }
    std::shared_ptr<ProcessType> GetInjectionProcess() const { return inj_process; }
    ProcessWeighter(std::shared_ptr<siren::injection::PhysicalProcess> phys_process, std::shared_ptr<ProcessType> inj_process, std::shared_ptr<siren::detector::DetectorModel> detector_model);

}; // ProcessWeighter

typedef ProcessWeighter<siren::injection::PrimaryInjectionProcess> PrimaryProcessWeighter;
typedef ProcessWeighter<siren::injection::SecondaryInjectionProcess> SecondaryProcessWeighter;

// One factor of a vertex weight. value is empty when the factor was not
// evaluated, and note then says why. unit gives the differential and unit of
// the value; it is empty when the distribution that supplies the factor does
// not declare one.
struct WeightTerm {
    std::string name;
    std::optional<double> value;
    std::string unit;
    std::string note;
};

// One proposal of the final-state proposal, evaluated at the event's final
// state. density is in the proposal's own convention. density_in_weighting is
// the same density converted to the vertex's weighting convention; it is empty
// if that conversion is not allowed.
struct ProposalComponentDensity {
    std::string name;
    double mixture_weight = 1.0;   // 1 for a proposal outside a mixture
    siren::dataclasses::PhaseSpaceConvention convention;
    double density = 0.0;
    std::optional<double> density_in_weighting;
};

// One tree vertex's weight factors for one injector, recorded for
// diagnostics. The weight uses generation / physical. Each is the product of
// its terms; an empty value was not evaluated, and flags say why.
// The final-state terms are in weighting_convention: the convention shared by
// the generation and physical sides at this vertex.
struct VertexWeightFactors {
    int injector_index = 0;
    int depth = 0;
    int vertex_pdg = 0;  // particle interacting at this vertex, not the event's primary
    siren::dataclasses::PhaseSpaceConvention weighting_convention;
    std::optional<double> generation;
    std::optional<double> physical;
    std::vector<WeightTerm> generation_terms;
    std::vector<WeightTerm> physical_terms;
    // The injector's final-state proposal for this signature, if it has one.
    std::string proposal_name;
    siren::dataclasses::PhaseSpaceConvention proposal_convention;
    // Empty when the proposal densities were not evaluated.
    std::optional<std::vector<ProposalComponentDensity>> proposal_components;
    // Distributions equal on both sides, left out of both products.
    std::vector<std::string> cancelled;
    std::vector<std::string> flags;

    // Readable summary with the unit and convention of every value.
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
    // With factors given, also record each term and the weighting convention.
    double ComputeGenerationProbability(unsigned int idx,
        std::shared_ptr<siren::dataclasses::InteractionTreeDatum> const & datum,
        VertexWeightFactors * factors = nullptr) const;
    void RecordVertexDiagnostics(unsigned int idx,
        std::shared_ptr<siren::dataclasses::InteractionTreeDatum> const & datum,
        VertexWeightFactors & factors, bool evaluate_densities = true) const;
    // Physical factors are evaluated only after establishing injector support.
    double ComputePhysicalProbability(unsigned int idx,
        std::shared_ptr<siren::dataclasses::InteractionTreeDatum> const & datum,
        VertexWeightFactors * factors = nullptr) const;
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
