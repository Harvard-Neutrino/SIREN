#pragma once
#ifndef SIREN_Weighter_H
#define SIREN_Weighter_H

#include <atomic>
#include <functional>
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
#include "SIREN/utilities/Unit.h"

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

// Computes the weight factors for one pair of injection and physical
// processes. The processes must keep the interaction collections they had at
// Initialize; otherwise computing a weight throws ConfigurationError.
template<typename ProcessType>
class ProcessWeighter {
private:
    friend class Weighter;
    std::shared_ptr<siren::injection::PhysicalProcess> phys_process;
    std::shared_ptr<ProcessType> inj_process;
    std::vector<std::shared_ptr<typename ProcessType::InjectionType>> unique_gen_distributions;
    std::vector<std::shared_ptr<siren::distributions::WeightableDistribution>> unique_phys_distributions;
    // Distributions listed by both processes, with equal interactions: left
    // out of both products, but they still bound the support.
    std::vector<std::shared_ptr<typename ProcessType::InjectionType>> shared_distributions;
    std::vector<std::string> cancelled_distribution_names;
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
    // SurvivalFromCreation with transport inputs that are already built.
    double SurvivalFromCreation(
        std::tuple<siren::math::Vector3D, siren::math::Vector3D> const & bounds,
        siren::dataclasses::InteractionRecord const & record,
        TransportInputs const & inputs) const;
    siren::dataclasses::PhaseSpaceConvention WeightingConvention(
        siren::dataclasses::InteractionRecord const & record) const;
    double PhysicalProbability(
        std::tuple<siren::math::Vector3D, siren::math::Vector3D> const & bounds,
        siren::dataclasses::InteractionRecord const & record,
        siren::dataclasses::PhaseSpaceConvention const & convention,
        VertexWeightFactors * factors = nullptr,
        bool * survival_underflow = nullptr) const;
    double GenerationProbability(
        siren::dataclasses::InteractionTreeDatum const & datum,
        siren::dataclasses::PhaseSpaceConvention const & convention) const;
    void ListWeightTerms(
        siren::dataclasses::InteractionRecord const & record,
        VertexWeightFactors & factors) const;
    // Product of the normalizations set on the physical distributions;
    // multiplies the physical density.
    double normalization;
    // Unit of this vertex's factor of the weight, physical over generation,
    // from the units that the distributions and normalizations state.
    siren::utilities::Unit vertex_unit;
    // The densities, normalizations, cross sections and decay widths that
    // state no unit, by name.
    std::vector<std::string> unstated_units;
    // Unit of `normalization` for the printout, e.g. "[m^-2]"; empty if a
    // normalization states no unit.
    std::string normalization_label;
    void FindUnits();
public:
    siren::utilities::Unit const & VertexUnit() const { return vertex_unit; }
    std::vector<std::string> const & UnstatedUnits() const { return unstated_units; }
    double InteractionProbability(std::tuple<siren::math::Vector3D, siren::math::Vector3D> const & bounds, siren::dataclasses::InteractionRecord const & record) const;
    double InteractionDepth(std::tuple<siren::math::Vector3D, siren::math::Vector3D> const & bounds, siren::dataclasses::InteractionRecord const & record) const;
    // Returns exp(-depth) between the two points of `bounds`.
    double SurvivalProbability(std::tuple<siren::math::Vector3D, siren::math::Vector3D> const & bounds, siren::dataclasses::InteractionRecord const & record) const;
    double NormalizedPositionProbability(std::tuple<siren::math::Vector3D, siren::math::Vector3D> const & bounds, siren::dataclasses::InteractionRecord const & record) const;
    // Returns exp(-depth) from record.primary_initial_position to the first
    // point of `bounds`, whatever the weighting mode.
    double SurvivalFromCreation(std::tuple<siren::math::Vector3D, siren::math::Vector3D> const & bounds, siren::dataclasses::InteractionRecord const & record) const;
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

// The density at the event of one component of an injector's final-state
// proposal.
struct ProposalDensity {
    std::string name;
    double mixture_weight = 1.0;  // 1 for a proposal outside a mixture
    siren::dataclasses::PhaseSpaceConvention convention;  // the proposal's own
    double density = 0.0;         // in `convention`
    // In the vertex's weighting convention; empty if that conversion is not
    // allowed.
    std::optional<double> density_in_weighting;
};

// One factor of the generation or physical probability. An empty value was
// not evaluated; an empty unit was not stated.
struct WeightTerm {
    std::string name;
    std::optional<double> value;
    std::string unit;
};

// The weight factors of one tree vertex for one injector, for diagnostics. An
// empty value was not evaluated, and flags say why.
struct VertexWeightFactors {
    int injector_index = 0;
    int depth = 0;
    // PDG code of the particle at this vertex, not the event's primary.
    int vertex_pdg = 0;
    // Convention of the final-state density in generation and physical.
    siren::dataclasses::PhaseSpaceConvention weighting_convention;
    double generation = 1.0;
    std::optional<double> physical;
    // Transport factors of physical; empty also when the weighting mode does
    // not compute them.
    std::optional<double> interaction_prob;  // 1 - exp(-tau) between the bounds
    std::optional<double> position_prob;     // vertex density along the path, m^-1
    std::optional<double> survival_from_creation;  // exp(-tau) from the creation point to the first bound
    // That survival is below the smallest normal double, so it and the weight are 0.
    bool survival_underflow = false;
    // Factors of generation and physical, in the order they are multiplied.
    std::vector<WeightTerm> generation_terms;
    std::vector<WeightTerm> physical_terms;
    // The injector's proposal for this signature and the density of each of
    // its components.
    siren::dataclasses::PhaseSpaceConvention proposal_convention;
    std::optional<std::vector<ProposalDensity>> proposal_densities;
    // Distributions equal on both sides, left out of both.
    std::vector<std::string> cancelled;
    std::vector<std::string> flags;

    // Returns the factors as a text table, each value with its unit and
    // convention.
    std::string Print() const;
};

// The unit of the event weight, from the units that the distributions and
// the normalizations state. It depends on the configuration, not on the event.
struct WeightUnit {
    // In meters, GeV and steradians, e.g. "m^2"; "1" for a number of events.
    std::string unit = "1";
    // The densities, normalizations, cross sections and decay widths that
    // state no unit. Their values are taken as given, and `unit` does not
    // include their units.
    std::vector<std::string> unstated;
    // Cases in which `unit` does not hold for every event.
    std::vector<std::string> notes;

    // `unit`, followed by what states no unit, for example
    // "m^2; no unit is stated for the normalization of NormalizationConstant".
    std::string Text() const;
};

// The event weight with the factors of every vertex for every pooled
// injector. The total is NaN, with flags, for invalid probabilities, overflow
// or an event no injector can produce, and zero without physical support.
struct EventWeightBreakdown {
    double total = 0.0;
    WeightUnit unit;
    std::vector<VertexWeightFactors> vertices;

    std::string Print() const;
};

// Parent class for calculating event weights
// Assumes there is a unique secondary physical process for each particle type
class Weighter {
public:
    // Receives the warning texts of the Weighter; without one they go to std::cerr.
    using WarningSink = std::function<void(std::string const &)>;
    static WarningSink * & ThreadWarningSink();
    static std::string WeightUnderflowWarning();
private:
    Weighter() = default;

    // Set once this weighter has warned of a weight set to zero; a copy warns again.
    struct OnceFlag {
        std::atomic<bool> done{false};
        OnceFlag() = default;
        OnceFlag(OnceFlag const &) {}
        OnceFlag & operator=(OnceFlag const &) { return *this; }
        bool Claim() { return !done.load(std::memory_order_relaxed) && !done.exchange(true); }
    };
    mutable OnceFlag weight_underflow_warned;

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
    // Returns the physical factors of injector idx at one vertex, using that
    // injector's bounds; the generation density is left for the caller. Throws
    // ConfigurationError if the injector has no secondary weighter for the
    // vertex particle.
    VertexWeightFactors ComputeVertexFactors(unsigned int idx,
        std::shared_ptr<siren::dataclasses::InteractionTreeDatum> const & datum,
        bool with_diagnostics = false) const;
    // Returns the pooled event weight. The total is NaN for an event that cannot
    // be weighted; the first cause is then written to `problem` if not null.
    EventWeightBreakdown PoolEventWeight(siren::dataclasses::InteractionTree const & tree,
        bool with_diagnostics, std::string * problem) const;
public:
    // Returns the event weight
    //   w = 1 / sum_i [ N_i * prod_d p_gen(i, d) / prod_d p_phys(i, d) ],
    // with N_i = TotalAttempts() of injector i and d the vertices of the tree.
    // Throws for a tree of an earlier run and for an incomplete plan of events.
    // p_phys uses injector i's bounds. Injectors with N_i = 0 or a zero
    // generation density add nothing. Zero outside the physical support.
    // Throws WeightCalculationError for an event that cannot be weighted;
    // EventWeightWithBreakdown returns NaN with flags instead.
    double EventWeight(siren::dataclasses::InteractionTree const & tree) const;
    EventWeightBreakdown EventWeightWithBreakdown(siren::dataclasses::InteractionTree const & tree) const;
    // Returns the unit of the weights of this weighter. A stated unit that is
    // not written in meters, GeV and steradians throws ConfigurationError when
    // the weighter is built.
    WeightUnit GetWeightUnit() const;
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
