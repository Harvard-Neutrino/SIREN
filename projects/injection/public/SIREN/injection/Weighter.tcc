#pragma once
#ifndef SIREN_Weighter_TCC
#define SIREN_Weighter_TCC
#include "SIREN/injection/Weighter.h"

#include <iterator>                                              // for ite...
#include <array>                                                  // for array
#include <cassert>                                                // for assert
#include <limits>
#include <optional>
#include <cmath>                                                  // for exp
#include <initializer_list>                                       // for ini...
#include <iostream>                                               // for ope...
#include <sstream>                                                // for ost...
#include <stdexcept>                                              // for out...

#include <type_traits>

#include "SIREN/interactions/Decay.h"            // for Dec...
#include "SIREN/interactions/CrossSection.h"            // for Cro...
#include "SIREN/interactions/InteractionCollection.h"  // for Cro...
#include "SIREN/injection/FinalStateProposal.h"
#include "SIREN/dataclasses/InteractionRecord.h"         // for Int...
#include "SIREN/dataclasses/InteractionSignature.h"      // for Int...
#include "SIREN/detector/DetectorModel.h"                   // for Ear...
#include "SIREN/detector/Coordinates.h"
#include "SIREN/distributions/Distributions.h"           // for Inj...
#include "SIREN/geometry/Geometry.h"                     // for Geo...
#include "SIREN/injection/Injector.h"                // for Inj...
#include "SIREN/injection/Process.h"                     // for Phy...
#include "SIREN/injection/FinalStateProbability.h"
#include "SIREN/injection/PhaseSpaceDensity.h"
#include "SIREN/math/Vector3D.h"                         // for Vec...
#include "SIREN/utilities/Errors.h"
#include "SIREN/utilities/Unit.h"

#include <tuple>
#include <fstream>
#include <algorithm>

namespace siren {
namespace injection {

inline double one_minus_exp_of_negative(double x) {
    if(x < 1e-1) {
        return std::exp(std::log(x) - x/2.0 + x*x/24.0 - x*x*x*x/2880.0);
    } else {
        return 1.0 - std::exp(-x);
    }
}

// Returns exp(-depth). Throws for a negative or NaN depth, which indicates a
// wrong width or cross section. The exponential is evaluated directly, because
// 1 - interaction_probability_from_depth has a relative error of about
// 1e-16 / survival.
inline double survival_from_depth(double total_interaction_depth) {
    if(std::isnan(total_interaction_depth) || total_interaction_depth < 0.0) {
        std::ostringstream message;
        message.precision(17);
        message << "SurvivalProbability: interaction depth " << total_interaction_depth
                << " is negative or NaN; check the decay widths and cross sections";
        throw siren::utilities::WeightCalculationError(message.str());
    }
    return std::exp(-total_interaction_depth);
}

// 1 - exp(-depth), with the linear limit for a small interaction depth.
inline double interaction_probability_from_depth(double total_interaction_depth) {
    if(total_interaction_depth < 1e-6)
        return total_interaction_depth;
    return one_minus_exp_of_negative(total_interaction_depth);
}

inline double log_one_minus_exp_of_negative(double x) {
    if(x < 1e-1) {
        return std::log(x) - x/2.0 + x*x/24.0 - x*x*x*x/2880.0;
    } else if(x > 3) {
        double ex = std::exp(-x);
        double ex2 = ex * ex;
        double ex3 = ex2 * ex;
        double ex4 = ex3 * ex;
        double ex5 = ex4 * ex;
        double ex6 = ex5 * ex;
        return -(ex + ex2 / 2.0 + ex3 / 3.0 + ex4 / 4.0 + ex5 / 5.0 + ex6 / 6.0);
    } else {
        return std::log(1.0 - std::exp(-x));
    }
}

//---------------
// class ProcessWeighter
//---------------

template<typename ProcessType>
void ProcessWeighter<ProcessType>::RequireInitialInteractions() const {
    if(inj_process->GetInteractions() != initial_gen_interactions
            || phys_process->GetInteractions() != initial_phys_interactions) {
        throw siren::utilities::ConfigurationError(
            "ProcessWeighter: a process holds another interaction collection than "
            "when the weighter was built; build the weighter again "
            "[siren-docs: errors#configuration]");
    }
}

template<typename ProcessType>
void ProcessWeighter<ProcessType>::Initialize() {
    normalization = 1.0;
    for(auto physical_dist : phys_process->GetPhysicalDistributions()) {
        const siren::distributions::PhysicallyNormalizedDistribution* p = dynamic_cast<const siren::distributions::PhysicallyNormalizedDistribution*>(physical_dist.get());
        if(p) {
            if(p->IsNormalizationSet()) {
                normalization *= p->GetNormalization();
            }
        }
    }
    // Objects are compared by identity, not by equal(); a distribution whose
    // PhysicalDensityDiffers() is never left out.
    auto const & gen_interactions = inj_process->GetInteractions();
    auto const & phys_interactions = phys_process->GetInteractions();
    bool const same_interactions = gen_interactions && phys_interactions
        && (gen_interactions == phys_interactions || *gen_interactions == *phys_interactions);
    unique_gen_distributions = GetInjectionDistributions();
    unique_phys_distributions = phys_process->GetPhysicalDistributions();
    shared_distributions.clear();
    cancelled_distribution_names.clear();
    initial_gen_interactions = gen_interactions;
    initial_phys_interactions = phys_interactions;
    for(typename std::vector<std::shared_ptr<typename ProcessType::InjectionType>>::reverse_iterator gen_it = unique_gen_distributions.rbegin();
            gen_it != unique_gen_distributions.rend(); ++gen_it) {
        for(std::vector<std::shared_ptr<siren::distributions::WeightableDistribution>>::reverse_iterator phys_it = unique_phys_distributions.rbegin();
                phys_it != unique_phys_distributions.rend(); ++phys_it) {
            if(same_interactions && (*gen_it) && (*gen_it) == (*phys_it)
                    && !(*phys_it)->PhysicalDensityDiffers()) {
                cancelled_distribution_names.push_back((*gen_it)->Name());
                shared_distributions.push_back(*gen_it);
                unique_gen_distributions.erase(std::next(gen_it).base());
                unique_phys_distributions.erase(std::next(phys_it).base());
                break;
            }
        }
    }

    // WeightingConvention throws MeasureCompatibilityError here if a proposal
    // shares no measure with the physical density of its signature.
    for(auto const & entry : inj_process->GetFinalStateProposals()) {
        siren::dataclasses::InteractionRecord record;
        record.signature = entry.first;
        WeightingConvention(record);
    }

    FindUnits();
}

// Works out vertex_unit from the units that the distributions and the
// normalizations state. The final state has the same convention in generation
// and physical, so it adds no unit. Throws ConfigurationError for a stated
// unit that is not written in meters, GeV and steradians, and for a cross
// section or a decay width that is not stated in cm^2 or GeV.
template<typename ProcessType>
void ProcessWeighter<ProcessType>::FindUnits() {
    using siren::utilities::Unit;
    using siren::utilities::RequireStandardUnit;
    vertex_unit = Unit();
    unstated_units.clear();

    // The physical density of the vertex position along the path.
    if(inj_process->GetWeightingMode().compute_position_probability)
        vertex_unit = vertex_unit * Unit::Parse("m^-1");

    for(auto const & distribution : unique_phys_distributions) {
        std::string const text = distribution->DensityUnit();
        if(text.empty())
            unstated_units.push_back(distribution->Name());
        else
            vertex_unit = vertex_unit * RequireStandardUnit(text, "The density of " + distribution->Name());
    }
    for(auto const & distribution : unique_gen_distributions) {
        std::string const text = distribution->DensityUnit();
        if(text.empty())
            unstated_units.push_back(distribution->Name());
        else
            vertex_unit = vertex_unit / RequireStandardUnit(text, "The density of " + distribution->Name());
    }

    Unit normalization_unit;
    bool normalization_stated = true;
    for(auto const & distribution : phys_process->GetPhysicalDistributions()) {
        auto const * normalized = dynamic_cast<const siren::distributions::PhysicallyNormalizedDistribution*>(distribution.get());
        if(!normalized || !normalized->IsNormalizationSet())
            continue;
        std::string const & text = normalized->GetNormalizationUnit();
        if(text.empty()) {
            unstated_units.push_back("the normalization of " + distribution->Name());
            normalization_stated = false;
        } else {
            normalization_unit = normalization_unit * Unit::Parse(text);
        }
    }
    vertex_unit = vertex_unit * normalization_unit;
    normalization_label = normalization_stated ? "[" + normalization_unit.Text() + "]" : "";

    // The cross sections and decay widths. SIREN takes them in cm^2 and GeV,
    // so a stated unit adds nothing to vertex_unit.
    for(auto const & interactions : {phys_process->GetInteractions(), inj_process->GetInteractions()}) {
        if(!interactions)
            continue;
        for(std::string const & name : interactions->UnstatedUnits())
            if(std::find(unstated_units.begin(), unstated_units.end(), name) == unstated_units.end())
                unstated_units.push_back(name);
    }
}

template<typename ProcessType>
struct ProcessWeighter<ProcessType>::TransportInputs {
    siren::detector::DetectorPosition vertex;
    siren::geometry::Geometry::IntersectionList intersections;
    std::vector<siren::dataclasses::ParticleType> targets;
    std::vector<double> total_cross_sections;
    double total_decay_length;
};

// The interaction density from these inputs, sum over targets of number
// density times total cross section plus 1 / decay length, must match the sum
// in EnumerateInteractionCandidates.
template<typename ProcessType>
typename ProcessWeighter<ProcessType>::TransportInputs
ProcessWeighter<ProcessType>::BuildTransportInputs(
        siren::dataclasses::InteractionRecord const & record) const {
    using siren::detector::DetectorDirection;
    using siren::detector::DetectorPosition;

    DetectorPosition vertex(siren::math::Vector3D(
            record.interaction_vertex[0],
            record.interaction_vertex[1],
            record.interaction_vertex[2]));
    siren::math::Vector3D primary_direction(
            record.primary_momentum[1],
            record.primary_momentum[2],
            record.primary_momentum[3]);
    primary_direction.normalize();

    auto intersections = detector_model->GetIntersections(
        vertex, DetectorDirection(primary_direction));
    auto const & cross_sections_by_target =
        phys_process->GetInteractions()->GetCrossSectionsByTarget();
    std::vector<siren::dataclasses::ParticleType> targets;
    targets.reserve(cross_sections_by_target.size());
    std::vector<double> total_cross_sections;
    double total_decay_length =
        phys_process->GetInteractions()->TotalDecayLengthAllFinalStates(record);

    siren::dataclasses::InteractionRecord target_record = record;
    for(auto const & target_xs : cross_sections_by_target) {
        targets.push_back(target_xs.first);
        target_record.target_mass = detector_model->GetTargetMass(target_xs.first);
        double total_xs = 0.0;
        for(auto const & xs : target_xs.second) {
            auto signatures = xs->GetPossibleSignaturesFromParents(
                record.signature.primary_type, target_xs.first);
            for(auto const & signature : signatures) {
                target_record.signature = signature;
                total_xs += xs->TotalCrossSection(target_record);
            }
        }
        total_cross_sections.push_back(total_xs);
    }

    return {vertex, std::move(intersections), std::move(targets),
        std::move(total_cross_sections), total_decay_length};
}

template<typename ProcessType>
double ProcessWeighter<ProcessType>::InteractionDepthFromInputs(
        std::tuple<siren::math::Vector3D, siren::math::Vector3D> const & bounds,
        TransportInputs const & inputs) const {
    using siren::detector::DetectorPosition;
    return detector_model->GetInteractionDepthInCGS(
        inputs.intersections, DetectorPosition(std::get<0>(bounds)),
        DetectorPosition(std::get<1>(bounds)), inputs.targets,
        inputs.total_cross_sections, inputs.total_decay_length);
}

template<typename ProcessType>
double ProcessWeighter<ProcessType>::InteractionDepth(
        std::tuple<siren::math::Vector3D, siren::math::Vector3D> const & bounds,
        siren::dataclasses::InteractionRecord const & record) const {
    return InteractionDepthFromInputs(bounds, BuildTransportInputs(record));
}

// Probability to interact or decay between the bounds: 1 - exp(-depth).
template<typename ProcessType>
double ProcessWeighter<ProcessType>::InteractionProbability(std::tuple<siren::math::Vector3D, siren::math::Vector3D> const & bounds, siren::dataclasses::InteractionRecord const & record) const {
    return interaction_probability_from_depth(InteractionDepth(bounds, record));
}

template<typename ProcessType>
double ProcessWeighter<ProcessType>::SurvivalProbability(std::tuple<siren::math::Vector3D, siren::math::Vector3D> const & bounds, siren::dataclasses::InteractionRecord const & record) const {
    return survival_from_depth(InteractionDepth(bounds, record));
}

template<typename ProcessType>
double ProcessWeighter<ProcessType>::NormalizedPositionProbability(
        std::tuple<siren::math::Vector3D, siren::math::Vector3D> const & bounds,
        siren::dataclasses::InteractionRecord const & record) const {
    auto inputs = BuildTransportInputs(record);
    return NormalizedPositionProbabilityFromInputs(
        bounds, inputs, InteractionDepthFromInputs(bounds, inputs));
}

// Density of the vertex position along the path [1/m], given an interaction
// between the bounds.
template<typename ProcessType>
double ProcessWeighter<ProcessType>::NormalizedPositionProbabilityFromInputs(
        std::tuple<siren::math::Vector3D, siren::math::Vector3D> const & bounds,
        TransportInputs const & inputs,
        double total_interaction_depth) const {
    using siren::detector::DetectorPosition;

    double traversed_interaction_depth = detector_model->GetInteractionDepthInCGS(
        inputs.intersections, DetectorPosition(std::get<0>(bounds)),
        inputs.vertex, inputs.targets, inputs.total_cross_sections,
        inputs.total_decay_length);
    double interaction_density = detector_model->GetInteractionDensity(
        inputs.intersections, inputs.vertex, inputs.targets,
        inputs.total_cross_sections, inputs.total_decay_length); // m^-1

    double prob_density;
    // This is equivalent to equation 11 of the SIREN paper
    // Reach out to the authors if you disagree and we can send the derivation :)
    if(total_interaction_depth < 1e-6) {
        prob_density = interaction_density / total_interaction_depth;
    } else {
        prob_density = interaction_density * exp(-log_one_minus_exp_of_negative(total_interaction_depth) - traversed_interaction_depth);
    }

    return prob_density;
}

// `inputs` holds the intersections of the line of flight with the detector.
// The creation point, the bounds and the vertex all lie on this line.
template<typename ProcessType>
double ProcessWeighter<ProcessType>::SurvivalFromCreation(
        std::tuple<siren::math::Vector3D, siren::math::Vector3D> const & bounds,
        siren::dataclasses::InteractionRecord const & record,
        TransportInputs const & inputs) const {
    std::tuple<siren::math::Vector3D, siren::math::Vector3D> upstream(
        siren::math::Vector3D(record.primary_initial_position), std::get<0>(bounds));
    return survival_from_depth(InteractionDepthFromInputs(upstream, inputs));
}

template<typename ProcessType>
double ProcessWeighter<ProcessType>::SurvivalFromCreation(std::tuple<siren::math::Vector3D, siren::math::Vector3D> const & bounds, siren::dataclasses::InteractionRecord const & record) const {
    return SurvivalFromCreation(bounds, record, BuildTransportInputs(record));
}

template<typename ProcessType>
double ProcessWeighter<ProcessType>::PhysicalProbability(std::tuple<siren::math::Vector3D, siren::math::Vector3D> const & bounds,
        siren::dataclasses::InteractionRecord const & record ) const {

    return PhysicalProbability(bounds, record, WeightingConvention(record));
}

template<typename ProcessType>
PhaseSpaceConvention ProcessWeighter<ProcessType>::WeightingConvention(
        siren::dataclasses::InteractionRecord const & record) const {
    return CommonConvention({
        GenerationFinalStateConvention(*inj_process, record),
        PhysicalFinalStateConvention(*phys_process, record)});
}

template<typename ProcessType>
double ProcessWeighter<ProcessType>::PhysicalProbability(
        std::tuple<siren::math::Vector3D, siren::math::Vector3D> const & bounds,
        siren::dataclasses::InteractionRecord const & record,
        PhaseSpaceConvention const & convention,
        VertexWeightFactors * factors,
        bool * survival_underflow) const {
    RequireInitialInteractions();

    double physical_probability = 1.0;
    auto mode = inj_process->GetWeightingMode();
    // The three transport factors share one set of inputs.
    std::optional<TransportInputs> inputs;
    if (mode.compute_interaction_probability || mode.compute_position_probability) {
        inputs = BuildTransportInputs(record);
        double total_interaction_depth = InteractionDepthFromInputs(bounds, *inputs);
        if (mode.compute_interaction_probability) {
            double probability = interaction_probability_from_depth(total_interaction_depth);
            if (factors) factors->interaction_prob = probability;
            physical_probability *= probability;
        }
        if (mode.compute_position_probability) {
            double probability = NormalizedPositionProbabilityFromInputs(
                bounds, *inputs, total_interaction_depth);
            if (factors) factors->position_prob = probability;
            physical_probability *= probability;
        }
    }
    if (mode.survival_from_creation) {
        // Equal bounds mark a record outside the support of the position
        // distribution. Its generation density is zero, so the Weighter does
        // not evaluate its physical factors.
        double survival = 1.0;
        if (std::get<0>(bounds) != std::get<1>(bounds)) {
            if (!inputs) inputs = BuildTransportInputs(record);
            survival = SurvivalFromCreation(bounds, record, *inputs);
            if (!(survival >= std::numeric_limits<double>::min())) {
                if (std::isnan(survival)) {
                    throw siren::utilities::WeightCalculationError(
                        "The survival from the creation point to the injection bounds is NaN");
                }
                // Creation point hundreds of decay lengths before the bounds: survival 0 as a double.
                survival = 0.0;
                if (survival_underflow) *survival_underflow = true;
                if (factors) factors->survival_underflow = true;
            }
        }
        if (factors) factors->survival_from_creation = survival;
        physical_probability *= survival;
    }
    physical_probability *= PhysicalSignatureAndFinalStateProbability(
        detector_model, *phys_process, record, convention);
    if(physical_probability < 0.0 || !std::isfinite(physical_probability))
        return physical_probability;

    for(auto physical_dist : unique_phys_distributions) {
        double density = physical_dist->PhysicalDensity(detector_model, phys_process->GetInteractions(), record);
        if(density < 0.0 || !std::isfinite(density))
            return density;
        physical_probability *= density;
    }
    if(!std::isfinite(physical_probability))
        return physical_probability;

    if(normalization < 0.0 || !std::isfinite(normalization))
        return normalization;
    return normalization * physical_probability;
}

template<typename ProcessType>
double ProcessWeighter<ProcessType>::GenerationProbability(siren::dataclasses::InteractionTreeDatum const & datum ) const {

    return GenerationProbability(datum, WeightingConvention(datum.record));
}

template<typename ProcessType>
double ProcessWeighter<ProcessType>::GenerationProbability(
        siren::dataclasses::InteractionTreeDatum const & datum,
        PhaseSpaceConvention const & convention) const {
    RequireInitialInteractions();

    double gen_probability = GenerationSignatureAndFinalStateProbability(
        detector_model, *inj_process, datum.record, convention);
    if(gen_probability < 0.0 || !std::isfinite(gen_probability))
        return gen_probability;

    for(auto gen_dist : unique_gen_distributions) {
        double density = gen_dist->GenerationProbability(detector_model, inj_process->GetInteractions(), datum.record);
        if(density < 0.0 || !std::isfinite(density))
            return density;
        gen_probability *= density;
    }
    if(!std::isfinite(gen_probability))
        return gen_probability;
    // A shared distribution cancels in the weight, but a zero density still
    // means that this injector cannot produce the event.
    for(auto const & distribution : shared_distributions) {
        double density = distribution->GenerationProbability(detector_model, inj_process->GetInteractions(), datum.record);
        if(density < 0.0 || !std::isfinite(density))
            return density;
        if(density == 0.0)
            gen_probability = 0.0;
    }
    return gen_probability;
}

// Lists the factors of GenerationProbability and PhysicalProbability in the
// order they are multiplied. Needs factors.weighting_convention and the
// transport factors stored by PhysicalProbability.
template<typename ProcessType>
void ProcessWeighter<ProcessType>::ListWeightTerms(
        siren::dataclasses::InteractionRecord const & record,
        VertexWeightFactors & factors) const {
    PhaseSpaceConvention const & convention = factors.weighting_convention;
    std::string const final_state_name = "final state, P(signature) p(final state | signature)";
    std::string const final_state_unit = siren::dataclasses::PhaseSpaceDensityUnit(convention.measure);
    // The stated unit of a distribution, e.g. "[GeV^-1]"; empty if not stated.
    auto density_label = [](siren::distributions::WeightableDistribution const & distribution) {
        std::string const text = distribution.DensityUnit();
        return text.empty() ? text : "[" + siren::utilities::Unit::Parse(text).Text() + "]";
    };

    auto & generation = factors.generation_terms;
    generation.push_back({final_state_name, GenerationSignatureAndFinalStateProbability(
        detector_model, *inj_process, record, convention), final_state_unit});
    for(auto const & distribution : unique_gen_distributions)
        generation.push_back({distribution->Name(), distribution->GenerationProbability(
            detector_model, inj_process->GetInteractions(), record), density_label(*distribution)});

    if(!factors.physical) return;
    auto & physical = factors.physical_terms;
    physical.push_back({"interaction probability, 1 - exp(-tau)", factors.interaction_prob, "[1]"});
    physical.push_back({"vertex position along the path", factors.position_prob, "per dl [m^-1]"});
    if(factors.survival_from_creation)
        physical.push_back({"survival from the creation point, exp(-tau)", factors.survival_from_creation, "[1]"});
    physical.push_back({final_state_name, PhysicalSignatureAndFinalStateProbability(
        detector_model, *phys_process, record, convention), final_state_unit});
    for(auto const & distribution : unique_phys_distributions)
        physical.push_back({distribution->Name(), distribution->PhysicalDensity(
            detector_model, phys_process->GetInteractions(), record), density_label(*distribution)});
    if(normalization != 1.0)
        physical.push_back({"normalization of the physical distributions", normalization, normalization_label});
}

template<typename ProcessType>
double ProcessWeighter<ProcessType>::EventWeight(std::tuple<siren::math::Vector3D, siren::math::Vector3D> const & bounds,
        siren::dataclasses::InteractionTreeDatum const & datum) const {
    PhaseSpaceConvention convention = WeightingConvention(datum.record);
    double physical = PhysicalProbability(bounds, datum.record, convention);
    double generation = GenerationProbability(datum, convention);
    if(generation <= 0.0 || !std::isfinite(generation)
       || physical < 0.0 || !std::isfinite(physical)) {
        std::ostringstream oss;
        oss << "ProcessWeighter::EventWeight: unusable probabilities for primary type "
            << datum.record.signature.primary_type
            << ": generation_probability=" << generation
            << ", physical_probability=" << physical
            << " [siren-docs: errors#weight-calc]";
        throw siren::utilities::WeightCalculationError(oss.str());
    }
    double weight = physical / generation;
    if(!std::isfinite(weight) || weight < 0.0) {
        std::ostringstream oss;
        oss << "ProcessWeighter::EventWeight: unusable event weight=" << weight
            << " for primary type " << datum.record.signature.primary_type
            << " [siren-docs: errors#weight-calc]";
        throw siren::utilities::WeightCalculationError(oss.str());
    }
    return weight;
}

template<typename ProcessType>
ProcessWeighter<ProcessType>::ProcessWeighter(std::shared_ptr<siren::injection::PhysicalProcess> phys_process, std::shared_ptr<ProcessType> inj_process, std::shared_ptr<siren::detector::DetectorModel> detector_model)
    : phys_process(phys_process)
      , inj_process(inj_process)
      , detector_model(detector_model)
{
    Initialize();
}


template<>
inline std::vector<std::shared_ptr<siren::distributions::PrimaryInjectionDistribution>> const & PrimaryProcessWeighter::GetInjectionDistributions() {
    return inj_process->GetPrimaryInjectionDistributions();
}

template<>
inline std::vector<std::shared_ptr<siren::distributions::SecondaryInjectionDistribution>> const & SecondaryProcessWeighter::GetInjectionDistributions() {
    return inj_process->GetSecondaryInjectionDistributions();
}

} // namespace injection
} // namespace siren

#endif // SIREN_Weighter_TCC
