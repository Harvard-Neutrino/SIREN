#pragma once
#ifndef SIREN_Weighter_TCC
#define SIREN_Weighter_TCC
#include "SIREN/injection/Weighter.h"

#include <iterator>                                              // for ite...
#include <array>                                                  // for array
#include <cassert>                                                // for assert
#include <limits>
#include <cmath>                                                  // for exp
#include <initializer_list>                                       // for ini...
#include <iostream>                                               // for ope...
#include <sstream>                                                // for ost...
#include <stdexcept>                                              // for out...
#include <sstream>

#include <type_traits>

#include "SIREN/interactions/Decay.h"            // for Dec...
#include "SIREN/interactions/CrossSection.h"            // for Cro...
#include "SIREN/interactions/InteractionCollection.h"  // for Cro...
#include "SIREN/injection/FinalStateProposal.h"
#include "SIREN/dataclasses/InteractionRecord.h"         // for Int...
#include "SIREN/dataclasses/InteractionSignature.h"      // for Int...
#include "SIREN/detector/DetectorModel.h"                   // for Ear...
#include "SIREN/detector/Coordinates.h"
#include "SIREN/distributions/primary/PrimaryExternalDistribution.h"
#include "SIREN/distributions/Distributions.h"           // for Inj...
#include "SIREN/geometry/Geometry.h"                     // for Geo...
#include "SIREN/injection/Injector.h"                // for Inj...
#include "SIREN/injection/Process.h"                     // for Phy...
#include "SIREN/injection/FinalStateProbability.h"
#include "SIREN/math/Vector3D.h"                         // for Vec...
#include "SIREN/utilities/Errors.h"

#include <tuple>
#include <cassert>
#include <fstream>
#include <algorithm>

#include "SIREN/injection/Injector.h"
#include "SIREN/interactions/CrossSection.h"
#include "SIREN/dataclasses/InteractionSignature.h"

namespace siren {
namespace injection {

double one_minus_exp_of_negative(double x) {
    if(x < 1e-1) {
        return std::exp(std::log(x) - x/2.0 + x*x/24.0 - x*x*x*x/2880.0);
    } else {
        return 1.0 - std::exp(-x);
    }
}

// 1 - exp(-depth), with the linear limit for a small interaction depth.
double interaction_probability_from_depth(double total_interaction_depth) {
    if(total_interaction_depth < 1e-6)
        return total_interaction_depth;
    return one_minus_exp_of_negative(total_interaction_depth);
}

double log_one_minus_exp_of_negative(double x) {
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

// The shared distributions were found for the interactions that the two
// processes held at Initialize. If either process has been given another
// collection since, each side evaluates them again.
template<typename ProcessType>
bool ProcessWeighter<ProcessType>::SharedDistributionsApply() const {
    return inj_process->GetInteractions() == shared_gen_interactions
        && phys_process->GetInteractions() == shared_phys_interactions;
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
    // A distribution object listed by both processes has the same density on
    // both sides, provided the two processes also have equal interactions. It
    // is then evaluated once, in GenerationProbability, and left out of both
    // products. Distinct objects are each evaluated on their own side, so a
    // weight never depends on the equal() of a distribution.
    auto const & gen_interactions = inj_process->GetInteractions();
    auto const & phys_interactions = phys_process->GetInteractions();
    bool const same_interactions = gen_interactions && phys_interactions
        && (gen_interactions == phys_interactions || *gen_interactions == *phys_interactions);
    unique_gen_distributions = GetInjectionDistributions();
    bounds_from_distribution = false;
    for(auto const & distribution : unique_gen_distributions) {
        auto vertex = dynamic_cast<siren::distributions::VertexPositionDistribution const *>(distribution.get());
        if(vertex && vertex->ProvidesExternalBounds()) bounds_from_distribution = true;
    }
    unique_phys_distributions = phys_process->GetPhysicalDistributions();
    shared_distributions.clear();
    cancelled_distribution_names.clear();
    shared_gen_interactions = gen_interactions;
    shared_phys_interactions = phys_interactions;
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

    // A proposal must share a measure with the physical density of its
    // signature. Check each signature now, not at the first event.
    for(auto const & entry : inj_process->GetFinalStateProposals()) {
        siren::dataclasses::InteractionRecord record;
        record.signature = entry.first;
        WeightingConvention(record);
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

// Interaction depth (dimensionless) between the two bounds.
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
    double total_interaction_depth = InteractionDepth(bounds, record);
    if (bounds_from_distribution)
        return -std::expm1(-total_interaction_depth);
    return interaction_probability_from_depth(total_interaction_depth);
}

template<typename ProcessType>
double ProcessWeighter<ProcessType>::SurvivalProbability(std::tuple<siren::math::Vector3D, siren::math::Vector3D> const & bounds, siren::dataclasses::InteractionRecord const & record) const {
    // exp(-depth) directly: 1 - InteractionProbability has a relative error of
    // about 1e-16 / survival and rounds a survival below ~5e-17 to zero.
    double total_interaction_depth = InteractionDepth(bounds, record);
    if(std::isnan(total_interaction_depth) || total_interaction_depth < 0.0) {
        std::ostringstream message;
        message.precision(17);
        message << "SurvivalProbability: interaction depth " << total_interaction_depth
                << " is negative or NaN; check the decay widths and cross sections";
        throw std::runtime_error(message.str());
    }
    return std::exp(-total_interaction_depth);
}

template<typename ProcessType>
double ProcessWeighter<ProcessType>::NormalizedPositionProbability(
        std::tuple<siren::math::Vector3D, siren::math::Vector3D> const & bounds,
        siren::dataclasses::InteractionRecord const & record) const {
    auto inputs = BuildTransportInputs(record);
    return NormalizedPositionProbabilityFromInputs(
        bounds, inputs, InteractionDepthFromInputs(bounds, inputs));
}

// Density of the vertex position along the path (m^-1), given an interaction
// between the bounds. total_interaction_depth is the depth between the bounds.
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

    if (bounds_from_distribution) {
        if (interaction_density == 0) return 0;
        if (!(interaction_density > 0) || !std::isfinite(interaction_density) ||
            !(total_interaction_depth > 0) || !(traversed_interaction_depth >= 0))
            throw siren::utilities::WeightCalculationError("Invalid interaction density or depth on segment");
        double log_density = std::log(interaction_density) - traversed_interaction_depth
            - std::log(-std::expm1(-total_interaction_depth));
        double position_density = std::exp(log_density);
        if (position_density == 0)
            throw siren::utilities::WeightCalculationError("Positive segment position density underflowed");
        if (!std::isfinite(position_density))
            throw siren::utilities::WeightCalculationError("Unrepresentable segment position density");
        return position_density;
    }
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

template<typename ProcessType>
double ProcessWeighter<ProcessType>::CreationSurvival(std::tuple<siren::math::Vector3D, siren::math::Vector3D> const & bounds, siren::dataclasses::InteractionRecord const & record) const {
    if(!phys_process->GetWeightingMode().survival_from_creation) {
        return 1.0;
    }
    // A record outside the distribution's support has the empty bounds
    // ((0,0,0),(0,0,0)) and a zero generation density; leave it to the
    // existing off-support handling.
    if(std::get<0>(bounds) == std::get<1>(bounds)) {
        return 1.0;
    }
    std::tuple<siren::math::Vector3D, siren::math::Vector3D> upstream(
        siren::math::Vector3D(record.primary_initial_position), std::get<0>(bounds));
    double depth = InteractionDepth(upstream, record);
    if(std::isnan(depth) || depth < 0.0) {
        std::ostringstream message;
        message.precision(17);
        message << "CreationSurvival: interaction depth " << depth << " from the creation point "
                << "to the injection bounds is negative or NaN; check the decay widths and "
                << "cross sections";
        throw siren::utilities::WeightCalculationError(message.str());
    }
    double survival = std::exp(-depth);
    if(!(survival >= std::numeric_limits<double>::min())) {
        std::ostringstream message;
        message.precision(17);
        message << "CreationSurvival: exp(-" << depth << ") from the creation point to the "
                << "injection bounds is below the smallest normal double; the weight cannot "
                << "be represented";
        throw siren::utilities::WeightCalculationError(message.str());
    }
    return survival;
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
        VertexWeightFactors * factors) const {

    double physical_probability = 1.0;
    auto mode = phys_process->GetWeightingMode();
    bool const segment = bounds_from_distribution;
    auto multiply = [&](double first, double second) {
        double product = first * second;
        if (segment && first > 0 && second > 0 && product == 0) {
            if (!factors) throw siren::utilities::WeightCalculationError("Positive segment weight product underflowed");
            factors->flags.emplace_back("Positive segment weight product underflowed");
            return std::numeric_limits<double>::quiet_NaN();
        }
        return product;
    };
    if (segment) {
        for (auto const & dist : unique_phys_distributions) {
            auto table = dynamic_cast<siren::distributions::PrimaryExternalDistribution const *>(dist.get());
            if (table && table->PhysicalDensity(detector_model, phys_process->GetInteractions(), record) == 0)
                return 0;
        }
    }
    if (mode.compute_interaction_probability || mode.compute_position_probability) {
        // Both transport factors use the same cross sections, intersections
        // and total interaction depth, so these are computed once.
        TransportInputs inputs = BuildTransportInputs(record);
        double total_interaction_depth = InteractionDepthFromInputs(bounds, inputs);
        if (mode.compute_interaction_probability) {
            double probability;
            if (segment)
                probability = -std::expm1(-total_interaction_depth);
            else
                probability = interaction_probability_from_depth(total_interaction_depth);
            if (factors) factors->interaction_prob = probability;
            physical_probability = multiply(physical_probability, probability);
        }
        if (mode.compute_position_probability) {
            double probability;
            try {
                probability = NormalizedPositionProbabilityFromInputs(
                    bounds, inputs, total_interaction_depth);
            } catch (siren::utilities::WeightCalculationError const & error) {
                if (!factors) throw;
                factors->flags.push_back(error.what());
                factors->position_prob = std::numeric_limits<double>::quiet_NaN();
                return factors->position_prob;
            }
            if (factors) factors->position_prob = probability;
            physical_probability = multiply(physical_probability, probability);
        }
    }
    if (mode.survival_from_creation) {
        double probability = CreationSurvival(bounds, record);
        if (factors) factors->survival = probability;
        physical_probability = multiply(physical_probability, probability);
    }
    physical_probability = multiply(physical_probability, PhysicalFinalStateProbability(
        detector_model, *phys_process, record, convention));
    if(physical_probability < 0.0 || !std::isfinite(physical_probability))
        return physical_probability;

    for(auto physical_dist : unique_phys_distributions) {
        double density = physical_dist->PhysicalDensity(detector_model, phys_process->GetInteractions(), record);
        if(density < 0.0 || !std::isfinite(density))
            return density;
        physical_probability = multiply(physical_probability, density);
    }
    if(!std::isfinite(physical_probability))
        return physical_probability;

    // Needed only if a process was given other interactions after Initialize.
    if(!SharedDistributionsApply()) {
        for(auto const & distribution : shared_distributions) {
            double density = distribution->PhysicalDensity(detector_model, phys_process->GetInteractions(), record);
            if(density < 0.0 || !std::isfinite(density))
                return density;
            physical_probability = multiply(physical_probability, density);
        }
    }
    if(normalization < 0.0 || !std::isfinite(normalization))
        return normalization;
    return multiply(normalization, physical_probability);
}

template<typename ProcessType>
double ProcessWeighter<ProcessType>::GenerationProbability(siren::dataclasses::InteractionTreeDatum const & datum ) const {

    return GenerationProbability(datum, WeightingConvention(datum.record));
}

template<typename ProcessType>
double ProcessWeighter<ProcessType>::GenerationProbability(
        siren::dataclasses::InteractionTreeDatum const & datum,
        PhaseSpaceConvention const & convention) const {

    double gen_probability = GenerationFinalStateProbability(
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
    // A shared distribution is not multiplied in. A zero density still means
    // that this injector cannot produce the event.
    bool const shared = SharedDistributionsApply();
    for(auto const & distribution : shared_distributions) {
        double density = distribution->GenerationProbability(detector_model, inj_process->GetInteractions(), datum.record);
        if(density < 0.0 || !std::isfinite(density))
            return density;
        if(!shared)
            gen_probability *= density;
        else if(density == 0.0)
            gen_probability = 0.0;
    }
    return gen_probability;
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
std::vector<std::shared_ptr<siren::distributions::PrimaryInjectionDistribution>> const & PrimaryProcessWeighter::GetInjectionDistributions() {
    return inj_process->GetPrimaryInjectionDistributions();
}

template<>
std::vector<std::shared_ptr<siren::distributions::SecondaryInjectionDistribution>> const & SecondaryProcessWeighter::GetInjectionDistributions() {
    return inj_process->GetSecondaryInjectionDistributions();
}

} // namespace injection
} // namespace siren

#endif // SIREN_Weighter_TCC
