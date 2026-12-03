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
#include <set>                                                    // for set
#include <sstream>                                                // for ost...
#include <stdexcept>                                              // for out...
#include <sstream>

#include <type_traits>

#include "SIREN/interactions/Decay.h"            // for Dec...
#include "SIREN/interactions/CrossSection.h"            // for Cro...
#include "SIREN/interactions/InteractionCollection.h"  // for Cro...
#include "SIREN/injection/PhaseSpaceChannel.h"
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

template<typename ProcessType>
bool ProcessWeighter<ProcessType>::MatchingInteractionContext() const {
    auto const & gen_interactions = inj_process->GetInteractions();
    auto const & phys_interactions = phys_process->GetInteractions();
    return gen_interactions && phys_interactions
        && (gen_interactions == phys_interactions || *gen_interactions == *phys_interactions);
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
    bool const matching_interactions = MatchingInteractionContext();
    unique_gen_distributions = GetInjectionDistributions();
    unique_phys_distributions = phys_process->GetPhysicalDistributions();
    cancelled_distribution_names.clear();
    cancelled_gen_distributions.clear();
    cancelled_phys_distributions.clear();
    for(typename std::vector<std::shared_ptr<typename ProcessType::InjectionType>>::reverse_iterator gen_it = unique_gen_distributions.rbegin();
            gen_it != unique_gen_distributions.rend(); ++gen_it) {
        for(std::vector<std::shared_ptr<siren::distributions::WeightableDistribution>>::reverse_iterator phys_it = unique_phys_distributions.rbegin();
                phys_it != unique_phys_distributions.rend(); ++phys_it) {
            if(matching_interactions && (*gen_it) && (*phys_it) && **gen_it == **phys_it
                    && !(*phys_it)->PhysicalDensityDiffers()) {
                cancelled_distribution_names.push_back((*gen_it)->Name());
                cancelled_gen_distributions.push_back(*gen_it);
                cancelled_phys_distributions.push_back(*phys_it);
                unique_gen_distributions.erase(std::next(gen_it).base());
                unique_phys_distributions.erase(std::next(phys_it).base());
                break;
            }
        }
    }

    // A proposal registered on either process must share a measure with the
    // other process's density. Check each signature now, not at the first event.
    std::set<siren::dataclasses::InteractionSignature> proposal_signatures;
    for(auto const & entry : inj_process->GetPhaseSpaceMap())
        proposal_signatures.insert(entry.first);
    for(auto const & entry : phys_process->GetPhaseSpaceMap())
        proposal_signatures.insert(entry.first);
    for(auto const & signature : proposal_signatures) {
        siren::dataclasses::InteractionRecord record;
        record.signature = signature;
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

template<typename ProcessType>
double ProcessWeighter<ProcessType>::InteractionDepth(
        std::tuple<siren::math::Vector3D, siren::math::Vector3D> const & bounds,
        siren::dataclasses::InteractionRecord const & record) const {
    using siren::detector::DetectorPosition;
    auto inputs = BuildTransportInputs(record);
    return detector_model->GetInteractionDepthInCGS(
        inputs.intersections, DetectorPosition(std::get<0>(bounds)),
        DetectorPosition(std::get<1>(bounds)), inputs.targets,
        inputs.total_cross_sections, inputs.total_decay_length);
}

template<typename ProcessType>
double ProcessWeighter<ProcessType>::InteractionProbability(std::tuple<siren::math::Vector3D, siren::math::Vector3D> const & bounds, siren::dataclasses::InteractionRecord const & record) const {
    double total_interaction_depth = InteractionDepth(bounds, record);

    if (phys_process->GetWeightingMode().bound_source == siren::dataclasses::VertexWeightingMode::BoundSource::Distribution)
        return -std::expm1(-total_interaction_depth);

    double interaction_probability;
    if(total_interaction_depth < 1e-6) {
        interaction_probability = total_interaction_depth;
    } else {
        interaction_probability = one_minus_exp_of_negative(total_interaction_depth);
    }
    return interaction_probability;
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
    using siren::detector::DetectorPosition;
    auto inputs = BuildTransportInputs(record);

    double total_interaction_depth = detector_model->GetInteractionDepthInCGS(
        inputs.intersections, DetectorPosition(std::get<0>(bounds)),
        DetectorPosition(std::get<1>(bounds)), inputs.targets,
        inputs.total_cross_sections, inputs.total_decay_length);
    double traversed_interaction_depth = detector_model->GetInteractionDepthInCGS(
        inputs.intersections, DetectorPosition(std::get<0>(bounds)),
        inputs.vertex, inputs.targets, inputs.total_cross_sections,
        inputs.total_decay_length);
    double interaction_density = detector_model->GetInteractionDensity(
        inputs.intersections, inputs.vertex, inputs.targets,
        inputs.total_cross_sections, inputs.total_decay_length); // m^-1

    if (phys_process->GetWeightingMode().bound_source == siren::dataclasses::VertexWeightingMode::BoundSource::Distribution) {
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
    return ResolveCommonFinalStateConvention(
        ProcessFinalStateConvention(*inj_process, record),
        ProcessFinalStateConvention(*phys_process, record));
}

template<typename ProcessType>
double ProcessWeighter<ProcessType>::PhysicalProbability(
        std::tuple<siren::math::Vector3D, siren::math::Vector3D> const & bounds,
        siren::dataclasses::InteractionRecord const & record,
        PhaseSpaceConvention const & convention,
        VertexWeightFactors * factors) const {

    double physical_probability = 1.0;
    auto mode = phys_process->GetWeightingMode();
    bool const segment = mode.bound_source == siren::dataclasses::VertexWeightingMode::BoundSource::Distribution;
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
    if (mode.compute_interaction_probability) {
        double probability = InteractionProbability(bounds, record);
        if (factors) factors->interaction_prob = probability;
        physical_probability = multiply(physical_probability, probability);
    }
    if (mode.compute_position_probability) {
        double probability;
        try {
            probability = NormalizedPositionProbability(bounds, record);
        } catch (siren::utilities::WeightCalculationError const & error) {
            if (!factors) throw;
            factors->flags.push_back(error.what());
            factors->position_prob = std::numeric_limits<double>::quiet_NaN();
            return factors->position_prob;
        }
        if (factors) factors->position_prob = probability;
        physical_probability = multiply(physical_probability, probability);
    }
    if (mode.survival_from_creation) {
        double probability = CreationSurvival(bounds, record);
        if (factors) factors->survival = probability;
        physical_probability = multiply(physical_probability, probability);
    }
    physical_probability = multiply(physical_probability, ProcessFinalStateProbability(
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

    bool const cancel_physical = MatchingInteractionContext();
    for(auto const & distribution : cancelled_phys_distributions) {
        double density = distribution->PhysicalDensity(detector_model, phys_process->GetInteractions(), record);
        if(density < 0.0 || !std::isfinite(density))
            return density;
        if(!cancel_physical)
            physical_probability = multiply(physical_probability, density);
        else if(density == 0.0)
            physical_probability = 0.0;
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

    double gen_probability = ProcessFinalStateProbability(
        detector_model, *inj_process, datum.record, convention, true);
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
    bool const cancel_generation = MatchingInteractionContext();
    for(auto const & distribution : cancelled_gen_distributions) {
        double density = distribution->GenerationProbability(detector_model, inj_process->GetInteractions(), datum.record);
        if(density < 0.0 || !std::isfinite(density))
            return density;
        if(!cancel_generation)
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
