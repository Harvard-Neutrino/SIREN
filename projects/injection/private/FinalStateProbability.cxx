#include "SIREN/injection/FinalStateProbability.h"
#include "SIREN/injection/PhaseSpaceChannel.h"
#include "SIREN/injection/Process.h"
#include "InteractionSelection.h"

#include <vector>                                                 // for vector
#include <cmath>                                                  // for isfinite
#include <cstddef>                                                // for size_t
#include <string>                                                 // for to_string
#include <sstream>

#include "SIREN/utilities/Errors.h"                     // for WeightCalculationError
#include "SIREN/interactions/CrossSection.h"            // for Cro...
#include "SIREN/interactions/InteractionCollection.h"  // for Cro...
#include "SIREN/interactions/Decay.h"                   // for Decay
#include "SIREN/dataclasses/InteractionRecord.h"         // for Int...
#include "SIREN/dataclasses/InteractionSignature.h"      // for Int...
#include "SIREN/detector/DetectorModel.h"                   // for Ear...

// The final-state factor of an event weight at one vertex.
//
// At a vertex the primary can undergo one of several interactions: each
// (model, signature) pair available there is a candidate, with a rate (see
// InteractionCandidate). The final-state factor for a record is
//
//     P(signature) * p(final state | signature),
//
// where P(signature) = (rate of the candidates with the record's signature)
// / (rate of all candidates), and p is a density in the final-state variables.
// A density is only defined with respect to a set of variables, here a
// PhaseSpaceConvention (topology and measure). The injection and physical
// densities are both expressed in one common convention before their ratio
// is taken.

namespace siren {
namespace injection {

namespace {

// Express a model's density in the `target` convention. Raises if the
// topologies differ or the measures have no known conversion.
double ConvertFinalStateDensity(
    double density,
    siren::dataclasses::PhaseSpaceTopology source_topology,
    siren::dataclasses::PhaseSpaceMeasure const & source_measure,
    PhaseSpaceConvention const & target,
    siren::dataclasses::InteractionRecord const & record)
{
    if (source_topology != target.topology) {
        throw siren::utilities::MeasureCompatibilityError(
            "Final-state topology does not match the requested weighting "
            "convention [siren-docs: errors#measure-compat]");
    }
    if (source_measure == target.measure) return density;
    return ConvertDensity(
        density, source_measure, target.measure, source_topology, record);
}

// The interaction candidates at a vertex and their summed rates. Enumerating
// candidates traverses the geometry, so each probability enumerates them once.
struct CandidateRates {
    std::vector<detail::InteractionCandidate> candidates;
    double total = 0.0;     // sum of the rates of all candidates
    double selected = 0.0;  // sum over candidates with the record's signature
};

// Enumerate the candidates at the record's vertex and sum their rates.

CandidateRates AccumulateRates(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record)
{
    CandidateRates rates;
    rates.candidates = detail::EnumerateInteractionCandidates(
        detector_model, interactions, record);
    for (detail::InteractionCandidate const & candidate : rates.candidates) {
        rates.total += candidate.rate;
        if (candidate.signature == record.signature) {
            rates.selected += candidate.rate;
        }
    }
    return rates;
}

// Sum of rate * density over the candidates with the record's signature, with
// each model's density expressed in `convention`. Not normalized: divide by
// the total rate for P(signature) * p(final state | signature), or by the
// selected rate for p(final state | signature).
double RateWeightedFinalStateProbability(
    std::vector<detail::InteractionCandidate> const & candidates,
    siren::dataclasses::InteractionRecord const & record,
    PhaseSpaceConvention const & convention)
{
    double selected_final_state = 0.0;
    for (detail::InteractionCandidate const & candidate : candidates) {
        if (candidate.signature != record.signature) continue;
        double density;
        if (auto decay = std::dynamic_pointer_cast<siren::interactions::Decay>(
                candidate.interaction)) {
            density = ConvertFinalStateDensity(
                decay->FinalStateProbability(record),
                decay->TopologyForSignature(candidate.signature),
                decay->MeasureForSignature(candidate.signature),
                convention, record);
        } else if (auto cross_section =
                std::dynamic_pointer_cast<siren::interactions::CrossSection>(
                    candidate.interaction)) {
            density = ConvertFinalStateDensity(
                cross_section->FinalStateProbability(record),
                cross_section->TopologyForSignature(candidate.signature),
                cross_section->MeasureForSignature(candidate.signature),
                convention, record);
        } else {
            throw siren::utilities::ConfigurationError(
                "Interaction candidate is neither a CrossSection nor a Decay "
                "[siren-docs: errors#configuration]");
        }
        selected_final_state += candidate.rate * density;
    }

    return selected_final_state;
}

// P(signature) * p(final state | signature) for the record. With a proposal
// (`phase_space` not null) the density is the proposal's; otherwise it is the
// rate-weighted density of the interaction models.
double RateWeightedProbability(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    CandidateRates const & rates,
    siren::dataclasses::InteractionRecord const & record,
    MultiChannelPhaseSpace const * phase_space,
    PhaseSpaceConvention const & convention)
{
    if (rates.total == 0) return 0.0;
    if (phase_space) {
        if (rates.selected == 0) return 0.0;
        double density = phase_space->DensityIn(detector_model, record, convention);
        return (rates.selected * density) / rates.total;
    }
    return RateWeightedFinalStateProbability(rates.candidates, record, convention)
        / rates.total;
}

// One convention in which every model that can produce the record's
// signature can express its density. Raises if the models declare conventions
// with no common measure. Returns an unspecified convention if no model
// produces the signature.
PhaseSpaceConvention SelectedFinalStateConvention(
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record)
{
    PhaseSpaceConvention result;
    bool any_model = false;
    // Combine one model's declared convention with those seen so far.
    auto include = [&](siren::dataclasses::PhaseSpaceTopology topology,
                       siren::dataclasses::PhaseSpaceMeasure const & measure) {
        PhaseSpaceConvention declared;
        declared.topology = topology;
        declared.measure = measure;
        result = any_model
            ? ResolveCommonFinalStateConvention(result, declared) : declared;
        any_model = true;
    };

    for (auto const & decay : interactions->GetDecays()) {
        for (auto const & signature :
             decay->GetPossibleSignaturesFromParent(
                 record.signature.primary_type)) {
            if (signature != record.signature) continue;
            include(decay->TopologyForSignature(signature),
                    decay->MeasureForSignature(signature));
        }
    }
    for (auto const & target_xs : interactions->GetCrossSectionsByTarget()) {
        for (auto const & cross_section : target_xs.second) {
            for (auto const & signature :
                 cross_section->GetPossibleSignaturesFromParents(
                     record.signature.primary_type, target_xs.first)) {
                if (signature != record.signature) continue;
                include(cross_section->TopologyForSignature(signature),
                        cross_section->MeasureForSignature(signature));
            }
        }
    }
    return result;
}

} // anonymous namespace

// Of two conventions with the same topology, return the one into which the
// other's density can be converted. Raises if neither conversion exists.
PhaseSpaceConvention ResolveCommonFinalStateConvention(
    PhaseSpaceConvention const & first,
    PhaseSpaceConvention const & second)
{
    if (first == second) return first;

    if (first.topology != second.topology) {
        std::ostringstream oss;
        oss << "Final-state densities have different topologies ("
            << siren::dataclasses::PhaseSpaceTopologyName(first.topology)
            << " and "
            << siren::dataclasses::PhaseSpaceTopologyName(second.topology)
            << "); there is no common pointwise convention "
            << "[siren-docs: errors#measure-compat]";
        throw siren::utilities::MeasureCompatibilityError(oss.str());
    }

    if (PhaseSpaceDensityConvertible(
            first.topology, first.measure, second.measure)) {
        return second;
    }
    if (PhaseSpaceDensityConvertible(
            first.topology, second.measure, first.measure)) {
        return first;
    }

    std::ostringstream oss;
    oss << "Final-state densities use incompatible measures ("
        << siren::dataclasses::PhaseSpaceMeasureName(first.measure)
        << " and "
        << siren::dataclasses::PhaseSpaceMeasureName(second.measure)
        << ") within "
        << siren::dataclasses::PhaseSpaceTopologyName(first.topology)
        << "; there is no common pointwise convention "
        << "[siren-docs: errors#measure-compat]";
    throw siren::utilities::MeasureCompatibilityError(oss.str());
}

namespace {

// p(final state | signature) from the interaction models, in `convention`.
double SelectedFinalStateProbability(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record,
    PhaseSpaceConvention const & convention)
{
    // If one model produces the signature, its density is the answer and no
    // rates are needed. If several do, the answer is their rate-weighted mean.
    std::size_t matching_count = 0;
    double direct_density = 0.0;
    if (interactions->HasDecays()) {
        for (auto const & decay : interactions->GetDecays()) {
            for (auto const & sig :
                 decay->GetPossibleSignaturesFromParent(
                     record.signature.primary_type)) {
                if (sig == record.signature) {
                    ++matching_count;
                    direct_density = ConvertFinalStateDensity(
                        decay->FinalStateProbability(record),
                        decay->TopologyForSignature(sig),
                        decay->MeasureForSignature(sig),
                        convention, record);
                }
            }
        }
    }
    if (interactions->HasCrossSections()) {
        for (auto const & xs_list : interactions->GetCrossSectionsByTarget()) {
            for (auto const & xs : xs_list.second) {
                for (auto const & sig :
                     xs->GetPossibleSignaturesFromParents(
                         record.signature.primary_type,
                         xs_list.first)) {
                    if (sig == record.signature) {
                        ++matching_count;
                        direct_density = ConvertFinalStateDensity(
                            xs->FinalStateProbability(record),
                            xs->TopologyForSignature(sig),
                            xs->MeasureForSignature(sig),
                            convention, record);
                    }
                }
            }
        }
    }
    if (matching_count <= 1) return matching_count == 1 ? direct_density : 0.0;

    CandidateRates rates = AccumulateRates(detector_model, interactions, record);
    if (rates.selected <= 0.0 || !std::isfinite(rates.selected)) {
        throw siren::utilities::WeightCalculationError(
            "SelectedFinalStateProbability: cannot form a rate-conditional "
            "density from selected_rate=" + std::to_string(rates.selected));
    }
    double conditional_density = RateWeightedFinalStateProbability(
        rates.candidates, record, convention) / rates.selected;
    if (!std::isfinite(conditional_density)) {
        throw siren::utilities::WeightCalculationError(
            "SelectedFinalStateProbability: rate-conditional density is "
            "non-finite");
    }
    return conditional_density;
}

} // anonymous namespace

// P(signature): the rate of the candidates with the record's signature over
// the rate of all candidates. Zero if there is no candidate.
double ChannelSelectionProbability(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record)
{
    CandidateRates rates = AccumulateRates(detector_model, interactions, record);
    if (rates.total == 0) return 0.0;
    return rates.selected / rates.total;
}

// P(signature) for a vertex whose position is given. One if at most one
// candidate exists, so that a single decay or scattering needs no rate.
// Raises where ChannelSelectionProbability would return zero or a non-finite
// value.
double FixedVertexChannelSelectionProbability(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record)
{
    CandidateRates rates = AccumulateRates(detector_model, interactions, record);
    double total_rate = rates.total;
    double selected_rate = rates.selected;
    std::size_t candidate_count = rates.candidates.size();

    if (candidate_count <= 1) {
        return 1.0;
    }

    // Several candidates compete, so the factor needs a valid total rate.
    if (total_rate <= 0.0) {
        throw siren::utilities::WeightCalculationError(
            "FixedVertexChannelSelectionProbability: total interaction rate is "
            "non-positive (" + std::to_string(total_rate) + ") across "
            + std::to_string(candidate_count)
            + " competing channels; cannot form the channel-selection factor.");
    }
    double probability = selected_rate / total_rate;
    if (not std::isfinite(probability)) {
        throw siren::utilities::WeightCalculationError(
            "FixedVertexChannelSelectionProbability: non-finite channel-selection "
            "probability (selected_rate=" + std::to_string(selected_rate)
            + ", total_rate=" + std::to_string(total_rate) + ").");
    }
    return probability;
}

// P(signature) * p(final state | signature) from the interaction models.
// Applies to decays as well as cross sections.
double CrossSectionProbability(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record)
{
    auto convention = SelectedFinalStateConvention(interactions, record);
    CandidateRates rates = AccumulateRates(detector_model, interactions, record);
    return RateWeightedProbability(detector_model, rates, record, nullptr, convention);
}

// The same, with the density taken from a proposal.
double CrossSectionProbabilityWithPhaseSpace(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record,
    MultiChannelPhaseSpace const & phase_space)
{
    auto convention = phase_space.CommonConvention();
    CandidateRates rates = AccumulateRates(detector_model, interactions, record);
    return RateWeightedProbability(detector_model, rates, record, &phase_space, convention);
}

// The convention of a process's final-state density for this record: that of
// its proposal if it has one, otherwise that of its interaction models.
PhaseSpaceConvention ProcessFinalStateConvention(
    PhysicalProcess const & process,
    siren::dataclasses::InteractionRecord const & record)
{
    auto phase_space = process.GetPhaseSpace(record.signature);
    if (phase_space) return phase_space->CommonConvention();
    if (!process.GetInteractions()) return PhaseSpaceConvention();
    return SelectedFinalStateConvention(process.GetInteractions(), record);
}

// The final-state factor of a process in the weight, in `convention`. A
// propagated vertex uses the rates at the vertex. A fixed vertex multiplies
// the density by FixedVertexChannelSelectionProbability.
double ProcessFinalStateProbability(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    PhysicalProcess const & process,
    siren::dataclasses::InteractionRecord const & record,
    PhaseSpaceConvention const & convention)
{
    auto interactions = process.GetInteractions();
    auto phase_space = process.GetPhaseSpace(record.signature);
    if (process.GetWeightingMode().compute_interaction_probability) {
        CandidateRates rates = AccumulateRates(detector_model, interactions, record);
        return RateWeightedProbability(
            detector_model, rates, record, phase_space.get(), convention);
    }
    double density = phase_space
        ? phase_space->DensityIn(detector_model, record, convention)
        : SelectedFinalStateProbability(
            detector_model, interactions, record, convention);
    return density * FixedVertexChannelSelectionProbability(
        detector_model, interactions, record);
}

// The final-state factor with which the injector generated the record, in the
// process's own convention. Always uses the rates at the vertex, as the
// injector does when it selects the interaction.
double ProcessGenerationProbability(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    PhysicalProcess const & process,
    siren::dataclasses::InteractionRecord const & record)
{
    auto phase_space = process.GetPhaseSpace(record.signature);
    auto interactions = process.GetInteractions();
    auto convention = phase_space
        ? phase_space->CommonConvention()
        : SelectedFinalStateConvention(interactions, record);
    CandidateRates rates = AccumulateRates(detector_model, interactions, record);
    return RateWeightedProbability(
        detector_model, rates, record, phase_space.get(), convention);
}

} // namespace injection
} // namespace siren
