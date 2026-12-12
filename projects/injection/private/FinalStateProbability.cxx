#include "SIREN/injection/FinalStateProbability.h"
#include "SIREN/injection/FinalStateProposal.h"
#include "SIREN/injection/PhaseSpaceDensity.h"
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
// (model, signature) pair available there is a candidate, with an interaction
// density in 1/cm (see InteractionCandidate). The final-state factor for a
// record is
//
//     P(signature) * p(final state | signature),
//
// where P(signature) = (interaction density of the candidates with the
// record's signature) / (interaction density of all candidates), and p is a
// density in the final-state variables.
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
    return ConvertPhaseSpaceDensity(
        density, source_measure, target.measure, source_topology, record);
}

// A model's final-state density for the record, expressed in `convention`.
// Model is Decay or CrossSection. The two classes have these methods under
// the same names but share no base class that declares them.
template<typename Model>
double ModelDensityInConvention(
    Model const & model,
    siren::dataclasses::InteractionSignature const & signature,
    siren::dataclasses::InteractionRecord const & record,
    PhaseSpaceConvention const & convention)
{
    return ConvertFinalStateDensity(
        model.FinalStateProbability(record),
        model.TopologyForSignature(signature),
        model.MeasureForSignature(signature),
        convention, record);
}

// Call visit(model) for every decay and cross section of the collection that
// can produce the record's signature. `visit` is a generic lambda, because
// the model is a Decay or a CrossSection.
template<typename Visit>
void ForEachModelWithSignature(
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record,
    Visit && visit)
{
    for (auto const & decay : interactions->GetDecays()) {
        for (auto const & signature :
             decay->GetPossibleSignaturesFromParent(
                 record.signature.primary_type)) {
            if (signature == record.signature) visit(*decay);
        }
    }
    for (auto const & target_xs : interactions->GetCrossSectionsByTarget()) {
        for (auto const & cross_section : target_xs.second) {
            for (auto const & signature :
                 cross_section->GetPossibleSignaturesFromParents(
                     record.signature.primary_type, target_xs.first)) {
                if (signature == record.signature) visit(*cross_section);
            }
        }
    }
}

// The candidates at a vertex and their summed interaction densities [1/cm].
// Enumerating candidates traverses the geometry, so each probability
// enumerates them once.
struct CandidateInteractionDensities {
    std::vector<detail::InteractionCandidate> candidates;
    double total = 0.0;               // sum over all candidates
    double matching_signature = 0.0;  // sum over candidates with the record's signature
};

// Enumerate the candidates at the record's vertex and sum their interaction
// densities.

CandidateInteractionDensities SumCandidateInteractionDensities(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record)
{
    CandidateInteractionDensities densities;
    densities.candidates = detail::EnumerateInteractionCandidates(
        detector_model, interactions, record);
    for (detail::InteractionCandidate const & candidate : densities.candidates) {
        densities.total += candidate.interaction_density;
        if (candidate.signature == record.signature) {
            densities.matching_signature += candidate.interaction_density;
        }
    }
    return densities;
}

// Sum of (interaction density) * (final-state density) over the candidates
// with the record's signature, with each model's final-state density expressed
// in `convention`. Not normalized: divide by densities.total for
// P(signature) * p(final state | signature), or by densities.matching_signature for
// p(final state | signature).
double SumWeightedFinalStateDensity(
    std::vector<detail::InteractionCandidate> const & candidates,
    siren::dataclasses::InteractionRecord const & record,
    PhaseSpaceConvention const & convention)
{
    double weighted_density = 0.0;
    for (detail::InteractionCandidate const & candidate : candidates) {
        if (candidate.signature != record.signature) continue;
        double density;
        if (auto decay = std::dynamic_pointer_cast<siren::interactions::Decay>(
                candidate.interaction)) {
            density = ModelDensityInConvention(
                *decay, candidate.signature, record, convention);
        } else if (auto cross_section =
                std::dynamic_pointer_cast<siren::interactions::CrossSection>(
                    candidate.interaction)) {
            density = ModelDensityInConvention(
                *cross_section, candidate.signature, record, convention);
        } else {
            throw siren::utilities::ConfigurationError(
                "Interaction candidate is neither a CrossSection nor a Decay "
                "[siren-docs: errors#configuration]");
        }
        weighted_density += candidate.interaction_density * density;
    }

    return weighted_density;
}

// P(signature) * p(final state | signature) for the record. With a proposal
// (`proposal` not null) the density is the proposal's; otherwise it is the
// mean density of the interaction models, weighted by interaction density.
double SignatureAndFinalStateProbabilityInConvention(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    CandidateInteractionDensities const & densities,
    siren::dataclasses::InteractionRecord const & record,
    FinalStateProposal const * proposal,
    PhaseSpaceConvention const & convention)
{
    if (densities.total == 0) return 0.0;
    if (proposal) {
        if (densities.matching_signature == 0) return 0.0;
        double density = proposal->DensityIn(detector_model, record, convention);
        return (densities.matching_signature * density) / densities.total;
    }
    return SumWeightedFinalStateDensity(densities.candidates, record, convention)
        / densities.total;
}

// One convention in which every model that can produce the record's
// signature can express its density. Raises if the models declare conventions
// with no common measure. Returns an unspecified convention if no model
// produces the signature.
PhaseSpaceConvention ConventionForSignature(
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
            ? CommonConvention(result, declared) : declared;
        any_model = true;
    };

    ForEachModelWithSignature(interactions, record, [&](auto const & model) {
        include(model.TopologyForSignature(record.signature),
                model.MeasureForSignature(record.signature));
    });
    return result;
}

} // anonymous namespace

// Of two conventions with the same topology, return the one into which the
// other's density can be converted. Raises if neither conversion exists.
PhaseSpaceConvention CommonConvention(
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
double FinalStateDensityGivenSignature(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record,
    PhaseSpaceConvention const & convention)
{
    // If one model produces the signature, its density is the answer and no
    // interaction densities are needed. If several do, the answer is their
    // mean, weighted by interaction density.
    std::size_t matching_count = 0;
    double direct_density = 0.0;
    ForEachModelWithSignature(interactions, record, [&](auto const & model) {
        ++matching_count;
        direct_density = ModelDensityInConvention(
            model, record.signature, record, convention);
    });
    if (matching_count <= 1) return matching_count == 1 ? direct_density : 0.0;

    CandidateInteractionDensities densities = SumCandidateInteractionDensities(detector_model, interactions, record);
    if (densities.matching_signature <= 0.0 || !std::isfinite(densities.matching_signature)) {
        throw siren::utilities::WeightCalculationError(
            "FinalStateDensityGivenSignature: the interaction density of the "
            "record's signature is " + std::to_string(densities.matching_signature)
            + " 1/cm; cannot form the weighted mean density");
    }
    double conditional_density = SumWeightedFinalStateDensity(
        densities.candidates, record, convention) / densities.matching_signature;
    if (!std::isfinite(conditional_density)) {
        throw siren::utilities::WeightCalculationError(
            "FinalStateDensityGivenSignature: the weighted mean density is "
            "non-finite");
    }
    return conditional_density;
}

} // anonymous namespace

// P(signature): the interaction density of the candidates with the record's
// signature over that of all candidates. Zero if there is no candidate.
double SignatureProbability(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record)
{
    CandidateInteractionDensities densities =
        SumCandidateInteractionDensities(detector_model, interactions, record);
    if (densities.total == 0) return 0.0;
    return densities.matching_signature / densities.total;
}

// P(signature) for a vertex whose position is given. It differs from
// SignatureProbability in one case: if no candidate has a nonzero interaction
// density at the vertex, nothing competes and the factor is one. A fixed
// vertex may lie where the detector model has no material.
double FixedVertexSignatureProbability(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record)
{
    CandidateInteractionDensities densities =
        SumCandidateInteractionDensities(detector_model, interactions, record);
    if (densities.candidates.empty()) return 1.0;

    double probability = densities.matching_signature / densities.total;
    if (not std::isfinite(probability)) {
        throw siren::utilities::WeightCalculationError(
            "FixedVertexSignatureProbability: non-finite probability "
            "(matching interaction density "
            + std::to_string(densities.matching_signature) + " 1/cm, total "
            + std::to_string(densities.total) + " 1/cm).");
    }
    return probability;
}

// P(signature) * p(final state | signature) from the interaction models.
// Applies to decays as well as cross sections.
double SignatureAndFinalStateProbability(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record)
{
    auto convention = ConventionForSignature(interactions, record);
    CandidateInteractionDensities densities = SumCandidateInteractionDensities(detector_model, interactions, record);
    return SignatureAndFinalStateProbabilityInConvention(detector_model, densities, record, nullptr, convention);
}

// The same, with the density taken from a proposal.
double SignatureAndFinalStateProbabilityWithProposal(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record,
    FinalStateProposal const & proposal)
{
    auto convention = proposal.Convention();
    CandidateInteractionDensities densities = SumCandidateInteractionDensities(detector_model, interactions, record);
    return SignatureAndFinalStateProbabilityInConvention(detector_model, densities, record, &proposal, convention);
}

// ---- The physical side of the weight ----

// The convention of the physical final-state density for this record: that of
// the interaction models with the record's signature.
PhaseSpaceConvention PhysicalFinalStateConvention(
    PhysicalProcess const & process,
    siren::dataclasses::InteractionRecord const & record)
{
    if (!process.GetInteractions()) return PhaseSpaceConvention();
    return ConventionForSignature(process.GetInteractions(), record);
}

// The physical final-state factor, in `convention`. A propagated vertex uses
// the interaction densities at the vertex. A fixed vertex multiplies the
// density by FixedVertexSignatureProbability.
double PhysicalFinalStateProbability(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    PhysicalProcess const & process,
    siren::dataclasses::InteractionRecord const & record,
    PhaseSpaceConvention const & convention)
{
    auto interactions = process.GetInteractions();
    if (process.GetWeightingMode().compute_interaction_probability) {
        CandidateInteractionDensities densities = SumCandidateInteractionDensities(detector_model, interactions, record);
        return SignatureAndFinalStateProbabilityInConvention(
            detector_model, densities, record, nullptr, convention);
    }
    double density = FinalStateDensityGivenSignature(
        detector_model, interactions, record, convention);
    return density * FixedVertexSignatureProbability(
        detector_model, interactions, record);
}

// ---- The generation side of the weight ----

// The convention of the density from which an injection process draws the
// final state: that of its proposal for the signature, or else that of the
// interaction models.
PhaseSpaceConvention GenerationFinalStateConvention(
    InjectionProcess const & process,
    siren::dataclasses::InteractionRecord const & record)
{
    auto proposal = process.GetFinalStateProposal(record.signature);
    if (proposal) return proposal->Convention();
    if (!process.GetInteractions()) return PhaseSpaceConvention();
    return ConventionForSignature(process.GetInteractions(), record);
}

// The final-state factor with which an injection process generates the
// record, in `convention`. It does not depend on the weighting mode: the
// injector draws its candidate from the interaction densities at the vertex
// in every mode, and fails where no candidate has one.
double GenerationFinalStateProbability(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    InjectionProcess const & process,
    siren::dataclasses::InteractionRecord const & record,
    PhaseSpaceConvention const & convention)
{
    auto proposal = process.GetFinalStateProposal(record.signature);
    CandidateInteractionDensities densities = SumCandidateInteractionDensities(
        detector_model, process.GetInteractions(), record);
    return SignatureAndFinalStateProbabilityInConvention(
        detector_model, densities, record, proposal.get(), convention);
}

} // namespace injection
} // namespace siren
