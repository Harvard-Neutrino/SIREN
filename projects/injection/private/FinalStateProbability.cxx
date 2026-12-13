#include "SIREN/injection/FinalStateProbability.h"
#include "SIREN/injection/FinalStateProposal.h"
#include "SIREN/injection/PhaseSpaceDensity.h"
#include "SIREN/injection/Process.h"
#include "InteractionCandidates.h"

#include <vector>

#include "SIREN/utilities/Errors.h"
#include "SIREN/interactions/CrossSection.h"
#include "SIREN/interactions/InteractionCollection.h"
#include "SIREN/interactions/Decay.h"
#include "SIREN/dataclasses/InteractionRecord.h"
#include "SIREN/dataclasses/InteractionSignature.h"
#include "SIREN/detector/DetectorModel.h"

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
// PhaseSpaceConvention (topology and measure). The generation and the
// physical densities are both expressed in one common convention before
// their ratio is taken.

namespace siren {
namespace injection {

namespace {

// The convention in which every model of the collection that can produce the
// record's signature can express its density. Raises if they have no common
// measure; unspecified if no model produces the signature.
PhaseSpaceConvention ModelConvention(
    siren::interactions::InteractionCollection const & interactions,
    siren::dataclasses::InteractionRecord const & record)
{
    auto const & signature = record.signature;
    std::vector<PhaseSpaceConvention> declared;
    for (auto const & decay : interactions.GetDecays())
        for (auto const & s : decay->GetPossibleSignaturesFromParent(signature.primary_type))
            if (s == signature)
                declared.push_back({decay->TopologyForSignature(s), decay->MeasureForSignature(s)});
    for (auto const & [target, cross_sections] : interactions.GetCrossSectionsByTarget())
        for (auto const & xs : cross_sections)
            for (auto const & s : xs->GetPossibleSignaturesFromParents(signature.primary_type, target))
                if (s == signature)
                    declared.push_back({xs->TopologyForSignature(s), xs->MeasureForSignature(s)});
    if (declared.empty()) return PhaseSpaceConvention();
    return CommonConvention(declared);
}

// P(signature) * p(final state | signature) for the record, in `convention`.
// The candidates at the vertex give P(signature). The final-state density is
// the proposal's if one is given; otherwise it is the mean of the models'
// densities for the signature, weighted by their interaction densities.
double FinalStateFactor(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record,
    FinalStateProposal const * proposal,
    PhaseSpaceConvention const & convention)
{
    double total = 0.0;       // interaction density of all candidates [1/cm]
    double matching = 0.0;    // of the candidates with the record's signature
    double weighted = 0.0;    // sum of interaction density * model density
    for (auto const & candidate : detail::EnumerateInteractionCandidates(
             detector_model, interactions, record)) {
        total += candidate.interaction_density;
        if (candidate.signature != record.signature) continue;
        matching += candidate.interaction_density;
        if (proposal) continue;
        // Decay and CrossSection name these methods alike but share no base.
        auto model_density = [&](auto const & model) {
            return ConvertPhaseSpaceDensity(model.FinalStateProbability(record),
                {model.TopologyForSignature(candidate.signature),
                 model.MeasureForSignature(candidate.signature)},
                convention, record);
        };
        double density;
        if (auto decay = std::dynamic_pointer_cast<siren::interactions::Decay>(candidate.interaction))
            density = model_density(*decay);
        else if (auto xs = std::dynamic_pointer_cast<siren::interactions::CrossSection>(candidate.interaction))
            density = model_density(*xs);
        else
            throw siren::utilities::ConfigurationError(
                "Interaction candidate is neither a CrossSection nor a Decay "
                "[siren-docs: errors#configuration]");
        weighted += candidate.interaction_density * density;
    }
    if (total == 0) return 0.0;
    if (!proposal) return weighted / total;
    if (matching == 0) return 0.0;
    return (matching * proposal->DensityIn(detector_model, record, convention)) / total;
}

} // anonymous namespace

// P(signature): the interaction density of the candidates with the record's
// signature over that of all candidates. Zero if there is no candidate.
double SignatureProbability(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record)
{
    double total = 0.0;
    double matching = 0.0;
    for (auto const & candidate : detail::EnumerateInteractionCandidates(
             detector_model, interactions, record)) {
        total += candidate.interaction_density;
        if (candidate.signature == record.signature)
            matching += candidate.interaction_density;
    }
    if (total == 0) return 0.0;
    return matching / total;
}

// P(signature) * p(final state | signature) from the interaction models.
// Applies to decays as well as cross sections.
double SignatureAndFinalStateProbability(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record)
{
    return FinalStateFactor(detector_model, interactions, record, nullptr,
                            ModelConvention(*interactions, record));
}

// ---- The physical side of the weight ----

PhaseSpaceConvention PhysicalFinalStateConvention(
    PhysicalProcess const & process,
    siren::dataclasses::InteractionRecord const & record)
{
    if (!process.GetInteractions()) return PhaseSpaceConvention();
    return ModelConvention(*process.GetInteractions(), record);
}

double PhysicalSignatureAndFinalStateProbability(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    PhysicalProcess const & process,
    siren::dataclasses::InteractionRecord const & record,
    PhaseSpaceConvention const & convention)
{
    return FinalStateFactor(detector_model, process.GetInteractions(), record,
                            nullptr, convention);
}

// ---- The generation side of the weight ----

PhaseSpaceConvention GenerationFinalStateConvention(
    InjectionProcess const & process,
    siren::dataclasses::InteractionRecord const & record)
{
    auto proposal = process.GetFinalStateProposal(record.signature);
    if (proposal) return proposal->Convention();
    if (!process.GetInteractions()) return PhaseSpaceConvention();
    return ModelConvention(*process.GetInteractions(), record);
}

// The injector draws its candidate from the interaction densities at the
// vertex in every weighting mode, so P(signature) is the same as on the
// physical side; only the final-state density may be a proposal's.
double GenerationSignatureAndFinalStateProbability(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    InjectionProcess const & process,
    siren::dataclasses::InteractionRecord const & record,
    PhaseSpaceConvention const & convention)
{
    auto proposal = process.GetFinalStateProposal(record.signature);
    return FinalStateFactor(detector_model, process.GetInteractions(), record,
                            proposal.get(), convention);
}

} // namespace injection
} // namespace siren
