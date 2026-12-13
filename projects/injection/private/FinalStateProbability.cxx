#include "SIREN/injection/FinalStateProbability.h"
#include "SIREN/injection/FinalStateProposal.h"
#include "SIREN/injection/PhaseSpaceDensity.h"
#include "SIREN/injection/Process.h"
#include "InteractionCandidates.h"
#include "SIREN/utilities/Constants.h"

#include <vector>

#include "SIREN/utilities/Errors.h"
#include "SIREN/interactions/CrossSection.h"
#include "SIREN/interactions/InteractionCollection.h"
#include "SIREN/interactions/Decay.h"
#include "SIREN/dataclasses/InteractionRecord.h"
#include "SIREN/dataclasses/InteractionSignature.h"
#include "SIREN/detector/DetectorModel.h"

namespace siren {
namespace injection {

namespace {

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

double ModeledBranchFraction(
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record, double parent_width,
    std::vector<detail::InteractionCandidate> const & candidates, double total)
{
    double modeled_width = 0;
    auto candidate_record = record;
    for (auto const & candidate : candidates) {
        auto decay = std::dynamic_pointer_cast<siren::interactions::Decay>(candidate.interaction);
        if (!decay) continue;
        candidate_record.signature = candidate.signature;
        double width = decay->TotalDecayWidth(candidate_record);
        if (!std::isfinite(width) || width < 0)
            throw siren::utilities::WeightCalculationError("Invalid modeled decay width");
        modeled_width += width;
    }
    if (modeled_width > parent_width*(1+1e-12))
        throw siren::utilities::WeightCalculationError("Modeled decay widths exceed parent width");
    double missing_width = std::max(0.0, parent_width-modeled_width);
    if (missing_width == 0) return 1.0;
    // With no material competition the common boost cancels exactly, including
    // the stationary limit. This also avoids subtracting tiny rare branches.
    if (!interactions->HasCrossSections()) return modeled_width / parent_width;
    auto const & p = record.primary_momentum;
    double momentum = std::hypot(p[1],p[2],p[3]);
    if (momentum == 0) return modeled_width / parent_width;
    double missing_rate = missing_width * record.primary_mass / momentum
        * siren::utilities::Constants::cm / siren::utilities::Constants::hbarc;
    double probability = total / (total+missing_rate);
    if (!std::isfinite(probability))
        throw siren::utilities::WeightCalculationError("Nonfinite modeled interaction probability");
    return probability;
}

// Returns P(signature) * p(final state | signature) in `convention`. p is the
// density of `proposal` if it is not null, otherwise the mean of the models'
// densities weighted by their interaction densities.
// If generation is not null, this is the generation side: only the signatures
// that this injection process generates are candidates. If it is null, this is
// the physical side: all signatures are candidates, and a declared parent
// width multiplies the factor by the modeled branch fraction.
double FinalStateFactor(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record,
    FinalStateProposal const * proposal,
    PhaseSpaceConvention const & convention,
    InjectionProcess const * generation)
{
    double total = 0.0;       // interaction density of all candidates [1/cm; no unit at rest]
    double matching = 0.0;    // of the candidates with the record's signature
    double weighted = 0.0;    // sum of interaction density * model density
    std::vector<detail::InteractionCandidate> candidates =
        detail::EnumerateInteractionCandidates(detector_model, interactions, record, generation);
    for (auto const & candidate : candidates) {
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
    if (generation && !std::isfinite(total))
        throw siren::utilities::WeightCalculationError("The summed interaction density of the generated signatures is not finite");
    double branch_fraction = 1.0;
    double parent_width = generation ? 0.0 : interactions->ParentDecayWidth(record);
    if (parent_width > 0.0) {
        if (!(total > 0.0) || !std::isfinite(total))
            throw siren::utilities::WeightCalculationError("Invalid modeled interaction rate");
        branch_fraction = ModeledBranchFraction(interactions, record, parent_width, candidates, total);
    }
    if (total == 0) return 0.0;
    if (!proposal) return branch_fraction * weighted / total;
    if (matching == 0) return 0.0;
    return branch_fraction * (matching * proposal->DensityIn(detector_model, record, convention)) / total;
}

} // anonymous namespace

double SignatureProbability(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record)
{
    double total = 0.0;
    double matching = 0.0;
    std::vector<detail::InteractionCandidate> candidates =
        detail::EnumerateInteractionCandidates(detector_model, interactions, record);
    for (auto const & candidate : candidates) {
        total += candidate.interaction_density;
        if (candidate.signature == record.signature)
            matching += candidate.interaction_density;
    }
    if (total == 0) return 0.0;
    double branch_fraction = 1.0;
    double parent_width = interactions->ParentDecayWidth(record);
    if (parent_width > 0.0)
        branch_fraction = ModeledBranchFraction(interactions, record, parent_width, candidates, total);
    return branch_fraction * matching / total;
}

double SignatureAndFinalStateProbability(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record)
{
    return FinalStateFactor(detector_model, interactions, record, nullptr,
                            ModelConvention(*interactions, record), nullptr);
}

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
                            nullptr, convention, nullptr);
}

PhaseSpaceConvention GenerationFinalStateConvention(
    InjectionProcess const & process,
    siren::dataclasses::InteractionRecord const & record)
{
    auto proposal = process.GetFinalStateProposal(record.signature);
    if (proposal) return proposal->Convention();
    if (!process.GetInteractions()) return PhaseSpaceConvention();
    return ModelConvention(*process.GetInteractions(), record);
}

double GenerationSignatureAndFinalStateProbability(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    InjectionProcess const & process,
    siren::dataclasses::InteractionRecord const & record,
    PhaseSpaceConvention const & convention)
{
    auto proposal = process.GetFinalStateProposal(record.signature);
    return FinalStateFactor(detector_model, process.GetInteractions(), record,
                            proposal.get(), convention, &process);
}

} // namespace injection
} // namespace siren
