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

double CheckedProbabilityProduct(double a, double b) {
    if(!std::isfinite(a) || a < 0) return a;
    if(!std::isfinite(b) || b < 0) return b;
    double product = a * b;
    if(a > 0 && b > 0 && product == 0)
        throw siren::utilities::WeightCalculationError("Probability product underflow (not physical zero)");
    return product;
}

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

// Returns the fraction of the parent's interaction density that the models
// describe, for a parent with a declared width.
//   total:        summed interaction density of the candidates [1/cm; no unit
//                 for a parent at rest].
//   parent_width: declared inclusive width of the parent [GeV].
// With Gamma_b the width of the modeled signature b, m the mass of the parent
// and p its momentum, the fraction is
//     decays only:      sum_b Gamma_b / Gamma_parent
//     with scattering:
//         total / (total + (Gamma_parent - sum_b Gamma_b) m / (p hbar c)).
// The two agree without scattering, where total = sum_b Gamma_b m / (p hbar c).
double ModeledFraction(
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record, double parent_width,
    std::vector<detail::InteractionCandidate> const & candidates, double total)
{
    double modeled_width = 0;  // [GeV]
    auto candidate_record = record;
    for (auto const & candidate : candidates) {
        auto decay = std::dynamic_pointer_cast<siren::interactions::Decay>(candidate.interaction);
        if (!decay) continue;
        candidate_record.signature = candidate.signature;
        modeled_width += decay->TotalDecayWidth(candidate_record);
    }
    double missing_width = std::max(0.0, parent_width-modeled_width);  // [GeV]
    if (missing_width == 0) return 1.0;
    // The first form also holds for a parent at rest.
    if (!interactions->HasCrossSections()) return modeled_width / parent_width;
    double missing_density = 1.0 / (siren::interactions::DecayLength(missing_width, record)
                                    / siren::utilities::Constants::cm);  // [1/cm]
    double modeled_fraction = total / (total+missing_density);
    if (!std::isfinite(modeled_fraction))
        throw siren::utilities::WeightCalculationError("The modeled fraction of the interaction density is not finite");
    return modeled_fraction;
}

// Returns P(signature) * p(final state | signature) in `convention`.
// With a null injection_process this is the physical factor: all signatures
// are candidates, p is the average of the model densities weighted by their
// interaction densities, and a declared parent width multiplies the result by
// the modeled fraction. With an injection process this is the generation
// factor: only the signatures it generates are candidates, and p is the
// density of its proposal for the signature, if it has one.
double FinalStateFactor(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record,
    PhaseSpaceConvention const & convention,
    InjectionProcess const * injection_process)
{
    std::shared_ptr<FinalStateProposal> proposal = injection_process
        ? injection_process->GetFinalStateProposal(record.signature) : nullptr;
    double total = 0.0;       // interaction density of all candidates [1/cm; no unit at rest]
    double matching = 0.0;    // of the candidates with the record's signature
    // (interaction density, model density) of each candidate with the signature
    std::vector<std::pair<double, double>> terms;
    std::vector<detail::InteractionCandidate> candidates =
        detail::EnumerateInteractionCandidates(detector_model, interactions, record, injection_process);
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
        terms.push_back({candidate.interaction_density, density});
    }
    if (injection_process && !std::isfinite(total))
        throw siren::utilities::WeightCalculationError("The summed interaction density of the generated signatures is not finite");
    double modeled_fraction = 1.0;
    double parent_width = injection_process ? 0.0 : interactions->ParentDecayWidth();
    if (parent_width > 0.0) {
        if (!(total > 0.0) || !std::isfinite(total))
            throw siren::utilities::WeightCalculationError(
                "The summed interaction density of the modeled signatures is zero or not finite");
        modeled_fraction = ModeledFraction(interactions, record, parent_width, candidates, total);
    }
    if (total == 0) return 0.0;
    // Each interaction density is divided by the total before it multiplies a
    // final-state density, so that an underflow is reported, not hidden.
    double probability = 0.0;
    if (!proposal) {
        for (auto const & [interaction_density, density] : terms)
            probability += CheckedProbabilityProduct(interaction_density / total, density);
    } else {
        if (matching == 0) return 0.0;
        probability = CheckedProbabilityProduct(matching / total,
            proposal->DensityIn(detector_model, record, convention));
    }
    return CheckedProbabilityProduct(probability, modeled_fraction);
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
    double modeled_fraction = 1.0;
    double parent_width = interactions->ParentDecayWidth();
    if (parent_width > 0.0)
        modeled_fraction = ModeledFraction(interactions, record, parent_width, candidates, total);
    return modeled_fraction * matching / total;
}

double SignatureAndFinalStateProbability(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record)
{
    return FinalStateFactor(detector_model, interactions, record,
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
                            convention, nullptr);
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
    return FinalStateFactor(detector_model, process.GetInteractions(), record,
                            convention, &process);
}

} // namespace injection
} // namespace siren
