#include "SIREN/injection/FinalStateProbability.h"
#include "SIREN/injection/FinalStateProposal.h"
#include "SIREN/injection/PhaseSpaceDensity.h"
#include "SIREN/injection/Process.h"
#include "InteractionSelection.h"
#include "SIREN/utilities/Constants.h"

#include <vector>                                                 // for vector
#include <sstream>

#include "SIREN/utilities/Errors.h"                     // for MeasureCompatibilityError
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

double CheckedProbabilityProduct(double a, double b) {
    if(!std::isfinite(a) || a < 0) return a;
    if(!std::isfinite(b) || b < 0) return b;
    double product = a * b;
    if(a > 0 && b > 0 && product == 0)
        throw siren::utilities::WeightCalculationError("Probability product underflow (not physical zero)");
    return product;
}

// The convention in which densities given in `conventions` can be compared:
// their common topology and the measure chosen by CommonMeasure. Raises if
// the list is empty, the topologies differ or no common measure exists.
PhaseSpaceConvention CommonConvention(
    std::vector<PhaseSpaceConvention> const & conventions)
{
    if (conventions.empty()) {
        throw siren::utilities::MeasureCompatibilityError(
            "CommonConvention needs at least one convention "
            "[siren-docs: errors#measure-compat]");
    }
    std::vector<siren::dataclasses::PhaseSpaceMeasure> measures;
    for (PhaseSpaceConvention const & convention : conventions) {
        if (convention.topology != conventions.front().topology) {
            std::ostringstream oss;
            oss << "Final-state densities have different topologies ("
                << siren::dataclasses::PhaseSpaceTopologyName(
                    conventions.front().topology)
                << " and "
                << siren::dataclasses::PhaseSpaceTopologyName(
                    convention.topology)
                << "); there is no common pointwise convention "
                << "[siren-docs: errors#measure-compat]";
            throw siren::utilities::MeasureCompatibilityError(oss.str());
        }
        measures.push_back(convention.measure);
    }

    auto measure = CommonMeasure(conventions.front().topology, measures);
    if (!measure) {
        std::ostringstream oss;
        oss << "Final-state densities use incompatible measures (";
        for (std::size_t i = 0; i < measures.size(); ++i) {
            if (i > 0) oss << (i + 1 == measures.size() ? " and " : ", ");
            oss << siren::dataclasses::PhaseSpaceMeasureName(measures[i]);
        }
        oss << ") within "
            << siren::dataclasses::PhaseSpaceTopologyName(
                conventions.front().topology)
            << "; there is no common pointwise convention "
            << "[siren-docs: errors#measure-compat]";
        throw siren::utilities::MeasureCompatibilityError(oss.str());
    }
    return {conventions.front().topology, *measure};
}

namespace {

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
    return ConvertPhaseSpaceDensity(
        model.FinalStateProbability(record),
        {model.TopologyForSignature(signature),
         model.MeasureForSignature(signature)},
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
// densities. With for_generation, only the decay signatures selected for
// generation are candidates.

CandidateInteractionDensities SumCandidateInteractionDensities(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record, bool for_generation = false)
{
    CandidateInteractionDensities densities;
    densities.candidates = detail::EnumerateInteractionCandidates(
        detector_model, interactions, record, for_generation);
    for (detail::InteractionCandidate const & candidate : densities.candidates) {
        densities.total += candidate.interaction_density;
        if (candidate.signature == record.signature) {
            densities.matching_signature += candidate.interaction_density;
        }
    }
    return densities;
}

// Sum of (interaction density / normalization) * (final-state density) over
// the candidates with the record's signature, with each model's final-state
// density expressed in `convention`. Pass densities.total as the normalization
// for P(signature) * p(final state | signature), or
// densities.matching_signature for p(final state | signature).
double SumWeightedFinalStateDensity(
    std::vector<detail::InteractionCandidate> const & candidates,
    siren::dataclasses::InteractionRecord const & record,
    PhaseSpaceConvention const & convention, double normalization)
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
        weighted_density += CheckedProbabilityProduct(
            candidate.interaction_density / normalization, density);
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
        return CheckedProbabilityProduct(
            densities.matching_signature / densities.total, density);
    }
    return SumWeightedFinalStateDensity(
        densities.candidates, record, convention, densities.total);
}

double ModeledBranchFraction(
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record, double parent_width,
    CandidateInteractionDensities const & densities)
{
    double modeled_width = 0;
    auto candidate_record = record;
    for (auto const & candidate : densities.candidates) {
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
    double probability = densities.total / (densities.total+missing_rate);
    if (!std::isfinite(probability))
        throw siren::utilities::WeightCalculationError("Nonfinite modeled interaction probability");
    return probability;
}

// One convention in which every model that can produce the record's
// signature can express its density. Raises if the models declare conventions
// with no common measure. Returns an unspecified convention if no model
// produces the signature.
PhaseSpaceConvention ConventionForSignature(
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record)
{
    std::vector<PhaseSpaceConvention> declared;
    ForEachModelWithSignature(interactions, record, [&](auto const & model) {
        declared.push_back({model.TopologyForSignature(record.signature),
                            model.MeasureForSignature(record.signature)});
    });
    if (declared.empty()) return PhaseSpaceConvention();
    return CommonConvention(declared);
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

// The physical final-state factor for the record, in `convention`:
// P(signature) * p(final state | signature) from the interaction models. It
// does not depend on the weighting mode. It is zero if no candidate has an
// interaction density at the vertex, because the event cannot occur there.
double PhysicalFinalStateProbability(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    PhysicalProcess const & process,
    siren::dataclasses::InteractionRecord const & record,
    PhaseSpaceConvention const & convention)
{
    auto interactions = process.GetInteractions();
    CandidateInteractionDensities densities = SumCandidateInteractionDensities(
        detector_model, interactions, record);
    double probability = SignatureAndFinalStateProbabilityInConvention(
        detector_model, densities, record, nullptr, convention);
    double parent_width = interactions->ParentDecayWidth(record);
    if(parent_width > 0.0) {
        if(!(densities.total > 0.0) || !std::isfinite(densities.total))
            throw siren::utilities::WeightCalculationError("Invalid modeled interaction rate");
        probability = CheckedProbabilityProduct(probability,
            ModeledBranchFraction(interactions, record, parent_width, densities));
    }
    return probability;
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
    auto interactions = process.GetInteractions();
    // The injector draws among the decay signatures selected for generation.
    CandidateInteractionDensities densities = SumCandidateInteractionDensities(
        detector_model, interactions, record, true);
    if(interactions->HasDecayChannels() && !std::isfinite(densities.total))
        throw siren::utilities::WeightCalculationError("Nonfinite selected decay generation rate");
    return SignatureAndFinalStateProbabilityInConvention(
        detector_model, densities, record, proposal.get(), convention);
}

} // namespace injection
} // namespace siren
