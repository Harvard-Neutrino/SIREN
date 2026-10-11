#include "InteractionSelection.h"

#include <set>
#include <cmath>
#include <algorithm>

#include "SIREN/dataclasses/InteractionRecord.h"
#include "SIREN/detector/Coordinates.h"
#include "SIREN/detector/DetectorModel.h"
#include "SIREN/geometry/Geometry.h"
#include "SIREN/interactions/CrossSection.h"
#include "SIREN/interactions/Decay.h"
#include "SIREN/interactions/InteractionCollection.h"
#include "SIREN/math/Vector3D.h"
#include "SIREN/utilities/Constants.h"
#include "SIREN/utilities/Errors.h"

namespace siren {
namespace injection {
namespace detail {

std::vector<InteractionCandidate> EnumerateInteractionCandidates(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record, bool for_generation)
{
    if (!interactions) {
        throw siren::utilities::ConfigurationError(
            "Interaction selection requires an InteractionCollection "
            "[siren-docs: errors#configuration]");
    }
    if (!detector_model) {
        throw siren::utilities::ConfigurationError(
            "Interaction selection requires a DetectorModel "
            "[siren-docs: errors#configuration]");
    }

    siren::math::Vector3D interaction_vertex(
        record.interaction_vertex[0],
        record.interaction_vertex[1],
        record.interaction_vertex[2]);
    siren::geometry::Geometry::IntersectionList intersections;
    std::set<siren::dataclasses::ParticleType> available_targets;
    // Decays do not depend on material. In particular, long-lived
    // particles can decay outside the finite detector hierarchy; querying
    // material intersections there is unnecessary and can lose precision.
    if (interactions->HasCrossSections()) {
        siren::math::Vector3D primary_direction(
            record.primary_momentum[1],
            record.primary_momentum[2],
            record.primary_momentum[3]);
        // Material is looked up along the direction of motion, which a parent
        // at rest does not have.
        double speed = primary_direction.magnitude();
        if (!(speed > 0) || !std::isfinite(speed))
            throw siren::utilities::ConfigurationError(
                "Material interactions need a finite, nonzero primary momentum; "
                "a parent at rest supports decays only "
                "[siren-docs: errors#configuration]");
        primary_direction.normalize();
        intersections = detector_model->GetIntersections(
            siren::detector::DetectorPosition(interaction_vertex),
            siren::detector::DetectorDirection(primary_direction));
        available_targets = detector_model->GetAvailableTargets(
            intersections,
            siren::detector::DetectorPosition(record.interaction_vertex));
    }
    std::set<siren::dataclasses::ParticleType> const & possible_targets =
        interactions->TargetTypes();

    std::vector<InteractionCandidate> candidates;
    siren::dataclasses::InteractionRecord candidate_record = record;

    // Preserve the historical sampling order: cross sections first, decays
    // second. The probability is carried by each entry, so model ordering
    // affects only deterministic RNG interval placement, never precedence.
    for (auto const target : available_targets) {
        if (possible_targets.find(target) == possible_targets.end()) continue;
        double target_density = detector_model->GetParticleDensity(
            intersections,
            siren::detector::DetectorPosition(interaction_vertex), target);
        double target_mass = detector_model->GetTargetMass(target);
        for (auto const & cross_section :
             interactions->GetCrossSectionsForTarget(target)) {
            for (auto const & signature :
                 cross_section->GetPossibleSignaturesFromParents(
                     record.signature.primary_type, target)) {
                candidate_record.signature = signature;
                candidate_record.target_mass = target_mass;
                candidates.push_back(InteractionCandidate{
                    signature,
                    target_mass,
                    target_density
                        * cross_section->TotalCrossSection(candidate_record),
                    cross_section});
            }
        }
    }

    if(for_generation) interactions->ValidateDecayChannels();
    bool const at_rest = !interactions->HasCrossSections()
        && record.primary_mass > 0.0
        && record.primary_momentum[1] == 0.0
        && record.primary_momentum[2] == 0.0
        && record.primary_momentum[3] == 0.0;
    bool const validate_widths = interactions->HasDecayChannels() || at_rest;
    auto check_width = [](double width) {
        if(!std::isfinite(width) || width < 0)
            throw siren::utilities::ConfigurationError("Decay widths must be finite and nonnegative");
    };
    if (interactions->HasDecays()) {
        double total_width = 0;
        for (auto const & decay : interactions->GetDecays()) {
            if(validate_widths) {
                double width = decay->TotalDecayWidthAllFinalStates(record);
                check_width(width);
                total_width += width;
                check_width(total_width);
            }
            for (auto const & signature :
                 decay->GetPossibleSignaturesFromParent(
                     record.signature.primary_type)) {
                candidate_record.signature = signature;
                double width = 0;
                if(validate_widths) {
                    width = decay->TotalDecayWidth(candidate_record);
                    check_width(width);
                }
                if(for_generation && !interactions->AllowsDecay(signature)) continue;
                candidates.push_back(InteractionCandidate{
                    signature,
                    0.0,  // a decay has no target
                    at_rest ? width
                        : 1.0 / (decay->TotalDecayLength(candidate_record)
                           / siren::utilities::Constants::cm),
                    decay});
            }
        }
    }

    double scale = 0.0;
    for (auto const & candidate : candidates) {
        if (!std::isfinite(candidate.interaction_density) || candidate.interaction_density < 0.0) {
            throw siren::utilities::ConfigurationError(
                "Interaction densities must be finite and nonnegative "
                "[siren-docs: errors#configuration]");
        }
        scale = std::max(scale, candidate.interaction_density);
    }
    // At rest the values are decay widths. Only their ratios are used, so
    // scale them to the largest to avoid underflow.
    if (at_rest && scale > 0.0) {
        for (auto & candidate : candidates) candidate.interaction_density /= scale;
    }
    candidates.erase(std::remove_if(candidates.begin(), candidates.end(),
        [](InteractionCandidate const & c) { return c.interaction_density == 0.0; }), candidates.end());
    return candidates;
}

} // namespace detail
} // namespace injection
} // namespace siren
