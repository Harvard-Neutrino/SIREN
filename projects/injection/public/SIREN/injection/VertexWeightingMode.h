#pragma once
#ifndef SIREN_VertexWeightingMode_H
#define SIREN_VertexWeightingMode_H

#include <cstdint>                            // for uint32_t
#include <stdexcept>                          // for runtime_error
#include <cereal/cereal.hpp>                  // for make_nvp, CEREAL_CLASS_VERSION

namespace siren {
namespace injection {

// Controls which probability factors the Weighter computes at a vertex.
//
// The event weight at each vertex is a product of factors:
//   InteractionProbability * PositionProbability * FinalStateProbability
//
// Not all factors are meaningful for every vertex type. A pion read from a
// dk2nu file decays at a given point, so it has no interaction probability
// along a path. This struct states which factors are computed.
//
// Note: a Fixed vertex keeps the probability of the signature when the
// process has several candidates, because the injector draws the candidate
// in proportion to its interaction density in every mode. Only the
// path-interaction and position factors are dropped.
struct VertexWeightingMode {

    // Which probability factors to compute at this vertex.
    // When false, the factor is treated as 1.0 (no contribution).
    bool compute_interaction_probability = true;
    bool compute_position_probability = true;

    // Physical survival from primary_initial_position to the bounds entry.
    bool survival_from_creation = false;

    bool operator==(VertexWeightingMode const & o) const {
        return compute_interaction_probability == o.compute_interaction_probability
            && compute_position_probability == o.compute_position_probability
            && survival_from_creation == o.survival_from_creation;
    }
    bool operator!=(VertexWeightingMode const & o) const {
        return !(*this == o);
    }

    // ---- Named presets ----

    // Standard propagation: particle travels through the detector,
    // interaction probability computed from cross section * density.
    // This is the default and matches all existing SIREN behavior.
    static VertexWeightingMode Propagated() {
        return {true, true, false};
    }

    // Include survival before entering the injection bounds.
    static VertexWeightingMode PropagatedFromCreation() {
        return {true, true, true};
    }

    // Fixed vertex: position externally determined (input from dk2nu mesons, etc.).
    // No interaction or position probability computed.
    static VertexWeightingMode Fixed() {
        return {false, false, false};
    }

    // Throws if this combination of fields cannot be weighted.
    void Validate() const {
        if(survival_from_creation
           && !(compute_interaction_probability && compute_position_probability)) {
            throw std::runtime_error("VertexWeightingMode: survival_from_creation requires "
                "compute_interaction_probability and compute_position_probability "
                "(use PropagatedFromCreation())");
        }
    }

    // ---- Serialization ----
    // Versions 0 and 1 also stored an integer "BoundSource", which no
    // weight depended on. It is read and ignored. Versions 1 and 3 hold
    // survival_from_creation; versions 0 and 2 load with it false.
    template<class Archive>
    void save(Archive & archive, std::uint32_t const version) const {
        if(version == 3) {
            archive(::cereal::make_nvp("ComputeInteractionProbability", compute_interaction_probability));
            archive(::cereal::make_nvp("ComputePositionProbability", compute_position_probability));
            archive(::cereal::make_nvp("SurvivalFromCreation", survival_from_creation));
        } else {
            throw std::runtime_error("VertexWeightingMode is saved as version 3!");
        }
    }
    template<class Archive>
    void load(Archive & archive, std::uint32_t const version) {
        if(version > 3) {
            throw std::runtime_error("VertexWeightingMode only supports version <= 3!");
        }
        archive(::cereal::make_nvp("ComputeInteractionProbability", compute_interaction_probability));
        archive(::cereal::make_nvp("ComputePositionProbability", compute_position_probability));
        if(version <= 1) {
            int bound_source;
            archive(::cereal::make_nvp("BoundSource", bound_source));
        }
        survival_from_creation = false;
        if(version == 1 || version == 3) {
            archive(::cereal::make_nvp("SurvivalFromCreation", survival_from_creation));
        }
        Validate();
    }
};

} // namespace injection
} // namespace siren

CEREAL_CLASS_VERSION(siren::injection::VertexWeightingMode, 3);

#endif // SIREN_VertexWeightingMode_H
