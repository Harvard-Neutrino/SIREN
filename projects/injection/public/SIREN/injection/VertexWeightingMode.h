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

    bool operator==(VertexWeightingMode const & o) const {
        return compute_interaction_probability == o.compute_interaction_probability
            && compute_position_probability == o.compute_position_probability;
    }
    bool operator!=(VertexWeightingMode const & o) const {
        return !(*this == o);
    }

    // ---- Named presets ----

    // Standard propagation: particle travels through the detector,
    // interaction probability computed from cross section * density.
    // This is the default.
    static VertexWeightingMode Propagated() {
        return {true, true};
    }

    // Fixed vertex: position externally determined (input from dk2nu mesons, etc.).
    // No interaction or position probability computed.
    static VertexWeightingMode Fixed() {
        return {false, false};
    }

    // ---- Serialization ----
    // Version 0 also stored an integer "BoundSource", which no weight
    // depended on. It is read and ignored. Version 2 holds the two
    // switches. Version 1 is not read: files with it hold a third switch
    // that this class does not have.
    template<class Archive>
    void save(Archive & archive, std::uint32_t const version) const {
        if(version == 2) {
            archive(::cereal::make_nvp("ComputeInteractionProbability", compute_interaction_probability));
            archive(::cereal::make_nvp("ComputePositionProbability", compute_position_probability));
        } else {
            throw std::runtime_error("VertexWeightingMode is saved as version 2!");
        }
    }
    template<class Archive>
    void load(Archive & archive, std::uint32_t const version) {
        if(version != 0 && version != 2) {
            throw std::runtime_error("VertexWeightingMode only supports versions 0 and 2!");
        }
        archive(::cereal::make_nvp("ComputeInteractionProbability", compute_interaction_probability));
        archive(::cereal::make_nvp("ComputePositionProbability", compute_position_probability));
        if(version == 0) {
            int bound_source;
            archive(::cereal::make_nvp("BoundSource", bound_source));
        }
    }
};

} // namespace injection
} // namespace siren

CEREAL_CLASS_VERSION(siren::injection::VertexWeightingMode, 2);

#endif // SIREN_VertexWeightingMode_H
