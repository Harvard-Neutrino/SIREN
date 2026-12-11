#pragma once
#ifndef SIREN_VertexWeightingMode_H
#define SIREN_VertexWeightingMode_H

#include <string>
#include <cstdint>                            // for uint32_t
#include <stdexcept>                          // for runtime_error
#include <cereal/cereal.hpp>                  // for make_nvp, CEREAL_CLASS_VERSION

namespace siren {
namespace dataclasses {

// Controls how the Weighter computes probability factors at a vertex.
//
// The event weight at each vertex is a product of factors:
//   InteractionProbability * PositionProbability * FinalStateProbability
//
// Not all factors are meaningful for every vertex type. A dk2nu pion
// decays at a fixed point -- InteractionProbability is meaningless.
// A gamma-ray segment provides external bounds for the interaction
// probability integral. This struct lets the user control which
// factors are computed.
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

    // Intended source of the bounds for the interaction probability integral.
    enum class BoundSource {
        Geometry,      // Bounds from detector geometry intersections
        Distribution,  // Bounds from the vertex position distribution
        None           // No bounds (vertex is externally fixed)
        // Mixed bounds (an externally supplied starting point combined with a geometry-derived end
        // point, as dk2nu neutrino propagation would need) are not represented by this enum.
    };
    // TODO: not read by the weighter yet. The bounds always come from the
    // injector's vertex distribution (PrimaryInjectionBounds /
    // SecondaryInjectionBounds).
    BoundSource bound_source = BoundSource::Geometry;

    bool operator==(VertexWeightingMode const & o) const {
        return compute_interaction_probability == o.compute_interaction_probability
            && compute_position_probability == o.compute_position_probability
            && bound_source == o.bound_source;
    }
    bool operator!=(VertexWeightingMode const & o) const {
        return !(*this == o);
    }

    // ---- Named presets ----

    // Standard propagation: particle travels through the detector,
    // interaction probability computed from cross section * density.
    // This is the default.
    static VertexWeightingMode Propagated() {
        return {true, true, BoundSource::Geometry};
    }

    // Fixed vertex: position externally determined (input from dk2nu mesons, etc.).
    // No interaction or position probability computed.
    static VertexWeightingMode Fixed() {
        return {false, false, BoundSource::None};
    }

    // External bounds: interaction probability computed but within
    // bounds provided by the distribution (e.g., gamma-ray segments).
    // TODO: currently weights exactly like Propagated(), because bound_source
    // is not read.
    static VertexWeightingMode ExternalBounds() {
        return {true, true, BoundSource::Distribution};
    }

    // ---- Serialization ----
    // bound_source is archived as its underlying int so the enum encoding
    // is stable across compilers.
    template<class Archive>
    void save(Archive & archive, std::uint32_t const version) const {
        if(version == 0) {
            archive(::cereal::make_nvp("ComputeInteractionProbability", compute_interaction_probability));
            archive(::cereal::make_nvp("ComputePositionProbability", compute_position_probability));
            archive(::cereal::make_nvp("BoundSource", static_cast<int>(bound_source)));
        } else {
            throw std::runtime_error("VertexWeightingMode only supports version <= 0!");
        }
    }
    template<class Archive>
    void load(Archive & archive, std::uint32_t const version) {
        if(version == 0) {
            int bound_source_int;
            archive(::cereal::make_nvp("ComputeInteractionProbability", compute_interaction_probability));
            archive(::cereal::make_nvp("ComputePositionProbability", compute_position_probability));
            archive(::cereal::make_nvp("BoundSource", bound_source_int));
            if(bound_source_int != static_cast<int>(BoundSource::Geometry)
               && bound_source_int != static_cast<int>(BoundSource::Distribution)
               && bound_source_int != static_cast<int>(BoundSource::None)) {
                throw std::runtime_error("VertexWeightingMode: invalid BoundSource value "
                    + std::to_string(bound_source_int) + " in archive");
            }
            bound_source = static_cast<BoundSource>(bound_source_int);
        } else {
            throw std::runtime_error("VertexWeightingMode only supports version <= 0!");
        }
    }
};

std::string VertexWeightingModeName(VertexWeightingMode const & mode);

} // namespace dataclasses
} // namespace siren

CEREAL_CLASS_VERSION(siren::dataclasses::VertexWeightingMode, 0);

#endif // SIREN_VertexWeightingMode_H
