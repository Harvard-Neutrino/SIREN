#pragma once
#ifndef SIREN_VertexWeightingMode_H
#define SIREN_VertexWeightingMode_H

#include <cstdint>                            // for uint32_t
#include <stdexcept>                          // for runtime_error
#include <cereal/cereal.hpp>                  // for make_nvp, CEREAL_CLASS_VERSION

namespace siren {
namespace injection {

// Which transport factors of the physical vertex density the Weighter
// computes: the probability to interact between the injection bounds,
// 1 - exp(-tau), and the density of the vertex position along the path [1/m].
// P(signature) p(final state | signature) is computed in every mode.
struct VertexWeightingMode {

    // A factor that is not computed contributes 1 to the weight.
    bool compute_interaction_probability = true;
    bool compute_position_probability = true;

    bool operator==(VertexWeightingMode const & o) const {
        return compute_interaction_probability == o.compute_interaction_probability
            && compute_position_probability == o.compute_position_probability;
    }
    bool operator!=(VertexWeightingMode const & o) const {
        return !(*this == o);
    }

    // The particle travels through the detector: both factors are computed.
    // The default.
    static VertexWeightingMode Propagated() {
        return {true, true};
    }

    // The vertex position is given, e.g. a meson decay point read from a file:
    // no interaction or position probability.
    static VertexWeightingMode Fixed() {
        return {false, false};
    }

    template<class Archive>
    void save(Archive & archive, std::uint32_t const version) const {
        if(version == 0) {
            archive(::cereal::make_nvp("ComputeInteractionProbability", compute_interaction_probability));
            archive(::cereal::make_nvp("ComputePositionProbability", compute_position_probability));
        } else {
            throw std::runtime_error("VertexWeightingMode only supports version <= 0!");
        }
    }
    template<class Archive>
    void load(Archive & archive, std::uint32_t const version) {
        if(version == 0) {
            archive(::cereal::make_nvp("ComputeInteractionProbability", compute_interaction_probability));
            archive(::cereal::make_nvp("ComputePositionProbability", compute_position_probability));
        } else {
            throw std::runtime_error("VertexWeightingMode only supports version <= 0!");
        }
    }
};

} // namespace injection
} // namespace siren

CEREAL_CLASS_VERSION(siren::injection::VertexWeightingMode, 0);

#endif // SIREN_VertexWeightingMode_H
