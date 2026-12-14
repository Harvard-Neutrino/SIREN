#pragma once
#ifndef SIREN_VertexWeightingMode_H
#define SIREN_VertexWeightingMode_H

#include <cstdint>                            // for uint32_t
#include <stdexcept>                          // for runtime_error
#include <string>
#include <cereal/cereal.hpp>                  // for make_nvp, CEREAL_CLASS_VERSION

#include "SIREN/utilities/Errors.h"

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

    // The particle travels through the detector: both factors are computed.
    // The default.
    static VertexWeightingMode Propagated() {
        return {true, true, false};
    }

    // Include survival before entering the injection bounds.
    static VertexWeightingMode PropagatedFromCreation() {
        return {true, true, true};
    }

    // The vertex position is given, e.g. a meson decay point read from a file:
    // no interaction or position probability.
    static VertexWeightingMode Fixed() {
        return {false, false, false};
    }

    // Throws if this combination of fields cannot be weighted.
    void Validate() const {
        if(survival_from_creation
           && !(compute_interaction_probability && compute_position_probability)) {
            throw siren::utilities::ConfigurationError(std::string("VertexWeightingMode: survival_from_creation requires "
                "compute_interaction_probability and compute_position_probability, but they are ")
                + (compute_interaction_probability ? "true" : "false") + " and "
                + (compute_position_probability ? "true" : "false")
                + " (use PropagatedFromCreation()) [siren-docs: errors#configuration]");
        }
    }

    // Version 1 adds survival_from_creation; version 0 loads with it false.
    template<class Archive>
    void save(Archive & archive, std::uint32_t const version) const {
        if(version == 1) {
            archive(::cereal::make_nvp("ComputeInteractionProbability", compute_interaction_probability));
            archive(::cereal::make_nvp("ComputePositionProbability", compute_position_probability));
            archive(::cereal::make_nvp("SurvivalFromCreation", survival_from_creation));
        } else {
            throw std::runtime_error("VertexWeightingMode is saved as version 1!");
        }
    }
    template<class Archive>
    void load(Archive & archive, std::uint32_t const version) {
        if(version > 1) {
            throw std::runtime_error("VertexWeightingMode only supports version <= 1!");
        }
        archive(::cereal::make_nvp("ComputeInteractionProbability", compute_interaction_probability));
        archive(::cereal::make_nvp("ComputePositionProbability", compute_position_probability));
        survival_from_creation = false;
        if(version == 1) {
            archive(::cereal::make_nvp("SurvivalFromCreation", survival_from_creation));
        }
        Validate();
    }
};

} // namespace injection
} // namespace siren

CEREAL_CLASS_VERSION(siren::injection::VertexWeightingMode, 1);

#endif // SIREN_VertexWeightingMode_H
