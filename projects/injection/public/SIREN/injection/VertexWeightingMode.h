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
// computes. The mode states what the source of the primary describes.
//  - interaction probability: 1 - exp(-tau) between the injection bounds;
//  - position probability: density of the vertex position along that path [1/m];
//  - survival from creation: exp(-tau) from primary_initial_position to the
//    first injection bound.
// A factor that is not computed contributes 1 to the weight.
// P(signature) p(final state | signature) is computed in every mode.
struct VertexWeightingMode {

    bool compute_interaction_probability = true;
    bool compute_position_probability = true;
    bool survival_from_creation = false;

    bool operator==(VertexWeightingMode const & o) const {
        return compute_interaction_probability == o.compute_interaction_probability
            && compute_position_probability == o.compute_position_probability
            && survival_from_creation == o.survival_from_creation;
    }
    bool operator!=(VertexWeightingMode const & o) const {
        return !(*this == o);
    }

    // The source gives particles that arrive at the first injection bound.
    // The default.
    static VertexWeightingMode Propagated() {
        return {true, true, false};
    }

    // The source gives particles as they are produced, at
    // primary_initial_position; for a parent created upstream, with a
    // position distribution that keeps the creation point.
    static VertexWeightingMode PropagatedFromCreation() {
        return {true, true, true};
    }

    // The vertex position is given, for example a meson decay point read from
    // a file, and does not result from transport in SIREN.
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
