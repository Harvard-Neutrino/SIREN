#pragma once

#include <memory>
#include <vector>

#include "SIREN/dataclasses/InteractionSignature.h"
#include "SIREN/dataclasses/Particle.h"

namespace siren { namespace dataclasses { class InteractionRecord; } }
namespace siren { namespace detector { class DetectorModel; } }
namespace siren { namespace interactions {
class Interaction;
class InteractionCollection;
} }

namespace siren {
namespace injection {
namespace detail {

// One interaction the primary can undergo at a vertex: a model and one of its
// signatures. The injector draws one candidate in proportion to its
// interaction density; the weighter sums the same values to get the
// probability of a signature.
struct InteractionCandidate {
    siren::dataclasses::InteractionSignature signature;
    // Mass of the target [GeV]; zero for a decay.
    double target_mass;
    // This candidate's share of the interaction density at the vertex [1/cm]:
    // the interaction probability per unit path length. It is
    // (target number density [1/cm^3]) * (total cross section [cm^2]) for
    // scattering and 1 / (decay length [cm]) for a decay. DetectorModel's
    // GetInteractionDensity is the same quantity summed, in 1/m.
    // Exception: for a parent at rest (decays only) the decay length is zero,
    // so the field holds the decay width divided by the largest width among
    // the candidates (no unit). Only ratios between candidates are used.
    double interaction_density;
    std::shared_ptr<siren::interactions::Interaction> interaction;
};

// All candidates with nonzero interaction density for the record's primary
// at its vertex.
// Cross sections come first, then decays; the injector's draw depends on
// this order.
// If no_target_material is given, it is set to true when no candidate is a
// decay and every candidate's target has zero number density at the vertex.
// Then the primary has nothing to interact with there, whatever its energy.
//
// The sum of the candidates' densities must agree with the total interaction
// density that ProcessWeighter::BuildTransportInputs (Weighter.tcc) passes to
// the detector model for the same record.

std::vector<InteractionCandidate> EnumerateInteractionCandidates(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record,
    bool * no_target_material = nullptr);

} // namespace detail
} // namespace injection
} // namespace siren
