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
// signatures. The injector draws one candidate in proportion to its rate; the
// weighter sums the same rates to get the probability of a signature.
struct InteractionCandidate {
    siren::dataclasses::InteractionSignature signature;
    // Mass that the record carries as target_mass [GeV].
    double target_mass;
    // Interaction probability per unit path length at the vertex [1/cm]:
    // target number density * total cross section, or 1 / decay length.
    // For a parent at rest (decays only): the decay width divided by the
    // largest width among the candidates. Only ratios of rates are used.
    double rate;
    std::shared_ptr<siren::interactions::Interaction> interaction;
};

// All candidates with nonzero rate for the record's primary at its vertex.
// Cross sections come first, then decays; the injector's draw depends on
// this order.

std::vector<InteractionCandidate> EnumerateInteractionCandidates(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record);

} // namespace detail
} // namespace injection
} // namespace siren
