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

class InjectionProcess;

namespace detail {

// One interaction the primary can undergo at a vertex: a model and one of its
// signatures. The injector draws a candidate in proportion to its interaction
// density; the weighter sums the densities to get the probability of a signature.
struct InteractionCandidate {
    siren::dataclasses::InteractionSignature signature;
    // Mass of the target [GeV]; zero for a decay.
    double target_mass;
    // Interaction probability per unit path length [1/cm]: target number density
    // times total cross section for scattering, 1 / decay length for a decay.
    // For a parent at rest (decays only) it is the decay width divided by the
    // largest width among the candidates (no unit); only ratios are used.
    double interaction_density;
    std::shared_ptr<siren::interactions::Interaction> interaction;
};

// Returns all candidates with nonzero interaction density for the record's
// primary at its vertex, cross sections first and then decays. The order fixes
// the events drawn for a given seed.
// If injection_process is not null, its choice of signatures is validated,
// and only the signatures that it generates are candidates. The physical
// weight passes null and gets all signatures.
// If no_target_material is not null, it is set to true when no candidate is a
// decay and every target has zero number density at the vertex.
// The summed density must equal the one the Weighter uses for the interaction
// depth (ProcessWeighter::BuildTransportInputs), so that injection and
// weighting agree.
std::vector<InteractionCandidate> EnumerateInteractionCandidates(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record,
    InjectionProcess const * injection_process = nullptr,
    bool * no_target_material = nullptr);

} // namespace detail
} // namespace injection
} // namespace siren
