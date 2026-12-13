#pragma once
#ifndef SIREN_FinalStateProbability_H
#define SIREN_FinalStateProbability_H

#include <memory>
#include <vector>

#include "SIREN/dataclasses/PhaseSpaceConvention.h"

namespace siren { namespace dataclasses { class InteractionRecord; } }
namespace siren { namespace detector { class DetectorModel; } }
namespace siren { namespace interactions { class InteractionCollection; } }

namespace siren {
namespace injection {

class PhysicalProcess;
class InjectionProcess;

using PhaseSpaceConvention = siren::dataclasses::PhaseSpaceConvention;

// Returns the convention of the interaction models with the record's signature.
PhaseSpaceConvention PhysicalFinalStateConvention(
    PhysicalProcess const & process,
    siren::dataclasses::InteractionRecord const & record);

// Returns P(signature) * p(final state | signature) from the interaction
// models, in the requested convention. Zero if no candidate has an interaction
// density at the vertex.
double PhysicalSignatureAndFinalStateProbability(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    PhysicalProcess const & process,
    siren::dataclasses::InteractionRecord const & record,
    PhaseSpaceConvention const & convention);

// Returns the convention of the process's proposal for the record's signature,
// or else that of the interaction models.
PhaseSpaceConvention GenerationFinalStateConvention(
    InjectionProcess const & process,
    siren::dataclasses::InteractionRecord const & record);

// Returns P(signature) * p(final state | signature) with which the process
// generates the record, in the requested convention: P(signature) from the
// interaction densities, p from the proposal if there is one. Zero if no
// candidate has an interaction density at the vertex.
double GenerationSignatureAndFinalStateProbability(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    InjectionProcess const & process,
    siren::dataclasses::InteractionRecord const & record,
    PhaseSpaceConvention const & convention);

// Returns P(signature) * p(final state | signature) from the interaction
// models of a collection, for decays as well as cross sections.
double SignatureAndFinalStateProbability(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record);

// Returns the interaction density of the candidates with the record's
// signature over that of all candidates at the vertex; zero if the latter is
// zero.
double SignatureProbability(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record);

} // namespace injection
} // namespace siren

#endif // SIREN_FinalStateProbability_H
