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

// The final-state factor of the weight at one vertex is
//     P(signature) * p(final state | signature),
// where P(signature) is the interaction density of the candidates with the
// record's signature over that of all candidates at the vertex, and p is a
// density in a PhaseSpaceConvention. In generation only the generated
// signatures are candidates. In the physical weight with a declared parent
// width, the denominator also includes the interaction density of the decays
// that no model describes.

// Returns a * b. Throws WeightCalculationError if two positive factors
// underflow to zero; a negative or nonfinite factor is returned unchanged.
double CheckedProbabilityProduct(double a, double b);

// Returns the convention common to the interaction models that produce the
// record's signature, or a default (Unspecified) convention if none does.
// Throws MeasureCompatibilityError if the models share no measure.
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
// generates the record, in the requested convention. P(signature) always
// comes from the interaction densities, because the injector draws its
// candidate that way; p comes from the proposal if there is one. Zero if no
// candidate has an interaction density at the vertex.
double GenerationSignatureAndFinalStateProbability(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    InjectionProcess const & process,
    siren::dataclasses::InteractionRecord const & record,
    PhaseSpaceConvention const & convention);

// Returns P(signature) * p(final state | signature) from the models of
// `interactions`, with p in the convention common to the models that produce
// the signature.
double SignatureAndFinalStateProbability(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record);

// Returns the interaction density of the candidates with the record's
// signature over that of all candidates at the vertex; zero if the latter is
// zero. With a declared parent width it is multiplied by the fraction of the
// parent's interaction density that the models describe, as in
// SignatureAndFinalStateProbability.
double SignatureProbability(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record);

} // namespace injection
} // namespace siren

#endif // SIREN_FinalStateProbability_H
