#pragma once
#ifndef SIREN_FinalStateProbability_H
#define SIREN_FinalStateProbability_H

#include <memory>

#include "SIREN/dataclasses/PhaseSpaceConvention.h"

namespace siren { namespace dataclasses { class InteractionRecord; } }
namespace siren { namespace detector { class DetectorModel; } }
namespace siren { namespace interactions { class InteractionCollection; } }

namespace siren {
namespace injection {

class PhysicalProcess;
class InjectionProcess;
class FinalStateProposal;

using PhaseSpaceConvention = siren::dataclasses::PhaseSpaceConvention;

// Select a common convention in which both densities can be compared.
PhaseSpaceConvention CommonConvention(
    PhaseSpaceConvention const & first,
    PhaseSpaceConvention const & second);

// The convention of a process's final-state density at this record: that of
// `proposal` if it is given, otherwise that of the interaction models with
// the record's signature. Pass the proposal of an injection process for this
// signature, and nullptr for a physical process.
PhaseSpaceConvention ProcessFinalStateConvention(
    PhysicalProcess const & process,
    siren::dataclasses::InteractionRecord const & record,
    FinalStateProposal const * proposal);

// The final-state factor a process contributes in the requested convention:
// P(signature) * p(final state | signature). A propagated vertex takes
// P(signature) from the interaction densities at the vertex. A fixed vertex
// uses FixedVertexSignatureProbability. The density is that of `proposal` if
// it is given, otherwise that of the interaction models. Pass the proposal of
// an injection process for this signature, and nullptr for a physical process.
double ProcessFinalStateProbability(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    PhysicalProcess const & process,
    siren::dataclasses::InteractionRecord const & record,
    PhaseSpaceConvention const & convention,
    FinalStateProposal const * proposal);

// Final-state factor with which the injector generated the record, in the
// process's own convention. Includes the probability of the drawn candidate.
double ProcessGenerationProbability(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    InjectionProcess const & process,
    siren::dataclasses::InteractionRecord const & record);

// P(signature) * p(final state | signature) from the interaction models of a
// collection. Applies to decays as well as cross sections.
double SignatureAndFinalStateProbability(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record);

// The same, with the density taken from a proposal.
double SignatureAndFinalStateProbabilityWithProposal(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record,
    FinalStateProposal const & proposal);

// P(signature): the interaction density of the candidates with the record's
// signature over that of all candidates at the vertex.
double SignatureProbability(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record);

// P(signature) for a vertex whose position is given. Equal to
// SignatureProbability, except that it is one if no candidate has a nonzero
// interaction density at the vertex.
double FixedVertexSignatureProbability(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record);

// Former name of SignatureAndFinalStateProbability.
[[deprecated("use SignatureAndFinalStateProbability")]]
inline double CrossSectionProbability(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record)
{
    return SignatureAndFinalStateProbability(detector_model, interactions, record);
}

} // namespace injection
} // namespace siren

#endif // SIREN_FinalStateProbability_H
