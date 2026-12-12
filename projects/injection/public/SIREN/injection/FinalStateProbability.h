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

// ---- The physical side of the weight ----

// The convention of the physical final-state density for this record: that of
// the interaction models with the record's signature.
PhaseSpaceConvention PhysicalFinalStateConvention(
    PhysicalProcess const & process,
    siren::dataclasses::InteractionRecord const & record);

// The physical final-state factor in the requested convention:
// P(signature) * p(final state | signature), with the density of the
// interaction models. A propagated vertex takes P(signature) from the
// interaction densities at the vertex. A fixed vertex uses
// FixedVertexSignatureProbability.
double PhysicalFinalStateProbability(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    PhysicalProcess const & process,
    siren::dataclasses::InteractionRecord const & record,
    PhaseSpaceConvention const & convention);

// ---- The generation side of the weight ----

// The convention of the density from which an injection process draws the
// final state of this record: that of its proposal for the signature, or
// else that of the interaction models.
PhaseSpaceConvention GenerationFinalStateConvention(
    InjectionProcess const & process,
    siren::dataclasses::InteractionRecord const & record);

// The final-state factor with which an injection process generates the
// record, in the requested convention: P(signature) * p(final state |
// signature), with the density of the proposal if there is one. P(signature)
// always comes from the interaction densities at the vertex, because the
// injector draws its candidate that way in every weighting mode. The result
// is zero if no candidate has an interaction density there, since the
// injector fails at such a vertex.
double GenerationFinalStateProbability(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    InjectionProcess const & process,
    siren::dataclasses::InteractionRecord const & record,
    PhaseSpaceConvention const & convention);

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
