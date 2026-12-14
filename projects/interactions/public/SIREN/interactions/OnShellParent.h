#pragma once
#ifndef SIREN_Interactions_OnShellParent_H
#define SIREN_Interactions_OnShellParent_H

#include <cmath>
#include <sstream>

#include "SIREN/dataclasses/InteractionRecord.h"
#include "SIREN/math/FourMomentum.h"
#include "SIREN/utilities/Errors.h"

namespace siren {
namespace interactions {
namespace detail {

// Relative tolerance on the parent energy, so that primaries read from a file
// with rounded energies still count as on shell.
constexpr double kOnShellEnergyTolerance = 2e-5;

inline bool OnShellParentValid(siren::dataclasses::InteractionRecord const & record) {
    if (!(record.primary_mass > 0.0) || !std::isfinite(record.primary_mass))
        return false;
    auto const & momentum = record.primary_momentum;
    for (double component : momentum) {
        if (!std::isfinite(component))
            return false;
    }
    double shell_energy = std::hypot(
        record.primary_mass, std::hypot(momentum[1], momentum[2], momentum[3]));
    return std::abs(momentum[0] - shell_energy) <= kOnShellEnergyTolerance * shell_energy;
}

// Returns the on-shell four-momentum of the primary: its three-momentum with
// the energy set by its mass. The record itself is not changed.
inline siren::math::FourMomentum OnShellParent(siren::dataclasses::InteractionRecord const & record) {
    return siren::math::FourMomentum::FromMass(
        record.primary_mass, record.PrimaryFourMomentum().Momentum());
}

inline void RequireOnShellParent(siren::dataclasses::InteractionRecord const & record) {
    if (!OnShellParentValid(record)) {
        std::ostringstream message;
        message << "Decay parent needs a positive mass and an energy within a relative "
                << kOnShellEnergyTolerance << " of its mass shell";
        throw siren::utilities::InjectionFailure(
            siren::utilities::FailureReason::KinematicallyForbidden, message.str());
    }
}

} // namespace detail
} // namespace interactions
} // namespace siren

#endif // SIREN_Interactions_OnShellParent_H
