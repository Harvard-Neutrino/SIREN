#pragma once
#ifndef SIREN_Injection_OnShellParent_H
#define SIREN_Injection_OnShellParent_H

#include <cmath>

#include "SIREN/dataclasses/InteractionRecord.h"
#include "SIREN/math/FourMomentum.h"
#include "SIREN/utilities/Errors.h"

namespace siren {
namespace injection {
namespace detail {

enum class DecayFrame { Rest, Lab };

// Boost both light-cone components independently to retain backward daughters.
inline math::FourMomentum BoostDecayMomentum(math::FourMomentum const & daughter,
                                              math::FourMomentum const & parent,
                                              DecayFrame frame) {
    auto boost = parent.Momentum();
    double pp = boost.magnitude();
    if (pp == 0) return daughter;
    auto axis = boost/pp;
    double pd = daughter.Momentum().magnitude(), mass = daughter.Mass();
    math::Vector3D direction = pd > 0 ? daughter.Momentum()/pd : math::Vector3D(0,0,0);
    auto minus = direction-axis, plus = direction+axis;
    double radial = mass > 0 ? mass*(mass/(daughter.Energy()+pd)) : 0;
    double scale = (parent.Energy()+pp)/parent.Mass();
    if (frame == DecayFrame::Rest) scale = 1/scale;
    double forward = (radial + 0.5*pd*math::scalar_product(plus,plus))*scale;
    double backward = (radial + 0.5*pd*math::scalar_product(minus,minus))/scale;
    auto offset = math::scalar_product(direction,axis) >= 0 ? minus : plus;
    auto transverse = (offset - axis*math::scalar_product(offset,axis))*pd;
    return math::FourMomentum::FromMass(mass, transverse + axis*((forward-backward)/2));
}

// Relative tolerance on the parent energy, so that beam rows with rounded
// energies still count as on shell. The decay frame uses the declared mass and
// three-momentum; the record keeps its own energy for upstream densities.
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

inline siren::math::FourMomentum OnShellParent(siren::dataclasses::InteractionRecord const & record) {
    return siren::math::FourMomentum::FromMass(
        record.primary_mass, record.PrimaryFourMomentum().Momentum());
}

inline void RequireOnShellParent(siren::dataclasses::InteractionRecord const & record) {
    if (!OnShellParentValid(record)) {
        throw siren::utilities::InjectionFailure(
            siren::utilities::FailureReason::KinematicallyForbidden,
            "Decay parent needs a positive mass and an energy within a relative "
            "2e-5 of its mass shell");
    }
}

} // namespace detail
} // namespace injection
} // namespace siren

#endif // SIREN_Injection_OnShellParent_H
