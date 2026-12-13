#pragma once
#ifndef SIREN_PhaseSpaceJacobian_H
#define SIREN_PhaseSpaceJacobian_H

#include "SIREN/math/TwoBodyKinematics.h"

#include <cmath>

namespace siren {
namespace injection {
namespace phase_space_jacobian {

// The Jacobians between phase-space coordinates, one per physics relation.
// Each is the absolute derivative of the new coordinate with respect to the
// old one. A density converted to the new coordinate is divided by it; a
// density converted back is multiplied by it.
//
// A Jacobian is zero at the edge of phase space. A density divided by a zero
// (or non-finite) Jacobian is zero there.
inline double DivideByJacobian(double density, double jacobian) {
    if (!(jacobian > 0.0) || !std::isfinite(jacobian)) return 0.0;
    return density / jacobian;
}

// P -> spectator + (first second), then (first second) -> first + second.
// The Dalitz invariant s_spectator_first is linear in the cosine of the
// helicity angle of `first` in the pair rest frame:
//   |d s_spectator_first / d cos(theta_first)| = 2 p_spectator p_first,
// with both momenta in the pair rest frame.
inline double Recursive2BodyToDalitzAbsJacobian(
    double parent_mass,
    double spectator_mass,
    double first_mass,
    double second_mass,
    double pair_mass_squared)
{
    if (pair_mass_squared <= 0.0) return 0.0;
    double pair_mass = std::sqrt(pair_mass_squared);
    // The spectator's momentum in the pair rest frame is its momentum in the
    // parent rest frame scaled by M / m_pair.
    double p_spectator_in_pair_frame =
        siren::math::TwoBodyRestMomentumFromS(
            parent_mass * parent_mass, spectator_mass, pair_mass)
        * parent_mass / pair_mass;
    double p_first_in_pair_frame = siren::math::TwoBodyRestMomentumFromS(
        pair_mass_squared, first_mass, second_mass);
    return 2.0 * p_spectator_in_pair_frame * p_first_in_pair_frame;
}

// Deep inelastic scattering on a target of mass M at rest, beam energy E:
//   Q^2 = 2 M E x y,   |dQ^2 / dx| at fixed y = 2 M E y.
inline double BjorkenXYToQ2YAbsJacobian(
    double y,
    double target_mass,
    double incident_energy)
{
    return std::abs(2.0 * target_mass * incident_energy * y);
}

// Fixed-mass 2 -> 2 scattering on a target at rest:
//   Q^2 = 2 M E y + constant,   |dQ^2 / dy| = 2 M E.
// The constant depends on which final leg defines y and drops out. The
// energy-loss y and the recoil y differ by an affine map of unit slope, so
// both use this Jacobian. No azimuth is touched, so it also relates the
// measures that keep the azimuth.
inline double FixedMassYToQ2AbsJacobian(
    double target_mass,
    double incident_energy)
{
    return std::abs(2.0 * target_mass * incident_energy);
}

// 2 -> 2 scattering in the centre-of-mass frame:
//   Q^2 = -t = constant - 2 p_in p_out cos(theta_CM),
//   |dQ^2 / dcos(theta_CM)| = 2 p_in p_out.
// The azimuth is kept, so this relates dOmega_CM to dQ^2 dphi.
inline double SolidAngleRestToQ2AbsJacobian(
    double s,
    double m_beam,
    double m_target,
    double m_outgoing,
    double m_recoil)
{
    double incoming = siren::math::TwoBodyRestMomentumFromS(s, m_beam, m_target);
    double outgoing = siren::math::TwoBodyRestMomentumFromS(s, m_outgoing, m_recoil);
    return 2.0 * incoming * outgoing;
}

} // namespace phase_space_jacobian
} // namespace injection
} // namespace siren

#endif // SIREN_PhaseSpaceJacobian_H
