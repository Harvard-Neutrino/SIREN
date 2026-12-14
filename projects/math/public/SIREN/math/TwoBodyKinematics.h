#pragma once
#ifndef SIREN_Math_TwoBodyKinematics_H
#define SIREN_Math_TwoBodyKinematics_H

// Kinematics of a two-body state P -> A + B, or of a 2 -> 2 scattering in its
// center-of-mass frame. All functions take plain numbers. Masses, momenta and
// energies share one unit (GeV in SIREN), and c = 1.

#include <array>
#include <cmath>
#include <utility>

#include "SIREN/math/FourMomentum.h"

namespace siren {
namespace math {

// Kallen function lambda(a, b, c) = a^2 + b^2 + c^2 - 2(ab + ac + bc).
// The arguments are squared masses or invariants.
inline double Kallen(double a, double b, double c) {
    return a * a + b * b + c * c
         - 2.0 * (a * b + a * c + b * c);
}

// Momentum of either daughter in the parent rest frame,
//   p* = sqrt(lambda(M^2, mA^2, mB^2)) / (2 M).
// Returns 0 at or below threshold.
inline double TwoBodyRestMomentum(double parent_mass,
                                  double mass_a,
                                  double mass_b) {
    if (!(parent_mass > 0.0)) return 0.0;
    double product =
        (parent_mass - mass_a - mass_b)
        * (parent_mass + mass_a + mass_b)
        * (parent_mass + mass_a - mass_b)
        * (parent_mass - mass_a + mass_b);
    if (!(product > 0.0)) return 0.0;
    return std::sqrt(product) / (2.0 * parent_mass);
}

// The same momentum from the invariant s = M^2 and the daughter masses a and
// b. It stays positive when sqrt(s) rounds onto the threshold a + b.
inline double TwoBodyRestMomentumFromS(double s, double a, double b) {
    if (!(s > 0.0) || !std::isfinite(s)) return 0.0;
    int exponent;
    const double cm_mass = std::frexp(std::sqrt(s), &exponent);
    const double scaled_s = std::ldexp(s, -2 * exponent);
    // Retain the signed distance to threshold even if sqrt(s) rounds to a mass sum.
    const double correction = std::fma(-cm_mass, cm_mass, scaled_s) / (2.0 * cm_mass);
    if (!(a >= 0.0 && b >= 0.0)) return 0.0;
    if (a < b) std::swap(a, b);
    a = std::ldexp(a, -exponent);
    b = std::ldexp(b, -exponent);
    const double available = cm_mass - a;
    const double gap = (available - b) + correction;
    if (!(gap > 0.0)) return 0.0;
    const double p = std::sqrt(gap * ((available + b) + correction)
                     * (cm_mass + a + b) * (cm_mass + a - b)) / (2.0 * cm_mass);
    return std::ldexp(p, exponent);
}

// Energy of daughter A in the parent rest frame,
//   E_A* = (M^2 + mA^2 - mB^2) / (2 M).
inline double TwoBodyRestEnergy(double M, double mA, double mB) {
    return (M * M + mA * mA - mB * mB) / (2.0 * M);
}

// Laboratory four-momenta [GeV] of the daughters A and B of a decay P -> A + B
// that is isotropic in the parent rest frame. `parent` is the on-shell parent
// momentum with a known mass, which must be at least mass_a + mass_b. Two
// uniform numbers in [0, 1) set the direction of A in the rest frame, with the
// angles measured from the laboratory axes: cos(theta) = 2 u_cos - 1 and
// phi = 2 pi u_phi. B is back to back with A in the rest frame.
std::array<FourMomentum, 2> IsotropicTwoBodyDecayMomenta(
    FourMomentum const & parent,
    double mass_a,
    double mass_b,
    double u_cos,
    double u_phi
);

// One rest-frame solution for a daughter seen at a given laboratory angle.
struct TwoBodyLabSolution {
    double cos_theta_rest = 0.0; // cosine of the angle to the parent
                                 // direction, in the parent rest frame
    double p_lab = 0.0;          // daughter momentum in the laboratory
    double jacobian = 0.0;       // |dOmega_lab / dOmega_rest|
    bool valid = false;
};

// Rest-frame angles of a daughter observed at the laboratory angle
// cos_theta_lab to the parent direction. This inverts the boost
//   p_lab cos(theta_lab) = gamma (p_rest cos(theta_rest) + beta E_rest)
//   p_lab sin(theta_lab) = p_rest sin(theta_rest).
// If the daughter's rest-frame speed p_rest / E_rest is below the parent speed
// beta, there are two solutions inside the critical angle and none outside;
// otherwise there is one.
// Each solution carries
//   |dOmega_lab / dOmega_rest| = gamma p_rest |p_lab - beta E_lab cos(theta_lab)| / p_lab^2.
//
//   beta_parent, gamma_parent: parent velocity |p| / E and Lorentz factor E / M
//   p_rest, E_rest:            daughter momentum and energy in the parent rest frame
//   m_daughter:                daughter mass
std::array<TwoBodyLabSolution, 2> SolveLabAngle(
    double beta_parent,
    double gamma_parent,
    double p_rest,
    double E_rest,
    double m_daughter,
    double cos_theta_lab
);

// The same solutions, with the laboratory angle taken from the parent and
// daughter three-momenta. 1 - |cos(theta_lab)| keeps its precision for nearly
// collinear momenta.
std::array<TwoBodyLabSolution, 2> SolveLabAngleFromMomenta(
    double beta_parent,
    double gamma_parent,
    double p_rest,
    double E_rest,
    double m_daughter,
    std::array<double, 3> parent_momentum,
    std::array<double, 3> daughter_momentum
);

// Cosine of the largest laboratory angle that a massive daughter can reach.
// If the daughter's rest-frame velocity p_rest / E_rest is at least the parent
// velocity, as for a massless daughter, every angle is reachable and the
// result is -1. Returns NaN for nonfinite or negative inputs.
double CriticalCosTheta(
    double beta_parent,
    double gamma_parent,
    double p_rest,
    double E_rest,
    double m_daughter
);

} // namespace math
} // namespace siren

#endif // SIREN_Math_TwoBodyKinematics_H
