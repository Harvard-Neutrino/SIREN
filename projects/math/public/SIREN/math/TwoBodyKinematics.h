#pragma once
#ifndef SIREN_Math_TwoBodyKinematics_H
#define SIREN_Math_TwoBodyKinematics_H

#include <array>
#include <cmath>
#include <utility>

// Kinematics of a two-body decay P -> A + B, and of a two-body state with
// invariant mass squared s. Masses, energies and momenta are in GeV with
// c = 1. "Rest" means the rest frame of the parent, "lab" the frame in which
// the parent moves. Angles are measured from the direction of the parent.

namespace siren {
namespace math {

// Kallen function lambda(a, b, c) = a^2 + b^2 + c^2 - 2 (ab + ac + bc).
inline double Kallen(double a, double b, double c) {
    return a * a + b * b + c * c
         - 2.0 * (a * b + a * c + b * c);
}

// Breakup momentum for P -> A + B. The factorized form avoids cancellation
// in lambda(M^2,mA^2,mB^2) close to threshold.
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

// Breakup momentum given the invariant s, including thresholds that sqrt(s) rounds onto.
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

// Rest-frame energy of daughter A in P -> A + B
// E_A* = (M^2 + mA^2 - mB^2) / (2*M)
inline double TwoBodyRestEnergy(double M, double mA, double mB) {
    return (M * M + mA * mA - mB * mB) / (2.0 * M);
}

// One rest-frame solution for a daughter seen at a given lab angle.
struct TwoBodyLabSolution {
    double cos_theta_rest = 0.0;
    double p_lab = 0.0;        // lab momentum of the daughter [GeV]
    double jacobian = 0.0;     // |dOmega_lab / dOmega_rest|
    bool valid = false;
};

// Given a parent moving with velocity beta (Lorentz factor gamma), a
// daughter with rest-frame momentum p_rest and energy E_rest, and a lab
// angle cos_theta_lab, solve for the rest-frame angle cos_theta_rest.
//
// For massive daughters, there can be 0, 1, or 2 solutions.
// Returns an array of up to 2 solutions.
//
// This implements the inverse of the Lorentz boost relation:
//   p_lab * cos(theta_lab) = gamma * (p_rest * cos(theta_rest) + beta * E_rest)
//   p_lab * sin(theta_lab) = p_rest * sin(theta_rest)
//
// Each solution also carries the Jacobian
//   |dOmega_lab/dOmega_rest| = gamma * p_rest * |p_lab - beta * E_lab * cos_theta_lab| / p_lab^2
//
// Parameters:
//   beta_parent:   parent velocity (|p_parent| / E_parent)
//   gamma_parent:  parent Lorentz factor (E_parent / M_parent)
//   p_rest:        daughter momentum magnitude in parent rest frame
//   E_rest:        daughter energy in parent rest frame
//   m_daughter:    daughter mass
//   cos_theta_lab: desired lab-frame angle (between daughter and parent direction)
std::array<TwoBodyLabSolution, 2> SolveLabAngle(
    double beta_parent,
    double gamma_parent,
    double p_rest,
    double E_rest,
    double m_daughter,
    double cos_theta_lab
);

// Compute the critical angle: the largest lab angle a massive daughter can
// reach. Returns cos(theta_critical). When the daughter's rest-frame velocity
// p_rest / E_rest is at least the parent velocity, as for a massless daughter,
// every lab angle is reachable and this returns -1.
double CriticalCosTheta(
    double beta_parent,
    double gamma_parent,
    double p_rest,
    double E_rest,
    double m_daughter
);

// The same, with the lab angle taken from the momentum vectors of the parent
// and the daughter. It stays accurate when the two are nearly parallel or
// antiparallel, where 1 - |cos(theta_lab)| computed from the cosine loses
// precision.
std::array<TwoBodyLabSolution, 2> SolveLabAngleFromMomenta(
    double beta_parent,
    double gamma_parent,
    double p_rest,
    double E_rest,
    double m_daughter,
    std::array<double, 3> parent_momentum,
    std::array<double, 3> daughter_momentum
);

} // namespace math
} // namespace siren

#endif // SIREN_Math_TwoBodyKinematics_H
