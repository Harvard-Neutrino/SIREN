#pragma once
#ifndef SIREN_Math_Kinematics_H
#define SIREN_Math_Kinematics_H

#include <cmath>
#include <utility>

namespace siren {
namespace math {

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

} // namespace math
} // namespace siren

#endif // SIREN_Math_Kinematics_H
