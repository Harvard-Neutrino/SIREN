#pragma once
#ifndef SIREN_Math_FourMomentum_H
#define SIREN_Math_FourMomentum_H

#include <array>
#include <cmath>
#include <stdexcept>
#include <rk/rk.hh>

#include "SIREN/math/Vector3D.h"

namespace siren { namespace math {

// A four-momentum (E, px, py, pz) in GeV, metric (+,-,-,-). A momentum built
// from a mass is on shell and keeps that mass exactly; one built from
// components, or a sum or difference, has no known mass, and its mass is
// sqrt(E^2 - |p|^2).
class FourMomentum {
public:
    // Wraps the components as given; negative energy and spacelike vectors are
    // allowed. The result has no known mass and cannot be boosted.
    static FourMomentum FromComponents(std::array<double, 4> const & p) {
        return FourMomentum(rk::P4(p[0], geom3::Vector3(p[1], p[2], p[3])), false);
    }

    // Returns the on-shell momentum of mass `mass` and three-momentum p, with
    // E < 0 if negative_energy. Throws std::domain_error for a negative mass or
    // a nonfinite input.
    static FourMomentum FromMass(double mass, Vector3D const & p,
                                 bool negative_energy = false) {
        if (!std::isfinite(mass) || mass < 0.0
            || !std::isfinite(p.GetX()) || !std::isfinite(p.GetY())
            || !std::isfinite(p.GetZ()))
            throw std::domain_error("On-shell momentum needs finite components and a nonnegative mass");
        auto result = FourMomentum(rk::P4(
            geom3::Vector3(p.GetX(), p.GetY(), p.GetZ()), mass, negative_energy), true);
        result.RequireFinite();
        return result;
    }

    static FourMomentum RestoreOnShell(std::array<double, 4> const & p, double mass) {
        return FourMomentum(rk::P4::restoreOnShell(
            p[0], geom3::Vector3(p[1], p[2], p[3]), mass), true);
    }

    std::array<double, 4> Components() const {
        return {value_.e(), value_.px(), value_.py(), value_.pz()};
    }
    double Energy() const { return value_.e(); }
    Vector3D Momentum() const { return {value_.px(), value_.py(), value_.pz()}; }
    bool HasKnownMass() const { return known_mass_; }

    // Returns the signed E^2 - |p|^2 of the stored components, which is subject
    // to cancellation.
    double MassSquared() const { return value_.squared(); }
    // Returns the known mass, or sqrt(E^2 - |p|^2). Throws std::domain_error for
    // nonfinite components or, without a known mass, for E^2 - |p|^2 < 0 (as
    // for a collinear sum that rounds negative).
    double Mass() const {
        RequireFinite();
        if (!known_mass_ && !(MassSquared() >= 0.0))
            throw std::domain_error("A spacelike four-momentum has no particle mass");
        double mass = value_.m();
        if (!std::isfinite(mass))
            throw std::domain_error("Four-momentum mass is not finite");
        return mass;
    }

    // Returns this momentum boosted from the rest frame of `frame` to the lab
    // (BoostToLab) or from the lab to that rest frame (BoostToRest). Throws
    // std::domain_error unless both momenta have known masses and finite
    // components and the frame has positive mass and energy. BoostToRest loses
    // precision at large gamma.
    FourMomentum BoostToLab(FourMomentum const & frame) const {
        return Boost(frame, false);
    }
    FourMomentum BoostToRest(FourMomentum const & frame) const {
        return Boost(frame, true);
    }

    // Sums and differences keep raw components and have no known mass.
    friend FourMomentum operator+(FourMomentum const & a, FourMomentum const & b) {
        return FourMomentum(a.value_ + b.value_, false);
    }
    friend FourMomentum operator-(FourMomentum const & a, FourMomentum const & b) {
        return FourMomentum(a.value_ - b.value_, false);
    }

    // Returns the invariant mass of a + b, using known masses where available.
    // Throws std::domain_error if the pair is not timelike. Loses precision for
    // highly collinear high-energy pairs.
    static double InvariantMass(FourMomentum const & a, FourMomentum const & b) {
        double ma = a.Mass(), mb = b.Mass();
        double squared = ma * ma + mb * mb + 2.0 * a.value_.dot(b.value_);
        if (!std::isfinite(squared) || squared < 0.0)
            throw std::domain_error("The pair has no finite timelike invariant mass");
        return rk::invMass(a.value_, b.value_);
    }

private:
    rk::P4 value_;
    bool known_mass_;

    FourMomentum(rk::P4 const & value, bool known_mass)
        : value_(value), known_mass_(known_mass) {}

    void RequireFinite() const {
        for (double component : Components())
            if (!std::isfinite(component))
                throw std::domain_error("Four-momentum components must be finite");
    }

    FourMomentum Boost(FourMomentum const & frame, bool inverse) const {
        if (!known_mass_ || !frame.known_mass_)
            throw std::domain_error("A boost needs explicitly known particle and frame masses");
        Mass();
        if (!(frame.Mass() > 0.0) || !(frame.Energy() > 0.0))
            throw std::domain_error("A boost frame needs positive mass and energy");
        rk::P4 result = value_;
        result.boost(inverse ? frame.value_.restBoost() : frame.value_.labBoost());
        FourMomentum momentum(result, true);
        momentum.RequireFinite();
        return momentum;
    }
};

} }
#endif
