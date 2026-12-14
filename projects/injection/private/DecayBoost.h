#pragma once
#ifndef SIREN_Injection_DecayBoost_H
#define SIREN_Injection_DecayBoost_H

#include "SIREN/math/FourMomentum.h"
#include "SIREN/math/Vector3D.h"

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

} // namespace detail
} // namespace injection
} // namespace siren

#endif // SIREN_Injection_DecayBoost_H
