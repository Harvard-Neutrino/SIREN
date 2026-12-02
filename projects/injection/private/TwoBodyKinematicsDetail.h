#pragma once

#include "SIREN/injection/TwoBodyKinematics.h"

namespace siren::injection::detail {

std::array<TwoBodyLabSolution, 2> SolveLabAngleFromMomenta(
    double beta, double gamma, double p_rest, double E_rest, double mass,
    std::array<double, 3> parent, std::array<double, 3> daughter);

}
