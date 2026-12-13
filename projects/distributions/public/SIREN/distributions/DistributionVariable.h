#pragma once
#ifndef SIREN_DistributionVariable_H
#define SIREN_DistributionVariable_H

namespace siren {
namespace distributions {

enum class DistributionVariable {
    PrimaryMass,
    PrimaryEnergy,
    PrimaryDirection,
    PrimaryHelicity,
    PrimaryArea,
    InitialPosition,
    InteractionVertex,
    InteractionParameters,
};

} // namespace distributions
} // namespace siren

#endif // SIREN_DistributionVariable_H
