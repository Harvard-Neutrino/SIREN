#pragma once
#ifndef SIREN_PhaseSpaceDensity_H
#define SIREN_PhaseSpaceDensity_H

#include "SIREN/dataclasses/PhaseSpaceConvention.h"

namespace siren { namespace dataclasses { class InteractionRecord; } }

namespace siren {
namespace injection {

// Convert a probability density of the final state from the measure `from`
// to the measure `to`, at the kinematic point stored in `record`. The result
// is the input multiplied by the Jacobian |d(from variables)/d(to variables)|.
// Throws MeasureCompatibilityError when the two measures are not related by
// a change of variables within `topology`.
double ConvertPhaseSpaceDensity(
    double density,
    siren::dataclasses::PhaseSpaceMeasure const & from,
    siren::dataclasses::PhaseSpaceMeasure const & to,
    siren::dataclasses::PhaseSpaceTopology topology,
    siren::dataclasses::InteractionRecord const & record);

} // namespace injection
} // namespace siren

#endif // SIREN_PhaseSpaceDensity_H
