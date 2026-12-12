#pragma once
#ifndef SIREN_PhaseSpaceDensity_H
#define SIREN_PhaseSpaceDensity_H

#include "SIREN/dataclasses/PhaseSpaceConvention.h"

namespace siren { namespace dataclasses { class InteractionRecord; } }

namespace siren {
namespace injection {

// ------------------------------------------------------------------ //
//  Table of allowed conversions                                       //
// ------------------------------------------------------------------ //

// Measures in the same group of a topology are related by a known change of
// variables. -1 means the measure has no conversions in that topology.
int MeasureConvertibilityGroup(
    siren::dataclasses::PhaseSpaceTopology topology,
    siren::dataclasses::PhaseSpaceMeasure const & measure);

// True when the measure carries the azimuth as an explicit coordinate
// (the solid angles and the *Phi scattering measures).
bool MeasureHasExplicitAzimuth(
    siren::dataclasses::PhaseSpaceMeasure const & measure);

// True when the measure integrates the azimuth with a declared uniform
// conditional (CosThetaRest, MandelstamQ2, FixedMassY, BjorkenXY,
// MandelstamQ2Y).
bool MeasureIntegratesAzimuth(
    siren::dataclasses::PhaseSpaceMeasure const & measure);

// The explicit-azimuth partner of an azimuth-integrated measure
// (CosThetaRest -> SolidAngleRest, MandelstamQ2 -> MandelstamQ2Phi and so
// on). Identity for every other measure.
siren::dataclasses::PhaseSpaceMeasure MeasureWithExplicitAzimuth(
    siren::dataclasses::PhaseSpaceMeasure const & measure);

// Return whether a density in `from` can be evaluated pointwise in `to`.
// This is intentionally directional: an azimuth-integrated density has a
// declared uniform lift to an explicit-azimuth density, while a general joint
// density cannot be marginalized by a pointwise conversion.
bool PhaseSpaceDensityConvertible(
    siren::dataclasses::PhaseSpaceTopology topology,
    siren::dataclasses::PhaseSpaceMeasure const & from,
    siren::dataclasses::PhaseSpaceMeasure const & to);

// ------------------------------------------------------------------ //
//  Conversion                                                         //
// ------------------------------------------------------------------ //

// Convert a probability density of the final state from the measure `from`
// to the measure `to`, at the kinematic point stored in `record`. The result
// is the input multiplied by the Jacobian |d(from variables)/d(to variables)|.
// Throws MeasureCompatibilityError when PhaseSpaceDensityConvertible is false
// for the pair in `topology`.
double ConvertPhaseSpaceDensity(
    double density,
    siren::dataclasses::PhaseSpaceMeasure const & from,
    siren::dataclasses::PhaseSpaceMeasure const & to,
    siren::dataclasses::PhaseSpaceTopology topology,
    siren::dataclasses::InteractionRecord const & record);

} // namespace injection
} // namespace siren

#endif // SIREN_PhaseSpaceDensity_H
