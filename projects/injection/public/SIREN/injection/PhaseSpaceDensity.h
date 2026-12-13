#pragma once
#ifndef SIREN_PhaseSpaceDensity_H
#define SIREN_PhaseSpaceDensity_H

#include <optional>
#include <vector>

#include "SIREN/dataclasses/PhaseSpaceConvention.h"

namespace siren { namespace dataclasses { class InteractionRecord; } }

namespace siren {
namespace injection {

// Returns the group of the measure within the topology: measures in the same
// group are related by a known change of variables. -1 if the measure has no
// conversions in that topology.
int MeasureConvertibilityGroup(
    siren::dataclasses::PhaseSpaceTopology topology,
    siren::dataclasses::PhaseSpaceMeasure const & measure);

// Returns true when the measure omits an azimuth that is declared uniform.
bool MeasureIntegratesAzimuth(
    siren::dataclasses::PhaseSpaceMeasure const & measure);

// Returns the explicit-azimuth partner of an azimuth-integrated measure
// (CosThetaRest -> SolidAngleRest, Q2 -> Q2Phi and so on), or the measure
// itself.
siren::dataclasses::PhaseSpaceMeasure MeasureWithExplicitAzimuth(
    siren::dataclasses::PhaseSpaceMeasure const & measure);

// Returns whether a density in `from` can be converted to `to` (equal
// measures, or both in one group of the topology). Not symmetric: an
// azimuth-integrated density converts to one with the azimuth, but not the
// reverse.
bool PhaseSpaceDensityConvertible(
    siren::dataclasses::PhaseSpaceTopology topology,
    siren::dataclasses::PhaseSpaceMeasure const & from,
    siren::dataclasses::PhaseSpaceMeasure const & to);

// Returns the measure in the list to which all the others convert. If several
// do, the first in a fixed order of preference is chosen, so the result does
// not depend on the order of the list. Empty if there is none.
std::optional<siren::dataclasses::PhaseSpaceMeasure> CommonMeasure(
    siren::dataclasses::PhaseSpaceTopology topology,
    std::vector<siren::dataclasses::PhaseSpaceMeasure> const & measures);

// Returns the common topology of the conventions with the measure chosen by
// CommonMeasure. Throws if the list is empty, the topologies differ or there
// is no common measure.
siren::dataclasses::PhaseSpaceConvention CommonConvention(
    std::vector<siren::dataclasses::PhaseSpaceConvention> const & conventions);

// Converts a final-state density from measure `from` to measure `to` at the
// kinematic point of `record`: density * |d(from variables)/d(to variables)|.
// BjorkenXY measures need record.interaction_parameters["bjorken_y"]. Throws
// MeasureCompatibilityError if PhaseSpaceDensityConvertible is false or the
// record lacks what the conversion needs.
double ConvertPhaseSpaceDensity(
    double density,
    siren::dataclasses::PhaseSpaceMeasure const & from,
    siren::dataclasses::PhaseSpaceMeasure const & to,
    siren::dataclasses::PhaseSpaceTopology topology,
    siren::dataclasses::InteractionRecord const & record);

// Converts a final-state density between two conventions. Throws
// MeasureCompatibilityError if their topologies differ.
double ConvertPhaseSpaceDensity(
    double density,
    siren::dataclasses::PhaseSpaceConvention const & from,
    siren::dataclasses::PhaseSpaceConvention const & to,
    siren::dataclasses::InteractionRecord const & record);

} // namespace injection
} // namespace siren

#endif // SIREN_PhaseSpaceDensity_H
