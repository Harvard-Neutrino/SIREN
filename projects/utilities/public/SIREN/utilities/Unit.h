#pragma once
#ifndef SIREN_Unit_H
#define SIREN_Unit_H

#include <map>
#include <string>

namespace siren {
namespace utilities {

// The unit of one factor of an event weight.
//
// SIREN works in meters, GeV and steradians. Every value given to SIREN and
// every density a distribution returns is in these units. SIREN does not
// convert values. A unit is stated so that the unit of the weight can be
// worked out, and so that a value in another unit is refused.
//
// A unit is stated as text: names with whole-number powers, separated by
// spaces. Examples: "m^-2", "GeV^-1 sr^-1", "m^-2 s^-1", "1".
//   lengths:      m, cm, mm, km
//   energies:     GeV, eV, keV, MeV, TeV, PeV
//   solid angle:  sr
// Any other name, such as "s" or "POT", is kept as written. No factor of the
// weight is a density in it, so it passes through to the unit of the weight.
struct Unit {
    int length = 0;       // power of m
    int energy = 0;       // power of GeV
    int solid_angle = 0;  // power of sr
    // Names that pass through, with their powers, e.g. {"s", -1}.
    std::map<std::string, int> other;
    // Size of the stated unit in meters, GeV and steradians: 1 for "m^-2" and
    // 1e4 for "cm^-2".
    double size = 1.0;

    // Reads a stated unit. Throws ConfigurationError for text that does not
    // have the form above, or for a name that differs from a known one only
    // in upper and lower case.
    static Unit Parse(std::string const & text);

    // The unit written in meters, GeV and steradians, e.g. "m^-2 GeV^-1".
    // "1" for no unit. The size is not part of the text.
    std::string Text() const;

    Unit operator*(Unit const & factor) const;
    Unit operator/(Unit const & divisor) const;
    // Compares the powers, not the size.
    bool operator==(Unit const & unit) const;
    bool operator!=(Unit const & unit) const { return !(*this == unit); }
};

// Reads the unit stated for `what`, for example "NormalizationConstant".
// Throws ConfigurationError if it is not written in meters, GeV and
// steradians. The message gives the unit to use and the factor between the
// two.
Unit RequireStandardUnit(std::string const & text, std::string const & what);

// The same for a value that SIREN takes in one fixed unit, `required`: "cm^2"
// for a cross section and "GeV" for a decay width. Throws ConfigurationError
// for any other stated unit.
Unit RequireUnit(std::string const & text, std::string const & required, std::string const & what);

} // namespace utilities
} // namespace siren

#endif // SIREN_Unit_H
