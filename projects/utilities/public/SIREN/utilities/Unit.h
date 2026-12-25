#pragma once
#ifndef SIREN_Unit_H
#define SIREN_Unit_H

#include <map>
#include <string>

namespace siren {
namespace utilities {

// The unit of one factor of an event weight. SIREN works in meters, GeV and
// steradians and does not convert values: a value in another unit is refused.
//
// A unit is text: names with whole-number powers, e.g. "m^-2 GeV^-1" or "1".
//   lengths:      m, cm, mm, km
//   energies:     GeV, eV, keV, MeV, TeV, PeV
//   solid angle:  sr
// Any other name, such as "s" or "POT", passes through to the unit of the weight.
struct Unit {
    int length = 0;       // power of m
    int energy = 0;       // power of GeV
    int solid_angle = 0;  // power of sr
    // Names that pass through, with their powers, e.g. {"s", -1}.
    std::map<std::string, int> other;
    // Size in meters, GeV and steradians: 1e4 for "cm^-2".
    double size = 1.0;

    // Reads a unit from text. Throws ConfigurationError for text that is not
    // of the form above, or for a known name in another letter case.
    static Unit Parse(std::string const & text);

    // Returns the unit in meters, GeV and steradians, without the size; "1"
    // for none.
    std::string Text() const;

    Unit operator*(Unit const & factor) const;
    Unit operator/(Unit const & divisor) const;
    // Compares the powers, not the size.
    bool operator==(Unit const & unit) const;
    bool operator!=(Unit const & unit) const { return !(*this == unit); }
};

// Reads the unit stated for `what`. Throws ConfigurationError, with the unit
// to use, if it is not written in meters, GeV and steradians.
Unit RequireStandardUnit(std::string const & text, std::string const & what);

// Does the same for a value taken in one fixed unit, e.g. "cm^2" or "GeV".
Unit RequireUnit(std::string const & text, std::string const & required, std::string const & what);

} // namespace utilities
} // namespace siren

#endif // SIREN_Unit_H
