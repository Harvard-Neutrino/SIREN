#include "SIREN/utilities/Unit.h"

#include <algorithm>  // for transform
#include <cctype>     // for isalpha, tolower
#include <cmath>      // for pow, abs
#include <cstdlib>    // for strtol
#include <sstream>    // for istringstream, ostringstream

#include "SIREN/utilities/Errors.h"

namespace siren {
namespace utilities {

namespace {

enum class Dimension { Length, Energy, SolidAngle };

// A unit name SIREN knows, with its size in meters, GeV or steradians.
struct KnownUnit {
    char const * name;
    Dimension dimension;
    double size;
};

KnownUnit const known_units[] = {
    {"m", Dimension::Length, 1.0},
    {"cm", Dimension::Length, 1e-2},
    {"mm", Dimension::Length, 1e-3},
    {"km", Dimension::Length, 1e3},
    {"GeV", Dimension::Energy, 1.0},
    {"eV", Dimension::Energy, 1e-9},
    {"keV", Dimension::Energy, 1e-6},
    {"MeV", Dimension::Energy, 1e-3},
    {"TeV", Dimension::Energy, 1e3},
    {"PeV", Dimension::Energy, 1e6},
    {"sr", Dimension::SolidAngle, 1.0},
};

std::string LowerCase(std::string text) {
    std::transform(text.begin(), text.end(), text.begin(),
        [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return text;
}

[[noreturn]] void ThrowBadUnit(std::string const & text, std::string const & reason) {
    throw ConfigurationError(
        "The unit \"" + text + "\" cannot be read: " + reason
        + ". Write names with whole-number powers, separated by spaces, for example"
        " \"m^-2\" or \"GeV^-1 m^-2 s^-1\" [siren-docs: errors#configuration]");
}

void AppendPower(std::ostringstream & out, std::string const & name, int power) {
    if(power == 0) return;
    if(out.tellp() > 0) out << " ";
    out << name;
    if(power != 1) out << "^" << power;
}

} // anonymous namespace

Unit Unit::Parse(std::string const & text) {
    Unit unit;
    std::istringstream tokens(text);
    std::string token;
    bool any = false;
    while(tokens >> token) {
        any = true;
        if(token == "1") continue;

        // Split "name^power".
        std::string name = token;
        int power = 1;
        std::size_t const caret = token.find('^');
        if(caret != std::string::npos) {
            name = token.substr(0, caret);
            std::string const digits = token.substr(caret + 1);
            char * end = nullptr;
            long const value = std::strtol(digits.c_str(), &end, 10);
            if(digits.empty() || *end != '\0')
                ThrowBadUnit(text, "\"" + digits + "\" is not a whole-number power");
            power = static_cast<int>(value);
        }
        if(name.empty() || !std::all_of(name.begin(), name.end(),
                [](unsigned char c) { return std::isalpha(c) || c == '_'; }))
            ThrowBadUnit(text, "\"" + token + "\" is not a name with a power");

        bool known = false;
        for(KnownUnit const & candidate : known_units) {
            if(name == candidate.name) {
                if(candidate.dimension == Dimension::Length) unit.length += power;
                if(candidate.dimension == Dimension::Energy) unit.energy += power;
                if(candidate.dimension == Dimension::SolidAngle) unit.solid_angle += power;
                unit.size *= std::pow(candidate.size, power);
                known = true;
                break;
            }
            if(LowerCase(name) == LowerCase(candidate.name))
                ThrowBadUnit(text, "\"" + name + "\" is written \"" + candidate.name + "\"");
        }
        if(!known) {
            unit.other[name] += power;
            if(unit.other[name] == 0) unit.other.erase(name);
        }
    }
    if(!any)
        ThrowBadUnit(text, "it is empty; write \"1\" for a value without a unit");
    return unit;
}

std::string Unit::Text() const {
    std::ostringstream out;
    AppendPower(out, "m", length);
    AppendPower(out, "GeV", energy);
    AppendPower(out, "sr", solid_angle);
    for(auto const & [name, power] : other)
        AppendPower(out, name, power);
    std::string const text = out.str();
    return text.empty() ? "1" : text;
}

Unit Unit::operator*(Unit const & factor) const {
    Unit product = *this;
    product.length += factor.length;
    product.energy += factor.energy;
    product.solid_angle += factor.solid_angle;
    product.size *= factor.size;
    for(auto const & [name, power] : factor.other) {
        product.other[name] += power;
        if(product.other[name] == 0) product.other.erase(name);
    }
    return product;
}

Unit Unit::operator/(Unit const & divisor) const {
    Unit inverse;
    inverse.length = -divisor.length;
    inverse.energy = -divisor.energy;
    inverse.solid_angle = -divisor.solid_angle;
    inverse.size = 1.0 / divisor.size;
    for(auto const & [name, power] : divisor.other)
        inverse.other[name] = -power;
    return *this * inverse;
}

bool Unit::operator==(Unit const & unit) const {
    return length == unit.length && energy == unit.energy
        && solid_angle == unit.solid_angle && other == unit.other;
}

Unit RequireStandardUnit(std::string const & text, std::string const & what) {
    return RequireUnit(text, Unit::Parse(text).Text(), what);
}

Unit RequireUnit(std::string const & text, std::string const & required, std::string const & what) {
    Unit const unit = Unit::Parse(text);
    Unit const wanted = Unit::Parse(required);
    // Sizes are products of powers of ten, so rounding stays far below this.
    bool const same_powers = unit == wanted;
    if(same_powers && std::abs(unit.size / wanted.size - 1.0) < 1e-9)
        return unit;
    std::ostringstream message;
    message << what << ": the unit \"" << text << "\" is not the unit SIREN works in."
            << " Give the value in " << required << " and state that unit.";
    // The factor is known only between two units of the same quantity.
    if(same_powers)
        message << " 1 " << text << " = " << unit.size / wanted.size << " " << required << ".";
    message << " [siren-docs: errors#configuration]";
    throw ConfigurationError(message.str());
}

} // namespace utilities
} // namespace siren
