#include <gtest/gtest.h>

#include <string>

#include "SIREN/utilities/Errors.h"
#include "SIREN/utilities/Unit.h"

using siren::utilities::ConfigurationError;
using siren::utilities::RequireStandardUnit;
using siren::utilities::Unit;

TEST(Unit, ReadsPowersOfTheUnitsSirenWorksIn) {
    Unit const unit = Unit::Parse("GeV^-1 m^-2 sr^-1");
    EXPECT_EQ(unit.length, -2);
    EXPECT_EQ(unit.energy, -1);
    EXPECT_EQ(unit.solid_angle, -1);
    EXPECT_TRUE(unit.other.empty());
    EXPECT_TRUE(unit.IsStandard());
    EXPECT_EQ(unit.Text(), "m^-2 GeV^-1 sr^-1");
}

TEST(Unit, OneIsNoUnit) {
    EXPECT_EQ(Unit::Parse("1"), Unit());
    EXPECT_EQ(Unit::Parse("1").Text(), "1");
    EXPECT_EQ(Unit::Parse("m^-3 m^3").Text(), "1");
}

TEST(Unit, OtherNamesPassThrough) {
    Unit const unit = Unit::Parse("m^-2 POT^-1 s^-1");
    EXPECT_EQ(unit.other.at("POT"), -1);
    EXPECT_EQ(unit.other.at("s"), -1);
    EXPECT_TRUE(unit.IsStandard());
    EXPECT_EQ(unit.Text(), "m^-2 POT^-1 s^-1");
    // A name that cancels is removed.
    EXPECT_TRUE((unit * Unit::Parse("s POT")).other.empty());
}

TEST(Unit, SizeOfAnotherUnit) {
    EXPECT_DOUBLE_EQ(Unit::Parse("cm^-2").size, 1e4);
    EXPECT_DOUBLE_EQ(Unit::Parse("MeV^-1").size, 1e3);
    EXPECT_DOUBLE_EQ(Unit::Parse("km").size, 1e3);
    EXPECT_FALSE(Unit::Parse("cm^-2").IsStandard());
    // The powers are the same as for the unit SIREN works in.
    EXPECT_EQ(Unit::Parse("cm^-2"), Unit::Parse("m^-2"));
    EXPECT_EQ(Unit::Parse("cm^-2").Text(), "m^-2");
}

TEST(Unit, ProductAndQuotientAddPowers) {
    // Position along the path times a flux per area, over a density per volume.
    Unit const weight = Unit::Parse("m^-1") * Unit::Parse("m^-2") / Unit::Parse("m^-3");
    EXPECT_EQ(weight, Unit());
    EXPECT_EQ((Unit::Parse("m^-1") / Unit::Parse("m^-3")).Text(), "m^2");
    EXPECT_EQ((Unit::Parse("m^-1") / Unit::Parse("m^-3 GeV^-1 sr^-1")).Text(), "m^2 GeV sr");
}

TEST(Unit, RefusesTextThatIsNotAUnit) {
    EXPECT_THROW(Unit::Parse(""), ConfigurationError);
    EXPECT_THROW(Unit::Parse("1/m^2"), ConfigurationError);
    EXPECT_THROW(Unit::Parse("m^x"), ConfigurationError);
    EXPECT_THROW(Unit::Parse("m^"), ConfigurationError);
    EXPECT_THROW(Unit::Parse("m^-2.5"), ConfigurationError);
}

TEST(Unit, RefusesAKnownNameInAnotherCase) {
    try {
        Unit::Parse("Gev^-1");
        FAIL() << "expected ConfigurationError";
    } catch(ConfigurationError const & error) {
        EXPECT_NE(std::string(error.what()).find("\"GeV\""), std::string::npos);
    }
    EXPECT_THROW(Unit::Parse("M^-2"), ConfigurationError);
}

TEST(Unit, RequireStandardUnitNamesTheUnitToUseAndTheFactor) {
    EXPECT_EQ(RequireStandardUnit("m^-2 s^-1", "flux").Text(), "m^-2 s^-1");
    try {
        RequireStandardUnit("cm^-2", "NormalizationConstant");
        FAIL() << "expected ConfigurationError";
    } catch(ConfigurationError const & error) {
        std::string const message = error.what();
        EXPECT_NE(message.find("NormalizationConstant"), std::string::npos);
        EXPECT_NE(message.find("Give the value in m^-2"), std::string::npos);
        EXPECT_NE(message.find("1 cm^-2 = 10000 m^-2"), std::string::npos);
    }
}
