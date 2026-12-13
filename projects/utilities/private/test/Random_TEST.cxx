#include <gtest/gtest.h>

#include <limits>
#include <locale>
#include <sstream>
#include <string>

#include "SIREN/utilities/Random.h"

using siren::utilities::SIREN_random;

namespace {
void Load(SIREN_random & random, std::string const & text, unsigned int version) {
    std::istringstream stream(text);
    cereal::JSONInputArchive archive(stream);
    random.load(archive, version);
}

void SameContinuation(SIREN_random left, SIREN_random right) {
    EXPECT_EQ(left.get_seed(), right.get_seed());
    for(int i = 0; i < 1000; ++i) EXPECT_EQ(left.Uniform(), right.Uniform());
}

// A version 1 JSON archive of `random` with its engine state replaced.
std::string WithEngineState(SIREN_random const & random, std::string const & state) {
    std::stringstream stream;
    { cereal::JSONOutputArchive archive(stream); random.save(archive, 1); }
    std::string text = stream.str();
    std::string const key = "\"EngineState\": \"";
    auto begin = text.find(key) + key.size();
    text.replace(begin, text.find('"', begin) - begin, state);
    return text;
}

class GroupedNumbers : public std::numpunct<char> {
    char do_thousands_sep() const override { return ','; }
    std::string do_grouping() const override { return "\3"; }
};

struct RestoreLocale {
    std::locale original = std::locale();
    ~RestoreLocale() { std::locale::global(original); }
};
}

TEST(RandomArchive, VersionZeroRestartsFromTheSeed) {
    for(uint64_t seed : {uint64_t(0), uint64_t(17), std::numeric_limits<uint64_t>::max()}) {
        std::ostringstream stream;
        { cereal::JSONOutputArchive archive(stream); archive(cereal::make_nvp("Seed", seed)); }
        SIREN_random restored(999);
        restored.Uniform();
        Load(restored, stream.str(), 0);
        SameContinuation(SIREN_random(seed), restored);
    }
}

TEST(RandomArchive, VersionOneContinuesExactly) {
    for(unsigned int draws : {0, 7, 312, 400, 10000}) {
        SIREN_random original(17), from_json(999), from_binary(999);
        for(unsigned int i = 0; i < draws; ++i) original.Uniform();
        std::stringstream json;
        { cereal::JSONOutputArchive archive(json); archive(original); }
        { cereal::JSONInputArchive archive(json); archive(from_json); }
        SameContinuation(original, from_json);
        std::stringstream binary;
        { cereal::BinaryOutputArchive archive(binary); archive(original); }
        { cereal::BinaryInputArchive archive(binary); archive(from_binary); }
        SameContinuation(original, from_binary);
    }
}

TEST(RandomArchive, CorruptEngineStateLeavesDestinationUntouched) {
    SIREN_random source(17);
    std::string zero;
    for(int i = 0; i < 312; ++i) zero += "0 ";
#if defined(__GLIBCXX__)
    zero += "0";
#endif
    for(std::string const & bad : {std::string(""), std::string("1 2 3"),
                                   std::string("garbage"), zero}) {
        SIREN_random target(51);
        for(int i = 0; i < 9; ++i) target.Uniform();
        auto before = target;
        EXPECT_THROW(Load(target, WithEngineState(source, bad), 1), std::runtime_error);
        SameContinuation(before, target);
    }
}

TEST(RandomArchive, ForeignFormatAndUnsupportedVersionAreAtomic) {
    SIREN_random original(17), target(51);
    std::stringstream stream;
    { cereal::JSONOutputArchive archive(stream); original.save(archive, 1); }
    auto text = stream.str();
    auto begin = text.find("mt19937_64/");
    ASSERT_NE(begin, std::string::npos);
    text.replace(begin, text.find('"', begin) - begin, "unknown-library");
    auto before = target;
    EXPECT_THROW(Load(target, text, 1), std::runtime_error);
    SameContinuation(before, target);
    EXPECT_THROW(Load(target, stream.str(), 2), std::runtime_error);
    SameContinuation(before, target);
}

TEST(RandomArchive, IgnoresGlobalNumberGrouping) {
    RestoreLocale restore;
    std::locale::global(std::locale(std::locale::classic(), new GroupedNumbers));
    SIREN_random original(17), restored(999);
    for(int i = 0; i < 400; ++i) original.Uniform();
    std::stringstream stream;
    { cereal::JSONOutputArchive archive(stream); archive(original); }
    std::locale::global(std::locale::classic());
    { cereal::JSONInputArchive archive(stream); archive(restored); }
    SameContinuation(original, restored);
}

TEST(RandomArchive, TruncatedBinaryStateLeavesDestinationUntouched) {
    SIREN_random original(17), target(51);
    for(int i = 0; i < 9; ++i) target.Uniform();
    auto before = target;
    std::ostringstream output;
    { cereal::BinaryOutputArchive archive(output); original.save(archive, 1); }
    auto data = output.str();
    data.resize(data.size() / 2);
    std::istringstream input(data);
    cereal::BinaryInputArchive archive(input);
    EXPECT_THROW(target.load(archive, 1), std::runtime_error);
    SameContinuation(before, target);
}
