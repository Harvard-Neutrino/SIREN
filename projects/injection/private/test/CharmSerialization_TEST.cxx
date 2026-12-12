// Serialization round-trip tests for the charm-DIS decay classes and the Weighter.
//   1. CharmMesonDecay / CharmMesonDecay3Body must fully consume their body on
//      load (both default-constructible, so cereal uses member load(), not
//      load_and_construct). A trailing sentinel detects a load that skips the body.
//   2. A Weighter holding a charm decay process must survive SaveWeighter +
//      filename-ctor reconstruction (LoadWeighter) and re-serialize byte-identically.

#include <string>
#include <vector>
#include <memory>
#include <sstream>
#include <fstream>
#include <cstdio>

#include <gtest/gtest.h>

#include <cereal/archives/binary.hpp>
#include <cereal/types/memory.hpp>
#include <cereal/types/vector.hpp>
#include <cereal/types/polymorphic.hpp>

#include "SIREN/interactions/Decay.h"
#include "SIREN/interactions/CharmMesonDecay.h"
#include "SIREN/interactions/CharmMesonDecay3Body.h"
#include "SIREN/interactions/InteractionCollection.h"
#include "SIREN/injection/Process.h"
#include "SIREN/injection/Injector.h"
#include "SIREN/injection/Weighter.h"
#include "SIREN/detector/DetectorModel.h"
#include "SIREN/dataclasses/Particle.h"

using namespace siren::interactions;
using namespace siren::injection;
using siren::dataclasses::ParticleType;
using siren::detector::DetectorModel;

namespace {
// Round-trip a polymorphic Decay through a binary archive followed by a sentinel
// int (which reads back correctly only if the body was fully consumed on load).
std::shared_ptr<Decay> roundtrip_decay_with_sentinel(std::shared_ptr<Decay> orig,
                                                     bool & sentinel_ok) {
    const int kSentinel = 0x5A5A5A;
    std::stringstream ss;
    {
        cereal::BinaryOutputArchive oarchive(ss);
        oarchive(orig);
        int s = kSentinel;
        oarchive(s);
    }
    std::shared_ptr<Decay> loaded;
    int s = 0;
    {
        cereal::BinaryInputArchive iarchive(ss);
        iarchive(loaded);
        iarchive(s);
    }
    sentinel_ok = (s == kSentinel);
    return loaded;
}

std::string read_file(std::string const & path) {
    std::ifstream is(path, std::ios::binary);
    std::stringstream buf;
    buf << is.rdbuf();
    return buf.str();
}
} // namespace

TEST(CharmSerialization, CharmMesonDecayPolymorphicRoundTrip) {
    std::shared_ptr<Decay> orig = std::make_shared<CharmMesonDecay>(ParticleType::D0);
    bool sentinel_ok = false;
    std::shared_ptr<Decay> loaded = roundtrip_decay_with_sentinel(orig, sentinel_ok);
    ASSERT_NE(loaded, nullptr);
    EXPECT_NE(std::dynamic_pointer_cast<CharmMesonDecay>(loaded), nullptr);
    EXPECT_TRUE(orig->equal(*loaded));
    EXPECT_TRUE(loaded->equal(*orig));
    EXPECT_EQ(orig->GetPossibleSignatures().size(),
              loaded->GetPossibleSignatures().size());
    EXPECT_TRUE(sentinel_ok) << "decay body was not fully consumed on load";
}

TEST(CharmSerialization, CharmMesonDecay3BodyPolymorphicRoundTrip) {
    std::shared_ptr<Decay> orig = std::make_shared<CharmMesonDecay3Body>(ParticleType::D0);
    bool sentinel_ok = false;
    std::shared_ptr<Decay> loaded = roundtrip_decay_with_sentinel(orig, sentinel_ok);
    ASSERT_NE(loaded, nullptr);
    EXPECT_NE(std::dynamic_pointer_cast<CharmMesonDecay3Body>(loaded), nullptr);
    EXPECT_TRUE(orig->equal(*loaded));
    EXPECT_TRUE(loaded->equal(*orig));
    EXPECT_EQ(orig->GetPossibleSignatures().size(),
              loaded->GetPossibleSignatures().size());
    EXPECT_TRUE(sentinel_ok) << "decay body was not fully consumed on load";
}

// Weighter SaveWeighter/LoadWeighter with a charm decay process.
TEST(CharmSerialization, WeighterWithCharmDecaySaveLoad) {
    auto detector_model = std::make_shared<DetectorModel>();
    std::shared_ptr<Decay> decay = std::make_shared<CharmMesonDecay>(ParticleType::D0);
    auto ic = std::make_shared<InteractionCollection>(
        ParticleType::D0, std::vector<std::shared_ptr<Decay>>{decay});
    auto phys = std::make_shared<PhysicalProcess>(ParticleType::D0, ic);

    // Empty injectors keep the Weighter construction data-free (Initialize()'s
    // per-injector loop is then a no-op); the charm decay still rides through
    // the serialized PhysicalProcess graph.
    std::vector<std::shared_ptr<Injector>> no_injectors;
    std::vector<std::shared_ptr<PhysicalProcess>> no_secondaries;
    Weighter w(no_injectors, detector_model, phys, no_secondaries);

    std::string base = "/tmp/siren_charm_weighter_test";
    std::string base2 = base + "_rt";
    std::remove((base + ".siren_weighter").c_str());
    std::remove((base2 + ".siren_weighter").c_str());

    ASSERT_NO_THROW(w.SaveWeighter(base));   // writes <base>.siren_weighter

    // Filename ctor calls LoadWeighter to reconstruct from the file.
    std::unique_ptr<Weighter> w2;
    ASSERT_NO_THROW(w2.reset(new Weighter(no_injectors, base)));
    ASSERT_NE(w2, nullptr);

    // Re-serialize the loaded weighter; a faithful round-trip is byte-identical.
    ASSERT_NO_THROW(w2->SaveWeighter(base2));
    std::string bytes1 = read_file(base + ".siren_weighter");
    std::string bytes2 = read_file(base2 + ".siren_weighter");
    EXPECT_FALSE(bytes1.empty());
    EXPECT_EQ(bytes1, bytes2);

    std::remove((base + ".siren_weighter").c_str());
    std::remove((base2 + ".siren_weighter").c_str());
}

// A weighter file written by the main branch holds the version-0 archive with
// no header word. It still loads, through the constructor and LoadWeighter.
TEST(CharmSerialization, WeighterFileWithoutHeaderLoads) {
    auto detector_model = std::make_shared<DetectorModel>();
    std::shared_ptr<Decay> decay = std::make_shared<CharmMesonDecay>(ParticleType::D0);
    auto ic = std::make_shared<InteractionCollection>(
        ParticleType::D0, std::vector<std::shared_ptr<Decay>>{decay});
    auto phys = std::make_shared<PhysicalProcess>(ParticleType::D0, ic);
    std::vector<std::shared_ptr<Injector>> no_injectors;
    Weighter w(no_injectors, detector_model, phys,
               std::vector<std::shared_ptr<PhysicalProcess>>{});

    std::string base = "/tmp/siren_weighter_without_header_test";
    {
        std::ofstream os(base + ".siren_weighter", std::ios::binary);
        cereal::BinaryOutputArchive archive(os);
        w.save(archive, 0);
    }
    Weighter loaded(no_injectors, base);
    ASSERT_NE(loaded.GetPrimaryPhysicalProcess(), nullptr);
    EXPECT_EQ(loaded.GetPrimaryPhysicalProcess()->GetPrimaryType(), ParticleType::D0);
    EXPECT_NO_THROW(loaded.LoadWeighter(base));
    std::remove((base + ".siren_weighter").c_str());

    try {
        loaded.LoadWeighter(base);
        FAIL() << "Expected a missing file to be reported";
    } catch(std::runtime_error const & e) {
        EXPECT_NE(std::string(e.what()).find(base + ".siren_weighter"), std::string::npos);
    }
}
