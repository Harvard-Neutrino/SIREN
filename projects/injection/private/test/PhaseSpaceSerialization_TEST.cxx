#include <gtest/gtest.h>

#include <cereal/archives/binary.hpp>
#include <cereal/archives/json.hpp>
#include <cereal/types/memory.hpp>
#include <cereal/types/polymorphic.hpp>
#include <cereal/types/vector.hpp>

#include "SIREN/dataclasses/InteractionRecord.h"
#include "SIREN/dataclasses/ParticleType.h"
#include "SIREN/dataclasses/PhaseSpaceConvention.h"
#include "SIREN/dataclasses/VertexWeightingMode.h"
#include "SIREN/distributions/primary/direction/IsotropicDirection.h"
#include "SIREN/distributions/primary/mass/PrimaryMass.h"
#include "SIREN/geometry/Placement.h"
#include "SIREN/geometry/Sphere.h"
#include "SIREN/injection/Isotropic2BodyProposal.h"
#include "SIREN/injection/FinalStateProposal.h"
#include "SIREN/injection/PhysicalProposals.h"
#include "SIREN/injection/Process.h"
#include "SIREN/interactions/CharmMesonDecay.h"
#include "SIREN/interactions/DummyCrossSection.h"
#include "SIREN/interactions/InteractionCollection.h"
#include "SIREN/math/Vector3D.h"
#include "SIREN/utilities/Errors.h"
#include "SIREN/utilities/Random.h"

#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

using siren::dataclasses::InteractionRecord;
using siren::dataclasses::InteractionSignature;
using siren::dataclasses::ParticleType;
using siren::geometry::Geometry;
using siren::geometry::Placement;
using siren::geometry::Sphere;
using siren::injection::Isotropic2BodyProposal;
using siren::injection::MixtureProposal;
using siren::injection::NestedMixtureProposal;
using siren::injection::FinalStateProposal;
using siren::injection::PhaseSpaceTopology;
using siren::injection::PhysicalCrossSectionProposal;
using siren::injection::PhysicalDecayProposal;
using siren::injection::PhysicalProcess;
using siren::interactions::CharmMesonDecay;
using siren::interactions::DummyCrossSection;
using siren::interactions::InteractionCollection;
using siren::math::Vector3D;

using ProposalPtr = std::shared_ptr<FinalStateProposal>;

// Version 0 accepted a compatibility bypass. Write the original wire fields
// directly to exercise legacy archives independently of the current writer.
struct LegacyMixture {
    std::vector<ProposalPtr> proposals;
    std::vector<double> weights;
    bool allow_incompatible = true;

    template<class Archive>
    void save(Archive & archive, std::uint32_t const) const {
        archive(::cereal::make_nvp("Proposals", proposals));
        archive(::cereal::make_nvp("Weights", weights));
        archive(::cereal::make_nvp("AllowIncompatible", allow_incompatible));
    }
};

template<class OutputArchive, class T>
std::string SaveToString(T const & value) {
    std::stringstream stream;
    {
        OutputArchive archive(stream);
        archive(::cereal::make_nvp("Value", value));
    }
    return stream.str();
}

template<class InputArchive, class T>
T LoadFromString(std::string const & bytes) {
    std::stringstream stream(bytes);
    T loaded;
    InputArchive archive(stream);
    archive(::cereal::make_nvp("Value", loaded));
    return loaded;
}

template<class OutputArchive, class InputArchive, class T>
T RoundTripEqual(T const & value) {
    std::string first = SaveToString<OutputArchive>(value);
    T loaded = LoadFromString<InputArchive, T>(first);
    std::string second = SaveToString<OutputArchive>(loaded);
    EXPECT_EQ(first, second);
    return loaded;
}

std::shared_ptr<Geometry const> MakeTarget() {
    return Sphere(Placement(Vector3D(0.0, 0.0, 0.0)), 10.0, 0.0).create();
}

InteractionSignature DummySignature(ParticleType primary) {
    InteractionSignature signature;
    signature.primary_type = primary;
    signature.target_type = ParticleType::Nucleon;
    signature.secondary_types = {primary, ParticleType::Nucleon};
    return signature;
}

InteractionSignature CharmSignature(
    std::shared_ptr<CharmMesonDecay> const & decay)
{
    auto signatures = decay->GetPossibleSignaturesFromParent(ParticleType::D0);
    for (auto const & signature : signatures) {
        if (signature.secondary_types.size() == 3) return signature;
    }
    throw std::runtime_error("CharmMesonDecay has no D0 three-body signature");
}

std::vector<std::pair<std::string, ProposalPtr>> MakeConcreteProposals() {
    auto target = MakeTarget();
    auto decay = std::make_shared<CharmMesonDecay>(ParticleType::D0);
    auto cross_section = std::make_shared<DummyCrossSection>();

    auto nested_mixture = std::make_shared<MixtureProposal>(
        std::vector<ProposalPtr>{
            std::make_shared<Isotropic2BodyProposal>(0),
            std::make_shared<Isotropic2BodyProposal>(1)},
        std::vector<double>{0.4, 0.6});
    auto nested = std::make_shared<NestedMixtureProposal>(nested_mixture);
    nested->label = "inner";

    std::vector<std::pair<std::string, ProposalPtr>> proposals;
    proposals.emplace_back(
        "Isotropic2Body",
        std::make_shared<Isotropic2BodyProposal>(1));
    proposals.emplace_back(
        "PhysicalDecay",
        std::make_shared<PhysicalDecayProposal>(
            decay, CharmSignature(decay)));
    proposals.emplace_back(
        "PhysicalCrossSection",
        std::make_shared<PhysicalCrossSectionProposal>(
            cross_section, DummySignature(ParticleType::NuE)));
    proposals.emplace_back("NestedMixture", nested);
    return proposals;
}

} // namespace

TEST(PhaseSpaceSerialization, ConcreteProposalsRoundTripInJsonAndBinary) {
    auto proposals = MakeConcreteProposals();
    ASSERT_EQ(proposals.size(), 4u);

    for (auto const & entry : proposals) {
        SCOPED_TRACE(entry.first);
        ProposalPtr json_loaded = RoundTripEqual<
            cereal::JSONOutputArchive,
            cereal::JSONInputArchive>(entry.second);
        ProposalPtr binary_loaded = RoundTripEqual<
            cereal::BinaryOutputArchive,
            cereal::BinaryInputArchive>(entry.second);
        ASSERT_NE(json_loaded, nullptr);
        ASSERT_NE(binary_loaded, nullptr);
        EXPECT_EQ(json_loaded->Name(), entry.second->Name());
        EXPECT_EQ(binary_loaded->Name(), entry.second->Name());
    }
}

TEST(PhaseSpaceSerialization, MixtureProposalStateRoundTrips) {
    auto mixture = std::make_shared<MixtureProposal>(
        std::vector<ProposalPtr>{
            std::make_shared<Isotropic2BodyProposal>(0),
            std::make_shared<Isotropic2BodyProposal>(1)},
        std::vector<double>{0.3, 0.7});

    auto json_loaded = RoundTripEqual<
        cereal::JSONOutputArchive,
        cereal::JSONInputArchive>(mixture);
    auto binary_loaded = RoundTripEqual<
        cereal::BinaryOutputArchive,
        cereal::BinaryInputArchive>(mixture);

    auto expect_state = [&mixture](
        std::shared_ptr<MixtureProposal> const & loaded) {
        ASSERT_NE(loaded, nullptr);
        EXPECT_EQ(loaded->Proposals().size(), mixture->Proposals().size());
        EXPECT_EQ(loaded->Weights(), mixture->Weights());
    };
    expect_state(json_loaded);
    expect_state(binary_loaded);
}

TEST(PhaseSpaceSerialization, LegacyCompatibilityFlagCannotBypassValidation) {
    auto isotropic = std::make_shared<Isotropic2BodyProposal>(0);
    auto legacy = std::make_shared<LegacyMixture>();
    legacy->proposals = {isotropic, isotropic};
    // Legacy readers tolerated a tiny normalization discrepancy. Preserve the
    // exact values for continuation rather than changing the selection bounds.
    legacy->weights = {0.3, 0.70000000001};
    auto load = [&] {
        return LoadFromString<cereal::BinaryInputArchive,
                              std::shared_ptr<MixtureProposal>>(
            SaveToString<cereal::BinaryOutputArchive>(legacy));
    };
    auto loaded = load();
    EXPECT_EQ(loaded->Weights(), legacy->weights);

    legacy->weights = {0.3, 0.3};
    EXPECT_THROW(load(), siren::utilities::ConfigurationError);

    legacy->weights = {0.3, 0.7};
    auto cross_section = std::make_shared<DummyCrossSection>();
    legacy->proposals[1] = std::make_shared<PhysicalCrossSectionProposal>(
        cross_section, DummySignature(ParticleType::NuE));
    EXPECT_THROW(load(), siren::utilities::MeasureCompatibilityError);
}

TEST(PhaseSpaceSerialization, NestedMixtureRecurses) {
    auto inner = std::make_shared<MixtureProposal>(
        std::vector<ProposalPtr>{
            std::make_shared<Isotropic2BodyProposal>(0),
            std::make_shared<Isotropic2BodyProposal>(1)},
        std::vector<double>{0.2, 0.8});

    auto nested = std::make_shared<NestedMixtureProposal>(inner);
    nested->label = "inner-group";
    auto outer = std::make_shared<MixtureProposal>(
        std::vector<ProposalPtr>{
            nested, std::make_shared<Isotropic2BodyProposal>(0)},
        std::vector<double>{0.65, 0.35});

    auto loaded = RoundTripEqual<
        cereal::BinaryOutputArchive,
        cereal::BinaryInputArchive>(outer);
    ASSERT_NE(loaded, nullptr);
    ASSERT_EQ(loaded->Proposals().size(), 2u);
    auto loaded_nested = std::dynamic_pointer_cast<NestedMixtureProposal>(
        loaded->Proposals().at(0));
    ASSERT_NE(loaded_nested, nullptr);
    ASSERT_NE(loaded_nested->mixture, nullptr);
    EXPECT_EQ(loaded_nested->label, "inner-group");
    EXPECT_EQ(loaded_nested->mixture->Weights(), inner->Weights());
}

TEST(PhaseSpaceSerialization, PhysicalProcessPreservesFinalStateProposals) {
    auto cross_section = std::make_shared<DummyCrossSection>();
    auto interactions = std::make_shared<InteractionCollection>(
        ParticleType::NuE,
        std::vector<std::shared_ptr<siren::interactions::CrossSection>>{
            cross_section});
    auto process = std::make_shared<PhysicalProcess>(
        ParticleType::NuE, interactions);

    InteractionSignature first = DummySignature(ParticleType::NuE);
    InteractionSignature second = DummySignature(ParticleType::NuMu);
    auto first_proposal = std::make_shared<PhysicalCrossSectionProposal>(
        cross_section, first);
    auto second_proposal = std::make_shared<PhysicalCrossSectionProposal>(
        cross_section, second);
    process->SetFinalStateProposal(
        first,
        std::make_shared<MixtureProposal>(
            std::vector<ProposalPtr>{first_proposal},
            std::vector<double>{1.0}));
    process->SetFinalStateProposal(
        second,
        std::make_shared<MixtureProposal>(
            std::vector<ProposalPtr>{first_proposal, second_proposal},
            std::vector<double>{0.4, 0.6}));

    auto loaded = RoundTripEqual<
        cereal::JSONOutputArchive,
        cereal::JSONInputArchive>(process);
    ASSERT_NE(loaded, nullptr);
    ASSERT_EQ(loaded->GetFinalStateProposals().size(), 2u);
    ASSERT_TRUE(loaded->HasFinalStateProposal(first));
    ASSERT_TRUE(loaded->HasFinalStateProposal(second));
    EXPECT_EQ(loaded->GetFinalStateProposal(first)->Proposals().size(), 1u);
    EXPECT_EQ(loaded->GetFinalStateProposal(second)->Proposals().size(), 2u);
}

TEST(PhaseSpaceSerialization, PhysicalProcessVersion0FixtureLoadsDefaults) {
    // Version 0 predates weighting modes and proposals.
    constexpr char fixture[] = R"JSON({
        "PhysicalProcess": {
            "polymorphic_id": 1073741824,
            "ptr_wrapper": {
                "id": 2147483649,
                "data": {
                    "cereal_class_version": 0,
                    "PhysicalDistributions": [
                        {
                            "polymorphic_id": 2147483649,
                            "polymorphic_name": "siren::distributions::PrimaryMass",
                            "ptr_wrapper": {
                                "id": 2147483650,
                                "data": {
                                    "cereal_class_version": 0,
                                    "PrimaryMass": 0.0,
                                    "value0": {
                                        "cereal_class_version": 0,
                                        "value0": {
                                            "cereal_class_version": 0
                                        }
                                    }
                                }
                            }
                        },
                        {
                            "polymorphic_id": 2147483650,
                            "polymorphic_name": "siren::distributions::IsotropicDirection",
                            "ptr_wrapper": {
                                "id": 2147483651,
                                "data": {
                                    "cereal_class_version": 0,
                                    "value0": {
                                        "cereal_class_version": 0,
                                        "value0": {
                                            "value0": {}
                                        }
                                    }
                                }
                            }
                        }
                    ],
                    "value0": {
                        "cereal_class_version": 0,
                        "PrimaryType": 14,
                        "Interactions": {
                            "polymorphic_id": 1073741824,
                            "ptr_wrapper": {
                                "id": 2147483652,
                                "data": {
                                    "cereal_class_version": 0,
                                    "PrimaryType": 14,
                                    "TargetTypes": [2000002112],
                                    "CrossSections": [{
                                        "polymorphic_id": 2147483651,
                                        "polymorphic_name": "siren::interactions::DummyCrossSection",
                                        "ptr_wrapper": {
                                            "id": 2147483653,
                                            "data": {
                                                "cereal_class_version": 0,
                                                "value0": {"cereal_class_version": 0}
                                            }
                                        }
                                    }],
                                    "Decays": []
                                }
                            }
                        }
                    }
                }
            }
        }
    })JSON";

    std::stringstream stream(fixture);
    std::shared_ptr<PhysicalProcess> loaded;
    cereal::JSONInputArchive archive(stream);
    archive(::cereal::make_nvp("PhysicalProcess", loaded));

    ASSERT_NE(loaded, nullptr);
    EXPECT_EQ(loaded->GetPrimaryType(), ParticleType::NuMu);
    EXPECT_EQ(loaded->GetPhysicalDistributions().size(), 2u);
    ASSERT_NE(loaded->GetInteractions(), nullptr);
    EXPECT_EQ(loaded->GetInteractions()->GetCrossSections().size(), 1u);
    EXPECT_FALSE(loaded->HasAnyFinalStateProposal());
    EXPECT_TRUE(loaded->GetFinalStateProposals().empty());
    EXPECT_EQ(
        loaded->GetWeightingMode(),
        siren::dataclasses::VertexWeightingMode::Propagated());
}

TEST(PhaseSpaceSerialization, CorruptRandomEngineStateIsRejected) {
    std::stringstream stream(R"JSON({
        "value0": {"cereal_class_version": 1, "Seed": 5, "EngineState": "1 2 3"}
    })JSON");
    cereal::JSONInputArchive archive(stream);
    siren::utilities::SIREN_random random(7);
    EXPECT_THROW(archive(random), std::runtime_error);
}

TEST(PhaseSpaceSerialization, PhysicalProcessPreservesDecayAliasing) {
    auto decay = std::make_shared<CharmMesonDecay>(ParticleType::D0);
    InteractionSignature signature = CharmSignature(decay);
    auto interactions = std::make_shared<InteractionCollection>(
        ParticleType::D0,
        std::vector<std::shared_ptr<siren::interactions::Decay>>{decay});
    auto process = std::make_shared<PhysicalProcess>(
        ParticleType::D0, interactions);
    auto physical_proposal = std::make_shared<PhysicalDecayProposal>(
        decay, signature);
    process->SetFinalStateProposal(
        signature,
        std::make_shared<MixtureProposal>(
            std::vector<ProposalPtr>{physical_proposal},
            std::vector<double>{1.0}));

    auto loaded = RoundTripEqual<
        cereal::BinaryOutputArchive,
        cereal::BinaryInputArchive>(process);
    ASSERT_NE(loaded, nullptr);
    ASSERT_NE(loaded->GetInteractions(), nullptr);
    ASSERT_EQ(loaded->GetInteractions()->GetDecays().size(), 1u);
    auto loaded_mixture = loaded->GetFinalStateProposal(signature);
    ASSERT_NE(loaded_mixture, nullptr);
    ASSERT_EQ(loaded_mixture->Proposals().size(), 1u);
    auto loaded_proposal = std::dynamic_pointer_cast<PhysicalDecayProposal>(
        loaded_mixture->Proposals().front());
    ASSERT_NE(loaded_proposal, nullptr);
    EXPECT_EQ(
        loaded->GetInteractions()->GetDecays().front().get(),
        loaded_proposal->GetDecay().get());
}


TEST(PhaseSpaceSerialization, TamperedMeasureIsRejected) {
    constexpr char fixture[] = R"JSON({
        "Type": 999,
        "Spectator": 0,
        "PairFirst": 1,
        "PairSecond": 2
    })JSON";
    siren::dataclasses::PhaseSpaceMeasure measure;
    std::stringstream stream(fixture);
    cereal::JSONInputArchive archive(stream);
    EXPECT_THROW(measure.load(archive, 0), std::runtime_error);
}
