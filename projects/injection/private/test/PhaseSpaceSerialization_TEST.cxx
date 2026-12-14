#include <gtest/gtest.h>

#include <cereal/archives/binary.hpp>
#include <cereal/archives/json.hpp>
#include <cereal/types/memory.hpp>
#include <cereal/types/polymorphic.hpp>
#include <cereal/types/vector.hpp>

#include "SIREN/dataclasses/InteractionRecord.h"
#include "SIREN/dataclasses/ParticleType.h"
#include "SIREN/dataclasses/PhaseSpaceConvention.h"
#include "SIREN/injection/VertexWeightingMode.h"
#include "SIREN/distributions/primary/direction/IsotropicDirection.h"
#include "SIREN/distributions/primary/mass/PrimaryMass.h"
#include "SIREN/geometry/Placement.h"
#include "SIREN/geometry/Sphere.h"
#include "SIREN/injection/Isotropic2BodyProposal.h"
#include "SIREN/injection/FinalStateProposal.h"
#include "SIREN/injection/MixtureProposal.h"
#include "SIREN/injection/PhysicalProposals.h"
#include "SIREN/injection/Process.h"
#include "SIREN/interactions/CharmMesonDecay.h"
#include "SIREN/interactions/DummyCrossSection.h"
#include "SIREN/interactions/InteractionCollection.h"
#include "SIREN/math/Vector3D.h"
#include "SIREN/utilities/Errors.h"
#include "SIREN/utilities/Random.h"

#include <memory>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// A proposal whose measure can be changed after a mixture is built.
class DeclaredMeasureProposal : public siren::injection::FinalStateProposal {
public:
    siren::dataclasses::PhaseSpaceMeasure measure =
        siren::dataclasses::PhaseSpaceMeasure::SolidAngleRest();

    void Sample(
        std::shared_ptr<siren::utilities::SIREN_random>,
        std::shared_ptr<siren::detector::DetectorModel const>,
        siren::dataclasses::InteractionRecord &) const override {}
    double Density(
        std::shared_ptr<siren::detector::DetectorModel const>,
        siren::dataclasses::InteractionRecord const &) const override { return 1.0; }
    std::string Name() const override { return "DeclaredMeasure"; }
    siren::dataclasses::PhaseSpaceTopology Topology() const override {
        return siren::dataclasses::PhaseSpaceTopology::Decay2Body;
    }
    siren::dataclasses::PhaseSpaceMeasure Measure() const override { return measure; }

    template<class Archive>
    void save(Archive & archive, std::uint32_t const) const {
        archive(::cereal::virtual_base_class<siren::injection::FinalStateProposal>(this));
        archive(::cereal::make_nvp("Measure", measure));
    }
    template<class Archive>
    void load(Archive & archive, std::uint32_t const) {
        archive(::cereal::virtual_base_class<siren::injection::FinalStateProposal>(this));
        archive(::cereal::make_nvp("Measure", measure));
    }
};

CEREAL_CLASS_VERSION(DeclaredMeasureProposal, 0);
CEREAL_REGISTER_TYPE(DeclaredMeasureProposal);
CEREAL_REGISTER_POLYMORPHIC_RELATION(
    siren::injection::FinalStateProposal, DeclaredMeasureProposal);

namespace {

using siren::dataclasses::InteractionRecord;
using siren::dataclasses::InteractionSignature;
using siren::dataclasses::ParticleType;
using siren::geometry::Geometry;
using siren::geometry::Placement;
using siren::geometry::Sphere;
using siren::injection::Isotropic2BodyProposal;
using siren::injection::MixtureProposal;
using siren::injection::FinalStateProposal;
using siren::injection::PhaseSpaceTopology;
using siren::injection::PhysicalCrossSectionProposal;
using siren::injection::PhysicalDecayProposal;
using siren::injection::PhysicalProcess;
using siren::injection::PrimaryInjectionProcess;
using siren::injection::SecondaryInjectionProcess;
using siren::interactions::CharmMesonDecay;
using siren::interactions::DummyCrossSection;
using siren::interactions::InteractionCollection;
using siren::math::Vector3D;

using ProposalPtr = std::shared_ptr<FinalStateProposal>;

// Replaces the stored weights in the JSON archive of one mixture.
std::string WithArchivedWeights(std::string const & json, std::string const & weights) {
    std::size_t open = json.find('[', json.find("\"Weights\""));
    std::size_t close = json.find(']', open);
    return json.substr(0, open + 1) + weights + json.substr(close);
}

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

    auto inner_mixture = std::make_shared<MixtureProposal>(
        std::vector<ProposalPtr>{
            std::make_shared<Isotropic2BodyProposal>(),
            std::make_shared<Isotropic2BodyProposal>()},
        std::vector<double>{0.4, 0.6});

    std::vector<std::pair<std::string, ProposalPtr>> proposals;
    proposals.emplace_back(
        "Isotropic2Body",
        std::make_shared<Isotropic2BodyProposal>());
    proposals.emplace_back(
        "PhysicalDecay",
        std::make_shared<PhysicalDecayProposal>(
            decay, CharmSignature(decay)));
    proposals.emplace_back(
        "PhysicalCrossSection",
        std::make_shared<PhysicalCrossSectionProposal>(
            cross_section, DummySignature(ParticleType::NuE)));
    proposals.emplace_back("Mixture", inner_mixture);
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
        EXPECT_EQ(json_loaded->Convention(), entry.second->Convention());
        EXPECT_EQ(binary_loaded->Convention(), entry.second->Convention());
    }
}

TEST(PhaseSpaceSerialization, ConventionRoundTripsInJsonAndBinary) {
    siren::dataclasses::PhaseSpaceConvention convention;
    convention.topology = PhaseSpaceTopology::Decay3Body;
    convention.measure =
        siren::dataclasses::PhaseSpaceMeasure::DalitzPair(2, 0, 1);

    auto json_loaded = RoundTripEqual<
        cereal::JSONOutputArchive,
        cereal::JSONInputArchive>(convention);
    auto binary_loaded = RoundTripEqual<
        cereal::BinaryOutputArchive,
        cereal::BinaryInputArchive>(convention);
    EXPECT_EQ(json_loaded, convention);
    EXPECT_EQ(binary_loaded, convention);

    // SolidAngleLab keeps its daughter index through the round trip.
    convention.measure = siren::dataclasses::PhaseSpaceMeasure::SolidAngleLab(1);
    auto lab_loaded = RoundTripEqual<
        cereal::JSONOutputArchive,
        cereal::JSONInputArchive>(convention);
    EXPECT_EQ(lab_loaded.measure.daughter, 1);
    EXPECT_EQ(lab_loaded, convention);
}

TEST(PhaseSpaceSerialization, TamperedConventionTopologyIsRejected) {
    constexpr char fixture[] = R"JSON({
        "Topology": 99,
        "Measure": {
            "cereal_class_version": 0,
            "Type": 0,
            "Spectator": 0,
            "PairFirst": 1,
            "PairSecond": 2
        }
    })JSON";
    siren::dataclasses::PhaseSpaceConvention convention;
    std::stringstream stream(fixture);
    cereal::JSONInputArchive archive(stream);
    try {
        convention.load(archive, 0);
        FAIL() << "a topology value of 99 was accepted";
    } catch (std::runtime_error const & error) {
        EXPECT_EQ(std::string(error.what()),
            "PhaseSpaceConvention: invalid Topology value 99 in archive");
    }
}

TEST(PhaseSpaceSerialization, MixtureProposalStateRoundTrips) {
    auto mixture = std::make_shared<MixtureProposal>(
        std::vector<ProposalPtr>{
            std::make_shared<Isotropic2BodyProposal>(),
            std::make_shared<Isotropic2BodyProposal>()},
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

TEST(PhaseSpaceSerialization, MixtureIsValidatedOnLoad) {
    using Loaded = std::shared_ptr<MixtureProposal>;
    auto isotropic = std::make_shared<Isotropic2BodyProposal>();
    auto mixture = std::make_shared<MixtureProposal>(
        std::vector<ProposalPtr>{isotropic, isotropic},
        std::vector<double>{0.3, 0.7});
    std::string json = SaveToString<cereal::JSONOutputArchive>(mixture);

    // Stored weights are used exactly as written, so that a reloaded run
    // draws the same events. They are not normalized again.
    Loaded loaded = LoadFromString<cereal::JSONInputArchive, Loaded>(
        WithArchivedWeights(json, "0.3, 0.70000000001"));
    EXPECT_EQ(loaded->Weights(), (std::vector<double>{0.3, 0.70000000001}));

    // Weights that do not sum to one are rejected.
    EXPECT_THROW(
        (LoadFromString<cereal::JSONInputArchive, Loaded>(
            WithArchivedWeights(json, "0.3, 0.3"))),
        siren::utilities::ConfigurationError);

    // Proposals without a common measure are rejected.
    auto fixed = std::make_shared<DeclaredMeasureProposal>();
    auto changed = std::make_shared<DeclaredMeasureProposal>();
    auto pair = std::make_shared<MixtureProposal>(
        std::vector<ProposalPtr>{fixed, changed});
    std::string compatible = SaveToString<cereal::BinaryOutputArchive>(pair);
    EXPECT_NO_THROW((LoadFromString<cereal::BinaryInputArchive, Loaded>(compatible)));
    changed->measure = siren::dataclasses::PhaseSpaceMeasure::Q2();
    std::string incompatible = SaveToString<cereal::BinaryOutputArchive>(pair);
    EXPECT_THROW(
        (LoadFromString<cereal::BinaryInputArchive, Loaded>(incompatible)),
        siren::utilities::MeasureCompatibilityError);
}

TEST(PhaseSpaceSerialization, MixtureInsideMixtureIsRestored) {
    auto inner = std::make_shared<MixtureProposal>(
        std::vector<ProposalPtr>{
            std::make_shared<Isotropic2BodyProposal>(),
            std::make_shared<Isotropic2BodyProposal>()},
        std::vector<double>{0.2, 0.8});

    auto outer = std::make_shared<MixtureProposal>(
        std::vector<ProposalPtr>{
            inner, std::make_shared<Isotropic2BodyProposal>()},
        std::vector<double>{0.65, 0.35});

    auto loaded = RoundTripEqual<
        cereal::BinaryOutputArchive,
        cereal::BinaryInputArchive>(outer);
    ASSERT_NE(loaded, nullptr);
    ASSERT_EQ(loaded->Proposals().size(), 2u);
    auto loaded_inner = std::dynamic_pointer_cast<MixtureProposal>(
        loaded->Proposals().at(0));
    ASSERT_NE(loaded_inner, nullptr);
    EXPECT_EQ(loaded_inner->Weights(), inner->Weights());
}

TEST(PhaseSpaceSerialization, InjectionProcessPreservesFinalStateProposals) {
    auto cross_section = std::make_shared<DummyCrossSection>();
    auto interactions = std::make_shared<InteractionCollection>(
        ParticleType::NuE,
        std::vector<std::shared_ptr<siren::interactions::CrossSection>>{
            cross_section});
    auto process = std::make_shared<PrimaryInjectionProcess>(
        ParticleType::NuE, interactions);

    InteractionSignature first = DummySignature(ParticleType::NuE);
    InteractionSignature second = DummySignature(ParticleType::NuMu);
    auto first_proposal = std::make_shared<PhysicalCrossSectionProposal>(
        cross_section, first);
    auto second_proposal = std::make_shared<PhysicalCrossSectionProposal>(
        cross_section, second);
    // One signature gets a single proposal, the other a mixture.
    process->SetFinalStateProposal(first, first_proposal);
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
    EXPECT_NE(std::dynamic_pointer_cast<PhysicalCrossSectionProposal>(
        loaded->GetFinalStateProposal(first)), nullptr);
    auto loaded_mixture = std::dynamic_pointer_cast<MixtureProposal>(
        loaded->GetFinalStateProposal(second));
    ASSERT_NE(loaded_mixture, nullptr);
    EXPECT_EQ(loaded_mixture->Proposals().size(), 2u);
}

TEST(PhaseSpaceSerialization, PhysicalProcessVersion0FixtureLoadsDefaults) {
    // Version 0 has no weighting mode.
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
}

TEST(PhaseSpaceSerialization, PhysicalProcessVersion1BodySkipsItsWeightingMode) {
    // Version 1 stored a weighting mode, which is now read and dropped. The
    // sentinel shows that the reader stays aligned with the stream.
    PhysicalProcess original(ParticleType::NuMu, nullptr);
    std::stringstream stream;
    int sentinel = 714;
    {
        cereal::BinaryOutputArchive archive(stream);
        original.serialize(archive, 1);
        archive(sentinel);
    }
    PhysicalProcess loaded;
    {
        cereal::BinaryInputArchive archive(stream);
        loaded.serialize(archive, 1);
        sentinel = 0;
        archive(sentinel);
    }
    EXPECT_EQ(sentinel, 714);
    EXPECT_EQ(loaded.GetPrimaryType(), ParticleType::NuMu);
}

TEST(PhaseSpaceSerialization, InjectionProcessVersion0FixtureLoadsDefaults) {
    // Version 0 of an injection process has no proposals, and its base in the
    // archive is the version-0 physical process.
    constexpr char fixture[] = R"JSON({
        "PrimaryInjectionProcess": {
            "polymorphic_id": 1073741824,
            "ptr_wrapper": {
                "id": 2147483649,
                "data": {
                    "cereal_class_version": 0,
                    "PrimaryInjectionDistributions": [],
                    "value0": {
                        "cereal_class_version": 0,
                        "PhysicalDistributions": [],
                        "value0": {
                            "cereal_class_version": 0,
                            "PrimaryType": 14,
                            "Interactions": {
                                "polymorphic_id": 1073741824,
                                "ptr_wrapper": {
                                    "id": 2147483650,
                                    "data": {
                                        "cereal_class_version": 0,
                                        "PrimaryType": 14,
                                        "TargetTypes": [2000002112],
                                        "CrossSections": [{
                                            "polymorphic_id": 2147483649,
                                            "polymorphic_name": "siren::interactions::DummyCrossSection",
                                            "ptr_wrapper": {
                                                "id": 2147483651,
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
        }
    })JSON";

    std::stringstream stream(fixture);
    std::shared_ptr<PrimaryInjectionProcess> loaded;
    cereal::JSONInputArchive archive(stream);
    archive(::cereal::make_nvp("PrimaryInjectionProcess", loaded));

    ASSERT_NE(loaded, nullptr);
    EXPECT_EQ(loaded->GetPrimaryType(), ParticleType::NuMu);
    ASSERT_NE(loaded->GetInteractions(), nullptr);
    EXPECT_EQ(loaded->GetInteractions()->GetCrossSections().size(), 1u);
    EXPECT_TRUE(loaded->GetFinalStateProposals().empty());
    EXPECT_EQ(
        loaded->GetWeightingMode(),
        siren::injection::VertexWeightingMode::Propagated());
}

TEST(PhaseSpaceSerialization, SecondaryInjectionProcessVersion0FixtureLoadsPropagatedFromCreation) {
    // A secondary is created at the previous vertex, so an archive without a
    // mode loads with the only propagated mode a secondary may have.
    constexpr char fixture[] = R"JSON({
        "SecondaryInjectionProcess": {
            "polymorphic_id": 1073741824,
            "ptr_wrapper": {
                "id": 2147483649,
                "data": {
                    "cereal_class_version": 0,
                    "SecondaryInjectionDistributions": [],
                    "value0": {
                        "cereal_class_version": 0,
                        "PhysicalDistributions": [],
                        "value0": {
                            "cereal_class_version": 0,
                            "PrimaryType": 14,
                            "Interactions": {
                                "polymorphic_id": 1073741824,
                                "ptr_wrapper": {
                                    "id": 2147483650,
                                    "data": {
                                        "cereal_class_version": 0,
                                        "PrimaryType": 14,
                                        "TargetTypes": [2000002112],
                                        "CrossSections": [{
                                            "polymorphic_id": 2147483649,
                                            "polymorphic_name": "siren::interactions::DummyCrossSection",
                                            "ptr_wrapper": {
                                                "id": 2147483651,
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
        }
    })JSON";

    std::stringstream stream(fixture);
    std::shared_ptr<SecondaryInjectionProcess> loaded;
    cereal::JSONInputArchive archive(stream);
    archive(::cereal::make_nvp("SecondaryInjectionProcess", loaded));

    ASSERT_NE(loaded, nullptr);
    EXPECT_EQ(loaded->GetPrimaryType(), ParticleType::NuMu);
    EXPECT_EQ(
        loaded->GetWeightingMode(),
        siren::injection::VertexWeightingMode::PropagatedFromCreation());
}

TEST(PhaseSpaceSerialization, InjectionProcessStoresItsWeightingMode) {
    auto process = std::make_shared<PrimaryInjectionProcess>(ParticleType::NuMu, nullptr);
    process->SetWeightingMode(siren::injection::VertexWeightingMode::Fixed());
    auto loaded = RoundTripEqual<
        cereal::BinaryOutputArchive,
        cereal::BinaryInputArchive>(process);
    ASSERT_NE(loaded, nullptr);
    EXPECT_EQ(loaded->GetWeightingMode(), siren::injection::VertexWeightingMode::Fixed());
}

TEST(PhaseSpaceSerialization, WeightingModeRoundTripsItsTwoSwitches) {
    siren::injection::VertexWeightingMode mode =
        siren::injection::VertexWeightingMode::Fixed();

    std::stringstream saved;
    {
        cereal::JSONOutputArchive archive(saved);
        archive(cereal::make_nvp("mode", mode));
    }
    siren::injection::VertexWeightingMode reloaded;
    {
        cereal::JSONInputArchive archive(saved);
        archive(cereal::make_nvp("mode", reloaded));
    }
    EXPECT_EQ(reloaded, mode);
}

TEST(PhaseSpaceSerialization, InjectionProcessPreservesDecayAliasing) {
    auto decay = std::make_shared<CharmMesonDecay>(ParticleType::D0);
    InteractionSignature signature = CharmSignature(decay);
    auto interactions = std::make_shared<InteractionCollection>(
        ParticleType::D0,
        std::vector<std::shared_ptr<siren::interactions::Decay>>{decay});
    auto process = std::make_shared<PrimaryInjectionProcess>(
        ParticleType::D0, interactions);
    auto physical_proposal = std::make_shared<PhysicalDecayProposal>(
        decay, signature);
    process->SetFinalStateProposal(signature, physical_proposal);

    auto loaded = RoundTripEqual<
        cereal::BinaryOutputArchive,
        cereal::BinaryInputArchive>(process);
    ASSERT_NE(loaded, nullptr);
    ASSERT_NE(loaded->GetInteractions(), nullptr);
    ASSERT_EQ(loaded->GetInteractions()->GetDecays().size(), 1u);
    auto loaded_proposal = std::dynamic_pointer_cast<PhysicalDecayProposal>(
        loaded->GetFinalStateProposal(signature));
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
        "PairSecond": 2,
        "Daughter": 0
    })JSON";
    siren::dataclasses::PhaseSpaceMeasure measure;
    std::stringstream stream(fixture);
    cereal::JSONInputArchive archive(stream);
    EXPECT_THROW(measure.load(archive, 0), std::runtime_error);
}

TEST(GeneratedSignaturesSerialization, ReadsOldAndCurrentInjectionProcessBodies) {
    using siren::dataclasses::ParticleType;
    using siren::interactions::Decay;
    using siren::interactions::InteractionCollection;
    using siren::injection::InjectionProcess;
    auto decay = std::make_shared<siren::interactions::CharmMesonDecay>(ParticleType::D0);
    auto signatures = decay->GetPossibleSignaturesFromParent(ParticleType::D0);
    ASSERT_GE(signatures.size(), 3u);
    auto interactions = std::make_shared<InteractionCollection>(
        ParticleType::D0, std::vector<std::shared_ptr<Decay>>{decay});
    InjectionProcess original(ParticleType::D0, interactions);
    original.SetGeneratedSignatures(
        std::vector<siren::dataclasses::InteractionSignature>{signatures[0], signatures[1]});
    // Version 0 has no generated or skipped signatures; version 1 stores both lists.
    for(std::uint32_t version : {0u, 1u}) {
        std::stringstream stream;
        int sentinel = 714;
        {
            cereal::BinaryOutputArchive archive(stream);
            original.serialize(archive, version);
            archive(sentinel);
        }
        InjectionProcess loaded;
        {
            cereal::BinaryInputArchive archive(stream);
            loaded.serialize(archive, version);
            sentinel = 0;
            archive(sentinel);
        }
        EXPECT_EQ(sentinel, 714);
        EXPECT_EQ(loaded.GetPrimaryType(), ParticleType::D0);
        if(version == 0) {
            EXPECT_FALSE(loaded.GetGeneratedSignatures().has_value());
            EXPECT_TRUE(loaded.GetSkippedSignatures().empty());
            EXPECT_TRUE(loaded.GeneratesSignature(signatures[2]));
        } else {
            EXPECT_EQ(loaded.GetGeneratedSignatures(), original.GetGeneratedSignatures());
            EXPECT_EQ(loaded.GetSkippedSignatures(), original.GetSkippedSignatures());
            EXPECT_TRUE(loaded.GeneratesSignature(signatures[0]));
            EXPECT_FALSE(loaded.GeneratesSignature(signatures[2]));
        }
    }
}

TEST(GeneratedSignaturesSerialization, ArchiveWithBothListsIsRejected) {
    using siren::dataclasses::ParticleType;
    using siren::interactions::Decay;
    using siren::interactions::InteractionCollection;
    using siren::injection::InjectionProcess;
    auto decay = std::make_shared<siren::interactions::CharmMesonDecay>(ParticleType::D0);
    auto signatures = decay->GetPossibleSignaturesFromParent(ParticleType::D0);
    ASSERT_GE(signatures.size(), 2u);
    auto interactions = std::make_shared<InteractionCollection>(
        ParticleType::D0, std::vector<std::shared_ptr<Decay>>{decay});
    InjectionProcess process(ParticleType::D0, interactions);
    std::optional<std::vector<siren::dataclasses::InteractionSignature>> generated =
        std::vector<siren::dataclasses::InteractionSignature>{signatures[0]};
    std::vector<siren::dataclasses::InteractionSignature> skipped{signatures[1]};
    // Write the version 1 layout by hand with both lists set.
    std::stringstream stream;
    {
        cereal::BinaryOutputArchive archive(stream);
        archive(process.GetFinalStateProposals(), generated, skipped);
        archive(cereal::virtual_base_class<siren::injection::PhysicalProcess>(&process));
    }
    InjectionProcess loaded;
    cereal::BinaryInputArchive archive(stream);
    EXPECT_THROW(loaded.serialize(archive, 1), siren::utilities::ConfigurationError);
}
