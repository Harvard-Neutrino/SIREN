#include <gtest/gtest.h>

#include "PhaseSpaceTestFixtures.h"
#include "SIREN/dataclasses/InteractionRecord.h"
#include "SIREN/dataclasses/ParticleType.h"
#include "SIREN/injection/FinalStateProbability.h"
#include "SIREN/injection/PhysicalProposals.h"
#include "SIREN/interactions/CrossSection.h"
#include "SIREN/interactions/Decay.h"
#include "SIREN/interactions/DummyCrossSection.h"
#include "SIREN/utilities/Errors.h"
#include "SIREN/utilities/Random.h"

#include <memory>
#include <string>
#include <vector>

// Tests of PhysicalProposals.cxx and of the measures that interaction models
// declare.

using siren::dataclasses::InteractionRecord;
using siren::injection::PhaseSpaceMeasure;
using siren::injection::PhaseSpaceTopology;
using siren::dataclasses::ParticleType;
using siren::injection::PhysicalDecayProposal;
using siren::injection::test::SignatureWithSecondaries;
using siren::injection::test::MixedSignatureDecay;
using siren::injection::test::MixedSignatureCrossSection;

namespace {

class MixedArityDecay : public siren::interactions::Decay {
public:
    bool equal(siren::interactions::Decay const &) const override {
        return false;
    }

    double TotalDecayWidthAllFinalStates(InteractionRecord const &) const override {
        return 0.0;
    }

    double TotalDecayWidth(siren::dataclasses::ParticleType) const override {
        return 0.0;
    }

    double TotalDecayWidth(InteractionRecord const &) const override {
        return 0.0;
    }

    double DifferentialDecayWidth(InteractionRecord const &) const override {
        return 0.0;
    }

    void SampleFinalState(
        siren::dataclasses::CrossSectionDistributionRecord &,
        std::shared_ptr<siren::utilities::SIREN_random>) const override {}

    std::vector<siren::dataclasses::InteractionSignature>
    GetPossibleSignatures() const override {
        return {TwoBodySignature(), ThreeBodySignature()};
    }

    std::vector<siren::dataclasses::InteractionSignature>
    GetPossibleSignaturesFromParent(siren::dataclasses::ParticleType) const override {
        return GetPossibleSignatures();
    }

    double FinalStateProbability(InteractionRecord const &) const override {
        return 1.0;
    }

    std::vector<std::string> DensityVariables() const override {
        return {"CosTheta"};
    }

    PhaseSpaceMeasure MeasureForSignature(
        siren::dataclasses::InteractionSignature const & signature) const override {
        return signature.secondary_types.size() == 2
            ? PhaseSpaceMeasure::SolidAngleRest()
            : PhaseSpaceMeasure::HelicityAngles();
    }

    static siren::dataclasses::InteractionSignature TwoBodySignature() {
        siren::dataclasses::InteractionSignature sig;
        sig.primary_type = ParticleType::N4;
        sig.target_type = ParticleType::Decay;
        sig.secondary_types = {ParticleType::NuLight, ParticleType::Gamma};
        return sig;
    }

    static siren::dataclasses::InteractionSignature ThreeBodySignature() {
        siren::dataclasses::InteractionSignature sig;
        sig.primary_type = ParticleType::N4;
        sig.target_type = ParticleType::Decay;
        sig.secondary_types = {
            ParticleType::NuLight,
            ParticleType::MuMinus,
            ParticleType::MuPlus
        };
        return sig;
    }
};

} // namespace

TEST(PhysicalAdapterSignature, PinsDecayTopologyAndMeasure) {
    auto decay = std::make_shared<MixedSignatureDecay>();
    auto two_body = SignatureWithSecondaries(2);
    auto three_body = SignatureWithSecondaries(3);

    siren::injection::PhysicalDecayProposal unpinned(decay);
    EXPECT_EQ(unpinned.Topology(), PhaseSpaceTopology::Unspecified);
    EXPECT_EQ(unpinned.Measure(), PhaseSpaceMeasure::Unspecified());

    siren::injection::PhysicalDecayProposal pinned_two(decay, two_body);
    EXPECT_EQ(pinned_two.Topology(), PhaseSpaceTopology::Decay2Body);
    EXPECT_EQ(pinned_two.Measure(), PhaseSpaceMeasure::SolidAngleRest());

    siren::injection::PhysicalDecayProposal pinned_three(decay, three_body);
    EXPECT_EQ(pinned_three.Topology(), PhaseSpaceTopology::Decay3Body);
    EXPECT_EQ(pinned_three.Measure(), PhaseSpaceMeasure::HelicityAngles());
}

TEST(PhysicalAdapterSignature, PinsCrossSectionTopologyAndMeasure) {
    auto cross_section = std::make_shared<MixedSignatureCrossSection>();
    auto two_body = SignatureWithSecondaries(2);
    auto three_body = SignatureWithSecondaries(3);

    siren::injection::PhysicalCrossSectionProposal unpinned(cross_section);
    EXPECT_EQ(unpinned.Topology(), PhaseSpaceTopology::Unspecified);
    EXPECT_EQ(unpinned.Measure(), PhaseSpaceMeasure::Unspecified());

    siren::injection::PhysicalCrossSectionProposal pinned_two(
        cross_section, two_body);
    EXPECT_EQ(pinned_two.Topology(), PhaseSpaceTopology::Scatter2to2);
    EXPECT_EQ(pinned_two.Measure(), PhaseSpaceMeasure::MandelstamQ2());

    siren::injection::PhysicalCrossSectionProposal pinned_three(
        cross_section, three_body);
    EXPECT_EQ(pinned_three.Topology(), PhaseSpaceTopology::Scatter2to3);
    EXPECT_EQ(pinned_three.Measure(), PhaseSpaceMeasure::MandelstamQ2());
}

TEST(PhysicalProposals, AcceptExplicitSignatureConventionOverride) {
    auto scatter_signature = SignatureWithSecondaries(2);
    auto cross_section = std::make_shared<MixedSignatureCrossSection>();
    siren::injection::PhaseSpaceConvention scatter_convention{
        PhaseSpaceTopology::Scatter2to2,
        PhaseSpaceMeasure::MandelstamQ2Phi()};

    siren::injection::PhysicalCrossSectionProposal scatter(
        cross_section, scatter_signature, scatter_convention);
    EXPECT_EQ(scatter.Topology(), scatter_convention.topology);
    EXPECT_EQ(scatter.Measure(), scatter_convention.measure);

    auto decay_signature = SignatureWithSecondaries(2);
    auto decay = std::make_shared<MixedSignatureDecay>();
    siren::injection::PhaseSpaceConvention decay_convention{
        PhaseSpaceTopology::Decay2Body,
        PhaseSpaceMeasure::SolidAngleLab(1)};

    siren::injection::PhysicalDecayProposal decay_proposal(
        decay, decay_signature, decay_convention);
    EXPECT_EQ(decay_proposal.Topology(), decay_convention.topology);
    EXPECT_EQ(decay_proposal.Measure(), decay_convention.measure);

    siren::injection::PhaseSpaceConvention wrong_topology{
        PhaseSpaceTopology::Decay2Body,
        PhaseSpaceMeasure::SolidAngleRest()};
    EXPECT_THROW(
        siren::injection::PhysicalCrossSectionProposal(
            cross_section, scatter_signature, wrong_topology),
        siren::utilities::ConfigurationError);

    siren::injection::PhaseSpaceConvention unspecified_measure{
        PhaseSpaceTopology::Scatter2to2,
        PhaseSpaceMeasure::Unspecified()};
    EXPECT_THROW(
        siren::injection::PhysicalCrossSectionProposal(
            cross_section, scatter_signature, unspecified_measure),
        siren::utilities::ConfigurationError);
}

TEST(PhysicalProposals, PhysicalDecayMeasureFromModel) {
    auto decay = std::make_shared<MixedArityDecay>();

    PhysicalDecayProposal generic(decay);
    PhysicalDecayProposal two_body(decay, MixedArityDecay::TwoBodySignature());
    PhysicalDecayProposal three_body(decay, MixedArityDecay::ThreeBodySignature());

    // MixedArityDecay declares a measure per signature only. The
    // signature-blind constructor reads Measure(), which stays Unspecified;
    // the signature constructors use the per-signature declaration.
    EXPECT_EQ(generic.Measure().type, PhaseSpaceMeasure::Type::Unspecified);
    EXPECT_EQ(two_body.Measure(), PhaseSpaceMeasure::SolidAngleRest());
    EXPECT_EQ(three_body.Measure(), PhaseSpaceMeasure::HelicityAngles());

}

TEST(InteractionMeasureDeclaration, UndeclaredMeasuresAreUnspecified) {
    // Density-variable names such as "Bjorken x" do not declare a measure;
    // only an override does.
    auto signature = SignatureWithSecondaries(2);
    siren::interactions::DummyCrossSection undeclared;
    EXPECT_EQ(undeclared.Measure(), PhaseSpaceMeasure::Unspecified());
    EXPECT_EQ(undeclared.MeasureForSignature(signature),
              PhaseSpaceMeasure::Unspecified());

    MixedSignatureCrossSection declared(PhaseSpaceMeasure::FixedMassYPhi());
    EXPECT_EQ(declared.MeasureForSignature(signature),
              PhaseSpaceMeasure::FixedMassYPhi());
}
