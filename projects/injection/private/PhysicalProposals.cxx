#include "SIREN/injection/PhysicalProposals.h"

#include "SIREN/dataclasses/InteractionSignature.h"
#include "SIREN/dataclasses/InteractionRecord.h"
#include "SIREN/dataclasses/PhaseSpaceConvention.h"
#include "SIREN/interactions/CrossSection.h"
#include "SIREN/interactions/Decay.h"
#include "SIREN/utilities/Errors.h"
#include "SIREN/utilities/Random.h"

#include <stdexcept>

namespace siren {
namespace injection {

namespace detail {

void CheckPhysicalProposalArchiveVersion(std::uint32_t version, char const * proposal_name) {
    if (version != 0) {
        throw std::runtime_error(
            std::string(proposal_name) + " only supports version <= 0!");
    }
}

PhaseSpaceTopology ReadPhysicalProposalTopology(int topology, char const * proposal_name) {
    if (topology != static_cast<int>(PhaseSpaceTopology::Decay2Body)
        && topology != static_cast<int>(PhaseSpaceTopology::Decay3Body)
        && topology != static_cast<int>(PhaseSpaceTopology::DecayNBody)
        && topology != static_cast<int>(PhaseSpaceTopology::Scatter2to2)
        && topology != static_cast<int>(PhaseSpaceTopology::Scatter2to3)
        && topology != static_cast<int>(PhaseSpaceTopology::Unspecified)) {
        throw std::runtime_error(std::string(proposal_name)
            + ": invalid PhaseSpaceTopology value " + std::to_string(topology)
            + " in archive");
    }
    return static_cast<PhaseSpaceTopology>(topology);
}

} // namespace detail

namespace {

template<class Interaction>
std::shared_ptr<Interaction> RequireInteraction(
        std::shared_ptr<Interaction> interaction, char const * error_message) {
    if (!interaction) {
        throw std::runtime_error(error_message);
    }
    return interaction;
}

void ValidateConventionOverride(
    PhaseSpaceTopology signature_topology,
    PhaseSpaceConvention const & convention,
    char const * adapter_name)
{
    if (convention.topology != signature_topology) {
        throw siren::utilities::ConfigurationError(
            std::string(adapter_name) +
            " convention topology does not match the selected signature "
            "[siren-docs: errors#measure-compat]");
    }
    if (convention.measure.type == PhaseSpaceMeasure::Type::Unspecified) {
        throw siren::utilities::ConfigurationError(
            std::string(adapter_name) +
            " convention override requires an explicit measure "
            "[siren-docs: errors#measure-compat]");
    }
}

} // anonymous namespace

// ================================================================ //
//  PhysicalDecayProposal                                              //
// ================================================================ //

PhysicalDecayProposal::PhysicalDecayProposal(
    std::shared_ptr<siren::interactions::Decay> decay)
    : decay_(RequireInteraction(std::move(decay),
        "PhysicalDecayProposal requires a non-null Decay"))
    , topology_(PhaseSpaceTopology::Unspecified)
    , measure_(PhaseSpaceMeasure::Unspecified())
{
    topology_ = decay_->Topology();
    measure_ = decay_->Measure();
}

PhysicalDecayProposal::PhysicalDecayProposal(
    std::shared_ptr<siren::interactions::Decay> decay,
    siren::dataclasses::InteractionSignature const & signature)
    : decay_(RequireInteraction(std::move(decay),
        "PhysicalDecayProposal requires a non-null Decay"))
    , topology_(PhaseSpaceTopology::Unspecified)
    , measure_(PhaseSpaceMeasure::Unspecified())
{
    topology_ = decay_->TopologyForSignature(signature);
    measure_ = decay_->MeasureForSignature(signature);
}

PhysicalDecayProposal::PhysicalDecayProposal(
    std::shared_ptr<siren::interactions::Decay> decay,
    siren::dataclasses::InteractionSignature const & signature,
    PhaseSpaceConvention const & convention)
    : decay_(RequireInteraction(std::move(decay),
        "PhysicalDecayProposal requires a non-null Decay"))
    , topology_(PhaseSpaceTopology::Unspecified)
    , measure_(PhaseSpaceMeasure::Unspecified())
{
    PhaseSpaceTopology signature_topology =
        decay_->TopologyForSignature(signature);
    ValidateConventionOverride(
        signature_topology, convention, "PhysicalDecayProposal");
    topology_ = convention.topology;
    measure_ = convention.measure;
}

void PhysicalDecayProposal::Sample(
    std::shared_ptr<siren::utilities::SIREN_random> random,
    std::shared_ptr<siren::detector::DetectorModel const>,
    siren::dataclasses::InteractionRecord & record) const
{
    siren::dataclasses::CrossSectionDistributionRecord csdr(record);
    decay_->SampleFinalState(csdr, random);
    csdr.Finalize(record);
}

double PhysicalDecayProposal::Density(
    std::shared_ptr<siren::detector::DetectorModel const>,
    siren::dataclasses::InteractionRecord const & record) const
{
    return decay_->FinalStateProbability(record);
}

std::string PhysicalDecayProposal::Name() const {
    return "PhysicalDecay";
}

PhaseSpaceTopology PhysicalDecayProposal::Topology() const {
    return topology_;
}

PhaseSpaceMeasure PhysicalDecayProposal::Measure() const {
    return measure_;
}

std::shared_ptr<siren::interactions::Decay>
PhysicalDecayProposal::GetDecay() const {
    return decay_;
}

// ================================================================ //
//  PhysicalCrossSectionProposal                                       //
// ================================================================ //

PhysicalCrossSectionProposal::PhysicalCrossSectionProposal(
    std::shared_ptr<siren::interactions::CrossSection> cross_section)
    : cross_section_(RequireInteraction(std::move(cross_section),
        "PhysicalCrossSectionProposal requires a non-null CrossSection"))
    , topology_(PhaseSpaceTopology::Unspecified)
    , measure_(PhaseSpaceMeasure::Unspecified())
{
    topology_ = cross_section_->Topology();
    measure_ = cross_section_->Measure();
}

PhysicalCrossSectionProposal::PhysicalCrossSectionProposal(
    std::shared_ptr<siren::interactions::CrossSection> cross_section,
    siren::dataclasses::InteractionSignature const & signature)
    : cross_section_(RequireInteraction(std::move(cross_section),
        "PhysicalCrossSectionProposal requires a non-null CrossSection"))
    , topology_(PhaseSpaceTopology::Unspecified)
    , measure_(PhaseSpaceMeasure::Unspecified())
{
    topology_ = cross_section_->TopologyForSignature(signature);
    measure_ = cross_section_->MeasureForSignature(signature);
}

PhysicalCrossSectionProposal::PhysicalCrossSectionProposal(
    std::shared_ptr<siren::interactions::CrossSection> cross_section,
    siren::dataclasses::InteractionSignature const & signature,
    PhaseSpaceConvention const & convention)
    : cross_section_(RequireInteraction(std::move(cross_section),
        "PhysicalCrossSectionProposal requires a non-null CrossSection"))
    , topology_(PhaseSpaceTopology::Unspecified)
    , measure_(PhaseSpaceMeasure::Unspecified())
{
    PhaseSpaceTopology signature_topology =
        cross_section_->TopologyForSignature(signature);
    ValidateConventionOverride(
        signature_topology, convention, "PhysicalCrossSectionProposal");
    topology_ = convention.topology;
    measure_ = convention.measure;
}

void PhysicalCrossSectionProposal::Sample(
    std::shared_ptr<siren::utilities::SIREN_random> random,
    std::shared_ptr<siren::detector::DetectorModel const>,
    siren::dataclasses::InteractionRecord & record) const
{
    siren::dataclasses::CrossSectionDistributionRecord csdr(record);
    cross_section_->SampleFinalState(csdr, random);
    csdr.Finalize(record);
}

double PhysicalCrossSectionProposal::Density(
    std::shared_ptr<siren::detector::DetectorModel const>,
    siren::dataclasses::InteractionRecord const & record) const
{
    return cross_section_->FinalStateProbability(record);
}

std::string PhysicalCrossSectionProposal::Name() const {
    return "PhysicalCrossSection";
}

PhaseSpaceTopology PhysicalCrossSectionProposal::Topology() const {
    return topology_;
}

PhaseSpaceMeasure PhysicalCrossSectionProposal::Measure() const {
    return measure_;
}

std::shared_ptr<siren::interactions::CrossSection>
PhysicalCrossSectionProposal::GetCrossSection() const {
    return cross_section_;
}

} // namespace injection
} // namespace siren
