#pragma once
#ifndef SIREN_PhysicalProposals_H
#define SIREN_PhysicalProposals_H

#include "SIREN/injection/FinalStateProposal.h"
#include "SIREN/interactions/CrossSection.h"
#include "SIREN/interactions/Decay.h"

#include <cstdint>
#include <memory>
#include <stdexcept>
#include <string>

#include <cereal/access.hpp>
#include <cereal/archives/binary.hpp>
#include <cereal/archives/json.hpp>
#include <cereal/cereal.hpp>
#include <cereal/types/base_class.hpp>
#include <cereal/types/memory.hpp>
#include <cereal/types/polymorphic.hpp>

namespace siren { namespace dataclasses { struct InteractionSignature; } }

namespace siren {
namespace injection {

namespace detail {

void CheckPhysicalProposalArchiveVersion(std::uint32_t version, char const * proposal_name);

} // namespace detail

// Proposal that draws from a Decay model and returns the model's own density.
class PhysicalDecayProposal : public FinalStateProposal {
public:
    explicit PhysicalDecayProposal(
        std::shared_ptr<siren::interactions::Decay> decay);
    PhysicalDecayProposal(
        std::shared_ptr<siren::interactions::Decay> decay,
        siren::dataclasses::InteractionSignature const & signature);
    // Declares the convention of a model that does not declare its own. The
    // topology must match the signature; the measure is taken as the caller's
    // statement of what FinalStateProbability returns.
    PhysicalDecayProposal(
        std::shared_ptr<siren::interactions::Decay> decay,
        siren::dataclasses::InteractionSignature const & signature,
        PhaseSpaceConvention const & convention);

    void Sample(
        std::shared_ptr<siren::utilities::SIREN_random> random,
        std::shared_ptr<siren::detector::DetectorModel const> detector_model,
        siren::dataclasses::InteractionRecord & record
    ) const override;

    double Density(
        std::shared_ptr<siren::detector::DetectorModel const> detector_model,
        siren::dataclasses::InteractionRecord const & record
    ) const override;

    std::string Name() const override;
    PhaseSpaceTopology Topology() const override;
    PhaseSpaceMeasure Measure() const override;

    std::shared_ptr<siren::interactions::Decay> GetDecay() const;

private:
    friend class cereal::access;

    PhysicalDecayProposal() = default;

    std::shared_ptr<siren::interactions::Decay> decay_;
    PhaseSpaceConvention convention_;

    template<class Archive>
    void save(Archive & archive, std::uint32_t const version) const {
        detail::CheckPhysicalProposalArchiveVersion(version, "PhysicalDecayProposal");
        archive(::cereal::make_nvp("Decay", decay_));
        archive(::cereal::make_nvp("Convention", convention_));
        archive(::cereal::virtual_base_class<FinalStateProposal>(this));
    }

    template<class Archive>
    void load(Archive & archive, std::uint32_t const version) {
        detail::CheckPhysicalProposalArchiveVersion(version, "PhysicalDecayProposal");
        archive(::cereal::make_nvp("Decay", decay_));
        archive(::cereal::make_nvp("Convention", convention_));
        archive(::cereal::virtual_base_class<FinalStateProposal>(this));
    }
};

class PhysicalCrossSectionProposal : public FinalStateProposal {
public:
    explicit PhysicalCrossSectionProposal(
        std::shared_ptr<siren::interactions::CrossSection> cross_section);
    PhysicalCrossSectionProposal(
        std::shared_ptr<siren::interactions::CrossSection> cross_section,
        siren::dataclasses::InteractionSignature const & signature);
    // Declares the convention; see PhysicalDecayProposal.
    PhysicalCrossSectionProposal(
        std::shared_ptr<siren::interactions::CrossSection> cross_section,
        siren::dataclasses::InteractionSignature const & signature,
        PhaseSpaceConvention const & convention);

    void Sample(
        std::shared_ptr<siren::utilities::SIREN_random> random,
        std::shared_ptr<siren::detector::DetectorModel const> detector_model,
        siren::dataclasses::InteractionRecord & record
    ) const override;

    double Density(
        std::shared_ptr<siren::detector::DetectorModel const> detector_model,
        siren::dataclasses::InteractionRecord const & record
    ) const override;

    std::string Name() const override;
    PhaseSpaceTopology Topology() const override;
    PhaseSpaceMeasure Measure() const override;

    std::shared_ptr<siren::interactions::CrossSection> GetCrossSection() const;

private:
    friend class cereal::access;

    PhysicalCrossSectionProposal() = default;

    std::shared_ptr<siren::interactions::CrossSection> cross_section_;
    PhaseSpaceConvention convention_;

    template<class Archive>
    void save(Archive & archive, std::uint32_t const version) const {
        detail::CheckPhysicalProposalArchiveVersion(version, "PhysicalCrossSectionProposal");
        archive(::cereal::make_nvp("CrossSection", cross_section_));
        archive(::cereal::make_nvp("Convention", convention_));
        archive(::cereal::virtual_base_class<FinalStateProposal>(this));
    }

    template<class Archive>
    void load(Archive & archive, std::uint32_t const version) {
        detail::CheckPhysicalProposalArchiveVersion(version, "PhysicalCrossSectionProposal");
        archive(::cereal::make_nvp("CrossSection", cross_section_));
        archive(::cereal::make_nvp("Convention", convention_));
        archive(::cereal::virtual_base_class<FinalStateProposal>(this));
    }
};

} // namespace injection
} // namespace siren

CEREAL_CLASS_VERSION(siren::injection::PhysicalDecayProposal, 0);
CEREAL_REGISTER_TYPE(siren::injection::PhysicalDecayProposal);
CEREAL_REGISTER_POLYMORPHIC_RELATION(
    siren::injection::FinalStateProposal,
    siren::injection::PhysicalDecayProposal);

CEREAL_CLASS_VERSION(siren::injection::PhysicalCrossSectionProposal, 0);
CEREAL_REGISTER_TYPE(siren::injection::PhysicalCrossSectionProposal);
CEREAL_REGISTER_POLYMORPHIC_RELATION(
    siren::injection::FinalStateProposal,
    siren::injection::PhysicalCrossSectionProposal);

#endif // SIREN_PhysicalProposals_H
