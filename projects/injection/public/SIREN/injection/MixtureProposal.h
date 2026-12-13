#pragma once
#ifndef SIREN_MixtureProposal_H
#define SIREN_MixtureProposal_H

#include <cstdint>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <cereal/access.hpp>
#include <cereal/archives/binary.hpp>
#include <cereal/archives/json.hpp>
#include <cereal/cereal.hpp>
#include <cereal/types/base_class.hpp>
#include <cereal/types/memory.hpp>
#include <cereal/types/polymorphic.hpp>
#include <cereal/types/vector.hpp>

#include "SIREN/injection/FinalStateProposal.h"

namespace siren { namespace dataclasses { class InteractionRecord; } }
namespace siren { namespace detector { class DetectorModel; } }
namespace siren { namespace utilities { class SIREN_random; } }

namespace siren {
namespace injection {

// A proposal that draws from proposal i with probability weights[i]. Its
// density is sum_i weights[i] * proposals[i]->Density(...), with every term
// converted to the convention chosen by CommonConvention (PhaseSpaceDensity.h).
// The convention is found once, when the mixture is built or loaded; the
// constructor throws MeasureCompatibilityError if the proposals have none.
class MixtureProposal : public FinalStateProposal {
public:
    explicit MixtureProposal(
        std::vector<std::shared_ptr<FinalStateProposal>> proposals,
        std::vector<double> weights = {});

    std::vector<std::shared_ptr<FinalStateProposal>> const & Proposals() const {
        return proposals_;
    }
    std::vector<double> const & Weights() const { return weights_; }

    // Normalize the supplied weights, or use uniform weights for an empty
    // vector. A failed update leaves the existing weights intact.
    void SetWeights(std::vector<double> weights);

    // Draw one proposal with probability weights[i] and sample from it.
    void Sample(
        std::shared_ptr<siren::utilities::SIREN_random> random,
        std::shared_ptr<siren::detector::DetectorModel const> detector_model,
        siren::dataclasses::InteractionRecord & record
    ) const override;

    double Density(
        std::shared_ptr<siren::detector::DetectorModel const> detector_model,
        siren::dataclasses::InteractionRecord const & record
    ) const override;

    // The terms weights[i] * density_i of Density(), one per proposal, with
    // density_i in the mixture's convention.
    std::vector<double> DensityBreakdown(
        std::shared_ptr<siren::detector::DetectorModel const> detector_model,
        siren::dataclasses::InteractionRecord const & record
    ) const;

    std::string Name() const override;
    PhaseSpaceTopology Topology() const override;
    PhaseSpaceMeasure Measure() const override;

private:
    friend class cereal::access;
    // Cereal creates an empty object before loading and validating its fields.
    MixtureProposal() = default;

    std::vector<std::shared_ptr<FinalStateProposal>> proposals_;
    std::vector<double> weights_;
    // The common convention of the proposals, in which Density() is given.
    PhaseSpaceConvention convention_;

    // Sets convention_ from the proposals, or throws if they have none.
    void FindConvention();
    void ValidateArchivedWeights() const;

    template<class Archive>
    void save(Archive & archive, std::uint32_t const version) const {
        if (version == 0) {
            archive(::cereal::make_nvp(
                "FinalStateProposal",
                ::cereal::virtual_base_class<FinalStateProposal>(this)));
            archive(::cereal::make_nvp("Proposals", proposals_));
            archive(::cereal::make_nvp("Weights", weights_));
        } else {
            throw std::runtime_error(
                "MixtureProposal only supports version <= 0!");
        }
    }

    template<class Archive>
    void load(Archive & archive, std::uint32_t const version) {
        if (version != 0) {
            throw std::runtime_error(
                "MixtureProposal only supports version <= 0!");
        }

        std::vector<std::shared_ptr<FinalStateProposal>> loaded_proposals;
        std::vector<double> loaded_weights;
        archive(::cereal::make_nvp(
            "FinalStateProposal",
            ::cereal::virtual_base_class<FinalStateProposal>(this)));
        archive(::cereal::make_nvp("Proposals", loaded_proposals));
        archive(::cereal::make_nvp("Weights", loaded_weights));

        // Check the loaded fields before they replace the current ones. The
        // weights are kept exactly as stored, so a reloaded run continues
        // with the same draws.
        MixtureProposal loaded;
        loaded.proposals_ = std::move(loaded_proposals);
        loaded.weights_ = std::move(loaded_weights);
        loaded.ValidateArchivedWeights();
        loaded.FindConvention();
        proposals_ = std::move(loaded.proposals_);
        weights_ = std::move(loaded.weights_);
        convention_ = loaded.convention_;
    }
};

// Draws points from each proposal of the mixture and evaluates the other
// proposals' densities there, in the mixture's convention. Each proposal
// must cover the points the others draw. Returns one message per finding:
// densities that are not finite, negative, mostly zero, or far below the
// drawing proposal's (a ratio above 1e6). A healthy mixture gives an empty
// list.
std::vector<std::string> ProbeMixtureDensities(
    MixtureProposal const & mixture,
    std::shared_ptr<siren::utilities::SIREN_random> random,
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    siren::dataclasses::InteractionRecord template_record,
    int samples_per_proposal = 100);

} // namespace injection
} // namespace siren

CEREAL_CLASS_VERSION(siren::injection::MixtureProposal, 0);
CEREAL_REGISTER_TYPE(siren::injection::MixtureProposal);
CEREAL_REGISTER_POLYMORPHIC_RELATION(
    siren::injection::FinalStateProposal,
    siren::injection::MixtureProposal);

#endif // SIREN_MixtureProposal_H
