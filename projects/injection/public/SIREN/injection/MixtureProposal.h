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
// density is sum_i weights[i] * density_i, with every density_i in the common
// convention of the proposals (CommonConvention).
class MixtureProposal : public FinalStateProposal {
public:
    // Throws MeasureCompatibilityError if the proposals have no common
    // convention and ConfigurationError for invalid weights. Weights are
    // normalized to sum to one; empty weights mean uniform weights.
    explicit MixtureProposal(
        std::vector<std::shared_ptr<FinalStateProposal>> proposals,
        std::vector<double> weights = {});

    std::vector<std::shared_ptr<FinalStateProposal>> const & Proposals() const {
        return proposals_;
    }
    std::vector<double> const & Weights() const { return weights_; }

    // Normalizes and stores the weights; an empty vector gives uniform
    // weights. On failure the existing weights are kept.
    void SetWeights(std::vector<double> weights);

    void Sample(
        std::shared_ptr<siren::utilities::SIREN_random> random,
        std::shared_ptr<siren::detector::DetectorModel const> detector_model,
        siren::dataclasses::InteractionRecord & record
    ) const override;

    double Density(
        std::shared_ptr<siren::detector::DetectorModel const> detector_model,
        siren::dataclasses::InteractionRecord const & record
    ) const override;

    // Returns the terms weights[i] * density_i of Density(), one per proposal.
    std::vector<double> DensityBreakdown(
        std::shared_ptr<siren::detector::DetectorModel const> detector_model,
        siren::dataclasses::InteractionRecord const & record
    ) const;

    // Accumulate w^2 g_i/g in the common measure. Nested mixtures share the
    // outer density denominator.
    void Accumulate(std::shared_ptr<siren::detector::DetectorModel const> detector,
                    siren::dataclasses::InteractionRecord const & record,
                    double weight, bool recurse = true);
    void UpdateWeights(std::string const & rule = "alpha_sqrt_W",
                       double damping = 0.5, double min_weight = 0.001,
                       bool recurse = true);
    void ResetAccumulators(bool recurse = true);
    std::uint64_t TuningCount() const { return tuning_count_; }

    std::string Name() const override;
    PhaseSpaceTopology Topology() const override;
    PhaseSpaceMeasure Measure() const override;

private:
    friend class cereal::access;
    MixtureProposal() = default;

    std::vector<std::shared_ptr<FinalStateProposal>> proposals_;
    std::vector<double> weights_;
    PhaseSpaceConvention convention_;

    std::vector<double> tuning_log_sums_;
    std::vector<double> tuning_weights_;
    std::vector<std::shared_ptr<FinalStateProposal>> tuning_proposals_;
    std::uint64_t tuning_count_ = 0;
    void CheckTuningState() const;
    friend void CopyTunedWeights(MixtureProposal & destination,
                                 MixtureProposal const & source);

    void FindConvention();
    void ValidateArchivedWeights() const;

    template<class Archive>
    void save(Archive & archive, std::uint32_t const version) const {
        if (version == 0) {
            if (tuning_count_ != 0) {
                throw std::runtime_error("Finish or reset mixture tuning before serialization");
            }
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

        // The weights are kept exactly as stored, so that a reloaded run
        // makes the same draws.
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

// Transfer finalized coefficients between a pilot mixture and its production clone.
void CopyTunedWeights(MixtureProposal & destination,
                      MixtureProposal const & source);

// Draws points from each proposal of the mixture and evaluates the other
// proposals' densities there. Returns one message per problem found (densities
// that are not finite, negative, mostly zero, or below 1e-6 of the drawing
// proposal's); empty if there is none.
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
