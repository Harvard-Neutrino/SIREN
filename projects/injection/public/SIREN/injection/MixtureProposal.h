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
// converted to the measure chosen by CommonMeasure (PhaseSpaceDensity.h).
// Topology() and Measure() report the result, and throw
// MeasureCompatibilityError if the proposals have no such measure.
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

    // Severity-tagged compatibility diagnostic.  Fatal entries block a mixture
    // (measures not convertible); Info entries report a supported auto-conversion.
    struct MeasureDiagnostic {
        enum class Severity { Info, Fatal };
        Severity severity;
        std::string message;
    };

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

    // The terms weights[i] * density_i of Density(), one per proposal.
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

    // Validate topology and measure compatibility, returning every diagnostic
    // (Fatal and Info) with a severity tag. Info describes auto-conversions.
    std::vector<MeasureDiagnostic> MeasureDiagnostics() const;

private:
    friend class cereal::access;
    // Cereal creates an empty object before loading and validating its fields.
    MixtureProposal() = default;

    std::vector<std::shared_ptr<FinalStateProposal>> proposals_;
    std::vector<double> weights_;

    std::vector<double> tuning_log_sums_;
    std::vector<double> tuning_weights_;
    std::vector<std::shared_ptr<FinalStateProposal>> tuning_proposals_;
    std::uint64_t tuning_count_ = 0;
    void CheckTuningState() const;
    friend void CopyTunedWeights(MixtureProposal & destination,
                                 MixtureProposal const & source);

    struct ConventionEvaluation {
        PhaseSpaceConvention common;
        std::vector<PhaseSpaceMeasure> measures;
        std::vector<MeasureDiagnostic> diagnostics;
    };

    ConventionEvaluation EvaluateConventions() const;
    ConventionEvaluation RequireCompatibleConvention() const;
    void ValidateArchivedWeights() const;

    double ComputeDensity(
        std::shared_ptr<siren::detector::DetectorModel const> detector_model,
        siren::dataclasses::InteractionRecord const & record,
        ConventionEvaluation const & conventions,
        std::vector<double> * weighted = nullptr,
        std::vector<double> * bare = nullptr
    ) const;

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

        // Check the loaded fields before they replace the current ones. The
        // weights are kept exactly as stored, so a reloaded run continues
        // with the same draws.
        MixtureProposal loaded;
        loaded.proposals_ = std::move(loaded_proposals);
        loaded.weights_ = std::move(loaded_weights);
        loaded.ValidateArchivedWeights();
        loaded.RequireCompatibleConvention();
        proposals_ = std::move(loaded.proposals_);
        weights_ = std::move(loaded.weights_);
    }
};

// Transfer finalized coefficients between a pilot mixture and its production clone.
void CopyTunedWeights(MixtureProposal & destination,
                      MixtureProposal const & source);

// Probe peer densities at points sampled by each proposal.
std::vector<std::string> ValidateMixtureDensities(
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
