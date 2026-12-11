#pragma once
#ifndef SIREN_FinalStateProposal_H
#define SIREN_FinalStateProposal_H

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
#include <cereal/types/string.hpp>
#include <cereal/types/vector.hpp>

#include "SIREN/dataclasses/PhaseSpaceConvention.h"

namespace siren { namespace dataclasses { class InteractionRecord; } }
namespace siren { namespace detector { class DetectorModel; } }
namespace siren { namespace utilities { class SIREN_random; } }

namespace siren {
namespace injection {

// The convention types live in dataclasses.
using PhaseSpaceTopology = siren::dataclasses::PhaseSpaceTopology;
using PhaseSpaceMeasure = siren::dataclasses::PhaseSpaceMeasure;
using PhaseSpaceConvention = siren::dataclasses::PhaseSpaceConvention;
using siren::dataclasses::PhaseSpaceTopologyName;
using siren::dataclasses::PhaseSpaceMeasureName;
using siren::dataclasses::MeasureConvertibilityGroup;
using siren::dataclasses::PhaseSpaceDensityConvertible;

// A proposal must evaluate its density at points drawn by every peer proposal.
class FinalStateProposal {
public:
    virtual ~FinalStateProposal() = default;

    template<class Archive>
    void save(Archive &, std::uint32_t const version) const {
        if (version != 0) {
            throw std::runtime_error(
                "FinalStateProposal only supports version <= 0!");
        }
    }

    template<class Archive>
    void load(Archive &, std::uint32_t const version) {
        if (version != 0) {
            throw std::runtime_error(
                "FinalStateProposal only supports version <= 0!");
        }
    }

    virtual void Sample(
        std::shared_ptr<siren::utilities::SIREN_random> random,
        std::shared_ptr<siren::detector::DetectorModel const> detector_model,
        siren::dataclasses::InteractionRecord & record
    ) const = 0;

    virtual double Density(
        std::shared_ptr<siren::detector::DetectorModel const> detector_model,
        siren::dataclasses::InteractionRecord const & record
    ) const = 0;

    virtual std::string Name() const = 0;

    // Structural shape of the final state.
    virtual PhaseSpaceTopology Topology() const = 0;

    // What variables the density is differential in.
    virtual PhaseSpaceMeasure Measure() const = 0;

};

// Mixture density is sum_i weights[i] * proposals[i]->Density(...).
class MixtureProposal {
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
    // Returns the index of the proposal that was used.
    int Sample(
        std::shared_ptr<siren::utilities::SIREN_random> random,
        std::shared_ptr<siren::detector::DetectorModel const> detector_model,
        siren::dataclasses::InteractionRecord & record
    ) const;

    double Density(
        std::shared_ptr<siren::detector::DetectorModel const> detector_model,
        siren::dataclasses::InteractionRecord const & record
    ) const;

    double DensityIn(
        std::shared_ptr<siren::detector::DetectorModel const> detector_model,
        siren::dataclasses::InteractionRecord const & record,
        PhaseSpaceMeasure const & measure
    ) const;

    // DensityIn with the full convention: additionally checks that the
    // mixture's topology matches, throwing MeasureCompatibilityError when it
    // does not.
    double DensityIn(
        std::shared_ptr<siren::detector::DetectorModel const> detector_model,
        siren::dataclasses::InteractionRecord const & record,
        PhaseSpaceConvention const & convention
    ) const;

    std::vector<double> DensityBreakdown(
        std::shared_ptr<siren::detector::DetectorModel const> detector_model,
        siren::dataclasses::InteractionRecord const & record
    ) const;

    // Return the convention shared by, or convertible from, all proposals.
    // Throws MeasureCompatibilityError if no common convention exists.
    PhaseSpaceTopology CommonTopology() const;

    PhaseSpaceMeasure CommonMeasure() const;

    // CommonTopology() and CommonMeasure() as one convention.
    PhaseSpaceConvention CommonConvention() const;

    // Validate topology and measure compatibility, returning every diagnostic
    // (Fatal and Info) with a severity tag. Info describes auto-conversions.
    std::vector<MeasureDiagnostic> MeasureDiagnostics() const;

private:
    friend class cereal::access;
    // Cereal creates an empty object before loading and validating its fields.
    MixtureProposal() = default;

    std::vector<std::shared_ptr<FinalStateProposal>> proposals_;
    std::vector<double> weights_;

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
        std::vector<double> * weighted = nullptr
    ) const;

    template<class Archive>
    void save(Archive & archive, std::uint32_t const version) const {
        if (version == 0) {
            archive(::cereal::make_nvp("Proposals", proposals_));
            archive(::cereal::make_nvp("Weights", weights_));
            // Retain the version-0 wire field for existing readers.
            bool legacy_allow_incompatible = false;
            archive(::cereal::make_nvp(
                "AllowIncompatible", legacy_allow_incompatible));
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
        bool legacy_allow_incompatible = false;
        archive(::cereal::make_nvp("Proposals", loaded_proposals));
        archive(::cereal::make_nvp("Weights", loaded_weights));
        archive(::cereal::make_nvp(
            "AllowIncompatible", legacy_allow_incompatible));

        MixtureProposal loaded;
        loaded.proposals_ = std::move(loaded_proposals);
        loaded.weights_ = std::move(loaded_weights);
        // Preserve exact weights for deterministic continuation. The legacy
        // compatibility override never changes validation on load.
        loaded.ValidateArchivedWeights();
        loaded.RequireCompatibleConvention();
        *this = std::move(loaded);
    }
};

// Probe peer densities at points sampled by each proposal.
std::vector<std::string> ValidateMixtureDensities(
    MixtureProposal const & mixture,
    std::shared_ptr<siren::utilities::SIREN_random> random,
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    siren::dataclasses::InteractionRecord template_record,
    int samples_per_proposal = 100);

class NestedMixtureProposal : public FinalStateProposal {
public:
    std::shared_ptr<MixtureProposal> mixture;
    std::string label = "NestedMixture";

    NestedMixtureProposal() = default;
    explicit NestedMixtureProposal(
        std::shared_ptr<MixtureProposal> mixture_)
        : mixture(mixture_) {}

    template<class Archive>
    void save(Archive & archive, std::uint32_t const version) const {
        if (version == 0) {
            archive(::cereal::make_nvp(
                "FinalStateProposal",
                ::cereal::virtual_base_class<FinalStateProposal>(this)));
            archive(::cereal::make_nvp("Mixture", mixture));
            archive(::cereal::make_nvp("Label", label));
        } else {
            throw std::runtime_error(
                "NestedMixtureProposal only supports version <= 0!");
        }
    }

    template<class Archive>
    void load(Archive & archive, std::uint32_t const version) {
        if (version == 0) {
            archive(::cereal::make_nvp(
                "FinalStateProposal",
                ::cereal::virtual_base_class<FinalStateProposal>(this)));
            archive(::cereal::make_nvp("Mixture", mixture));
            archive(::cereal::make_nvp("Label", label));
        } else {
            throw std::runtime_error(
                "NestedMixtureProposal only supports version <= 0!");
        }
    }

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

};

} // namespace injection
} // namespace siren

CEREAL_CLASS_VERSION(siren::injection::FinalStateProposal, 0);
CEREAL_CLASS_VERSION(siren::injection::MixtureProposal, 0);
CEREAL_CLASS_VERSION(siren::injection::NestedMixtureProposal, 0);
CEREAL_REGISTER_TYPE(siren::injection::NestedMixtureProposal);
CEREAL_REGISTER_POLYMORPHIC_RELATION(
    siren::injection::FinalStateProposal,
    siren::injection::NestedMixtureProposal);

#endif // SIREN_FinalStateProposal_H
