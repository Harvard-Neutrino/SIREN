#include "SIREN/injection/MixtureProposal.h"
#include "SIREN/injection/PhaseSpaceDensity.h"

#include "SIREN/dataclasses/InteractionRecord.h"
#include "SIREN/utilities/Random.h"
#include "SIREN/utilities/Errors.h"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <sstream>

namespace siren {
namespace injection {

namespace {

// Checks that there are proposals, one weight per proposal, and that every
// weight is finite and nonnegative. Returns the weight sum.
double CheckedWeightSum(
    std::vector<std::shared_ptr<FinalStateProposal>> const & proposals,
    std::vector<double> const & weights,
    std::string const & where)
{
    if (proposals.empty()) {
        throw siren::utilities::ConfigurationError(
            where + ": the mixture has no proposals [siren-docs: errors#configuration]");
    }
    if (proposals.size() != weights.size()) {
        throw siren::utilities::ConfigurationError(
            where + ": " + std::to_string(weights.size()) + " weights for "
            + std::to_string(proposals.size()) + " proposals [siren-docs: errors#configuration]");
    }
    for (size_t i = 0; i < weights.size(); ++i) {
        if (!std::isfinite(weights[i]) || weights[i] < 0.0) {
            std::ostringstream oss;
            oss << where << ": weight " << i << " is " << weights[i]
                << " (must be finite and nonnegative) [siren-docs: errors#configuration]";
            throw siren::utilities::ConfigurationError(oss.str());
        }
    }
    return std::accumulate(weights.begin(), weights.end(), 0.0);
}

} // anonymous namespace

MixtureProposal::MixtureProposal(
    std::vector<std::shared_ptr<FinalStateProposal>> proposals,
    std::vector<double> weights)
    : proposals_(std::move(proposals))
{
    SetWeights(std::move(weights));
    FindConvention();
}

void MixtureProposal::SetWeights(std::vector<double> weights) {
    if (weights.empty() && !proposals_.empty()) {
        weights.assign(proposals_.size(), 1.0 / static_cast<double>(proposals_.size()));
    } else {
        double sum = CheckedWeightSum(proposals_, weights, "MixtureProposal::SetWeights");
        if (!std::isfinite(sum) || sum <= 0.0) {
            std::ostringstream oss;
            oss << "MixtureProposal::SetWeights: weight sum is " << sum
                << " (must be finite and positive) [siren-docs: errors#configuration]";
            throw siren::utilities::ConfigurationError(oss.str());
        }
        for (double & weight : weights) weight /= sum;
    }
    weights_ = std::move(weights);
}

void MixtureProposal::ValidateArchivedWeights() const {
    double sum = CheckedWeightSum(proposals_, weights_, "MixtureProposal::load");
    if (!(std::abs(sum - 1.0) <= 1e-9)) {
        std::ostringstream oss;
        oss << "MixtureProposal::load: weights sum to " << sum
            << ", expected 1 [siren-docs: errors#configuration]";
        throw siren::utilities::ConfigurationError(oss.str());
    }
}

void MixtureProposal::FindConvention() {
    std::vector<PhaseSpaceConvention> conventions;
    for (auto const & proposal : proposals_) {
        if (!proposal)
            throw siren::utilities::ConfigurationError("Null final-state proposal");
        conventions.push_back(proposal->Convention());
    }
    try {
        convention_ = CommonConvention(conventions);
    } catch (siren::utilities::MeasureCompatibilityError const & e) {
        throw siren::utilities::MeasureCompatibilityError(
            std::string("MixtureProposal: incompatible proposals: ") + e.what());
    }
}

void MixtureProposal::Sample(
    std::shared_ptr<siren::utilities::SIREN_random> random,
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    siren::dataclasses::InteractionRecord & record) const
{
    double r = random->Uniform(0, 1);
    double cumulative = 0.0;
    int selected = static_cast<int>(proposals_.size()) - 1;
    for (int i = 0; i < static_cast<int>(proposals_.size()); ++i) {
        cumulative += weights_[i];
        if (r < cumulative) {
            selected = i;
            break;
        }
    }

    proposals_[selected]->Sample(random, detector_model, record);
}

double MixtureProposal::ComputeDensity(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    siren::dataclasses::InteractionRecord const & record,
    std::vector<double> * weighted) const
{
    if (weighted) weighted->reserve(proposals_.size());
    double density = 0.0;
    for (std::size_t i = 0; i < proposals_.size(); ++i) {
        double d = proposals_[i]->Density(detector_model, record);
        if (!std::isfinite(d) || d < 0.0) {
            throw siren::utilities::WeightCalculationError(
                "Final-state proposal density must be finite and nonnegative");
        }
        d = ConvertPhaseSpaceDensity(
            d, proposals_[i]->Measure(), convention_.measure,
            convention_.topology, record);
        double contribution = weights_[i] * d;
        if (weighted) weighted->push_back(contribution);
        density += contribution;
    }
    if (!std::isfinite(density) || density < 0.0) {
        throw siren::utilities::WeightCalculationError("Invalid mixture density");
    }
    return density;
}

double MixtureProposal::Density(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    siren::dataclasses::InteractionRecord const & record) const
{
    return ComputeDensity(detector_model, record);
}

std::vector<double> MixtureProposal::DensityBreakdown(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    siren::dataclasses::InteractionRecord const & record) const
{
    std::vector<double> weighted;
    ComputeDensity(detector_model, record, &weighted);
    return weighted;
}

std::string MixtureProposal::Name() const {
    return "Mixture";
}

PhaseSpaceTopology MixtureProposal::Topology() const {
    return convention_.topology;
}

PhaseSpaceMeasure MixtureProposal::Measure() const {
    return convention_.measure;
}

std::vector<std::string> ValidateMixtureDensities(
    MixtureProposal const & mixture,
    std::shared_ptr<siren::utilities::SIREN_random> random,
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    siren::dataclasses::InteractionRecord template_record,
    int samples_per_proposal)
{
    std::vector<std::string> diagnostics;

    auto const & proposals = mixture.Proposals();
    auto convention = mixture.Convention();
    for (size_t i = 0; i < proposals.size(); ++i) {
        int n_zero = 0;
        int n_nan = 0;
        int n_neg = 0;
        int n_unsampleable = 0;
        double max_ratio = 0.0;

        for (int s = 0; s < samples_per_proposal; ++s) {
            siren::dataclasses::InteractionRecord record = template_record;
            try {
                proposals[i]->Sample(random, detector_model, record);
            } catch (siren::utilities::InjectionFailure const &) {
                ++n_unsampleable;
                continue;
            }

            double d_self = ConvertPhaseSpaceDensity(
                proposals[i]->Density(detector_model, record),
                proposals[i]->Measure(), convention.measure,
                convention.topology, record);
            if (d_self <= 0 || !std::isfinite(d_self)) continue;

            for (size_t j = 0; j < proposals.size(); ++j) {
                if (i == j) continue;
                double d_other = ConvertPhaseSpaceDensity(
                    proposals[j]->Density(detector_model, record),
                    proposals[j]->Measure(), convention.measure,
                    convention.topology, record);

                if (std::isnan(d_other)) {
                    ++n_nan;
                } else if (d_other < 0) {
                    ++n_neg;
                } else if (d_other == 0) {
                    ++n_zero;
                } else {
                    double ratio = d_self / d_other;
                    if (ratio > max_ratio) max_ratio = ratio;
                }
            }
        }

        if (n_nan > 0) {
            std::ostringstream oss;
            oss << "Proposal " << i << " (" << proposals[i]->Name()
                << "): " << n_nan << "/" << samples_per_proposal
                << " samples produced NaN density from other proposals";
            diagnostics.push_back(oss.str());
        }
        if (n_neg > 0) {
            std::ostringstream oss;
            oss << "Proposal " << i << " (" << proposals[i]->Name()
                << "): " << n_neg << "/" << samples_per_proposal
                << " samples produced negative density from other proposals";
            diagnostics.push_back(oss.str());
        }
        if (n_zero > samples_per_proposal / 2) {
            std::ostringstream oss;
            oss << "Proposal " << i << " (" << proposals[i]->Name()
                << "): " << n_zero << "/" << samples_per_proposal
                << " samples got zero density from other proposals "
                << "(possible measure mismatch or non-overlapping support)";
            diagnostics.push_back(oss.str());
        }
        if (max_ratio > 1e6) {
            std::ostringstream oss;
            oss << "Proposal " << i << " (" << proposals[i]->Name()
                << "): max density ratio " << max_ratio
                << " (extreme ratio may indicate measure mismatch)";
            diagnostics.push_back(oss.str());
        }
        if (n_unsampleable == samples_per_proposal) {
            std::ostringstream oss;
            oss << "Proposal " << i << " (" << proposals[i]->Name()
                << "): the probe template lies outside the proposal's "
                << "support (" << n_unsampleable << "/" << samples_per_proposal
                << " draws raised InjectionFailure); density probe skipped "
                << "for this proposal";
            diagnostics.push_back(oss.str());
        }
    }

    return diagnostics;
}

} // namespace injection
} // namespace siren
