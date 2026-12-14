#include "SIREN/injection/MixtureProposal.h"
#include "SIREN/injection/PhaseSpaceDensity.h"

#include "SIREN/dataclasses/InteractionRecord.h"
#include "SIREN/utilities/Random.h"
#include "SIREN/utilities/Errors.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <numeric>
#include <set>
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

std::vector<double> MixtureProposal::DensityBreakdown(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    siren::dataclasses::InteractionRecord const & record) const
{
    std::vector<double> terms;
    terms.reserve(proposals_.size());
    for (std::size_t i = 0; i < proposals_.size(); ++i) {
        double d = proposals_[i]->DensityIn(detector_model, record, convention_);
        if (!std::isfinite(d) || d < 0.0) {
            throw siren::utilities::WeightCalculationError(
                "Final-state proposal density must be finite and nonnegative");
        }
        terms.push_back(weights_[i] * d);
    }
    return terms;
}

double MixtureProposal::Density(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    siren::dataclasses::InteractionRecord const & record) const
{
    std::vector<double> terms = DensityBreakdown(detector_model, record);
    double density = std::accumulate(terms.begin(), terms.end(), 0.0);
    if (!std::isfinite(density)) {
        throw siren::utilities::WeightCalculationError("Invalid mixture density");
    }
    return density;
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

namespace {
using Mixture = MixtureProposal;

std::vector<Mixture *> TuningTree(Mixture * root, bool recurse) {
    std::vector<Mixture *> out;
    std::set<Mixture *> seen;
    std::function<void(Mixture *)> visit = [&](Mixture * m) {
        if(!seen.insert(m).second)
            throw std::invalid_argument("Tuning requires an unshared, acyclic mixture tree");
        out.push_back(m);
        if(recurse) for(auto const & proposal : m->Proposals()) {
            auto nested = std::dynamic_pointer_cast<Mixture>(proposal);
            if(nested) visit(nested.get());
        }
    };
    visit(root);
    return out;
}

double LogAdd(double a, double b) {
    if(a == -std::numeric_limits<double>::infinity()) return b;
    if(b == -std::numeric_limits<double>::infinity()) return a;
    double hi = std::max(a, b);
    return hi + std::log1p(std::exp(std::min(a, b) - hi));
}
}

void MixtureProposal::CheckTuningState() const {
    if(tuning_count_ && (weights_ != tuning_weights_ || proposals_ != tuning_proposals_))
        throw std::invalid_argument("Mixture changed during tuning; reset accumulators first");
}

void MixtureProposal::Accumulate(
        std::shared_ptr<siren::detector::DetectorModel const> detector,
        siren::dataclasses::InteractionRecord const & record,
        double weight, bool recurse) {
    if(!std::isfinite(weight))
        throw siren::utilities::WeightCalculationError("Non-finite tuning weight");
    auto mixtures = TuningTree(this, recurse);
    for(auto m : mixtures) m->CheckTuningState();
    double g = Density(detector, record);
    if(!std::isfinite(g) || g <= 0)
        throw siren::utilities::WeightCalculationError("Tuning point has no proposal support");
    auto topology = convention_.topology;
    auto measure = convention_.measure;
    std::vector<std::vector<double>> updates;
    for(auto m : mixtures) {
        if(m->convention_.topology != topology)
            throw siren::utilities::MeasureCompatibilityError("Nested tuning topology mismatch");
        // The unweighted density of each component, in this mixture's measure.
        std::vector<double> bare;
        for(auto const & proposal : m->proposals_) {
            double d = proposal->DensityIn(detector, record, m->convention_);
            if(m != this && std::isfinite(d) && d >= 0)
                d = ConvertPhaseSpaceDensity(d, m->convention_.measure, measure, topology, record);
            bare.push_back(d);
        }
        std::vector<double> sums = m->tuning_log_sums_;
        if(!m->tuning_count_) sums.assign(m->Proposals().size(), -std::numeric_limits<double>::infinity());
        if(m->tuning_count_ == std::numeric_limits<std::uint64_t>::max())
            throw std::overflow_error("Tuning count overflow");
        for(std::size_t i = 0; i < bare.size(); ++i) {
            if(!std::isfinite(bare[i]) || bare[i] < 0)
                throw siren::utilities::WeightCalculationError("Invalid tuning channel density");
            if(weight != 0 && bare[i] > 0) {
                // Log sums avoid overflow in w^2 and retain very small contributions.
                double term = 2 * std::log(std::abs(weight)) + std::log(bare[i]) - std::log(g);
                sums[i] = LogAdd(sums[i], term);
            }
        }
        updates.push_back(std::move(sums));
    }
    for(std::size_t i = 0; i < mixtures.size(); ++i) {
        auto m = mixtures[i];
        m->tuning_log_sums_ = std::move(updates[i]);
        m->tuning_weights_ = m->Weights();
        m->tuning_proposals_ = m->Proposals();
        ++m->tuning_count_;
    }
}

void MixtureProposal::UpdateWeights(std::string const & rule,
        double damping, double min_weight, bool recurse) {
    if(rule != "alpha_sqrt_W" && rule != "sqrt_W")
        throw std::invalid_argument("Unknown tuning rule");
    if(!std::isfinite(damping) || damping < 0 || damping > 1 ||
       !std::isfinite(min_weight) || min_weight <= 0)
        throw std::invalid_argument("Tuning requires 0 <= damping <= 1 and a positive min_weight");
    auto mixtures = TuningTree(this, recurse);
    std::vector<std::vector<double>> proposals;
    for(auto m : mixtures) {
        m->CheckTuningState();
        std::size_t n = m->Weights().size();
        if(n * min_weight > 1)
            throw std::invalid_argument("min_weight exceeds the mixture simplex");
        auto candidate = m->Weights();
        if(m->tuning_count_) {
            std::vector<double> logs(n);
            for(std::size_t i = 0; i < n; ++i) {
                logs[i] = m->tuning_log_sums_[i] / 2;
                if(rule == "alpha_sqrt_W") logs[i] += std::log(m->Weights()[i]);
            }
            double peak = *std::max_element(logs.begin(), logs.end());
            if(std::isfinite(peak)) {
                double total = 0;
                for(std::size_t i = 0; i < n; ++i) total += (candidate[i] = std::exp(logs[i] - peak));
                for(std::size_t i = 0; i < n; ++i) {
                    double target = min_weight + (1 - n * min_weight) * candidate[i] / total;
                    candidate[i] = damping * target + (1 - damping) * m->Weights()[i];
                }
            }
        }
        // The floor is a support guarantee, including zero-statistic pilots.
        double free = 0;
        for(auto & w : candidate) { w = std::max(0.0, w - min_weight); free += w; }
        for(auto & w : candidate)
            w = min_weight + (1 - n * min_weight) * (free > 0 ? w / free : 1.0 / n);
        proposals.push_back(std::move(candidate));
    }
    for(std::size_t i = 0; i < mixtures.size(); ++i) {
        mixtures[i]->weights_ = std::move(proposals[i]);
        mixtures[i]->ResetAccumulators(false);
    }
}

void CopyTunedWeights(MixtureProposal & destination,
                      MixtureProposal const & source) {
    if (source.tuning_count_ || destination.tuning_count_) {
        throw std::invalid_argument("Finish or reset mixture tuning before copying weights");
    }

    bool same_channels = source.proposals_.size() == destination.proposals_.size();
    for (std::size_t i = 0; same_channels && i < source.proposals_.size(); ++i)
        same_channels = source.proposals_[i]->Measure() == destination.proposals_[i]->Measure();
    if (source.convention_ != destination.convention_ || !same_channels) {
        throw std::invalid_argument("Tuned weights require matching mixture conventions and channel counts");
    }
    source.ValidateArchivedWeights();
    auto weights = source.weights_;
    destination.weights_ = std::move(weights);
}

void MixtureProposal::ResetAccumulators(bool recurse) {
    for(auto m : TuningTree(this, recurse)) {
        m->tuning_count_ = 0;
        m->tuning_log_sums_.clear();
        m->tuning_weights_.clear();
        m->tuning_proposals_.clear();
    }
}

std::vector<std::string> ProbeMixtureDensities(
    MixtureProposal const & mixture,
    std::shared_ptr<siren::utilities::SIREN_random> random,
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    siren::dataclasses::InteractionRecord template_record,
    int samples_per_proposal)
{
    std::vector<std::string> findings;

    auto const & proposals = mixture.Proposals();
    auto convention = mixture.Convention();
    for (size_t i = 0; i < proposals.size(); ++i) {
        int n_zero = 0;
        int n_not_finite = 0;
        int n_neg = 0;
        double max_ratio = 0.0;

        for (int s = 0; s < samples_per_proposal; ++s) {
            siren::dataclasses::InteractionRecord record = template_record;
            try {
                proposals[i]->Sample(random, detector_model, record);
            } catch (siren::utilities::InjectionFailure const &) {
                continue;
            }

            double d_self = proposals[i]->DensityIn(
                detector_model, record, convention);
            if (d_self <= 0 || !std::isfinite(d_self)) continue;

            for (size_t j = 0; j < proposals.size(); ++j) {
                if (i == j) continue;
                double d_other = proposals[j]->DensityIn(
                    detector_model, record, convention);

                if (!std::isfinite(d_other)) {
                    ++n_not_finite;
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

        if (n_not_finite > 0) {
            std::ostringstream oss;
            oss << "Proposal " << i << " (" << proposals[i]->Name()
                << "): " << n_not_finite << "/" << samples_per_proposal
                << " samples produced a non-finite density from other proposals";
            findings.push_back(oss.str());
        }
        if (n_neg > 0) {
            std::ostringstream oss;
            oss << "Proposal " << i << " (" << proposals[i]->Name()
                << "): " << n_neg << "/" << samples_per_proposal
                << " samples produced negative density from other proposals";
            findings.push_back(oss.str());
        }
        if (n_zero > samples_per_proposal / 2) {
            std::ostringstream oss;
            oss << "Proposal " << i << " (" << proposals[i]->Name()
                << "): " << n_zero << "/" << samples_per_proposal
                << " samples got zero density from other proposals "
                << "(possible measure mismatch or non-overlapping support)";
            findings.push_back(oss.str());
        }
        if (max_ratio > 1e6) {
            std::ostringstream oss;
            oss << "Proposal " << i << " (" << proposals[i]->Name()
                << "): max density ratio " << max_ratio
                << " (extreme ratio may indicate measure mismatch)";
            findings.push_back(oss.str());
        }
    }

    return findings;
}

} // namespace injection
} // namespace siren
