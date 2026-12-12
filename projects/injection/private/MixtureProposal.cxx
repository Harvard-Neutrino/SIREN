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
    RequireCompatibleConvention();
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

MixtureProposal::ConventionEvaluation
MixtureProposal::EvaluateConventions() const {
    if (proposals_.empty()) {
        throw siren::utilities::ConfigurationError("MixtureProposal has no proposals");
    }
    // Read the conventions once per call. A model behind a proposal may
    // change, and one sample or density must use one set of conventions.
    ConventionEvaluation result;
    result.measures.reserve(proposals_.size());
    for (std::size_t i = 0; i < proposals_.size(); ++i) {
        auto const * proposal = proposals_[i].get();
        if (!proposal) {
            throw siren::utilities::ConfigurationError("Null final-state proposal");
        }
        PhaseSpaceConvention convention = proposal->Convention();
        result.measures.push_back(convention.measure);
        if (i == 0) {
            result.common = convention;
        } else if (convention.topology != result.common.topology) {
            std::ostringstream message;
            message << "Topology mismatch: proposal 0 (" << proposals_[0]->Name()
                    << ") is " << PhaseSpaceTopologyName(result.common.topology)
                    << " but proposal " << i << " (" << proposal->Name()
                    << ") is " << PhaseSpaceTopologyName(convention.topology)
                    << " [siren-docs: errors#measure-compat]";
            result.diagnostics.push_back(
                {MeasureDiagnostic::Severity::Fatal, message.str()});
        }
    }
    // A measure comparison is meaningful only when topologies agree.
    if (!result.diagnostics.empty()) return result;

    auto const & measures = result.measures;
    auto common_measure = CommonMeasure(result.common.topology, measures);
    if (!common_measure) {
        std::ostringstream message;
        message << "Measure incompatibility: no measure of the proposals "
                << "receives all the others within "
                << PhaseSpaceTopologyName(result.common.topology)
                << " topology (";
        for (std::size_t i = 0; i < proposals_.size(); ++i) {
            if (i > 0) message << ", ";
            message << "proposal " << i << " (" << proposals_[i]->Name()
                    << ") uses " << PhaseSpaceMeasureName(measures[i]);
        }
        message << ") [siren-docs: errors#measure-compat]";
        result.diagnostics.push_back(
            {MeasureDiagnostic::Severity::Fatal, message.str()});
        return result;
    }
    result.common.measure = *common_measure;

    for (std::size_t i = 0; i < proposals_.size(); ++i) {
        if (measures[i] == result.common.measure) continue;
        std::ostringstream message;
        message << "Proposal " << i << " (" << proposals_[i]->Name()
                << ") uses " << PhaseSpaceMeasureName(measures[i])
                << "; will auto-convert to "
                << PhaseSpaceMeasureName(result.common.measure);
        result.diagnostics.push_back(
            {MeasureDiagnostic::Severity::Info, message.str()});
    }
    return result;
}

MixtureProposal::ConventionEvaluation
MixtureProposal::RequireCompatibleConvention() const {
    auto result = EvaluateConventions();
    std::string errors;
    for (auto const & diagnostic : result.diagnostics) {
        if (diagnostic.severity == MeasureDiagnostic::Severity::Fatal) {
            errors += "\n  - " + diagnostic.message;
        }
    }
    if (!errors.empty()) {
        throw siren::utilities::MeasureCompatibilityError(
            "MixtureProposal: incompatible proposals:" + errors);
    }
    return result;
}

void MixtureProposal::Sample(
    std::shared_ptr<siren::utilities::SIREN_random> random,
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    siren::dataclasses::InteractionRecord & record) const
{
    RequireCompatibleConvention();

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
    ConventionEvaluation const & conventions,
    std::vector<double> * weighted,
    std::vector<double> * bare) const
{
    if (weighted) weighted->reserve(proposals_.size());
    if (bare) {
        bare->clear();
        bare->reserve(proposals_.size());
    }
    double density = 0.0;
    for (std::size_t i = 0; i < proposals_.size(); ++i) {
        double d = proposals_[i]->Density(detector_model, record);
        if (!std::isfinite(d) || d < 0.0) {
            throw siren::utilities::WeightCalculationError(
                "Final-state proposal density must be finite and nonnegative");
        }
        d = ConvertPhaseSpaceDensity(
            d, conventions.measures[i], conventions.common.measure,
            conventions.common.topology, record);
        if (bare) bare->push_back(d);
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
    return ComputeDensity(detector_model, record, RequireCompatibleConvention());
}

std::vector<double> MixtureProposal::DensityBreakdown(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    siren::dataclasses::InteractionRecord const & record) const
{
    std::vector<double> weighted;
    ComputeDensity(detector_model, record, RequireCompatibleConvention(), &weighted);
    return weighted;
}

std::string MixtureProposal::Name() const {
    return "Mixture";
}

PhaseSpaceTopology MixtureProposal::Topology() const {
    return RequireCompatibleConvention().common.topology;
}

PhaseSpaceMeasure MixtureProposal::Measure() const {
    return RequireCompatibleConvention().common.measure;
}

std::vector<MixtureProposal::MeasureDiagnostic>
MixtureProposal::MeasureDiagnostics() const {
    return EvaluateConventions().diagnostics;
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
    std::vector<double> bare;
    auto const conventions = RequireCompatibleConvention();
    double g = ComputeDensity(detector, record, conventions, nullptr, &bare);
    if(!std::isfinite(g) || g <= 0)
        throw siren::utilities::WeightCalculationError("Tuning point has no proposal support");
    auto topology = conventions.common.topology;
    auto measure = conventions.common.measure;
    std::vector<std::vector<double>> updates;
    for(auto m : mixtures) {
        if(m != this) {
            auto const local_conventions = m->RequireCompatibleConvention();
            if(local_conventions.common.topology != topology)
                throw siren::utilities::MeasureCompatibilityError("Nested tuning topology mismatch");
            m->ComputeDensity(detector, record, local_conventions, nullptr, &bare);
            auto local = local_conventions.common.measure;
            for(auto & d : bare) d = ConvertPhaseSpaceDensity(d, local, measure, topology, record);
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

    auto const source_conventions = source.RequireCompatibleConvention();
    auto const destination_conventions = destination.RequireCompatibleConvention();
    if (!(source_conventions.common == destination_conventions.common)
            || source_conventions.measures != destination_conventions.measures) {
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

std::vector<std::string> ValidateMixtureDensities(
    MixtureProposal const & mixture,
    std::shared_ptr<siren::utilities::SIREN_random> random,
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    siren::dataclasses::InteractionRecord template_record,
    int samples_per_proposal)
{
    std::vector<std::string> diagnostics;
    for (auto const & diagnostic : mixture.MeasureDiagnostics())
        diagnostics.push_back(diagnostic.message);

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
