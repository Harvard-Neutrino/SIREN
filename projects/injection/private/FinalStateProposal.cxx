#include "SIREN/injection/FinalStateProposal.h"
#include "SIREN/injection/PhaseSpaceDensity.h"

#include "SIREN/dataclasses/InteractionRecord.h"
#include "SIREN/utilities/Random.h"
#include "SIREN/utilities/Errors.h"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <sstream>
#include <typeinfo>

namespace siren {
namespace injection {

using MType = PhaseSpaceMeasure::Type;

namespace {

int MeasurePriority(PhaseSpaceMeasure const & m) {
    switch (m.type) {
        case MType::SolidAngleRest:  return 0;
        case MType::Recursive2Body:  return 0;
        case MType::MandelstamQ2Phi:  return 1;
        case MType::FixedMassYPhi:    return 2;
        case MType::MandelstamQ2YPhi: return 3;
        case MType::BjorkenXYPhi:     return 4;
        case MType::MandelstamQ2:     return 5;
        case MType::FixedMassY:       return 6;
        case MType::MandelstamQ2Y:    return 7;
        case MType::BjorkenXY:        return 8;
        case MType::HelicityAngles:   return 9;
        case MType::DalitzPair:       return 10;
        case MType::SolidAngleLab:    return 11;
        case MType::CosThetaRest:    return 12;
        case MType::Unspecified:     return 13;
    }
    return 12;
}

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
    // Nested proposals can be reassigned through shared ownership. Reject
    // recursive mixtures before invoking any sampler or density.
    thread_local std::vector<MixtureProposal const *> active;
    if (std::find(active.begin(), active.end(), this) != active.end()) {
        throw siren::utilities::ConfigurationError("A mixture proposal contains itself");
    }
    active.push_back(this);
    struct PopActive {
        std::vector<MixtureProposal const *> & stack;
        ~PopActive() { stack.pop_back(); }
    } pop{active};

    // Read the proposal conventions once. Their backing models may change, and
    // sampling/density use the conventions observed for the current operation.
    ConventionEvaluation result;
    result.measures.reserve(proposals_.size());
    for (std::size_t i = 0; i < proposals_.size(); ++i) {
        auto const * proposal = proposals_[i].get();
        if (!proposal) {
            throw siren::utilities::ConfigurationError("Null final-state proposal");
        }
        PhaseSpaceConvention convention;
        if (typeid(*proposal) == typeid(NestedMixtureProposal)) {
            auto const & nested = static_cast<NestedMixtureProposal const &>(*proposal);
            if (!nested.mixture) {
                throw siren::utilities::ConfigurationError(
                    "Nested mixture proposal has no mixture");
            }
            convention = nested.mixture->CommonConvention();
        } else {
            convention = {proposal->Topology(), proposal->Measure()};
        }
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
    if (std::all_of(measures.begin(), measures.end(),
                    [&](auto const & measure) { return measure == measures.front(); })) {
        return result;
    }

    bool found_viable = false;
    int best_count = -1;
    int best_priority = 100;
    bool has_specified = std::any_of(
        measures.begin(), measures.end(),
        [](PhaseSpaceMeasure const & measure) {
            return measure.type != MType::Unspecified;
        });
    for (auto const & candidate : measures) {
        if (has_specified && candidate.type == MType::Unspecified) continue;
        bool viable = std::all_of(
            measures.begin(), measures.end(),
            [&](PhaseSpaceMeasure const & source) {
                return PhaseSpaceDensityConvertible(
                    result.common.topology, source, candidate);
            });
        if (found_viable && !viable) continue;
        if (!found_viable && viable) {
            found_viable = true;
            best_count = -1;
            best_priority = 100;
        }
        int count = static_cast<int>(std::count(
            measures.begin(), measures.end(), candidate));
        int priority = MeasurePriority(candidate);
        if (count > best_count ||
            (count == best_count && priority < best_priority)) {
            result.common.measure = candidate;
            best_count = count;
            best_priority = priority;
        }
    }

    for (std::size_t i = 0; i < proposals_.size(); ++i) {
        if (measures[i] == result.common.measure) continue;
        std::ostringstream diagnostic;
        MeasureDiagnostic::Severity severity;
        if (!PhaseSpaceDensityConvertible(
                result.common.topology, measures[i], result.common.measure)) {
            diagnostic << "Measure incompatibility: proposal " << i
                       << " (" << proposals_[i]->Name() << ") uses "
                       << PhaseSpaceMeasureName(measures[i])
                       << " which is not convertible to "
                       << PhaseSpaceMeasureName(result.common.measure)
                       << " within "
                       << PhaseSpaceTopologyName(result.common.topology)
                       << " topology [siren-docs: errors#measure-compat]";
            severity = MeasureDiagnostic::Severity::Fatal;
        } else {
            diagnostic << "Proposal " << i << " (" << proposals_[i]->Name()
                       << ") uses " << PhaseSpaceMeasureName(measures[i])
                       << "; will auto-convert to "
                       << PhaseSpaceMeasureName(result.common.measure);
            severity = MeasureDiagnostic::Severity::Info;
        }
        result.diagnostics.push_back({severity, diagnostic.str()});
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

int MixtureProposal::Sample(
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
    return selected;
}

double MixtureProposal::ComputeDensity(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    siren::dataclasses::InteractionRecord const & record,
    ConventionEvaluation const & conventions,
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
            d, conventions.measures[i], conventions.common.measure,
            conventions.common.topology, record);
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

double MixtureProposal::DensityIn(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    siren::dataclasses::InteractionRecord const & record,
    PhaseSpaceMeasure const & measure) const
{
    auto conventions = RequireCompatibleConvention();
    double density = ComputeDensity(detector_model, record, conventions);
    return ConvertPhaseSpaceDensity(
        density, conventions.common.measure, measure,
        conventions.common.topology, record);
}

double MixtureProposal::DensityIn(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    siren::dataclasses::InteractionRecord const & record,
    PhaseSpaceConvention const & convention) const
{
    auto conventions = RequireCompatibleConvention();
    if (conventions.common.topology != convention.topology) {
        std::ostringstream oss;
        oss << "Phase-space topology "
            << PhaseSpaceTopologyName(conventions.common.topology)
            << " does not match the requested density convention "
            << PhaseSpaceTopologyName(convention.topology)
            << " [siren-docs: errors#measure-compat]";
        throw siren::utilities::MeasureCompatibilityError(oss.str());
    }
    double density = ComputeDensity(detector_model, record, conventions);
    return ConvertPhaseSpaceDensity(
        density, conventions.common.measure, convention.measure,
        convention.topology, record);
}

std::vector<double> MixtureProposal::DensityBreakdown(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    siren::dataclasses::InteractionRecord const & record) const
{
    std::vector<double> weighted;
    ComputeDensity(detector_model, record, RequireCompatibleConvention(), &weighted);
    return weighted;
}

PhaseSpaceTopology MixtureProposal::CommonTopology() const {
    return CommonConvention().topology;
}

PhaseSpaceMeasure MixtureProposal::CommonMeasure() const {
    return CommonConvention().measure;
}

PhaseSpaceConvention MixtureProposal::CommonConvention() const {
    return RequireCompatibleConvention().common;
}

std::vector<MixtureProposal::MeasureDiagnostic>
MixtureProposal::MeasureDiagnostics() const {
    return EvaluateConventions().diagnostics;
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
    auto convention = mixture.CommonConvention();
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

void NestedMixtureProposal::Sample(
    std::shared_ptr<siren::utilities::SIREN_random> random,
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    siren::dataclasses::InteractionRecord & record) const
{
    if (!mixture) {
        throw std::runtime_error("NestedMixtureProposal has no inner mixture");
    }
    mixture->Sample(random, detector_model, record);
}

double NestedMixtureProposal::Density(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    siren::dataclasses::InteractionRecord const & record) const
{
    if (!mixture) return 0.0;
    return mixture->Density(detector_model, record);
}

std::string NestedMixtureProposal::Name() const {
    return label;
}

PhaseSpaceTopology NestedMixtureProposal::Topology() const {
    if (!mixture) return PhaseSpaceTopology::Unspecified;
    return mixture->CommonTopology();
}

PhaseSpaceMeasure NestedMixtureProposal::Measure() const {
    if (!mixture) return PhaseSpaceMeasure::Unspecified();
    return mixture->CommonMeasure();
}

} // namespace injection
} // namespace siren
