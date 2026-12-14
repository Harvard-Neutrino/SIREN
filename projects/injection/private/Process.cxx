#include "SIREN/injection/Process.h"

#include "SIREN/utilities/Errors.h"

#include <algorithm>
#include <sstream>
#include <string>
#include <tuple>

#include "SIREN/interactions/CrossSection.h"
#include "SIREN/interactions/Decay.h"

namespace siren {
namespace injection {

Process::Process(siren::dataclasses::ParticleType _primary_type, std::shared_ptr<interactions::InteractionCollection> _interactions) : primary_type(_primary_type), interactions(_interactions) {}

Process::Process(Process const & other) : primary_type(other.primary_type), interactions(other.interactions) {}

Process::Process(Process && other) : primary_type(other.primary_type), interactions(other.interactions) {}

Process & Process::operator=(Process const & other) {
    primary_type = other.primary_type;
    interactions = other.interactions;
    return *this;
}

Process & Process::operator=(Process && other) {
    primary_type = other.primary_type;
    interactions = other.interactions;
    return *this;
}

void Process::SetInteractions(std::shared_ptr<interactions::InteractionCollection> _interactions) {
    interactions = _interactions;
    primary_type = interactions->GetPrimaryType();
}

std::shared_ptr<interactions::InteractionCollection> Process::GetInteractions() const {
    return interactions;
}

void Process::SetPrimaryType(siren::dataclasses::ParticleType _primary_type) {
    primary_type = _primary_type;
    if(interactions)
        interactions->SetPrimaryType(_primary_type);
}

siren::dataclasses::ParticleType Process::GetPrimaryType() const {
    return primary_type;
}

bool Process::operator==(Process const & other) const {
    return std::tie(
        primary_type,
        interactions)
        ==
        std::tie(
        other.primary_type,
        other.interactions);
}

bool Process::MatchesHead(std::shared_ptr<Process> const & other) const {
    return primary_type==other->primary_type;
}

PhysicalProcess::PhysicalProcess(siren::dataclasses::ParticleType _primary_type, std::shared_ptr<interactions::InteractionCollection> _interactions) : Process(_primary_type, _interactions) {};

PhysicalProcess::PhysicalProcess(PhysicalProcess const & other) : Process(other), physical_distributions(other.physical_distributions), weighting_mode_(other.weighting_mode_) {};

PhysicalProcess::PhysicalProcess(PhysicalProcess && other) : Process(other), physical_distributions(std::move(other.physical_distributions)), weighting_mode_(other.weighting_mode_) {};

PhysicalProcess & PhysicalProcess::operator=(PhysicalProcess const & other) {
    Process::operator=(other);
    physical_distributions = other.physical_distributions;
    weighting_mode_ = other.weighting_mode_;
    return *this;
};

PhysicalProcess & PhysicalProcess::operator=(PhysicalProcess && other) {
    Process::operator=(other);
    physical_distributions = std::move(other.physical_distributions);
    weighting_mode_ = other.weighting_mode_;
    return *this;
};

void PhysicalProcess::AddPhysicalDistribution(std::shared_ptr<distributions::WeightableDistribution> dist) {
    for(auto _dist: physical_distributions) {
        if((*_dist) == (*dist))
            throw std::runtime_error("Cannot add duplicate WeightableDistributions");
    }
    physical_distributions.push_back(dist);
}

std::vector<std::shared_ptr<distributions::WeightableDistribution>> const & PhysicalProcess::GetPhysicalDistributions() const {
    return physical_distributions;
}

void PhysicalProcess::SetPhysicalDistributions(std::vector<std::shared_ptr<distributions::WeightableDistribution>> const & distributions) {
    for(std::vector<std::shared_ptr<distributions::WeightableDistribution>>::const_iterator it_1 = distributions.begin(); it_1 != distributions.end(); ++it_1) {
        for(std::vector<std::shared_ptr<distributions::WeightableDistribution>>::const_iterator it_2 = it_1 + 1; it_2 != distributions.end(); ++it_2) {
            if((*it_1) == (*it_2))
                throw std::runtime_error("Cannot add duplicate WeightableDistributions");
        }
    }
    physical_distributions = distributions;
}

InjectionProcess::InjectionProcess(siren::dataclasses::ParticleType _primary_type, std::shared_ptr<interactions::InteractionCollection> _interactions) : PhysicalProcess(_primary_type, _interactions) {};

void InjectionProcess::SetFinalStateProposal(
    siren::dataclasses::InteractionSignature const & sig,
    std::shared_ptr<FinalStateProposal> proposal)
{
    if (!proposal) {
        final_state_proposals_.erase(sig);
        return;
    }
    final_state_proposals_[sig] = proposal;
}

std::shared_ptr<FinalStateProposal> InjectionProcess::GetFinalStateProposal(
    siren::dataclasses::InteractionSignature const & sig) const
{
    auto it = final_state_proposals_.find(sig);
    if (it != final_state_proposals_.end()) return it->second;
    return nullptr;
}

bool InjectionProcess::HasFinalStateProposal(
    siren::dataclasses::InteractionSignature const & sig) const
{
    return GetFinalStateProposal(sig) != nullptr;
}

void InjectionProcess::SetGeneratedSignatures(
    std::optional<std::vector<siren::dataclasses::InteractionSignature>> signatures)
{
    if (signatures) CheckSignatureList(*signatures, "generated");
    generated_signatures_ = std::move(signatures);
    skipped_signatures_.clear();
}

void InjectionProcess::SetSkippedSignatures(
    std::vector<siren::dataclasses::InteractionSignature> signatures)
{
    CheckSignatureList(signatures, "skipped");
    skipped_signatures_ = std::move(signatures);
    generated_signatures_.reset();
}

bool InjectionProcess::GeneratesSignature(
    siren::dataclasses::InteractionSignature const & signature) const
{
    auto listed = [&](std::vector<siren::dataclasses::InteractionSignature> const & list) {
        return std::find(list.begin(), list.end(), signature) != list.end();
    };
    if (generated_signatures_) return listed(*generated_signatures_);
    return !listed(skipped_signatures_);
}

void InjectionProcess::ValidateGeneratedSignatures() const {
    if (generated_signatures_) CheckSignatureList(*generated_signatures_, "generated");
    else CheckSignatureList(skipped_signatures_, "skipped");
}

void InjectionProcess::CheckSignatureList(
    std::vector<siren::dataclasses::InteractionSignature> const & signatures,
    std::string const & kind) const
{
    using siren::utilities::ConfigurationError;
    char const * const docs = " [siren-docs: errors#configuration]";
    if (signatures.empty()) {
        if (kind == "generated")
            throw ConfigurationError(std::string("The list of generated signatures is empty; use None to generate all signatures") + docs);
        return;
    }
    auto interactions = GetInteractions();
    // Without interaction models there is nothing to check the list against.
    if (!interactions) return;

    // Compare the list with the signatures that the models of this process
    // have for its primary. in_a_model[i] is true if a model has signatures[i].
    // a_model_has_others is true if a model has a signature that is not listed.
    std::vector<bool> in_a_model(signatures.size(), false);
    bool a_model_has_others = false;
    auto compare = [&](std::vector<siren::dataclasses::InteractionSignature> const & model_signatures) {
        for (auto const & signature : model_signatures) {
            bool listed = false;
            for (size_t i = 0; i < signatures.size(); ++i) {
                if (signatures[i] == signature) {
                    in_a_model[i] = true;
                    listed = true;
                }
            }
            if (!listed) a_model_has_others = true;
        }
    };
    for (auto const & decay : interactions->GetDecays())
        compare(decay->GetPossibleSignaturesFromParent(GetPrimaryType()));
    for (auto const & [target, cross_sections] : interactions->GetCrossSectionsByTarget())
        for (auto const & cross_section : cross_sections)
            compare(cross_section->GetPossibleSignaturesFromParents(GetPrimaryType(), target));

    for (size_t i = 0; i < signatures.size(); ++i) {
        auto const first = signatures.begin();
        bool const named_before = std::find(first, first + i, signatures[i]) != first + i;
        if (in_a_model[i] && !named_before) continue;
        std::ostringstream text;
        if (!in_a_model[i])
            text << "The " << kind << " signature " << signatures[i]
                 << " belongs to no interaction model of this process" << docs;
        else
            text << "The list of " << kind << " signatures names " << signatures[i] << " twice" << docs;
        throw ConfigurationError(text.str());
    }
    // Only a skipped list can leave nothing to generate. A generated list that
    // passed the checks above names at least one signature of a model.
    if (kind == "skipped" && !a_model_has_others)
        throw ConfigurationError(std::string("The skipped signatures leave nothing to generate") + docs);
}

PrimaryInjectionProcess::PrimaryInjectionProcess(siren::dataclasses::ParticleType _primary_type, std::shared_ptr<interactions::InteractionCollection> _interactions) : InjectionProcess(_primary_type, _interactions) {};

PrimaryInjectionProcess::PrimaryInjectionProcess(PrimaryInjectionProcess const & other) : InjectionProcess(other), primary_injection_distributions(other.primary_injection_distributions) {};

PrimaryInjectionProcess::PrimaryInjectionProcess(PrimaryInjectionProcess && other) : InjectionProcess(other), primary_injection_distributions(other.primary_injection_distributions) {};

PrimaryInjectionProcess & PrimaryInjectionProcess::operator=(PrimaryInjectionProcess const & other) {
    InjectionProcess::operator=(other);
    primary_injection_distributions = other.primary_injection_distributions;
    return *this;
};

PrimaryInjectionProcess & PrimaryInjectionProcess::operator=(PrimaryInjectionProcess && other) {
    InjectionProcess::operator=(other);
    primary_injection_distributions = other.primary_injection_distributions;
    return *this;
};

void PrimaryInjectionProcess::AddPhysicalDistribution(std::shared_ptr<distributions::WeightableDistribution> dist) {
    throw std::runtime_error("Cannot add a physical distribution to an PrimaryInjectionProcess");
}
void PrimaryInjectionProcess::AddPrimaryInjectionDistribution(std::shared_ptr<distributions::PrimaryInjectionDistribution> dist) {
    for(auto _dist: primary_injection_distributions) {
        if((*_dist) == (*dist))
            throw std::runtime_error("Cannot add duplicate PrimaryInjectionDistributions");
    }
    primary_injection_distributions.push_back(dist);
    physical_distributions.push_back(std::static_pointer_cast<distributions::WeightableDistribution>(dist));
}

void PrimaryInjectionProcess::SetPrimaryInjectionDistributions(std::vector<std::shared_ptr<distributions::PrimaryInjectionDistribution>> const & distributions) {
    for(std::vector<std::shared_ptr<distributions::PrimaryInjectionDistribution>>::const_iterator it_1 = distributions.begin(); it_1 != distributions.end(); ++it_1) {
        for(std::vector<std::shared_ptr<distributions::PrimaryInjectionDistribution>>::const_iterator it_2 = it_1 + 1; it_2 != distributions.end(); ++it_2) {
            if((*it_1) == (*it_2))
                throw std::runtime_error("Cannot add duplicate PrimaryInjectionDistributions");
        }
    }
    primary_injection_distributions = distributions;
    physical_distributions.clear();
    for(auto dist: primary_injection_distributions) {
        physical_distributions.push_back(std::static_pointer_cast<distributions::WeightableDistribution>(dist));
    }
}

std::vector<std::shared_ptr<distributions::PrimaryInjectionDistribution>> const & PrimaryInjectionProcess::GetPrimaryInjectionDistributions() const {
    return primary_injection_distributions;
}

/////////////////////////////////////////////

SecondaryInjectionProcess::SecondaryInjectionProcess(siren::dataclasses::ParticleType _primary_type, std::shared_ptr<interactions::InteractionCollection> _interactions) : InjectionProcess(_primary_type, _interactions) {};

SecondaryInjectionProcess::SecondaryInjectionProcess(SecondaryInjectionProcess const & other) : InjectionProcess(other), secondary_injection_distributions(other.secondary_injection_distributions) {};

SecondaryInjectionProcess::SecondaryInjectionProcess(SecondaryInjectionProcess && other) : InjectionProcess(other), secondary_injection_distributions(other.secondary_injection_distributions) {};

SecondaryInjectionProcess & SecondaryInjectionProcess::operator=(SecondaryInjectionProcess const & other) {
    InjectionProcess::operator=(other);
    secondary_injection_distributions = other.secondary_injection_distributions;
    return *this;
};

SecondaryInjectionProcess & SecondaryInjectionProcess::operator=(SecondaryInjectionProcess && other) {
    InjectionProcess::operator=(other);
    secondary_injection_distributions = other.secondary_injection_distributions;
    return *this;
};

void SecondaryInjectionProcess::SetSecondaryType(siren::dataclasses::ParticleType _primary_type) {
    SetPrimaryType(_primary_type);
}

siren::dataclasses::ParticleType SecondaryInjectionProcess::GetSecondaryType() const {
    return GetPrimaryType();
}

void SecondaryInjectionProcess::AddPhysicalDistribution(std::shared_ptr<distributions::WeightableDistribution> dist) {
    throw std::runtime_error("Cannot add a physical distribution to an SecondaryInjectionProcess");
}

void SecondaryInjectionProcess::AddSecondaryInjectionDistribution(std::shared_ptr<distributions::SecondaryInjectionDistribution> dist) {
    for(auto _dist: secondary_injection_distributions) {
        if((*_dist) == (*dist))
            throw std::runtime_error("Cannot add duplicate SecondaryInjectionDistributions");
    }
    physical_distributions.push_back(std::static_pointer_cast<distributions::WeightableDistribution>(dist));
    secondary_injection_distributions.push_back(dist);
}

void SecondaryInjectionProcess::SetSecondaryInjectionDistributions(std::vector<std::shared_ptr<distributions::SecondaryInjectionDistribution>> const & distributions) {
    for(std::vector<std::shared_ptr<distributions::SecondaryInjectionDistribution>>::const_iterator it_1 = distributions.begin(); it_1 != distributions.end(); ++it_1) {
        for(std::vector<std::shared_ptr<distributions::SecondaryInjectionDistribution>>::const_iterator it_2 = it_1 + 1; it_2 != distributions.end(); ++it_2) {
            if((*it_1) == (*it_2))
                throw std::runtime_error("Cannot add duplicate SecondaryInjectionDistributions");
        }
    }
    secondary_injection_distributions = distributions;
    physical_distributions.clear();
    for(auto dist: secondary_injection_distributions) {
        physical_distributions.push_back(std::static_pointer_cast<distributions::WeightableDistribution>(dist));
    }
}

std::vector<std::shared_ptr<distributions::SecondaryInjectionDistribution>> const & SecondaryInjectionProcess::GetSecondaryInjectionDistributions() const {
    return secondary_injection_distributions;
}

} // namespace injection
} // namespace siren
