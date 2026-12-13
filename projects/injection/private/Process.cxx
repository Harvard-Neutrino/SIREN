#include "SIREN/injection/Process.h"

#include "SIREN/utilities/Errors.h"

#include <algorithm>
#include <set>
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
    std::swap(generated_signatures_, signatures);
    try {
        ValidateSignatureSelection();
    } catch(...) {
        std::swap(generated_signatures_, signatures);
        throw;
    }
}

void InjectionProcess::SetSkippedSignatures(
    std::vector<siren::dataclasses::InteractionSignature> signatures)
{
    std::swap(skipped_signatures_, signatures);
    try {
        ValidateSignatureSelection();
    } catch(...) {
        std::swap(skipped_signatures_, signatures);
        throw;
    }
}

bool InjectionProcess::GeneratesSignature(
    siren::dataclasses::InteractionSignature const & signature) const
{
    auto listed = [&](std::vector<siren::dataclasses::InteractionSignature> const & list) {
        return std::find(list.begin(), list.end(), signature) != list.end();
    };
    if (generated_signatures_ && !listed(*generated_signatures_)) return false;
    return !listed(skipped_signatures_);
}

void InjectionProcess::ValidateSignatureSelection() const {
    using siren::utilities::ConfigurationError;
    if (!generated_signatures_ && skipped_signatures_.empty()) return;
    if (generated_signatures_ && generated_signatures_->empty())
        throw ConfigurationError("The list of generated signatures is empty; use None to generate all signatures");
    auto interactions = GetInteractions();
    // Without interaction models there is nothing to check the lists against.
    if (!interactions) return;

    // Every signature that a model of this process has for its primary.
    std::set<siren::dataclasses::InteractionSignature> available;
    for (auto const & decay : interactions->GetDecays())
        for (auto const & signature : decay->GetPossibleSignaturesFromParent(GetPrimaryType()))
            available.insert(signature);
    for (auto const & [target, cross_sections] : interactions->GetCrossSectionsByTarget())
        for (auto const & cross_section : cross_sections)
            for (auto const & signature : cross_section->GetPossibleSignaturesFromParents(GetPrimaryType(), target))
                available.insert(signature);

    auto check = [&](std::vector<siren::dataclasses::InteractionSignature> const & list, std::string const & name) {
        std::set<siren::dataclasses::InteractionSignature> seen;
        for (auto const & signature : list) {
            if (!available.count(signature))
                throw ConfigurationError("The list of " + name + " signatures names a signature that no interaction model of this process has");
            if (!seen.insert(signature).second)
                throw ConfigurationError("The list of " + name + " signatures names a signature twice");
        }
    };
    if (generated_signatures_) check(*generated_signatures_, "generated");
    check(skipped_signatures_, "skipped");
    if (generated_signatures_)
        for (auto const & signature : skipped_signatures_)
            if (std::find(generated_signatures_->begin(), generated_signatures_->end(), signature) != generated_signatures_->end())
                throw ConfigurationError("A signature is in both the generated and the skipped list");
    if (std::none_of(available.begin(), available.end(),
            [&](siren::dataclasses::InteractionSignature const & s) { return GeneratesSignature(s); }))
        throw ConfigurationError("The generated and skipped signatures leave no signature to generate");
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
