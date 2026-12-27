#include "SIREN/injection/Injector.h"

#include <array>
#include <cmath>
#include <string>
#include <algorithm>
#include <fstream>
#include <iostream>
#include <random>
#include <sstream>

#include <rk/rk.hh>

#include "SIREN/interactions/CrossSection.h"
#include "SIREN/interactions/DarkNewsCrossSection.h"
#include "SIREN/interactions/InteractionCollection.h"
#include "SIREN/interactions/Decay.h"
#include "SIREN/dataclasses/DecaySignature.h"
#include "SIREN/dataclasses/InteractionSignature.h"
#include "SIREN/dataclasses/Particle.h"
#include "SIREN/detector/DetectorModel.h"
#include "SIREN/detector/MaterialModel.h"
#include "SIREN/detector/Path.h"
#include "SIREN/detector/Coordinates.h"
#include "SIREN/distributions/Distributions.h"
#include "SIREN/distributions/primary/PrimaryExternalDistribution.h"
#include "SIREN/distributions/primary/vertex/DecayRangeFunction.h"
#include "SIREN/distributions/primary/vertex/VertexPositionDistribution.h"
#include "SIREN/distributions/secondary/vertex/SecondaryVertexPositionDistribution.h"
#include "SIREN/geometry/Geometry.h"
#include "SIREN/injection/Process.h"
#include "SIREN/injection/FinalStateProbability.h"
#include "InteractionCandidates.h"
#include "SIREN/math/Vector3D.h"
#include "SIREN/utilities/Constants.h"
#include "SIREN/utilities/Errors.h"
#include "SIREN/utilities/Random.h"
#include "SIREN/utilities/Unit.h"

namespace siren {
namespace injection {

using detector::DetectorPosition;
using detector::DetectorDirection;

RunPlan RunPlan::Events(unsigned int events, unsigned int max_attempts) {
    if(events == 0 or max_attempts < events)
        throw std::invalid_argument("RunPlan::Events: needs 0 < events <= max_attempts, got events="
            + std::to_string(events) + ", max_attempts=" + std::to_string(max_attempts));
    RunPlan plan(max_attempts);
    plan.kind = RunPlan::Kind::Events;
    plan.events = events;
    return plan;
}

//---------------
// class Injector
//---------------

Injector::Injector() {}

std::uint64_t RunNumber::NewID() {
    // Zero is kept for trees that no injector made.
    std::random_device device;
    std::uint64_t id = 0;
    while(id == 0)
        id = (std::uint64_t(device()) << 32) | std::uint64_t(device());
    return id;
}

void Injector::RenewRunID() {
    if(progress_.attempts != 0)
        throw std::logic_error("Injector::RenewRunID: the run has made attempts; reset it first");
    run_number_ = RunNumber();
}

bool Injector::Finished() const {
    if(progress_.attempts >= plan_.attempt_limit)
        return true;
    return plan_.CountsEvents() and progress_.events >= plan_.events;
}

std::vector<std::string> Injector::UnstatedUnits() const {
    std::vector<std::string> unstated;
    auto add = [&unstated](std::string const & name) {
        if(std::find(unstated.begin(), unstated.end(), name) == unstated.end())
            unstated.push_back(name);
    };
    auto add_density = [&add](siren::distributions::WeightableDistribution const & distribution) {
        std::string const unit = distribution.DensityUnit();
        if(unit.empty())
            add(distribution.Name());
        else
            siren::utilities::RequireStandardUnit(unit, "The density of " + distribution.Name());
    };
    auto add_interactions = [&add](std::shared_ptr<siren::interactions::InteractionCollection> const & interactions) {
        if(!interactions)
            return;
        for(std::string const & name : interactions->UnstatedUnits())
            add(name);
    };

    if(primary_process) {
        for(auto const & distribution : primary_process->GetPrimaryInjectionDistributions())
            add_density(*distribution);
        add_interactions(primary_process->GetInteractions());
    }
    for(auto const & process : secondary_processes) {
        for(auto const & distribution : process->GetSecondaryInjectionDistributions())
            add_density(*distribution);
        add_interactions(process->GetInteractions());
    }
    return unstated;
}

unsigned int Injector::TotalAttempts() const {
    if(not plan_.CountsEvents())
        return plan_.attempt_limit;
    if(not Finished())
        throw std::runtime_error("Injector::TotalAttempts: the run of " + std::to_string(plan_.events)
            + " events is not complete (" + std::to_string(progress_.events) + " events in "
            + std::to_string(progress_.attempts) + " attempts), so the number of attempts that"
            " divides its weights is not known yet");
    return progress_.attempts;
}

void Injector::MarkWeighted() const {
    if(not plan_.CountsEvents() or Finished())
        run_record_.weighted = true;
}

void Injector::MarkSaved() const {
    if(not plan_.CountsEvents() or Finished())
        run_record_.saved = true;
}

bool Injector::ClaimUnfinishedRunWarning(bool saving) const {
    if(plan_.CountsEvents() or Finished())
        return false;
    if(saving and progress_.attempts == 0)
        return false;
    if(run_record_.unfinished_warned.load(std::memory_order_relaxed))
        return false;
    return not run_record_.unfinished_warned.exchange(true);
}

std::string Injector::UnfinishedRunWarning() const {
    std::string const planned = std::to_string(plan_.attempt_limit);
    return "the run is a plan of " + planned + " attempts and has made "
        + std::to_string(progress_.attempts) + "; its weights divide by " + planned
        + ", so events of a run that stops here are weighted as if all " + planned
        + " attempts had been made";
}

void Injector::Reset(RunPlan const & plan, bool warn) {
    if(warn and not RunRecorded())
        std::cerr << "SIREN Injector::Reset: the run that ends made " << progress_.attempts
                  << " attempts and was neither saved nor weighted, so the number of attempts"
                     " that divides the weights of its events is lost" << std::endl;
    plan_ = plan;
    progress_ = RunProgress();
    run_number_.index += 1;
    run_record_ = RunRecord();
    unregistered_secondary_count_ = 0;
    failure_ledger_.Clear();
    last_failure_message_.clear();
    last_failed_tree_ = siren::dataclasses::InteractionTree();
}

Injector::Injector(
        RunPlan plan,
        std::string filename,
        std::shared_ptr<siren::utilities::SIREN_random> random) :
    plan_(plan),
    random(random)
{
    LoadInjector(filename);
}

Injector::Injector(
        RunPlan plan,
        std::shared_ptr<siren::detector::DetectorModel> detector_model,
        std::shared_ptr<siren::utilities::SIREN_random> random) :
    plan_(plan),
    random(random),
    detector_model(detector_model)
{}

Injector::Injector(
        RunPlan plan,
        std::shared_ptr<siren::detector::DetectorModel> detector_model,
        std::shared_ptr<injection::PrimaryInjectionProcess> primary_process,
        std::shared_ptr<siren::utilities::SIREN_random> random) :
    plan_(plan),
    random(random),
    detector_model(detector_model)
{
    SetPrimaryProcess(primary_process);
}

Injector::Injector(
        RunPlan plan,
        std::shared_ptr<siren::detector::DetectorModel> detector_model,
        std::shared_ptr<injection::PrimaryInjectionProcess> primary_process,
        std::vector<std::shared_ptr<injection::SecondaryInjectionProcess>> secondary_processes,
        std::shared_ptr<siren::utilities::SIREN_random> random) :
    plan_(plan),
    random(random),
    detector_model(detector_model)
{
    SetPrimaryProcess(primary_process);
    for(auto secondary_process : secondary_processes) {
        AddSecondaryProcess(secondary_process);
    }
}


std::shared_ptr<distributions::VertexPositionDistribution> Injector::FindPrimaryVertexDistribution(std::shared_ptr<siren::injection::PrimaryInjectionProcess> process) {
    std::shared_ptr<distributions::VertexPositionDistribution> vertex_distribution;
    std::shared_ptr<distributions::VertexPositionDistribution> initial_position_only;
    bool has_external_origin = false;
    for(auto distribution : process->GetPrimaryInjectionDistributions()) {
        std::set<distributions::DistributionVariable> variables = distribution->ProvidedVariables();
        std::shared_ptr<distributions::VertexPositionDistribution> position_distribution =
            std::dynamic_pointer_cast<distributions::VertexPositionDistribution>(distribution);
        if(variables.count(distributions::DistributionVariable::InteractionVertex)) {
            if(!position_distribution) {
                throw siren::utilities::AddProcessFailure(
                    "Distribution " + distribution->Name()
                    + " provides InteractionVertex but cannot provide injection bounds");
            }
            vertex_distribution = position_distribution;
        } else if(position_distribution && variables.count(distributions::DistributionVariable::InitialPosition)) {
            if(std::dynamic_pointer_cast<distributions::PrimaryExternalDistribution>(position_distribution))
                has_external_origin = true;
            else
                initial_position_only = position_distribution;
        }
    }
    if(vertex_distribution)
        return vertex_distribution;
    if(initial_position_only)
        return initial_position_only;
    if(has_external_origin)
        throw siren::utilities::ConfigurationError(
            "An initial-position-only external table requires a separate vertex sampler");
    throw(siren::utilities::AddProcessFailure("No primary vertex distribution specified!"));
}

std::shared_ptr<distributions::SecondaryVertexPositionDistribution> Injector::FindSecondaryVertexDistribution(std::shared_ptr<siren::injection::SecondaryInjectionProcess> process) {
    for(std::shared_ptr<distributions::SecondaryInjectionDistribution> distribution : process->GetSecondaryInjectionDistributions()) {
        distributions::SecondaryVertexPositionDistribution * raw_ptr = dynamic_cast<distributions::SecondaryVertexPositionDistribution*>(distribution.get());
        if(raw_ptr)
            return std::dynamic_pointer_cast<distributions::SecondaryVertexPositionDistribution>(distribution);
    }
    throw(siren::utilities::AddProcessFailure("No secondary vertex distribution specified!"));
}

void Injector::SetPrimaryProcess(std::shared_ptr<siren::injection::PrimaryInjectionProcess> primary) {
    if(!primary) throw siren::utilities::AddProcessFailure("Primary process cannot be null");
    std::shared_ptr<distributions::VertexPositionDistribution> vtx_dist = FindPrimaryVertexDistribution(primary);
    primary_process = primary;
    primary_position_distribution = vtx_dist;
}

void Injector::AddSecondaryProcess(std::shared_ptr<siren::injection::SecondaryInjectionProcess> secondary) {
    if(!secondary) throw siren::utilities::AddProcessFailure("Secondary process cannot be null");
    if(secondary_process_map.count(secondary->GetPrimaryType()))
        throw siren::utilities::AddProcessFailure("Duplicate secondary particle type");
    std::shared_ptr<distributions::SecondaryVertexPositionDistribution> vtx_dist = FindSecondaryVertexDistribution(secondary);
    secondary_processes.push_back(secondary);
    secondary_position_distributions.push_back(vtx_dist);
    secondary_process_map.insert({secondary->GetPrimaryType(), secondary});
    secondary_position_distribution_map.insert({secondary->GetPrimaryType(), vtx_dist});
}

void Injector::SetSecondaryProcesses(std::vector<std::shared_ptr<siren::injection::SecondaryInjectionProcess>> secondaries) {
    Injector candidate(*this);
    candidate.secondary_processes.clear();
    candidate.secondary_position_distributions.clear();
    candidate.secondary_process_map.clear();
    candidate.secondary_position_distribution_map.clear();
    for(auto const & secondary : secondaries) candidate.AddSecondaryProcess(secondary);
    secondary_processes.swap(candidate.secondary_processes);
    secondary_position_distributions.swap(candidate.secondary_position_distributions);
    secondary_process_map.swap(candidate.secondary_process_map);
    secondary_position_distribution_map.swap(candidate.secondary_position_distribution_map);
}

siren::dataclasses::InteractionRecord Injector::NewRecord() const {
    siren::dataclasses::InteractionRecord record;
    record.signature.primary_type = primary_process->GetPrimaryType();
    return record;
}

void Injector::SetRandom(std::shared_ptr<siren::utilities::SIREN_random> random) {
    this->random = random;
}

std::shared_ptr<siren::utilities::SIREN_random> Injector::GetRandom() const {
    return random;
}

std::shared_ptr<siren::interactions::Interaction> Injector::SelectCandidate(
    siren::dataclasses::InteractionRecord & record,
    InjectionProcess const & process) const
{
    std::shared_ptr<siren::interactions::InteractionCollection> interactions = process.GetInteractions();
    if(!interactions) {
        throw siren::utilities::ConfigurationError(
            "Injector: the process has no InteractionCollection, so no "
            "interaction candidate can be selected "
            "[siren-docs: errors#configuration]");
    }
    // Make sure the particle has interacted
    if(std::isnan(record.interaction_vertex[0]) ||
            std::isnan(record.interaction_vertex[1]) ||
            std::isnan(record.interaction_vertex[2])) {
        throw(siren::utilities::InjectionFailure("No particle interaction!"));
    }

    // Sum of the candidates' interaction densities [1/cm; no unit for a parent
    // at rest].
    double total_interaction_density = 0.0;
    bool no_target_material = false;
    std::vector<detail::InteractionCandidate> candidates =
        detail::EnumerateInteractionCandidates(
            detector_model, interactions, record, &process, &no_target_material);
    std::vector<double> cumulative_interaction_density;
    cumulative_interaction_density.reserve(candidates.size());
    for (detail::InteractionCandidate const & candidate : candidates) {
        total_interaction_density += candidate.interaction_density;
        cumulative_interaction_density.push_back(total_interaction_density);
    }

    if (!std::isfinite(total_interaction_density))
        throw siren::utilities::ConfigurationError("Total interaction density is not finite");
    if(total_interaction_density == 0 && no_target_material)
        throw(siren::utilities::InjectionFailure(
            siren::utilities::FailureReason::NoTargetsOnPath,
            "No target material for this primary at the vertex!"));
    if(total_interaction_density == 0)
        throw(siren::utilities::InjectionFailure(
            siren::utilities::FailureReason::KinematicallyForbidden,
            "No valid interactions for this event!"));

    double r = random->Uniform(0, total_interaction_density);
    std::size_t index = 0;
    for(; (index + 1 < cumulative_interaction_density.size())
            && (r > cumulative_interaction_density[index]); ++index) {}
    detail::InteractionCandidate const & selected = candidates[index];
    record.signature = selected.signature;
    record.target_mass = selected.target_mass;
    return selected.interaction;
}

namespace {

[[noreturn]] void ThrowUnknownInteraction() {
    throw siren::utilities::ConfigurationError(
        "Injector: selected interaction is neither a CrossSection nor a "
        "Decay [siren-docs: errors#configuration]");
}

double SampleSelectedTime(
    std::shared_ptr<siren::interactions::Interaction> const & selected_interaction,
    siren::dataclasses::CrossSectionDistributionRecord const & record,
    std::shared_ptr<siren::utilities::SIREN_random> const & random)
{
    if (auto decay = std::dynamic_pointer_cast<siren::interactions::Decay>(
            selected_interaction))
        return decay->SampleDecayTime(record, random);
    if (auto cross_section =
            std::dynamic_pointer_cast<siren::interactions::CrossSection>(
                selected_interaction))
        return cross_section->SampleInteractionTime(record, random);
    ThrowUnknownInteraction();
}

void PrepareRecordForProposal(
    siren::dataclasses::InteractionRecord & record,
    std::shared_ptr<siren::interactions::Interaction> selected_interaction)
{
    std::vector<double> secondary_masses;
    std::vector<double> secondary_helicities;
    if (auto decay = std::dynamic_pointer_cast<siren::interactions::Decay>(
            selected_interaction)) {
        secondary_masses = decay->SecondaryMasses(
            record.signature.secondary_types);
        secondary_helicities = decay->SecondaryHelicities(record);
    } else if (auto cross_section =
            std::dynamic_pointer_cast<siren::interactions::CrossSection>(
                selected_interaction)) {
        secondary_masses = cross_section->SecondaryMassesForRecord(record);
        secondary_helicities = cross_section->SecondaryHelicities(record);
    } else {
        ThrowUnknownInteraction();
    }

    size_t n_secondaries = record.signature.secondary_types.size();
    if (secondary_masses.size() != n_secondaries) {
        throw siren::utilities::ConfigurationError(
            "Injector: SecondaryMasses returned " + std::to_string(secondary_masses.size())
            + " masses for " + std::to_string(n_secondaries) + " secondaries "
            "[siren-docs: errors#configuration]");
    }
    if (secondary_helicities.size() != n_secondaries) {
        secondary_helicities.assign(n_secondaries, 0.0);
    }

    record.secondary_masses = secondary_masses;
    record.secondary_helicities = secondary_helicities;
    record.secondary_ids.resize(n_secondaries);
    for (auto & id : record.secondary_ids) {
        id = siren::dataclasses::ParticleID::GenerateID();
    }
    record.secondary_momenta.assign(n_secondaries, {0.0, 0.0, 0.0, 0.0});
    record.secondary_times.assign(n_secondaries, record.interaction_time);
}

void ApplySelectedInteractionTime(
    siren::dataclasses::InteractionRecord & record,
    std::shared_ptr<siren::interactions::Interaction> selected_interaction,
    std::shared_ptr<siren::utilities::SIREN_random> random)
{
    siren::dataclasses::CrossSectionDistributionRecord xsec_record(record);
    record.interaction_time = SampleSelectedTime(selected_interaction, xsec_record, random);
    record.secondary_times.assign(
        record.signature.secondary_types.size(), record.interaction_time);
}

} // anonymous namespace

void Injector::SampleFinalStateFromModel(
    siren::dataclasses::InteractionRecord & record,
    std::shared_ptr<siren::interactions::Interaction> selected_interaction) const
{
    if(!selected_interaction) {
        throw siren::utilities::ConfigurationError(
            "Injector: no selected interaction is available for final-state "
            "sampling "
            "[siren-docs: errors#configuration]");
    }
    siren::dataclasses::CrossSectionDistributionRecord xsec_record(record);
    if (auto decay = std::dynamic_pointer_cast<siren::interactions::Decay>(
            selected_interaction)) {
        decay->SampleFinalState(xsec_record, random);
    } else if (auto cross_section =
            std::dynamic_pointer_cast<siren::interactions::CrossSection>(
                selected_interaction)) {
        cross_section->SampleFinalState(xsec_record, random);
    } else {
        ThrowUnknownInteraction();
    }
    // The selected interaction may change the vertex time (the position is
    // fixed); Finalize passes it to the daughters.
    double proposed_time = SampleSelectedTime(selected_interaction, xsec_record, random);
    if (proposed_time != xsec_record.GetInteractionTime()) {
        xsec_record.SetInteractionTime(proposed_time);
    }
    xsec_record.Finalize(record);
}

void Injector::SampleProcessFinalState(
    siren::dataclasses::InteractionRecord & record,
    InjectionProcess const & process) const
{
    std::shared_ptr<siren::interactions::Interaction> selected_interaction =
        SelectCandidate(record, process);
    auto proposal = process.GetFinalStateProposal(record.signature);
    if (proposal) {
        PrepareRecordForProposal(record, selected_interaction);
        proposal->Sample(random, detector_model, record);
        ApplySelectedInteractionTime(record, selected_interaction, random);
    } else {
        SampleFinalStateFromModel(record, selected_interaction);
    }
}

// Function to sample secondary processes
//
// Modifies an InteractionRecord with the new event
siren::dataclasses::InteractionRecord Injector::SampleSecondaryProcess(siren::dataclasses::SecondaryDistributionRecord & secondary_record) const {
    std::shared_ptr<siren::injection::SecondaryInjectionProcess> secondary_process = secondary_process_map.at(secondary_record.type);
    std::vector<std::shared_ptr<siren::distributions::SecondaryInjectionDistribution>> secondary_distributions = secondary_process->GetSecondaryInjectionDistributions();

    for(auto & distribution : secondary_distributions) {
        distribution->Sample(random, detector_model, secondary_process->GetInteractions(), secondary_record);
    }
    siren::dataclasses::InteractionRecord record;
    secondary_record.Finalize(record);
    SampleProcessFinalState(record, *secondary_process);
    return record;
}

siren::dataclasses::InteractionTree Injector::GenerateEvent() {
    if(Finished()) {
        throw(std::runtime_error("Injector::GenerateEvent: the run is complete; Reset starts a new run"));
    }
    progress_.attempts += 1;
    siren::dataclasses::InteractionRecord record;
    // Initial Process
    try {
        siren::dataclasses::PrimaryDistributionRecord primary_record(primary_process->GetPrimaryType());
        for(auto & distribution : primary_process->GetPrimaryInjectionDistributions()) {
            distribution->Sample(random, detector_model, primary_process->GetInteractions(), primary_record);
        }
        primary_record.Finalize(record);
        SampleProcessFinalState(record, *primary_process);
    } catch(siren::utilities::InjectionFailure const & e) {
        progress_.failures += 1;
        int primary_pdg = static_cast<int>(primary_process->GetPrimaryType());
        failure_ledger_.Record(0, primary_pdg, e.reason(), e.what());
        last_failure_message_ = e.what();
        // A vertex distribution can fail before Finalize sets the signature;
        // the primary type is set here so that the partial tree names it.
        if(record.signature.primary_type == siren::dataclasses::ParticleType::unknown) {
            record.signature.primary_type = primary_process->GetPrimaryType();
        }
        siren::dataclasses::InteractionTree partial_tree;
        partial_tree.add_entry(record);
        last_failed_tree_ = std::move(partial_tree);
        return siren::dataclasses::InteractionTree();
    }
    siren::dataclasses::InteractionTree tree;
    std::shared_ptr<siren::dataclasses::InteractionTreeDatum> parent = tree.add_entry(record);

    // Secondary Processes
    std::deque<std::tuple<std::shared_ptr<siren::dataclasses::InteractionTreeDatum>, std::shared_ptr<siren::dataclasses::SecondaryDistributionRecord>>> secondaries;
    std::function<void(std::shared_ptr<siren::dataclasses::InteractionTreeDatum>)> add_secondaries = [&](std::shared_ptr<siren::dataclasses::InteractionTreeDatum> parent) {
        for(size_t i=0; i<parent->record.signature.secondary_types.size(); ++i) {
            siren::dataclasses::ParticleType const & type = parent->record.signature.secondary_types[i];
            std::map<siren::dataclasses::ParticleType, std::shared_ptr<siren::injection::SecondaryInjectionProcess>>::iterator it = secondary_process_map.find(type);
            if(it == secondary_process_map.end()) {
                unregistered_secondary_count_ += 1;
                continue;
            }
            if(secondary_expansion_ ? secondary_expansion_->ShouldStop(tree, parent, i)
                    : (!stopping_condition || stopping_condition(tree, parent, i))) {
                continue;
            }
            secondaries.emplace_back(
                parent,
                std::make_shared<siren::dataclasses::SecondaryDistributionRecord>(parent->record, i)
            );
        }
    };

    add_secondaries(parent);
    while(secondaries.size() > 0) {
        for(int i = secondaries.size() - 1; i >= 0; --i) {
            std::shared_ptr<siren::dataclasses::InteractionTreeDatum> parent = std::get<0>(secondaries[i]);
            std::shared_ptr<siren::dataclasses::SecondaryDistributionRecord> secondary_dist = std::get<1>(secondaries[i]);
            secondaries.erase(secondaries.begin() + i);

            int current_secondary_pdg = static_cast<int>(secondary_dist->type);
            try {
                siren::dataclasses::InteractionRecord secondary_record = SampleSecondaryProcess(*secondary_dist);
                std::shared_ptr<siren::dataclasses::InteractionTreeDatum> secondary_datum = tree.add_entry(secondary_record, parent);
                // Daughter record is authoritative for its production time; keep the
                // parent's secondary_times slot in sync (single write point, after the
                // daughter override is finalized).
                size_t sidx = secondary_dist->GetSecondaryIndex();
                if(sidx < parent->record.secondary_times.size())
                    parent->record.secondary_times[sidx] = secondary_record.primary_initial_time;
                add_secondaries(secondary_datum);
            } catch(siren::utilities::InjectionFailure const & e) {
                progress_.failures += 1;
                int secondary_depth = static_cast<int>(parent->depth(tree)) + 1;
                int parent_or_primary_pdg = static_cast<int>(parent->record.signature.primary_type);
                // The ledger keeps only the first message of each kind, so build the
                // message only for the first failure of a kind.
                std::string message;
                if(!failure_ledger_.Contains(secondary_depth, parent_or_primary_pdg, e.reason()))
                    message = std::string(e.what()) + " (secondary pdg " + std::to_string(current_secondary_pdg) + ")";
                failure_ledger_.Record(secondary_depth, parent_or_primary_pdg, e.reason(), message);
                last_failure_message_ = e.what();
                last_failed_tree_ = std::move(tree);
                return siren::dataclasses::InteractionTree();
            }
        }
    }
    tree.header.event_number = progress_.events;
    tree.header.run_id = run_number_.id;
    tree.header.run_index = run_number_.index;
    tree.header.provenance["generator"] = "SIREN";
    progress_.events += 1;
    return tree;
}

double Injector::SecondaryGenerationProbability(std::shared_ptr<siren::dataclasses::InteractionTreeDatum> const & datum) const {
    return SecondaryGenerationProbability(datum, secondary_process_map.at(datum->record.signature.primary_type));
}

double Injector::SecondaryGenerationProbability(std::shared_ptr<siren::dataclasses::InteractionTreeDatum> const & datum,
        std::shared_ptr<siren::injection::SecondaryInjectionProcess> process) const {
    double probability = 1.0;
    for(auto const & dist : process->GetSecondaryInjectionDistributions()) {
        double prob = dist->GenerationProbability(detector_model, process->GetInteractions(), datum->record);
        probability *= prob;
    }
    probability *= GenerationSignatureAndFinalStateProbability(
        detector_model, *process, datum->record,
        GenerationFinalStateConvention(*process, datum->record));
    return probability;
}

double Injector::GenerationProbability(siren::dataclasses::InteractionTree const & tree) const {
    double probability = 1.0;
    std::vector<std::shared_ptr<siren::dataclasses::InteractionTreeDatum>>::const_iterator it = tree.tree.cbegin();
    while(it != tree.tree.cend()) {
        if((*it)->is_root()) probability *= GenerationProbability((*it));
        else probability *= SecondaryGenerationProbability((*it));
        ++it;
    }
    return probability;
}

double Injector::GenerationProbability(std::shared_ptr<siren::dataclasses::InteractionTreeDatum> const & datum,
        std::shared_ptr<siren::injection::PrimaryInjectionProcess> process) const {
    return GenerationProbability(datum->record, process);
}

double Injector::GenerationProbability(siren::dataclasses::InteractionRecord const & record,
        std::shared_ptr<siren::injection::PrimaryInjectionProcess> process) const {
    double probability = 1.0;
    if(!process) {
        process = primary_process;
        probability *= TotalAttempts();
    }
    for(auto const & dist : process->GetPrimaryInjectionDistributions()) {
        double prob = dist->GenerationProbability(detector_model, process->GetInteractions(), record);
        probability *= prob;
    }
    probability *= GenerationSignatureAndFinalStateProbability(
        detector_model, *process, record,
        GenerationFinalStateConvention(*process, record));
    return probability;
}

// TODO: do we need to save secondary process variables here?
std::set<std::vector<std::string>> Injector::DensityVariables() const {
    std::set<std::vector<std::string>> variable_sets;
    std::vector<std::string> variables;
    for(auto const & dist : primary_process->GetPrimaryInjectionDistributions()) {
        std::vector<std::string> new_variables = dist->DensityVariables();
        variables.reserve(variables.size() + new_variables.size());
        variables.insert(variables.end(), new_variables.begin(), new_variables.end());
    }
    std::vector<std::shared_ptr<siren::interactions::CrossSection>> xs_vec = primary_process->GetInteractions()->GetCrossSections();
    for(auto const & xs : xs_vec) {
        std::vector<std::string> new_variables = xs->DensityVariables();
        std::vector<std::string> variable_list;
        variable_list.reserve(variables.size() + new_variables.size());
        variable_list.insert(variable_list.end(), variables.begin(), variables.end());
        variable_list.insert(variable_list.end(), new_variables.begin(), new_variables.end());
        variable_sets.insert(variable_list);
    }
    return variable_sets;
}

std::string Injector::Name() const {
    return("Injector");
}

std::tuple<siren::math::Vector3D, siren::math::Vector3D> Injector::PrimaryInjectionBounds(siren::dataclasses::InteractionRecord const & interaction) const {
    if(!primary_position_distribution) {
        return std::tuple<siren::math::Vector3D, siren::math::Vector3D>(siren::math::Vector3D(0, 0, 0), siren::math::Vector3D(0, 0, 0));
    }
    return primary_position_distribution->InjectionBounds(detector_model, primary_process->GetInteractions(), interaction);
}

// Assumes there is a secondary process and position distribuiton for the provided particle type
std::tuple<siren::math::Vector3D, siren::math::Vector3D> Injector::SecondaryInjectionBounds(siren::dataclasses::InteractionRecord const & record) const {
    return secondary_position_distribution_map.at(record.signature.primary_type)->InjectionBounds(detector_model, secondary_process_map.at(record.signature.primary_type)->GetInteractions(), record);
}

std::vector<std::shared_ptr<siren::distributions::PrimaryInjectionDistribution>> Injector::GetPrimaryInjectionDistributions() const {
    return primary_process->GetPrimaryInjectionDistributions();
}

std::shared_ptr<siren::detector::DetectorModel> Injector::GetDetectorModel() const {
    return detector_model;
}

void Injector::SetDetectorModel(std::shared_ptr<siren::detector::DetectorModel> detector_model) {
    this->detector_model = detector_model;
}

std::shared_ptr<siren::interactions::InteractionCollection> Injector::GetInteractions() const {
    return primary_process->GetInteractions();
}

unsigned int Injector::UnregisteredSecondaryCount() const {
    return unregistered_secondary_count_;
}

std::string Injector::GetLastFailureMessage() const {
    return last_failure_message_;
}

siren::dataclasses::InteractionTree const & Injector::GetLastFailedTree() const {
    return last_failed_tree_;
}

FailureLedger const & Injector::GetFailureLedger() const {
    return failure_ledger_;
}

namespace {
// A headered injector archive starts with this word and the class version. A
// version-0 archive has no header and begins with EventsToInject.
constexpr std::uint32_t kInjectorArchiveMagic = 0x53494E4A; // "SINJ"
} // anonymous namespace

void Injector::SaveInjector(std::string const & filename) const {
    if (stopping_condition)
        throw std::runtime_error("Injector archives cannot preserve a stopping-condition callback");
    std::ofstream os(filename, std::ios::binary);
    if(!os) {
        throw std::runtime_error(
            "Failed to open injector archive '" + filename + "' for writing");
    }
    if(ClaimUnfinishedRunWarning(true))
        std::cerr << "SIREN Injector::SaveInjector: " << UnfinishedRunWarning() << std::endl;
    ::cereal::BinaryOutputArchive archive(os);
    std::uint32_t magic = kInjectorArchiveMagic;
    std::uint32_t version = ::cereal::detail::Version<Injector>::version;
    archive(magic, version);
    this->save(archive, version);
    MarkSaved();
}

void Injector::LoadInjector(std::string const & filename) {
    {
        std::ifstream is(filename, std::ios::binary);
        if(!is) {
            throw std::runtime_error(
                "Failed to load injector archive '" + filename + "': cannot open file");
        }
    }
    auto preserved_random = random;
    auto preserved_stopping_condition = stopping_condition;
    auto preserved_expansion = secondary_expansion_;
    auto next_revision = stopping_condition_revision_ + 1;
    {
        std::ifstream is(filename, std::ios::binary);
        ::cereal::BinaryInputArchive archive(is);
        std::uint32_t magic = 0;
        try {
            archive(magic);
        } catch(...) {
            // Too short for the header word: read it as version 0 below.
            magic = 0;
        }
        if(magic == kInjectorArchiveMagic) {
            try {
                std::uint32_t version = 0;
                archive(version);
                Injector temp;
                temp.load(archive, version);
                if(version < 2) {
                    temp.stopping_condition = preserved_stopping_condition;
                    temp.secondary_expansion_ = preserved_expansion;
                }
                temp.stopping_condition_revision_ = next_revision;
                *this = std::move(temp);
            } catch(std::exception const & e) {
                throw std::runtime_error(
                    "Failed to load injector archive '" + filename
                    + "': the headered parse failed: " + e.what());
            }
            if(!random) random = preserved_random;
            return;
        }
    }
    // Version 0: read the stream again from the start.
    try {
        std::ifstream is(filename, std::ios::binary);
        ::cereal::BinaryInputArchive archive(is);
        Injector temp;
        temp.load(archive, 0);
        temp.stopping_condition = preserved_stopping_condition;
        temp.secondary_expansion_ = preserved_expansion;
        temp.stopping_condition_revision_ = next_revision;
        *this = std::move(temp);
    } catch(std::exception const & e) {
        throw std::runtime_error(
            "Failed to load injector archive '" + filename
            + "': not a headered archive and the headerless version-0 parse "
              "failed: " + e.what());
    }
    random = preserved_random;
    stopping_condition = preserved_stopping_condition;
}

} // namespace injection
} // namespace siren
