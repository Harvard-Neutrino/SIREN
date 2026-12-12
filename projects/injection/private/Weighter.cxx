#include "SIREN/injection/Weighter.h"

#include <iterator>                                              // for ite...
#include <array>                                                  // for array
#include <cassert>                                                // for assert
#include <cstdio>                                                // for snprintf
#include <cmath>                                                  // for exp, isfinite
#include <cstdint>                                                // for uint32_t
#include <initializer_list>                                       // for ini...
#include <iostream>                                               // for ope...
#include <limits>                                                 // for quiet_NaN
#include <set>                                                    // for set
#include <stdexcept>
#include <sstream>
#include <tuple>
#include <cassert>
#include <fstream>
#include <algorithm>
                                             // for out...
#include "SIREN/interactions/CrossSection.h"            // for Cro...
#include "SIREN/interactions/InteractionCollection.h"  // for Cro...
#include "SIREN/dataclasses/InteractionRecord.h"         // for Int...
#include "SIREN/dataclasses/InteractionSignature.h"      // for Int...
#include "SIREN/detector/DetectorModel.h"                   // for Ear...
#include "SIREN/detector/Coordinates.h"
#include "SIREN/distributions/Distributions.h"           // for Inj...
#include "SIREN/geometry/Geometry.h"                     // for Geo...
#include "SIREN/injection/Injector.h"                // for Inj...
#include "SIREN/injection/MixtureProposal.h"
#include "SIREN/injection/PhaseSpaceDensity.h"
#include "SIREN/injection/Process.h"                     // for Phy...
#include "SIREN/math/Vector3D.h"                         // for Vec...
#include "SIREN/utilities/Errors.h"                       // for Con...


#include "SIREN/injection/Injector.h"

#include "SIREN/distributions/primary/PrimaryExternalDistribution.h"
#include "SIREN/distributions/primary/vertex/VertexPositionDistribution.h"

#include "SIREN/interactions/CrossSection.h"
#include "SIREN/interactions/InteractionCollection.h"

#include "SIREN/dataclasses/InteractionSignature.h"

#include <rk/rk.hh>

namespace siren {
namespace injection {

using detector::DetectorPosition;
using detector::DetectorDirection;

//---------------
// class Weighter
//---------------

void Weighter::Initialize() {
    // Idempotent: clear any weighters from a prior Initialize() so this can be
    // called again after LoadWeighter() or after injectors are overwritten.
    primary_process_weighters.clear();
    secondary_process_weighter_maps.clear();
    int i = 0;
    primary_process_weighters.reserve(injectors.size());
    secondary_process_weighter_maps.reserve(injectors.size());
    for(auto const & injector : injectors) {
        if(!primary_physical_process->MatchesHead(injector->GetPrimaryProcess())) {
            std::ostringstream oss;
            oss << "Weighter::Initialize: primary physical process (primary type "
                << primary_physical_process->GetPrimaryType()
                << ") does not match the injector primary process (primary type "
                << injector->GetPrimaryProcess()->GetPrimaryType()
                << ") for injector " << i
                << " [siren-docs: errors#configuration]";
            throw siren::utilities::ConfigurationError(oss.str());
        }
        auto const & mode = primary_physical_process->GetWeightingMode();
        if(mode.compute_interaction_probability || mode.compute_position_probability) {
            auto vertex = injector->FindPrimaryVertexDistribution(injector->GetPrimaryProcess());
            if(std::dynamic_pointer_cast<distributions::PrimaryExternalDistribution>(vertex))
                throw siren::utilities::ConfigurationError(
                    "External point-table vertices require Fixed weighting; use a separate vertex sampler for propagation");
        }
        primary_process_weighters.push_back(std::make_shared<PrimaryProcessWeighter>(PrimaryProcessWeighter(primary_physical_process, injector->GetPrimaryProcess(), detector_model)));
        std::map<siren::dataclasses::ParticleType, std::shared_ptr<SecondaryProcessWeighter>>
            injector_sec_process_weighter_map;
        std::map<siren::dataclasses::ParticleType, std::shared_ptr<siren::injection::SecondaryInjectionProcess>>
            injector_sec_process_map = injector->GetSecondaryProcessMap();
        for(auto const & sec_phys_process : secondary_physical_processes) {
            try{
                std::shared_ptr<siren::injection::SecondaryInjectionProcess> sec_inj_process = injector_sec_process_map.at(sec_phys_process->GetPrimaryType());
                if(!sec_phys_process->MatchesHead(sec_inj_process)) { // make sure cross section collection matches
                    std::ostringstream oss;
                    oss << "Weighter::Initialize: secondary physical process (primary type "
                        << sec_phys_process->GetPrimaryType()
                        << ") does not match the injector secondary process for injector "
                        << i << " [siren-docs: errors#configuration]";
                    throw siren::utilities::ConfigurationError(oss.str());
                }
                injector_sec_process_weighter_map[sec_phys_process->GetPrimaryType()] =
                    std::make_shared<SecondaryProcessWeighter>(
                            SecondaryProcessWeighter(
                                sec_phys_process,
                                sec_inj_process,detector_model
                            )
                    );
            } catch(const std::out_of_range& oor) {
                std::ostringstream oss;
                oss << "Weighter::Initialize: secondary physical process (primary type "
                    << sec_phys_process->GetPrimaryType()
                    << ") has no matching injector secondary process for injector "
                    << i << " (" << oor.what() << ") [siren-docs: errors#configuration]";
                throw siren::utilities::ConfigurationError(oss.str());
            }
        }
        if(injector_sec_process_weighter_map.size() != injector_sec_process_map.size()) {
            std::ostringstream oss;
            oss << "Weighter::Initialize: no one-to-one mapping between injection ("
                << injector_sec_process_map.size() << ") and physical ("
                << injector_sec_process_weighter_map.size()
                << ") secondary processes for injector " << i
                << " [siren-docs: errors#configuration]";
            throw siren::utilities::ConfigurationError(oss.str());
        }
        secondary_process_weighter_maps.push_back(injector_sec_process_weighter_map);
        ++i;
    }
}

// Record the injector's final-state proposal for the record's signature: its
// name and convention, and each of its proposals' densities in their own
// convention and in the weighting convention. Requires
// factors.weighting_convention to be set.
template<typename ProcessPtr>
static void RecordProposalDensities(VertexWeightFactors & factors,
        ProcessPtr const & inj_process,
        std::vector<std::string> const & cancelled_names,
        siren::dataclasses::InteractionRecord const & record,
        std::shared_ptr<siren::detector::DetectorModel> const & detector_model,
        bool evaluate_densities) {
    factors.cancelled = cancelled_names;
    if(!inj_process || !inj_process->HasFinalStateProposal(record.signature))
        return;
    auto proposal = inj_process->GetFinalStateProposal(record.signature);
    factors.proposal_name = proposal->Name();
    factors.proposal_convention = proposal->Convention();
    if(!evaluate_densities) {
        factors.flags.push_back("proposal densities not evaluated (no usable proposal)");
        return;
    }
    // A mixture lists each of its proposals; any other proposal lists itself.
    std::vector<std::shared_ptr<FinalStateProposal>> components{proposal};
    std::vector<double> mixture_weights{1.0};
    if(auto mixture = std::dynamic_pointer_cast<MixtureProposal>(proposal)) {
        components = mixture->Proposals();
        mixture_weights = mixture->Weights();
    }
    siren::dataclasses::PhaseSpaceConvention const & to = factors.weighting_convention;
    factors.proposal_components.emplace();
    for(std::size_t c = 0; c < components.size(); ++c) {
        ProposalComponentDensity component;
        component.name = components[c]->Name();
        component.mixture_weight = mixture_weights[c];
        component.convention = components[c]->Convention();
        component.density = components[c]->Density(detector_model, record);
        if(component.convention.topology == to.topology
           && PhaseSpaceDensityConvertible(to.topology, component.convention.measure, to.measure))
            component.density_in_weighting = ConvertPhaseSpaceDensity(
                component.density, component.convention, to, record);
        factors.proposal_components->push_back(std::move(component));
    }
}

double Weighter::ComputeGenerationProbability(unsigned int idx,
        std::shared_ptr<siren::dataclasses::InteractionTreeDatum> const & datum,
        VertexWeightFactors * factors) const {
    auto evaluate = [&](auto const & weighter) {
        if(!factors)
            return weighter.GenerationProbability(*datum);
        factors->weighting_convention = weighter.WeightingConvention(datum->record);
        return weighter.GenerationProbability(*datum, factors->weighting_convention, factors);
    };
    if(datum->is_root())
        return evaluate(*primary_process_weighters[idx]);
    try {
        return evaluate(*secondary_process_weighter_maps[idx].at(datum->record.signature.primary_type));
    } catch(const std::out_of_range & oor) {
        std::ostringstream oss;
        oss << "Weighter::ComputeGenerationProbability: no secondary process weighter for secondary type "
            << datum->record.signature.primary_type << " in injector " << idx
            << " (" << oor.what() << ") [siren-docs: errors#configuration]";
        throw siren::utilities::ConfigurationError(oss.str());
    }
}

void Weighter::RecordVertexDiagnostics(unsigned int idx,
        std::shared_ptr<siren::dataclasses::InteractionTreeDatum> const & datum,
        VertexWeightFactors & factors, bool evaluate_densities) const {
    if(datum->is_root()) {
        RecordProposalDensities(factors, injectors[idx]->GetPrimaryProcess(),
            primary_process_weighters[idx]->GetCancelledDistributionNames(),
            datum->record, detector_model, evaluate_densities);
    } else {
        RecordProposalDensities(factors,
            injectors[idx]->GetSecondaryProcessMap().at(datum->record.signature.primary_type),
            secondary_process_weighter_maps[idx].at(datum->record.signature.primary_type)
                ->GetCancelledDistributionNames(), datum->record, detector_model, evaluate_densities);
    }
}

double Weighter::ComputePhysicalProbability(unsigned int idx,
        std::shared_ptr<siren::dataclasses::InteractionTreeDatum> const & datum,
        VertexWeightFactors * factors) const {
    auto evaluate = [&](auto const & weighter, auto const & bounds) {
        return weighter.PhysicalProbability(
            bounds, datum->record, weighter.WeightingConvention(datum->record), factors);
    };
    if(datum->is_root())
        return evaluate(*primary_process_weighters[idx],
                        injectors[idx]->PrimaryInjectionBounds(datum->record));
    try {
        auto const & weighter = secondary_process_weighter_maps[idx].at(datum->record.signature.primary_type);
        return evaluate(*weighter, injectors[idx]->SecondaryInjectionBounds(datum->record));
    } catch(const std::out_of_range& oor) {
        std::ostringstream oss;
        oss << "Weighter::ComputePhysicalProbability: no secondary process weighter for secondary type "
            << datum->record.signature.primary_type
            << " in injector " << idx
            << " (" << oor.what() << ") [siren-docs: errors#configuration]";
        throw siren::utilities::ConfigurationError(oss.str());
    }
}

EventWeightBreakdown Weighter::PoolEventWeight(
        siren::dataclasses::InteractionTree const & tree,
        bool with_diagnostics,
        std::string * problem) const {
    // The weight pools every injector i that could have produced the tree:
    //
    //   w = 1 / sum_i [ N_i * prod_d p_gen(i, d) / prod_d p_phys(i, d) ]
    //
    // N_i is injector i's attempt count and d runs over the tree's vertices.
    // An injector with N_i = 0 adds nothing; the weight is undefined if every
    // injector that can produce the tree has N_i = 0.
    // The physical interaction and position probabilities depend on each
    // injector's bounds. The position density's normalization equals the
    // interaction probability, so their product is the unnormalized position
    // density. An injector whose generation density vanishes at some vertex
    // cannot produce the tree and contributes nothing; the weight is undefined
    // only if no injector can produce it.
    EventWeightBreakdown breakdown;
    std::string first_problem;
    auto reject = [&first_problem](std::string const & reason) {
        if(first_problem.empty())
            first_problem = reason;
    };

    if(tree.tree.empty())
        reject("cannot weight an empty or failed event");

    double inv_weight = 0.0;
    bool zero_weight = false;
    bool any_generating = false;
    // First injector that could produce the tree but has made no attempt.
    std::string idle_injector;
    for(unsigned int idx = 0; idx < injectors.size() && !tree.tree.empty(); ++idx) {
        std::string const injector_name = "injector " + std::to_string(idx);
        // N_i is the attempt count of the run that produced the events. An
        // injector that has made no attempt adds nothing to the sum.
        double const attempts = injectors[idx]->InjectionAttempts();
        double generation = 1.0;  // product of the generation densities
        double physical = 1.0;
        std::size_t const first_vertex = breakdown.vertices.size();
        bool zero_generation_density = false;
        bool invalid_generation_density = false;
        for(auto const & datum : tree.tree) {
            VertexWeightFactors factors;
            factors.injector_index = static_cast<int>(idx);
            factors.vertex_pdg = static_cast<int>(datum->record.signature.primary_type);
            double const density = ComputeGenerationProbability(
                idx, datum, with_diagnostics ? &factors : nullptr);
            factors.generation = density;
            if(!datum->is_root())
                factors.depth = static_cast<int>(datum->depth(tree));
            std::ostringstream where;
            where << injector_name << " at depth " << factors.depth
                  << " (pdg " << factors.vertex_pdg << ")";
            if(!std::isfinite(density) || density < 0.0) {
                std::string flag = std::isfinite(density)
                    ? "generation density negative" : "generation density non-finite";
                factors.flags.push_back(flag);
                reject(flag + " for " + where.str() + ": " + std::to_string(density));
                invalid_generation_density = true;
            } else if(density == 0.0) {
                factors.flags.push_back("generation density zero");
                zero_generation_density = true;
            }
            generation *= density;
            breakdown.vertices.push_back(std::move(factors));
        }
        if(!std::isfinite(generation)
           || (generation == 0.0 && !zero_generation_density)) {
            breakdown.vertices.back().flags.push_back("unusable event probabilities");
            reject("unusable generation probability for " + injector_name
                   + ": " + std::to_string(generation));
            invalid_generation_density = true;
        }
        if(attempts == 0 && generation > 0.0 && !invalid_generation_density) {
            if(idle_injector.empty())
                idle_injector = injector_name;
            breakdown.vertices.back().flags.push_back("injector has made no attempts");
        }
        if(generation == 0.0 || invalid_generation_density || attempts == 0) {
            for(std::size_t v = first_vertex; v < breakdown.vertices.size(); ++v) {
                auto & factors = breakdown.vertices[v];
                factors.flags.push_back("physical factors not evaluated (no usable proposal)");
                if(with_diagnostics)
                    RecordVertexDiagnostics(idx, tree.tree[v - first_vertex], factors, false);
            }
            continue;
        }
        any_generating = true;
        std::size_t vertex = first_vertex;
        for(auto const & datum : tree.tree) {
            auto & factors = breakdown.vertices[vertex++];
            double const density = ComputePhysicalProbability(
                idx, datum, with_diagnostics ? &factors : nullptr);
            factors.physical = density;
            if(with_diagnostics)
                RecordVertexDiagnostics(idx, datum, factors);
            std::ostringstream where;
            where << injector_name << " at depth " << factors.depth
                  << " (pdg " << factors.vertex_pdg << ")";
            if(!std::isfinite(density) || density < 0.0) {
                std::string flag = std::isfinite(density)
                    ? "physical density negative" : "physical density non-finite";
                factors.flags.push_back(flag);
                reject(flag + " for " + where.str() + ": " + std::to_string(density));
            } else if(density == 0.0) {
                factors.flags.push_back("outside physical support (weight 0)");
            }
            physical *= density;
        }
        std::ostringstream values;
        values << ": generation_probability=" << generation
               << ", physical_probability=" << physical;
        if(!std::isfinite(physical)) {
            breakdown.vertices.back().flags.push_back("unusable event probabilities");
            reject("unusable probabilities for " + injector_name + values.str());
            continue;
        }
        if(physical == 0.0) {
            zero_weight = true;
            continue;
        }
        inv_weight += attempts * generation / physical;
        if(!std::isfinite(inv_weight)) {
            breakdown.vertices.back().flags.push_back("inverse weight overflow");
            reject("inverse weight overflow at " + injector_name + values.str());
        }
    }
    if(!tree.tree.empty() && !any_generating) {
        if(!idle_injector.empty()) {
            reject(idle_injector + " has made no attempts, so the weight has no normalization");
        } else {
            if(!breakdown.vertices.empty())
                breakdown.vertices.back().flags.push_back("no injector can produce this event");
            reject("no injector can produce this event");
        }
    }

    double weight = zero_weight ? 0.0 : 1.0 / inv_weight;
    if(first_problem.empty() && (!std::isfinite(weight) || weight < 0.0)) {
        breakdown.vertices.back().flags.push_back("unusable event weight");
        reject("unusable event weight " + std::to_string(weight)
               + " from inverse weight " + std::to_string(inv_weight));
    }
    breakdown.total = first_problem.empty()
        ? weight : std::numeric_limits<double>::quiet_NaN();
    if(problem)
        *problem = first_problem;
    return breakdown;
}

// ---- Printouts of the weight breakdown ----

static std::string Number(double value) {
    char text[32];
    std::snprintf(text, sizeof(text), "%.6g", value);
    return text;
}

static std::string ConventionText(siren::dataclasses::PhaseSpaceConvention const & convention) {
    return siren::dataclasses::PhaseSpaceTopologyName(convention.topology) + ", "
        + siren::dataclasses::PhaseSpaceMeasureName(convention.measure);
}

// Print rows as left-aligned columns, each as wide as its longest cell.
static void PrintTable(std::ostream & out, std::vector<std::vector<std::string>> const & rows) {
    std::vector<std::size_t> widths;
    for(auto const & row : rows) {
        widths.resize(std::max(widths.size(), row.size()), 0);
        for(std::size_t c = 0; c < row.size(); ++c)
            widths[c] = std::max(widths[c], row[c].size());
    }
    for(auto const & row : rows) {
        std::string line = "     ";
        for(std::size_t c = 0; c < row.size(); ++c)
            line += " " + row[c] + std::string(widths[c] - row[c].size() + 2, ' ');
        out << line.substr(0, line.find_last_not_of(' ') + 1) << "\n";
    }
}

static void PrintTerms(std::ostream & out, std::vector<WeightTerm> const & terms) {
    std::vector<std::vector<std::string>> rows;
    for(WeightTerm const & term : terms) {
        rows.push_back({
            term.name,
            term.value ? Number(*term.value) : "not evaluated",
            !term.value ? "" : term.unit.empty() ? "[unit not declared]" : term.unit,
            term.note});
    }
    PrintTable(out, rows);
}

std::string VertexWeightFactors::Print() const {
    std::string const weighting_unit =
        siren::dataclasses::PhaseSpaceDensityUnit(weighting_convention.measure);
    std::ostringstream out;
    out << "Vertex at depth " << depth << ": particle " << vertex_pdg
        << ", injector " << injector_index << "\n";
    out << "  weighting convention: " << ConventionText(weighting_convention) << "\n";
    out << "  final-state densities below are " << weighting_unit << "\n";

    out << "\n  generation = " << (generation ? Number(*generation) : "not evaluated")
        << "   product of:\n";
    PrintTerms(out, generation_terms);
    out << "\n  physical = " << (physical ? Number(*physical) : "not evaluated");
    if(!physical_terms.empty()) out << "   product of:";
    out << "\n";
    PrintTerms(out, physical_terms);

    if(!proposal_name.empty()) {
        out << "\n  final-state proposal: " << proposal_name << " ("
            << ConventionText(proposal_convention) << ")\n";
        if(!proposal_components) {
            out << "      densities not evaluated\n";
        } else {
            std::vector<std::vector<std::string>> rows{
                {"mixture weight", "proposal", "density in its own convention", "in the weighting convention"}};
            for(ProposalComponentDensity const & c : *proposal_components) {
                rows.push_back({
                    Number(c.mixture_weight),
                    c.name,
                    Number(c.density) + " "
                        + siren::dataclasses::PhaseSpaceDensityUnit(c.convention.measure),
                    c.density_in_weighting
                        ? Number(*c.density_in_weighting) + " " + weighting_unit
                        : "no conversion"});
            }
            PrintTable(out, rows);
        }
    }
    if(!cancelled.empty()) {
        out << "\n  equal on both sides, left out of both:\n";
        for(std::string const & name : cancelled) out << "      " << name << "\n";
    }
    if(!flags.empty()) {
        out << "\n  notes:\n";
        for(std::string const & flag : flags) out << "      " << flag << "\n";
    }
    return out.str();
}

std::string EventWeightBreakdown::Print() const {
    std::ostringstream out;
    out << "Event weight = " << Number(total)
        << "   (1 / sum over injectors of attempts * generation / physical)\n";
    for(VertexWeightFactors const & vertex : vertices)
        out << "\n" << vertex.Print();
    return out.str();
}

double Weighter::EventWeight(siren::dataclasses::InteractionTree const & tree) const {
    std::string problem;
    EventWeightBreakdown breakdown = PoolEventWeight(tree, false, &problem);
    if(!problem.empty()) {
        throw siren::utilities::WeightCalculationError(
            "Weighter::EventWeight: " + problem + " [siren-docs: errors#weight-calc]");
    }
    return breakdown.total;
}

EventWeightBreakdown Weighter::EventWeightWithBreakdown(
        siren::dataclasses::InteractionTree const & tree) const {
    return PoolEventWeight(tree, true, nullptr);
}

std::vector<std::shared_ptr<Injector>> const & Weighter::GetInjectors() const {
    return injectors;
}

std::shared_ptr<siren::detector::DetectorModel> Weighter::GetDetectorModel() const {
    return detector_model;
}

std::shared_ptr<siren::injection::PhysicalProcess> Weighter::GetPrimaryPhysicalProcess() const {
    return primary_physical_process;
}

std::vector<std::shared_ptr<siren::injection::PhysicalProcess>> const & Weighter::GetSecondaryPhysicalProcesses() const {
    return secondary_physical_processes;
}

std::vector<double> Weighter::GetInteractionProbabilities(siren::dataclasses::InteractionTree const & tree, int i_inj) const {
    if(i_inj < 0 || static_cast<size_t>(i_inj) >= injectors.size()) {
        throw std::out_of_range("i_inj index out of range in GetInteractionProbabilities");
    }

    std::vector<double> int_probs;
    for(auto const & datum : tree.tree) {
        std::tuple<siren::math::Vector3D, siren::math::Vector3D> bounds;
        if(datum->is_root()) {
            bounds = injectors[i_inj]->PrimaryInjectionBounds(datum->record);
            int_probs.push_back(primary_process_weighters[i_inj]->InteractionProbability(bounds, datum->record));
        }
        else {
            try {
                bounds = injectors[i_inj]->SecondaryInjectionBounds(datum->record);
                int_probs.push_back(secondary_process_weighter_maps[i_inj].at(datum->record.signature.primary_type)->InteractionProbability(bounds, datum->record));
            } catch(const std::out_of_range& oor) {
                std::ostringstream oss;
                oss << "Weighter::GetInteractionProbabilities: no secondary process weighter for secondary type "
                    << datum->record.signature.primary_type
                    << " in injector " << i_inj
                    << " (" << oor.what() << ") [siren-docs: errors#configuration]";
                throw siren::utilities::ConfigurationError(oss.str());
            }
        }
    }
    return int_probs;
}

std::vector<double> Weighter::GetSurvivalProbabilities(siren::dataclasses::InteractionTree const & tree, int i_inj) const {
    if(i_inj < 0 || static_cast<size_t>(i_inj) >= injectors.size()) {
        throw std::out_of_range("i_inj index out of range in GetSurvivalProbabilities");
    }

    std::vector<double> survival_probs;
    for(auto const & datum : tree.tree) {
        std::tuple<siren::math::Vector3D, siren::math::Vector3D> bounds;
        if(datum->is_root()) {
            std::get<0>(bounds) = datum->record.primary_initial_position;
            std::get<1>(bounds) = std::get<0>(injectors[i_inj]->PrimaryInjectionBounds(datum->record));
            survival_probs.push_back(primary_process_weighters[i_inj]->SurvivalProbability(bounds, datum->record));
        }
        else {
            try {
                std::get<0>(bounds) = datum->record.primary_initial_position;
                std::get<1>(bounds) = std::get<0>(injectors[i_inj]->SecondaryInjectionBounds(datum->record));
                survival_probs.push_back(secondary_process_weighter_maps[i_inj].at(datum->record.signature.primary_type)->SurvivalProbability(bounds, datum->record));
            } catch(const std::out_of_range& oor) {
                std::ostringstream oss;
                oss << "Weighter::GetSurvivalProbabilities: no secondary process weighter for secondary type "
                    << datum->record.signature.primary_type
                    << " in injector " << i_inj
                    << " (" << oor.what() << ") [siren-docs: errors#configuration]";
                throw siren::utilities::ConfigurationError(oss.str());
            }
        }
    }
    return survival_probs;
}

namespace {
// Header word marking a version-stamped weighter archive; headerless archives
// begin directly with the Injectors payload.
constexpr std::uint32_t kWeighterArchiveMagic = 0x53575447; // "SWGT"
} // anonymous namespace

void Weighter::SaveWeighter(std::string const & filename) const {
    std::string const path = filename + ".siren_weighter";
    std::ofstream os(path, std::ios::binary);
    if(!os) {
        throw std::runtime_error(
            "Failed to open weighter archive '" + path + "' for writing");
    }
    ::cereal::BinaryOutputArchive archive(os);
    std::uint32_t magic = kWeighterArchiveMagic;
    // ::cereal::detail::Version<Weighter> is what CEREAL_CLASS_VERSION registered,
    // so the header version can never drift from the class version.
    std::uint32_t version = ::cereal::detail::Version<Weighter>::version;
    archive(magic, version);
    this->save(archive, version);
}

void Weighter::LoadWeighter(std::string const & filename) {
    std::string const path = filename + ".siren_weighter";
    // A missing file otherwise surfaces as a cryptic cereal stream error; name it.
    {
        std::ifstream is(path, std::ios::binary);
        if(!is) {
            throw std::runtime_error(
                "Failed to load weighter archive '" + path + "': cannot open file");
        }
    }
    {
        std::ifstream is(path, std::ios::binary);
        ::cereal::BinaryInputArchive archive(is);
        std::uint32_t magic = 0;
        try {
            archive(magic);
        } catch(...) {
            // Too short to hold a magic word; fall through to the headerless path.
            magic = 0;
        }
        if(magic == kWeighterArchiveMagic) {
            try {
                std::uint32_t version = 0;
                archive(version);
                Weighter temp;
                temp.load(archive, version);
                temp.Initialize();
                *this = std::move(temp);
            } catch(std::exception const & e) {
                throw std::runtime_error(
                    "Failed to load weighter archive '" + path + "': " + e.what());
            }
            return;
        }
    }
    // Headerless (legacy version-0) archive: the first word was the Injectors
    // payload, not a magic word. Reparse the whole stream from the start as the
    // version-0 schema, again into a temporary.
    try {
        std::ifstream is(path, std::ios::binary);
        ::cereal::BinaryInputArchive archive(is);
        Weighter temp;
        temp.load(archive, 0);
        temp.Initialize();
        *this = std::move(temp);
    } catch(std::exception const & e) {
        throw std::runtime_error(
            "Failed to load weighter archive '" + path
            + "': not a headered archive, and reading it as version 0 failed: " + e.what());
    }
}

Weighter::Weighter(std::vector<std::shared_ptr<Injector>> injectors, std::shared_ptr<siren::detector::DetectorModel> detector_model, std::shared_ptr<siren::injection::PhysicalProcess> primary_physical_process, std::vector<std::shared_ptr<siren::injection::PhysicalProcess>> secondary_physical_processes)
    : injectors(injectors)
      , detector_model(detector_model)
      , primary_physical_process(primary_physical_process)
      , secondary_physical_processes(secondary_physical_processes)
{
    Initialize();
}

Weighter::Weighter(std::vector<std::shared_ptr<Injector>> injectors, std::shared_ptr<siren::detector::DetectorModel> detector_model, std::shared_ptr<siren::injection::PhysicalProcess> primary_physical_process)
    : injectors(injectors)
      , detector_model(detector_model)
      , primary_physical_process(primary_physical_process)
      , secondary_physical_processes(std::vector<std::shared_ptr<siren::injection::PhysicalProcess>>())
{
    Initialize();
}

Weighter::Weighter(std::vector<std::shared_ptr<Injector>> _injectors, std::string filename) {
    LoadWeighter(filename);
    if(_injectors.size() > 0) {
        // overwrite the serialized injectors if the user have provided any
        injectors = _injectors;
    }
    Initialize();
}

} // namespace injection
} // namespace siren
