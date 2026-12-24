#include "SIREN/interactions/InteractionCollection.h"

#include <cmath>
#include <sstream>
#include <algorithm>
#include "SIREN/utilities/Errors.h"
#include "SIREN/utilities/Unit.h"

#include <map>                                                // for map
#include <set>                                                // for operator==
#include <tuple>                                              // for tie
#include <limits>                                             // for numeric...
#include <vector>                                             // for vector
#include <utility>                                            // for pair

#include "SIREN/interactions/Interaction.h"          // for Interaction
#include "SIREN/interactions/CrossSection.h"        // for CrossSe...
#include "SIREN/interactions/Decay.h"               // for Decay
#include "SIREN/dataclasses/InteractionRecord.h"     // for Interac...
#include "SIREN/dataclasses/InteractionSignature.h"  // for Interac...
#include "SIREN/dataclasses/Particle.h"              // for Particle
#include "SIREN/dataclasses/PhaseSpaceConvention.h"  // for DifferentialUnit

namespace siren {
namespace interactions {

namespace {
// Relative tolerance [no unit] for decay widths that must agree, or of which
// one must not exceed the other. It allows for rounding in a sum of widths.
constexpr double width_tolerance = 1e-12;

// Throws a ConfigurationError. Its text is the parts in order, followed by
// the documentation tag. Doubles are written with 17 significant digits.
// The text is built only when a check fails.
template<typename... Parts>
[[noreturn]] void ThrowConfigurationError(Parts const &... parts) {
    std::ostringstream text;
    text.precision(17);
    (text << ... << parts);
    text << " [siren-docs: errors#configuration]";
    throw siren::utilities::ConfigurationError(text.str());
}
}

void InteractionCollection::InitializeTargetTypes() {
    target_types.clear();
    cross_sections_by_target.clear();
    for(unsigned int i=0; i<cross_sections.size(); ++i) {
        // Gather target types
        std::vector<siren::dataclasses::ParticleType> xs_targets = cross_sections[i]->GetPossibleTargets();
        //target_types.reserve(target_types.size() + std::distance(xs_targets.begin(), xs_targets.end()));
        for(auto xs : xs_targets)
            target_types.insert(xs);

        // Track cross sections by their target type
        for(unsigned int j=0; j<xs_targets.size(); ++j) {
            siren::dataclasses::ParticleType target = xs_targets[j];
            std::map<siren::dataclasses::ParticleType, std::vector<std::shared_ptr<CrossSection>>>::const_iterator it = cross_sections_by_target.find(target);
            if(it == cross_sections_by_target.end()) {
                cross_sections_by_target.insert(it, std::make_pair(target, std::vector<std::shared_ptr<CrossSection>>{cross_sections[i]}));
            } else {
                cross_sections_by_target[target].push_back(cross_sections[i]);
            }
        }
    }

    // Remove duplicate target types
    // std::set<siren::dataclasses::ParticleType> target_set(target_types.begin(), target_types.end());
    // target_types.resize(target_set.size());
    // std::copy(target_set.begin(), target_set.end(), target_types.begin());
}

const std::vector<std::shared_ptr<CrossSection>> InteractionCollection::empty = {};

InteractionCollection::InteractionCollection() {}

InteractionCollection::InteractionCollection(siren::dataclasses::ParticleType primary_type, std::vector<std::shared_ptr<CrossSection>> cross_sections) : primary_type(primary_type), cross_sections(cross_sections) {
    InitializeTargetTypes();
    InitializeParentDecayWidth();
}

InteractionCollection::InteractionCollection(siren::dataclasses::ParticleType primary_type, std::vector<std::shared_ptr<Decay>> decays) : primary_type(primary_type), decays(decays) {
    InitializeTargetTypes();
    InitializeParentDecayWidth();
}

InteractionCollection::InteractionCollection(siren::dataclasses::ParticleType primary_type, std::vector<std::shared_ptr<CrossSection>> cross_sections, std::vector<std::shared_ptr<Decay>> decays) : primary_type(primary_type), cross_sections(cross_sections), decays(decays) {
    InitializeTargetTypes();
    InitializeParentDecayWidth();
}

InteractionCollection::InteractionCollection(siren::dataclasses::ParticleType primary_type, std::vector<std::shared_ptr<Interaction>> interactions) : primary_type(primary_type) {
    for(auto interaction : interactions) {
        std::shared_ptr<CrossSection> xs = std::dynamic_pointer_cast<CrossSection>(interaction);
        if(xs) {
            cross_sections.push_back(xs);
        } else {
            std::shared_ptr<Decay> dec = std::dynamic_pointer_cast<Decay>(interaction);
            if(dec) {
                decays.push_back(dec);
            } else {
                throw std::runtime_error("InteractionCollection: Interaction is neither a CrossSection nor a Decay");
            }
        }
    }
    InitializeTargetTypes();
    InitializeParentDecayWidth();
}

bool InteractionCollection::operator==(InteractionCollection const & other) const {
    return
        std::tie(primary_type, target_types, cross_sections, decays)
        ==
        std::tie(other.primary_type, other.target_types, other.cross_sections, other.decays);
}

std::vector<std::shared_ptr<CrossSection>> const & InteractionCollection::GetCrossSectionsForTarget(siren::dataclasses::ParticleType p) const {
    std::map<siren::dataclasses::ParticleType, std::vector<std::shared_ptr<CrossSection>>>::const_iterator it = cross_sections_by_target.find(p);
    if(it != cross_sections_by_target.end()) {
        return it->second;
    } else {
        return empty;
    }
}

void InteractionCollection::InitializeParentDecayWidth() {
    parent_decay_width = 0;
    for (auto const & decay : decays) {
        double declared = decay->ParentDecayWidth(primary_type);
        if (!std::isfinite(declared) || declared < 0)
            ThrowConfigurationError("The declared parent width (", declared, " GeV) is negative or not finite");
        if (declared == 0) continue;
        if (parent_decay_width > 0
            && std::abs(parent_decay_width - declared) > width_tolerance * std::max(parent_decay_width, declared))
            ThrowConfigurationError("Two models declare different parent widths (", parent_decay_width,
                                    " GeV and ", declared, " GeV)");
        parent_decay_width = declared;
    }
}

std::vector<std::string> InteractionCollection::UnstatedUnits() const {
    using siren::dataclasses::PhaseSpaceMeasure;
    using siren::utilities::Unit;

    // Checks the unit stated for a differential rate. It must be the unit of
    // the total rate per unit of the measure, for example "cm^2 sr^-1". The
    // variables of an Unspecified measure are not known. There the stated
    // unit may have further factors, written in the units SIREN works in.
    auto require_differential_unit = [](std::string const & stated, std::string const & total_unit,
            PhaseSpaceMeasure const & measure, std::string const & what) {
        std::string required = siren::dataclasses::DifferentialUnit(total_unit, measure);
        if (measure.type == PhaseSpaceMeasure::Type::Unspecified) {
            std::string const further = (Unit::Parse(stated) / Unit::Parse(total_unit)).Text();
            if (further != "1") required += " " + further;
        }
        siren::utilities::RequireUnit(stated, required, what);
    };

    // Each entry names the quantity, the particle and the class of the model.
    std::vector<std::string> unstated;
    auto add_unstated = [&unstated](std::string const & entry) {
        if (std::find(unstated.begin(), unstated.end(), entry) == unstated.end())
            unstated.push_back(entry);
    };
    std::ostringstream particle;
    particle << primary_type;

    for (auto const & model : cross_sections) {
        std::string const of_model = " of " + particle.str() + " (" + model->Name() + ")";
        std::string const total = model->CrossSectionUnit();
        if (total.empty())
            add_unstated("the cross section" + of_model);
        else
            siren::utilities::RequireUnit(total, "cm^2", "The cross section" + of_model);
        for (auto const & signature : model->GetPossibleSignatures()) {
            if (signature.primary_type != primary_type) continue;
            std::string const differential = model->DifferentialCrossSectionUnit(signature);
            if (differential.empty())
                add_unstated("the differential cross section" + of_model);
            else
                require_differential_unit(differential, "cm^2", model->MeasureForSignature(signature),
                    "The differential cross section" + of_model);
        }
    }
    for (auto const & model : decays) {
        std::string const of_model = " of " + particle.str() + " (" + model->Name() + ")";
        std::string const total = model->WidthUnit();
        if (total.empty())
            add_unstated("the decay width" + of_model);
        else
            siren::utilities::RequireUnit(total, "GeV", "The decay width" + of_model);
        for (auto const & signature : model->GetPossibleSignaturesFromParent(primary_type)) {
            std::string const differential = model->DifferentialWidthUnit(signature);
            if (differential.empty())
                add_unstated("the differential decay width" + of_model);
            else
                require_differential_unit(differential, "GeV", model->MeasureForSignature(signature),
                    "The differential decay width" + of_model);
        }
    }
    return unstated;
}

void InteractionCollection::CheckDecayWidths(dataclasses::InteractionRecord const & record) const {
    // The width of each model summed over its final states, and the width of
    // each of its signatures [GeV].
    double modeled_width = 0;
    double signature_widths = 0;
    auto signature_record = record;
    for (auto const & decay : decays) {
        double width = decay->TotalDecayWidthAllFinalStates(record);
        if (!std::isfinite(width) || width < 0)
            ThrowConfigurationError("A model's decay width summed over its final states (", width,
                                    " GeV) is negative or not finite");
        modeled_width += width;
        for (auto const & signature : decay->GetPossibleSignaturesFromParent(record.signature.primary_type)) {
            signature_record.signature = signature;
            double width = decay->TotalDecayWidth(signature_record);
            if (!std::isfinite(width) || width < 0)
                ThrowConfigurationError("The decay width of signature ", signature, " (", width,
                                        " GeV) is negative or not finite");
            signature_widths += width;
        }
    }
    double largest_sum = std::max(modeled_width, signature_widths);
    if (!std::isfinite(largest_sum))
        ThrowConfigurationError("The sum of the modeled decay widths (", largest_sum, " GeV) is not finite");
    if (parent_decay_width > 0 && largest_sum > parent_decay_width * (1 + width_tolerance))
        ThrowConfigurationError("The modeled decay widths (", largest_sum,
                                " GeV) exceed the declared parent width (", parent_decay_width, " GeV)");
}

double InteractionCollection::TotalDecayWidthAllFinalStates(dataclasses::InteractionRecord const & record) const {
    double width = parent_decay_width;
    if(width > 0) return width;
    if(!HasDecays()) return width;
    for(auto dec : decays) {
        width += dec->TotalDecayWidthAllFinalStates(record);
    }
    return width;
}

double InteractionCollection::TotalDecayLengthAllFinalStates(dataclasses::InteractionRecord const & record) const {
    if (parent_decay_width > 0) {
        if (!(record.primary_mass > 0))
            ThrowConfigurationError("A decaying parent needs a positive mass, not ", record.primary_mass, " GeV");
        return DecayLength(parent_decay_width, record);
    }
    double inv_length = 0;
    if(!HasDecays()) return std::numeric_limits<double>::infinity();
    for(auto dec : decays) {
        inv_length += 1./dec->TotalDecayLengthAllFinalStates(record);
    }
    if(inv_length == 0) return std::numeric_limits<double>::infinity();
    return 1./inv_length;
}

bool InteractionCollection::MatchesPrimary(dataclasses::InteractionRecord const & record) const {
    return primary_type == record.signature.primary_type;
}

siren::dataclasses::ParticleType InteractionCollection::GetPrimaryType() const {
    return primary_type;
}

void InteractionCollection::SetPrimaryType(siren::dataclasses::ParticleType primary_type) {
    this->primary_type = primary_type;
    InitializeParentDecayWidth();
}

std::map<siren::dataclasses::ParticleType, double> InteractionCollection::TotalCrossSectionByTarget(siren::dataclasses::InteractionRecord const & record) const {
    std::map<siren::dataclasses::ParticleType, double> result;
    for(siren::dataclasses::ParticleType target : target_types) {
        siren::dataclasses::InteractionRecord fake_record = record;
        fake_record.signature.target_type = target;

        double total_xs = 0;
        for(auto xs : cross_sections_by_target.at(target)) {
            total_xs += xs->TotalCrossSection(fake_record);
        }
        result.insert(std::make_pair(target, total_xs));
    }
    return result;
}

std::map<siren::dataclasses::ParticleType, double> InteractionCollection::TotalCrossSectionByTargetAllFinalStates(siren::dataclasses::InteractionRecord const & record) const {
    std::map<siren::dataclasses::ParticleType, double> result;
    for(siren::dataclasses::ParticleType target : target_types) {
        siren::dataclasses::InteractionRecord fake_record = record;
        fake_record.signature.target_type = target;

        double total_xs = 0;
        for(auto xs : cross_sections_by_target.at(target)) {
            total_xs += xs->TotalCrossSectionAllFinalStates(fake_record);
        }
        result.insert(std::make_pair(target, total_xs));
    }
    return result;
}

} // namespace interactions
} // namespace siren
