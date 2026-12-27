#pragma once
#ifndef SIREN_SecondaryExpansion_H
#define SIREN_SecondaryExpansion_H

#include <cstddef>
#include <cstdint>
#include <initializer_list>
#include <memory>
#include <stdexcept>
#include <vector>

#include <cereal/cereal.hpp>
#include <cereal/types/vector.hpp>

#include "SIREN/dataclasses/InteractionTree.h"
#include "SIREN/dataclasses/ParticleType.h"

namespace siren { namespace injection {

// States which daughters of an interaction continue to an interaction of
// their own. It does the work of the stopping condition of the Injector, in a
// form that can be archived.
//
// A daughter continues if at least one rule matches it. A daughter that no
// rule matches ends there. The primary interaction (depth 0) can have its own
// list of rules, for the case that a secondary particle has the same type as
// the primary.
class SecondaryExpansion {
public:
    // One rule: the matching daughters of `parent` continue.
    struct Rule {
        // The interacting particle.
        siren::dataclasses::ParticleType parent = siren::dataclasses::ParticleType::unknown;
        // The daughter type that continues. Not used if any_child is set.
        siren::dataclasses::ParticleType child = siren::dataclasses::ParticleType::unknown;
        // Position of the daughter in the signature; -1 for any position.
        std::int64_t child_index = -1;
        // The rule holds while the depth of the parent is below this number.
        // The primary interaction has depth 0. -1 for no limit.
        std::int64_t max_parent_depth = -1;
        // Every daughter type continues.
        bool any_child = false;

        bool operator==(Rule const & other) const {
            return parent == other.parent && child == other.child
                && child_index == other.child_index
                && max_parent_depth == other.max_parent_depth
                && any_child == other.any_child;
        }

        template<class Archive> void serialize(Archive & archive) {
            archive(cereal::make_nvp("Parent", parent),
                    cereal::make_nvp("Child", child),
                    cereal::make_nvp("ChildIndex", child_index),
                    cereal::make_nvp("MaxParentDepth", max_parent_depth),
                    cereal::make_nvp("AnyChild", any_child));
        }
    };

    explicit SecondaryExpansion(std::vector<Rule> rules = {})
        : rules_(std::move(rules)) { Validate(); }
    // `primary_rules` replace `rules` for the daughters of the primary interaction.
    SecondaryExpansion(std::vector<Rule> rules, std::vector<Rule> primary_rules)
        : rules_(std::move(rules)), primary_rules_(std::move(primary_rules)),
          has_primary_rules_(true) { Validate(); }

    // Returns true if daughter `index` of `parent` ends, false if it continues.
    bool ShouldStop(siren::dataclasses::InteractionTree const & tree,
                    std::shared_ptr<siren::dataclasses::InteractionTreeDatum> parent,
                    std::size_t index) const {
        if (!parent || index >= parent->record.signature.secondary_types.size())
            throw std::out_of_range("SecondaryExpansion child index is outside the parent signature");
        siren::dataclasses::InteractionSignature const & signature = parent->record.signature;
        std::int64_t depth = parent->depth(tree);
        for (Rule const & rule : (has_primary_rules_ && depth == 0) ? primary_rules_ : rules_) {
            if (rule.parent != signature.primary_type) continue;
            if (!rule.any_child && rule.child != signature.secondary_types[index]) continue;
            if (rule.child_index >= 0 && static_cast<std::size_t>(rule.child_index) != index) continue;
            if (rule.max_parent_depth >= 0 && depth >= rule.max_parent_depth) continue;
            return false;
        }
        return true;
    }

    bool operator==(SecondaryExpansion const & other) const {
        return rules_ == other.rules_ && primary_rules_ == other.primary_rules_
            && has_primary_rules_ == other.has_primary_rules_;
    }
    std::vector<Rule> const & GetRules() const { return rules_; }
    std::vector<Rule> const & GetPrimaryRules() const { return primary_rules_; }

    template<class Archive> void serialize(Archive & archive, std::uint32_t version) {
        if (version != 0) throw std::runtime_error("SecondaryExpansion only supports version 0");
        archive(cereal::make_nvp("Rules", rules_),
                cereal::make_nvp("HasPrimaryRules", has_primary_rules_),
                cereal::make_nvp("PrimaryRules", primary_rules_));
        Validate();
    }

private:
    void Validate() const {
        for (std::vector<Rule> const * rules : {&rules_, &primary_rules_})
            for (Rule const & rule : *rules)
                if (rule.parent == siren::dataclasses::ParticleType::unknown
                    || rule.child_index < -1 || rule.max_parent_depth < -1)
                    throw std::invalid_argument("Invalid SecondaryExpansion parent, index or depth");
    }

    std::vector<Rule> rules_;
    std::vector<Rule> primary_rules_;
    bool has_primary_rules_ = false;
};

} }

CEREAL_CLASS_VERSION(siren::injection::SecondaryExpansion, 0);

#endif
