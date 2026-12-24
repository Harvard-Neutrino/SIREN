#pragma once
#ifndef SIREN_CrossSection_H
#define SIREN_CrossSection_H

#include <memory>                                 // for shared_ptr
#include <string>                                 // for string
#include <vector>                                 // for vector
#include <cstdint>                                // for uint32_t

#include <cereal/cereal.hpp>
#include <cereal/archives/json.hpp>
#include <cereal/archives/binary.hpp>
#include <cereal/types/polymorphic.hpp>
#include <cereal/types/base_class.hpp>
#include <cereal/types/utility.hpp>

#include "SIREN/dataclasses/Particle.h"  // for Particle
#include "SIREN/dataclasses/InteractionSignature.h" // for InteractionSignature
#include "SIREN/dataclasses/PhaseSpaceConvention.h"
#include "SIREN/utilities/Random.h" // for SIREN_random
#include "SIREN/interactions/Interaction.h" // for Interaction

namespace siren { namespace dataclasses { class InteractionRecord; } }
namespace siren { namespace dataclasses { class CrossSectionDistributionRecord; } }
namespace siren { namespace dataclasses { struct InteractionSignature; } }
namespace siren { namespace utilities { class SIREN_random; } }

namespace siren {
namespace interactions {

class CrossSection : public Interaction {
friend cereal::access;
private:
    void SampleFinalState(dataclasses::InteractionRecord &, std::shared_ptr<siren::utilities::SIREN_random>) const;
public:
    CrossSection();
    virtual ~CrossSection() {};
    bool operator==(CrossSection const & other) const;
    virtual bool equal(CrossSection const & other) const = 0;
    // The unit of TotalCrossSection as text (see utilities/Unit.h). SIREN
    // works in cm^2. A class written in Python states the unit as the class
    // attribute cross_section_unit; empty if it states none.
    virtual std::string CrossSectionUnit() const { return "cm^2"; }
    // The unit of DifferentialCrossSection for `signature`: cm^2 per unit of
    // the measure of that signature, for example "cm^2 sr^-1" for
    // SolidAngleRest. A class written in Python states it as the class
    // attribute differential_cross_section_unit; empty if it states none.
    virtual std::string DifferentialCrossSectionUnit(dataclasses::InteractionSignature const & signature) const;
    virtual double TotalCrossSection(dataclasses::InteractionRecord const &) const = 0;
    virtual double TotalCrossSectionAllFinalStates(dataclasses::InteractionRecord const &) const;
    virtual double DifferentialCrossSection(dataclasses::InteractionRecord const &) const = 0;
    virtual double InteractionThreshold(dataclasses::InteractionRecord const &) const = 0;
    virtual void SampleFinalState(dataclasses::CrossSectionDistributionRecord &, std::shared_ptr<siren::utilities::SIREN_random>) const = 0;
    virtual double SampleInteractionTime(siren::dataclasses::CrossSectionDistributionRecord const & record, std::shared_ptr<siren::utilities::SIREN_random> random) const;
    // Returns the secondary masses [GeV] for one record; by default the masses
    // of the record's secondary types.
    virtual std::vector<double> SecondaryMassesForRecord(dataclasses::InteractionRecord const & record) const;
    virtual std::vector<double> SecondaryMasses(std::vector<dataclasses::ParticleType> const & secondary_types) const;
    virtual std::vector<double> SecondaryHelicities(dataclasses::InteractionRecord const & record) const;

    virtual std::vector<siren::dataclasses::ParticleType> GetPossibleTargets() const = 0;
    virtual std::vector<siren::dataclasses::ParticleType> GetPossibleTargetsFromPrimary(siren::dataclasses::ParticleType primary_type) const = 0;
    virtual std::vector<siren::dataclasses::ParticleType> GetPossiblePrimaries() const = 0;
    virtual std::vector<dataclasses::InteractionSignature> GetPossibleSignatures() const = 0;

    virtual std::vector<dataclasses::InteractionSignature> GetPossibleSignaturesFromParents(siren::dataclasses::ParticleType primary_type, siren::dataclasses::ParticleType target_type) const = 0;
    virtual double FinalStateProbability(dataclasses::InteractionRecord const & record) const = 0;
    virtual std::vector<std::string> DensityVariables() const = 0;
    // Returns the topology and measure in which FinalStateProbability is
    // differential for `signature`. By default the topology follows from the
    // number of secondaries and the measure is Unspecified.
    virtual siren::dataclasses::PhaseSpaceTopology TopologyForSignature(
        siren::dataclasses::InteractionSignature const & signature) const;
    virtual siren::dataclasses::PhaseSpaceMeasure MeasureForSignature(
        siren::dataclasses::InteractionSignature const & signature) const;
    template<class Archive>
    void save(Archive & archive, std::uint32_t const version) const {};
    template<class Archive>
    void load(Archive & archive, std::uint32_t const version) {};
}; // class CrossSection

} // namespace interactions
} // namespace siren

CEREAL_CLASS_VERSION(siren::interactions::CrossSection, 0);
CEREAL_REGISTER_TYPE(siren::interactions::CrossSection);
CEREAL_REGISTER_POLYMORPHIC_RELATION(siren::interactions::Interaction, siren::interactions::CrossSection);

#endif // SIREN_CrossSection_H
