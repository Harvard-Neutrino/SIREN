#pragma once
#ifndef SIREN_Decay_H
#define SIREN_Decay_H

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

class Decay : public Interaction {
friend cereal::access;
private:
public:
    Decay();
    virtual ~Decay() {};
    bool operator==(Decay const & other) const;
    virtual bool equal(Decay const & other) const = 0;
    // Returns the inclusive width [GeV] of the parent, including decays that
    // no model describes. Zero means that this model does not declare it; if no
    // model does, the lifetime follows from the sum of the modeled widths. All
    // models of one collection that declare it must give the same value.
    virtual double ParentDecayWidth(siren::dataclasses::ParticleType parent) const { return 0; }
    // The unit of the decay widths as text (see utilities/Unit.h). SIREN works
    // in GeV. A class written in Python states the unit as the class attribute
    // width_unit; empty if it states none.
    virtual std::string WidthUnit() const { return "GeV"; }
    // The unit of DifferentialDecayWidth for `signature`: GeV per unit of the
    // measure of that signature, for example "GeV sr^-1" for SolidAngleRest.
    // A class written in Python states it as the class attribute
    // differential_width_unit; empty if it states none.
    virtual std::string DifferentialWidthUnit(dataclasses::InteractionSignature const & signature) const;
    virtual double TotalDecayWidthAllFinalStates(dataclasses::InteractionRecord const &) const = 0;
    virtual double TotalDecayWidth(siren::dataclasses::ParticleType primary) const = 0;
    virtual double TotalDecayWidth(dataclasses::InteractionRecord const &) const = 0;
    virtual double TotalDecayLengthAllFinalStates(siren::dataclasses::InteractionRecord const & record) const;
    virtual double TotalDecayLength(siren::dataclasses::InteractionRecord const & record) const;
    virtual double DifferentialDecayWidth(dataclasses::InteractionRecord const &) const = 0;
    virtual void SampleFinalState(dataclasses::CrossSectionDistributionRecord &, std::shared_ptr<siren::utilities::SIREN_random>) const = 0;
    virtual double SampleDecayTime(siren::dataclasses::CrossSectionDistributionRecord const & record, std::shared_ptr<siren::utilities::SIREN_random> random) const;
    virtual std::vector<double> SecondaryMasses(std::vector<siren::dataclasses::ParticleType> const & secondary_types) const;
    virtual std::vector<double> SecondaryHelicities(dataclasses::InteractionRecord const & record) const;
    virtual std::vector<siren::dataclasses::InteractionSignature> GetPossibleSignatures() const = 0;
    virtual std::vector<siren::dataclasses::InteractionSignature> GetPossibleSignaturesFromParent(siren::dataclasses::ParticleType primary) const = 0;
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

}; // class Decay

// Mean decay length [m] of a parent with total width `width` [GeV], and the
// momentum p [GeV] and mass m [GeV] of the record's primary:
//     (|p| / m) hbar c / width.
// The mass must be positive.
double DecayLength(double width, siren::dataclasses::InteractionRecord const & record);

} // namespace interactions
} // namespace siren

CEREAL_CLASS_VERSION(siren::interactions::Decay, 0);
CEREAL_REGISTER_TYPE(siren::interactions::Decay);
CEREAL_REGISTER_POLYMORPHIC_RELATION(siren::interactions::Interaction, siren::interactions::Decay);

#endif // SIREN_Decay_H
