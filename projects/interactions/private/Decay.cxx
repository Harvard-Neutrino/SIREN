#include "SIREN/interactions/Decay.h"

#include <array>                                           // for array
#include <cmath>                                           // for hypot

#include "SIREN/dataclasses/InteractionRecord.h"
#include "SIREN/dataclasses/ParticleMasses.h"
#include "SIREN/dataclasses/PhaseSpaceConvention.h"
#include "SIREN/utilities/Constants.h"

namespace siren {
namespace interactions {

Decay::Decay() {}

bool Decay::operator==(Decay const & other) const {
    if(this == &other)
        return true;
    else
        return this->equal(other);
}

double DecayLength(double width, dataclasses::InteractionRecord const & record) {
    std::array<double, 4> const & p = record.primary_momentum;
    return std::hypot(p[1], p[2], p[3]) / record.primary_mass
        * siren::utilities::Constants::hbarc / width;
}

double Decay::TotalDecayLengthAllFinalStates(dataclasses::InteractionRecord const & interaction) const {
    return DecayLength(TotalDecayWidthAllFinalStates(interaction), interaction);
}

double Decay::TotalDecayLength(dataclasses::InteractionRecord const & interaction) const {
    return DecayLength(TotalDecayWidth(interaction), interaction);
}

double Decay::SampleDecayTime(dataclasses::CrossSectionDistributionRecord const & record, std::shared_ptr<siren::utilities::SIREN_random> random) const {
    // Identity default: keep the flight-time value already on the record.
    return record.GetInteractionTime();
}

std::vector<double> Decay::SecondaryMasses(std::vector<siren::dataclasses::ParticleType> const & secondary_types) const {
    std::vector<double> masses;
    masses.reserve(secondary_types.size());
    for(auto const & type : secondary_types) {
        masses.push_back(siren::dataclasses::GetParticleMass(type));
    }
    return masses;
}

std::vector<double> Decay::SecondaryHelicities(dataclasses::InteractionRecord const & record) const {
    return std::vector<double>(record.signature.secondary_types.size(), 0.0);
}

std::string Decay::DifferentialWidthUnit(dataclasses::InteractionSignature const & signature) const {
    return siren::dataclasses::DifferentialUnit("GeV", MeasureForSignature(signature));
}

siren::dataclasses::PhaseSpaceTopology Decay::TopologyForSignature(
    siren::dataclasses::InteractionSignature const & signature) const
{
    using T = siren::dataclasses::PhaseSpaceTopology;
    size_t n = signature.secondary_types.size();
    if (n == 2) return T::Decay2Body;
    if (n == 3) return T::Decay3Body;
    if (n > 3)  return T::DecayNBody;
    return T::Unspecified;
}

siren::dataclasses::PhaseSpaceMeasure Decay::MeasureForSignature(
    siren::dataclasses::InteractionSignature const &) const
{
    return siren::dataclasses::PhaseSpaceMeasure::Unspecified();
}

} // namespace interactions
} // namespace siren
