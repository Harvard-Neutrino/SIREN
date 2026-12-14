#include "SIREN/interactions/IsotropicTwoBodyDecay.h"

#include <cmath>
#include <sstream>
#include <string>
#include <tuple>

#include "SIREN/dataclasses/InteractionRecord.h"
#include "SIREN/dataclasses/ParticleMasses.h"
#include "SIREN/math/TwoBodyKinematics.h"
#include "SIREN/utilities/Random.h"
#include "SIREN/utilities/Errors.h"

namespace siren { namespace interactions {

IsotropicTwoBodyDecay::IsotropicTwoBodyDecay(siren::dataclasses::InteractionSignature signature,
    double partial_width,
    std::optional<double> parent_width,
    std::optional<std::vector<double>> masses,
    std::optional<std::vector<double>> helicities)
    : signature_(std::move(signature)), partial_width_(partial_width), parent_width_(parent_width)
{
    if (masses) {
        masses_ = std::move(*masses);
    } else {
        for (auto type : signature_.secondary_types)
            masses_.push_back(siren::dataclasses::GetParticleMass(type));
    }
    helicities_ = helicities ? std::move(*helicities)
                             : std::vector<double>(signature_.secondary_types.size(), 0.0);
    Validate();
}

void IsotropicTwoBodyDecay::Validate() const {
    using PT = siren::dataclasses::ParticleType;
    std::ostringstream text;
    text.precision(17);
    text << "IsotropicTwoBodyDecay of " << signature_ << ": ";
    auto fail = [&text](std::string const & problem) {
        text << problem << " [siren-docs: errors#configuration]";
        throw siren::utilities::ConfigurationError(text.str());
    };
    if (signature_.primary_type == PT::unknown || signature_.target_type != PT::Decay
        || signature_.secondary_types.size() != 2)
        fail("needs a decay signature with two daughters");
    if (!std::isfinite(partial_width_) || partial_width_ <= 0) {
        text << "partial width " << partial_width_ << " GeV ";
        fail("must be finite and positive");
    }
    if (parent_width_ && (!std::isfinite(*parent_width_) || *parent_width_ < partial_width_)) {
        text << "parent width " << *parent_width_ << " GeV ";
        fail("must be finite and at least the partial width");
    }
    if (masses_.size() != 2 || helicities_.size() != 2) {
        text << masses_.size() << " masses and " << helicities_.size() << " helicities given; ";
        fail("needs one mass and one helicity per daughter");
    }
    for (double mass : masses_)
        if (!std::isfinite(mass) || mass < 0) {
            text << "mass " << mass << " GeV ";
            fail("must be finite and nonnegative");
        }
    for (double helicity : helicities_)
        if (!std::isfinite(helicity)) {
            text << "helicity " << helicity << " ";
            fail("must be finite");
        }
}

bool IsotropicTwoBodyDecay::equal(Decay const & other) const {
    auto p = dynamic_cast<IsotropicTwoBodyDecay const *>(&other);
    return p && std::tie(signature_, partial_width_, parent_width_, masses_, helicities_)
        == std::tie(p->signature_, p->partial_width_, p->parent_width_, p->masses_, p->helicities_);
}

double IsotropicTwoBodyDecay::ParentDecayWidth(siren::dataclasses::InteractionRecord const & record) const {
    return record.signature.primary_type == signature_.primary_type ? parent_width_.value_or(0) : 0;
}

double IsotropicTwoBodyDecay::TotalDecayWidthAllFinalStates(siren::dataclasses::InteractionRecord const & record) const {
    return TotalDecayWidth(record.signature.primary_type);
}

double IsotropicTwoBodyDecay::TotalDecayWidth(siren::dataclasses::ParticleType primary) const {
    return primary == signature_.primary_type ? partial_width_ : 0;
}

double IsotropicTwoBodyDecay::TotalDecayWidth(siren::dataclasses::InteractionRecord const & record) const {
    return record.signature == signature_ ? partial_width_ : 0;
}

double IsotropicTwoBodyDecay::DifferentialDecayWidth(siren::dataclasses::InteractionRecord const & record) const {
    return TotalDecayWidth(record) * FinalStateProbability(record);
}

// True if the record has this signature, a parent with positive mass and two
// daughters whose masses fit within it.
bool IsotropicTwoBodyDecay::Allowed(siren::dataclasses::InteractionRecord const & record) const {
    if (record.signature != signature_ || record.secondary_masses.size() != 2) return false;
    double parent_mass = record.primary_mass;
    double mass_a = record.secondary_masses[0], mass_b = record.secondary_masses[1];
    return std::isfinite(parent_mass) && parent_mass > 0
        && mass_a >= 0 && mass_b >= 0 && parent_mass >= mass_a + mass_b;
}

double IsotropicTwoBodyDecay::FinalStateProbability(siren::dataclasses::InteractionRecord const & record) const {
    return Allowed(record) ? 1.0 / (4.0 * M_PI) : 0.0;
}

void IsotropicTwoBodyDecay::SampleFinalState(siren::dataclasses::CrossSectionDistributionRecord & output,
    std::shared_ptr<siren::utilities::SIREN_random> random) const
{
    if (output.signature != signature_)
        throw std::invalid_argument("IsotropicTwoBodyDecay cannot sample a different signature");
    siren::dataclasses::InteractionRecord record = output.record;
    record.secondary_masses = masses_;
    if (!Allowed(record))
        throw siren::utilities::InjectionFailure(
            siren::utilities::FailureReason::KinematicallyForbidden,
            "IsotropicTwoBodyDecay has no kinematically allowed two-body phase space");
    // The cosine is drawn before the azimuth; this order fixes the events of a seed.
    double u_cos = random->Uniform(0, 1);
    double u_phi = random->Uniform(0, 1);
    auto parent = siren::math::FourMomentum::FromMass(
        record.primary_mass, record.PrimaryFourMomentum().Momentum());
    auto daughters = siren::math::IsotropicTwoBodyDecayMomenta(
        parent, masses_[0], masses_[1], u_cos, u_phi);
    for (std::size_t i = 0; i < 2; ++i) {
        auto & daughter = output.GetSecondaryParticleRecord(i);
        daughter.SetMass(masses_[i]);
        daughter.SetFourMomentum(daughters[i].Components());
        daughter.SetHelicity(helicities_[i]);
    }
}

std::vector<double> IsotropicTwoBodyDecay::SecondaryMasses(
    std::vector<siren::dataclasses::ParticleType> const & types) const {
    if (types != signature_.secondary_types)
        throw std::invalid_argument("IsotropicTwoBodyDecay secondary types do not match its signature");
    return masses_;
}

std::vector<double> IsotropicTwoBodyDecay::SecondaryHelicities(
    siren::dataclasses::InteractionRecord const & record) const {
    if (record.signature.secondary_types != signature_.secondary_types)
        throw std::invalid_argument("IsotropicTwoBodyDecay secondary types do not match its signature");
    return helicities_;
}

std::vector<siren::dataclasses::InteractionSignature> IsotropicTwoBodyDecay::GetPossibleSignatures() const {
    return {signature_};
}

std::vector<siren::dataclasses::InteractionSignature> IsotropicTwoBodyDecay::GetPossibleSignaturesFromParent(
    siren::dataclasses::ParticleType primary) const {
    if (primary != signature_.primary_type) return {};
    return {signature_};
}

std::vector<std::string> IsotropicTwoBodyDecay::DensityVariables() const {
    return {siren::dataclasses::PhaseSpaceMeasureName(MeasureForSignature(signature_))};
}

siren::dataclasses::PhaseSpaceTopology IsotropicTwoBodyDecay::TopologyForSignature(
    siren::dataclasses::InteractionSignature const & signature) const {
    if (signature != signature_) throw std::invalid_argument("Unknown IsotropicTwoBodyDecay signature");
    return siren::dataclasses::PhaseSpaceTopology::Decay2Body;
}

siren::dataclasses::PhaseSpaceMeasure IsotropicTwoBodyDecay::MeasureForSignature(
    siren::dataclasses::InteractionSignature const & signature) const {
    if (signature != signature_) throw std::invalid_argument("Unknown IsotropicTwoBodyDecay signature");
    return siren::dataclasses::PhaseSpaceMeasure::SolidAngleRest();
}

}}
