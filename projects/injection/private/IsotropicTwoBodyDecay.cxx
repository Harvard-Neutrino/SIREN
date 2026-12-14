#include "SIREN/injection/IsotropicTwoBodyDecay.h"

#include <cmath>
#include <sstream>
#include <string>
#include <tuple>

#include "SIREN/dataclasses/InteractionRecord.h"
#include "SIREN/dataclasses/ParticleMasses.h"
#include "SIREN/injection/Isotropic2BodyProposal.h"
#include "SIREN/utilities/Errors.h"

namespace siren { namespace injection {

IsotropicTwoBodyDecay::IsotropicTwoBodyDecay(siren::dataclasses::InteractionSignature signature,
    double partial_width,
    std::optional<double> parent_width,
    std::optional<std::vector<double>> masses,
    std::optional<std::vector<double>> helicities)
    : signature_(std::move(signature)), partial_width_(partial_width)
{
    if (parent_width) {
        // Zero is the stored value for "not declared", so it is not a valid declaration.
        if (!(*parent_width > 0)) {
            std::ostringstream text;
            text << "IsotropicTwoBodyDecay parent width must be positive, not " << *parent_width
                 << " GeV [siren-docs: errors#configuration]";
            throw siren::utilities::ConfigurationError(text.str());
        }
        parent_width_ = *parent_width;
    }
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
    if (parent_width_ != 0 && (!std::isfinite(parent_width_) || parent_width_ < partial_width_)) {
        text << "parent width " << parent_width_ << " GeV ";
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

bool IsotropicTwoBodyDecay::equal(siren::interactions::Decay const & other) const {
    auto p = dynamic_cast<IsotropicTwoBodyDecay const *>(&other);
    return p && std::tie(signature_, partial_width_, parent_width_, masses_, helicities_)
        == std::tie(p->signature_, p->partial_width_, p->parent_width_, p->masses_, p->helicities_);
}

double IsotropicTwoBodyDecay::ParentDecayWidth(siren::dataclasses::InteractionRecord const & record) const {
    return record.signature.primary_type == signature_.primary_type ? parent_width_ : 0;
}

// This model has one signature, so the sum over its final states is the partial width.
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

double IsotropicTwoBodyDecay::FinalStateProbability(siren::dataclasses::InteractionRecord const & record) const {
    if (record.signature != signature_) return 0;
    // 1 / (4 pi) for a kinematically valid record, zero otherwise.
    return Isotropic2BodyProposal().Density(nullptr, record);
}

void IsotropicTwoBodyDecay::SampleFinalState(siren::dataclasses::CrossSectionDistributionRecord & output,
    std::shared_ptr<siren::utilities::SIREN_random> random) const
{
    if (output.signature != signature_)
        throw std::invalid_argument("IsotropicTwoBodyDecay cannot sample a different signature");
    // The isotropic proposal holds the two-body kinematics. It reads the
    // parent momentum and the daughter masses from an InteractionRecord.
    siren::dataclasses::InteractionRecord record = output.record;
    record.interaction_parameters = output.GetInteractionParameters();
    record.secondary_masses = masses_;
    record.secondary_helicities = helicities_;
    record.secondary_momenta.resize(2);
    Isotropic2BodyProposal().Sample(random, nullptr, record);
    for (std::size_t i = 0; i < 2; ++i) {
        auto & daughter = output.GetSecondaryParticleRecord(i);
        daughter.SetMass(masses_[i]);
        daughter.SetFourMomentum(record.secondary_momenta[i]);
        daughter.SetHelicity(helicities_[i]);
    }
    output.SetInteractionParameters(record.interaction_parameters);
}

std::vector<double> IsotropicTwoBodyDecay::SecondaryMasses(
    std::vector<siren::dataclasses::ParticleType> const & types) const {
    if (types != signature_.secondary_types)
        throw std::invalid_argument("IsotropicTwoBodyDecay secondary types do not match its signature");
    return masses_;
}

std::vector<double> IsotropicTwoBodyDecay::SecondaryHelicities(
    siren::dataclasses::InteractionRecord const &) const {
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
