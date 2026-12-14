#pragma once
#ifndef SIREN_IsotropicTwoBodyDecay_H
#define SIREN_IsotropicTwoBodyDecay_H

#include <cstdint>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include <cereal/cereal.hpp>
#include <cereal/types/base_class.hpp>
#include <cereal/types/optional.hpp>
#include <cereal/types/polymorphic.hpp>
#include <cereal/types/vector.hpp>

#include "SIREN/interactions/Decay.h"
#include "SIREN/dataclasses/InteractionSignature.h"
#include "SIREN/dataclasses/PhaseSpaceConvention.h"

namespace siren { namespace interactions {

// A two-body decay of one signature whose widths are given as numbers. The
// daughters are uniform in solid angle in the parent rest frame, so the
// final-state density is 1/(4 pi) per steradian (measure SolidAngleRest).
//
// This model is for a decay whose rate is known, for example from a measured
// lifetime and branching fraction, and whose angular distribution is
// isotropic, as for a spin-zero or unpolarized parent.
class IsotropicTwoBodyDecay : public Decay {
public:
    // partial_width [GeV]: width of this signature.
    // parent_width [GeV]: inclusive width of the parent, including decays that
    //     no model in the collection describes. It sets the lifetime. Without
    //     scattering, the physical weight carries partial_width / parent_width.
    //     If absent, the lifetime is the sum of the widths of the models in the
    //     collection.
    // masses [GeV]: daughter masses, in the order of the signature. If absent,
    //     the masses of the particle table are used.
    // helicities: daughter helicities, in the same order. If absent, zero.
    // Throws a ConfigurationError if a value is not valid, for example a
    // partial_width that is not positive or a parent_width below it.
    IsotropicTwoBodyDecay(siren::dataclasses::InteractionSignature signature,
        double partial_width,
        std::optional<double> parent_width = std::nullopt,
        std::optional<std::vector<double>> masses = std::nullopt,
        std::optional<std::vector<double>> helicities = std::nullopt);

    bool equal(Decay const &) const override;

    // The widths are in GeV and are zero for a parent or a signature other than
    // that of this model. ParentDecayWidth returns parent_width, or zero if it
    // was not given. The model has one signature, so the total widths all
    // return partial_width.
    double ParentDecayWidth(siren::dataclasses::ParticleType parent) const override;
    double TotalDecayWidthAllFinalStates(siren::dataclasses::InteractionRecord const &) const override;
    double TotalDecayWidth(siren::dataclasses::ParticleType) const override;
    double TotalDecayWidth(siren::dataclasses::InteractionRecord const &) const override;
    // Returns partial_width / (4 pi) [GeV / sr] for a kinematically allowed
    // record, and zero otherwise.
    double DifferentialDecayWidth(siren::dataclasses::InteractionRecord const &) const override;
    // Returns 1 / (4 pi) [1 / sr] for a kinematically allowed record, and
    // zero otherwise.
    double FinalStateProbability(siren::dataclasses::InteractionRecord const &) const override;

    void SampleFinalState(siren::dataclasses::CrossSectionDistributionRecord &,
        std::shared_ptr<siren::utilities::SIREN_random>) const override;
    // Return the stored masses [GeV] and helicities. Both throw
    // std::invalid_argument if the daughter types are not those of the
    // signature.
    std::vector<double> SecondaryMasses(std::vector<siren::dataclasses::ParticleType> const &) const override;
    std::vector<double> SecondaryHelicities(siren::dataclasses::InteractionRecord const &) const override;

    std::vector<siren::dataclasses::InteractionSignature> GetPossibleSignatures() const override;
    std::vector<siren::dataclasses::InteractionSignature> GetPossibleSignaturesFromParent(
        siren::dataclasses::ParticleType) const override;
    std::vector<std::string> DensityVariables() const override;
    siren::dataclasses::PhaseSpaceTopology TopologyForSignature(
        siren::dataclasses::InteractionSignature const &) const override;
    siren::dataclasses::PhaseSpaceMeasure MeasureForSignature(
        siren::dataclasses::InteractionSignature const &) const override;

    // Decay has save and load, so a serialize function here would be
    // ambiguous for cereal.
    template<class Archive> void save(Archive & ar, std::uint32_t version) const {
        if (version != 0) throw std::runtime_error("IsotropicTwoBodyDecay only supports archive version 0");
        ar(cereal::make_nvp("Signature", signature_),
           cereal::make_nvp("PartialWidth", partial_width_),
           cereal::make_nvp("ParentWidth", parent_width_),
           cereal::make_nvp("Masses", masses_),
           cereal::make_nvp("Helicities", helicities_),
           cereal::virtual_base_class<Decay>(this));
    }
    template<class Archive> void load(Archive & ar, std::uint32_t version) {
        if (version != 0) throw std::runtime_error("IsotropicTwoBodyDecay only supports archive version 0");
        ar(cereal::make_nvp("Signature", signature_),
           cereal::make_nvp("PartialWidth", partial_width_),
           cereal::make_nvp("ParentWidth", parent_width_),
           cereal::make_nvp("Masses", masses_),
           cereal::make_nvp("Helicities", helicities_),
           cereal::virtual_base_class<Decay>(this));
        Validate();
    }
private:
    friend class cereal::access;
    IsotropicTwoBodyDecay() = default;
    void Validate() const;
    bool Allowed(siren::dataclasses::InteractionRecord const & record) const;

    siren::dataclasses::InteractionSignature signature_;
    double partial_width_ = 0;         // [GeV]
    std::optional<double> parent_width_;  // [GeV]
    std::vector<double> masses_;       // [GeV], one per daughter
    std::vector<double> helicities_;   // one per daughter
};

}}

CEREAL_CLASS_VERSION(siren::interactions::IsotropicTwoBodyDecay, 0);
CEREAL_REGISTER_TYPE(siren::interactions::IsotropicTwoBodyDecay);
CEREAL_REGISTER_POLYMORPHIC_RELATION(siren::interactions::Decay, siren::interactions::IsotropicTwoBodyDecay);

#endif // SIREN_IsotropicTwoBodyDecay_H
