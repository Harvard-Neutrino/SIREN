#pragma once
#ifndef SIREN_SecondaryDecayRangePositionDistribution_H
#define SIREN_SecondaryDecayRangePositionDistribution_H

#include <cstdint>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <tuple>

#include <cereal/access.hpp>
#include <cereal/types/base_class.hpp>
#include <cereal/types/memory.hpp>
#include <cereal/types/polymorphic.hpp>
#include <cereal/types/utility.hpp>

#include "SIREN/dataclasses/InteractionRecord.h"
#include "SIREN/distributions/secondary/vertex/SecondaryVertexPositionDistribution.h"
#include "SIREN/interactions/InteractionCollection.h"
#include "SIREN/math/Vector3D.h"

namespace siren { namespace detector { class DetectorModel; } }
namespace siren { namespace geometry { class Geometry; } }
namespace siren { namespace utilities { class SIREN_random; } }

namespace siren {
namespace distributions {

/**
 * Places a secondary vertex on the parent ray, weighted toward positions from
 * which a collinear daughter with a fixed fraction of its largest momentum,
 * sqrt(E_p^2 - m_d^2), interacts or decays inside a fiducial volume. A parent
 * with E_p <= m_d cannot produce the daughter. For fiducial intervals [a_i, b_i]:
 *
 *   q(s) = kappa_1(s) exp(-tau_1(0,s)) P_2(s),
 *   P_2(s) = sum_i exp(-(tau_2(max(s,a_i))-tau_2(s)))
 *                    (1-exp(-(tau_2(b_i)-tau_2(max(s,a_i))))).
 *
 * tau_1 and tau_2 are the interaction depths of parent and daughter.
 */
class SecondaryDecayRangePositionDistribution
    : virtual public SecondaryVertexPositionDistribution {
    friend cereal::access;

private:
    struct DensityContext;

    std::shared_ptr<siren::geometry::Geometry> fiducial_volume_ = nullptr;
    std::shared_ptr<siren::interactions::InteractionCollection> daughter_interactions_ = nullptr;
    double daughter_mass_ = 0.0;
    double daughter_momentum_fraction_ = 1.0;
    double max_length_ = std::numeric_limits<double>::infinity();

    std::shared_ptr<DensityContext> BuildDensityContext(
        std::shared_ptr<siren::detector::DetectorModel const> detector_model,
        std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
        siren::dataclasses::InteractionRecord const & record, bool sampling = false) const;
    double LogDaughterSuccessProbability(
        DensityContext const & context, double distance) const;

public:
    SecondaryDecayRangePositionDistribution();
    // fiducial_volume: the volume in which the daughter should interact or decay.
    // daughter_interactions: the cross sections and decays of the daughter.
    // daughter_mass: the daughter mass in GeV.
    // daughter_momentum_fraction: the fraction, in (0, 1], of the largest momentum the daughter can have.
    // max_length: in m from the parent initial position; infinite by default.
    // A wrong setting raises siren::utilities::ConfigurationError.
    SecondaryDecayRangePositionDistribution(
        std::shared_ptr<siren::geometry::Geometry> fiducial_volume,
        std::shared_ptr<siren::interactions::InteractionCollection> daughter_interactions,
        double daughter_mass,
        double daughter_momentum_fraction = 1.0,
        double max_length = std::numeric_limits<double>::infinity());
    SecondaryDecayRangePositionDistribution(
        SecondaryDecayRangePositionDistribution const &) = default;

    void SampleVertex(
        std::shared_ptr<siren::utilities::SIREN_random> rand,
        std::shared_ptr<siren::detector::DetectorModel const> detector_model,
        std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
        siren::dataclasses::SecondaryDistributionRecord & record) const override;

    double GenerationProbability(
        std::shared_ptr<siren::detector::DetectorModel const> detector_model,
        std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
        siren::dataclasses::InteractionRecord const & record) const override;

    std::string Name() const override;
    std::shared_ptr<SecondaryInjectionDistribution> clone() const override;

    std::tuple<siren::math::Vector3D, siren::math::Vector3D> InjectionBounds(
        std::shared_ptr<siren::detector::DetectorModel const> detector_model,
        std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
        siren::dataclasses::InteractionRecord const & record) const override;

    template<typename Archive>
    void save(Archive & archive, std::uint32_t const version) const {
        if(version != 0) {
            throw std::runtime_error(
                "SecondaryDecayRangePositionDistribution only supports version <= 0!");
        }
        archive(::cereal::make_nvp("FiducialVolume", fiducial_volume_));
        archive(::cereal::make_nvp("DaughterInteractions", daughter_interactions_));
        archive(::cereal::make_nvp("DaughterMass", daughter_mass_));
        archive(::cereal::make_nvp("DaughterMomentumFraction", daughter_momentum_fraction_));
        archive(::cereal::make_nvp("MaxLength", max_length_));
        archive(cereal::virtual_base_class<SecondaryVertexPositionDistribution>(this));
    }

    template<typename Archive>
    static void load_and_construct(
        Archive & archive,
        cereal::construct<SecondaryDecayRangePositionDistribution> & construct,
        std::uint32_t const version) {
        if(version != 0) {
            throw std::runtime_error(
                "SecondaryDecayRangePositionDistribution only supports version <= 0!");
        }
        std::shared_ptr<siren::geometry::Geometry> fiducial_volume;
        std::shared_ptr<siren::interactions::InteractionCollection> daughter_interactions;
        double daughter_mass;
        double daughter_momentum_fraction;
        double max_length;
        archive(::cereal::make_nvp("FiducialVolume", fiducial_volume));
        archive(::cereal::make_nvp("DaughterInteractions", daughter_interactions));
        archive(::cereal::make_nvp("DaughterMass", daughter_mass));
        archive(::cereal::make_nvp("DaughterMomentumFraction", daughter_momentum_fraction));
        archive(::cereal::make_nvp("MaxLength", max_length));
        construct(fiducial_volume, daughter_interactions, daughter_mass,
                  daughter_momentum_fraction, max_length);
        archive(cereal::virtual_base_class<SecondaryVertexPositionDistribution>(construct.ptr()));
    }

protected:
    bool equal(WeightableDistribution const & distribution) const override;
    bool less(WeightableDistribution const & distribution) const override;
};

} // namespace distributions
} // namespace siren

CEREAL_CLASS_VERSION(siren::distributions::SecondaryDecayRangePositionDistribution, 0);
CEREAL_REGISTER_TYPE(siren::distributions::SecondaryDecayRangePositionDistribution);
CEREAL_REGISTER_POLYMORPHIC_RELATION(
    siren::distributions::SecondaryVertexPositionDistribution,
    siren::distributions::SecondaryDecayRangePositionDistribution);

#endif // SIREN_SecondaryDecayRangePositionDistribution_H
