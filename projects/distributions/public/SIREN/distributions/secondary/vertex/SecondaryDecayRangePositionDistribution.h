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
#include "SIREN/math/Matrix3D.h"
#include "SIREN/math/Vector3D.h"

namespace siren { namespace detector { class DetectorModel; } }
namespace siren { namespace geometry { class Geometry; } }
namespace siren { namespace utilities { class SIREN_random; } }

namespace siren {
namespace distributions {

/**
 * Places a secondary vertex on the parent ray, preferring positions from which
 * a daughter of mass m_d can reach a fiducial volume and decay or interact in it.
 * With t the parent interaction depth from the start of the ray in the detector,
 * T its total and kappa the parent interaction density, the density per length is
 *
 *   q(s) = kappa(s) exp(-t) [ (1 - eps) P_K(t) / N_P + eps / (1 - exp(-T)) ],
 *
 * where eps = physical_share and N_P = int_0^T exp(-t) P_K(t) dt. P_K interpolates
 * log P linearly in t between fixed points on the ray, and P = A D:
 *
 *   A = c exp(-b^2 / (2 w^2)),  c = sigma_V^2 / w^2,  w^2 = sigma_V^2 + d^2 tan^2(theta),
 *   D = c P_2 + (1 - c) D_line.
 *
 * sigma_V^2 is the variance of the volume transverse to the parent direction,
 * b the impact parameter of the parent ray and d the distance to the center of
 * the volume.
 * theta = daughter_angle_scale * atan(m_d / p_d), with daughter momentum
 * p_d = daughter_momentum_fraction * sqrt(E_p^2 - m_d^2). P_2 is the probability
 * that a daughter along the parent ray decays or interacts in the volume; D_line
 * the same along the line to the center, for a sphere of the size of the volume
 * in that direction. The proposal P only shapes the density, so weights are exact
 * for any P. A parent with E_p <= m_d cannot produce the daughter.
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
    double daughter_angle_scale_ = 1.0;
    double physical_share_ = 0.05;
    // Center (m) and second moments S_ij (m^2) of the fiducial volume.
    siren::math::Vector3D fiducial_center_;
    siren::math::Matrix3D fiducial_moments_;

    // Restores an archived object without recomputing the moments.
    SecondaryDecayRangePositionDistribution(
        std::shared_ptr<siren::geometry::Geometry> fiducial_volume,
        std::shared_ptr<siren::interactions::InteractionCollection> daughter_interactions,
        double daughter_mass, double daughter_momentum_fraction, double max_length,
        double daughter_angle_scale, double physical_share,
        siren::math::Vector3D const & fiducial_center,
        siren::math::Matrix3D const & fiducial_moments);
    void CheckSettings() const;
    // The numerical settings, in the order equal() and less() compare them.
    auto NumericalSettings() const {
        return std::tie(daughter_mass_, daughter_momentum_fraction_, max_length_, daughter_angle_scale_, physical_share_);
    }

    std::shared_ptr<DensityContext> BuildDensityContext(
        std::shared_ptr<siren::detector::DetectorModel const> detector_model,
        std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
        siren::dataclasses::InteractionRecord const & record) const;

public:
    SecondaryDecayRangePositionDistribution();
    // fiducial_volume: the volume in which the daughter should interact or decay.
    // daughter_interactions: the cross sections and decays of the daughter.
    // daughter_mass: the daughter mass in GeV.
    // daughter_momentum_fraction: the fraction, in (0, 1], of the largest momentum the daughter can have.
    // max_length: in m from the parent initial position; infinite by default.
    // daughter_angle_scale: theta in units of atan(m_d / p_d); positive.
    // physical_share: the share eps, in (0, 1], of the plain physical vertex density.
    // A wrong setting raises siren::utilities::ConfigurationError.
    SecondaryDecayRangePositionDistribution(
        std::shared_ptr<siren::geometry::Geometry> fiducial_volume,
        std::shared_ptr<siren::interactions::InteractionCollection> daughter_interactions,
        double daughter_mass,
        double daughter_momentum_fraction = 1.0,
        double max_length = std::numeric_limits<double>::infinity(),
        double daughter_angle_scale = 1.0,
        double physical_share = 0.05);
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

    // Center (m) and second moments S_ij (m^2) of the fiducial volume.
    siren::math::Vector3D const & FiducialCenter() const { return fiducial_center_; }
    siren::math::Matrix3D const & FiducialMoments() const { return fiducial_moments_; }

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
        archive(::cereal::make_nvp("DaughterAngleScale", daughter_angle_scale_));
        archive(::cereal::make_nvp("PhysicalShare", physical_share_));
        archive(::cereal::make_nvp("FiducialCenter", fiducial_center_));
        archive(::cereal::make_nvp("FiducialMoments", fiducial_moments_));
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
        double daughter_angle_scale;
        double physical_share;
        siren::math::Vector3D fiducial_center;
        siren::math::Matrix3D fiducial_moments;
        archive(::cereal::make_nvp("FiducialVolume", fiducial_volume));
        archive(::cereal::make_nvp("DaughterInteractions", daughter_interactions));
        archive(::cereal::make_nvp("DaughterMass", daughter_mass));
        archive(::cereal::make_nvp("DaughterMomentumFraction", daughter_momentum_fraction));
        archive(::cereal::make_nvp("MaxLength", max_length));
        archive(::cereal::make_nvp("DaughterAngleScale", daughter_angle_scale));
        archive(::cereal::make_nvp("PhysicalShare", physical_share));
        archive(::cereal::make_nvp("FiducialCenter", fiducial_center));
        archive(::cereal::make_nvp("FiducialMoments", fiducial_moments));
        construct(fiducial_volume, daughter_interactions, daughter_mass,
                  daughter_momentum_fraction, max_length, daughter_angle_scale,
                  physical_share, fiducial_center, fiducial_moments);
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
