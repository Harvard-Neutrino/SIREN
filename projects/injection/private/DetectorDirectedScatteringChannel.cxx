#include "SIREN/injection/DetectorDirectedScatteringChannel.h"

#include "DetectorDirectedChannelUtils.h"
#include "SIREN/dataclasses/RecordKinematics.h"

#include "SIREN/dataclasses/InteractionRecord.h"
#include "SIREN/injection/GeometryVolume.h"
#include "SIREN/injection/InvariantMassMapping.h"
#include "SIREN/injection/PhaseSpaceJacobian.h"
#include "SIREN/math/Vector3D.h"
#include "SIREN/utilities/Errors.h"
#include "SIREN/utilities/Random.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>
#include <stdexcept>
#include <utility>

namespace siren {
namespace injection {

namespace {

using siren::math::FourMomentum;
using siren::dataclasses::PrimaryMomentum;
using siren::dataclasses::SecondaryMomentum;
using siren::dataclasses::SetSecondaryMomentum;

std::optional<FourMomentum> TryBeamMomentum(siren::dataclasses::InteractionRecord const & record) {
    auto raw = PrimaryMomentum(record);
    if (!std::isfinite(raw.Energy()) || !std::isfinite(record.target_mass) ||
        !(record.target_mass > 0.0)) return std::nullopt;
    try {
        auto beam = FourMomentum::FromMass(record.primary_mass, raw.Momentum());
        if (!(beam.Energy() > 0.0) ||
            std::abs(raw.Energy() - beam.Energy()) > 2e-5 * beam.Energy()) return std::nullopt;
        return beam;
    } catch (std::domain_error const &) {
        return std::nullopt;
    }
}

FourMomentum BeamMomentum(siren::dataclasses::InteractionRecord const & record) {
    auto beam = TryBeamMomentum(record);
    if (!beam) {
        throw siren::utilities::InjectionFailure(
            siren::utilities::FailureReason::KinematicallyForbidden,
            "Directed scattering needs an on-shell beam and a positive stationary target mass");
    }
    return *beam;
}

struct ScatteringCM {
    double s, incoming, outgoing;
    bool Open() const { return incoming > 0.0 && outgoing > 0.0; }
};

ScatteringCM CenterOfMass(double energy, double m1, double m2, double m3, double m4) {
    double s = m1*m1 + m2*m2 + 2.*m2*energy;
    return {s, siren::math::TwoBodyRestMomentumFromS(s, m1, m2),
               siren::math::TwoBodyRestMomentumFromS(s, m3, m4)};
}

double ComputeQ2(FourMomentum const & p1, FourMomentum const & p3, FourMomentum const & p4,
                 double m1, double m2, double m3, double m4, double s)
{
    auto beam = p1.Momentum();
    auto final = p3.Momentum();
    double k1 = beam.magnitude(), k3 = final.magnitude();
    double plus1 = p1.Energy() + k1, plus3 = p3.Energy() + k3;
    double minus_difference = m3*(m3/plus3) - m1*(m1/plus1);
    double radial = (plus1 - plus3) * minus_difference;
    double angular = 0.0;
    if (k1 > 0.0 && k3 > 0.0) {
        auto axis = beam / k1;
        auto difference = axis - final / k3;
        angular = k1 * k3 * siren::math::scalar_product(difference, difference);
        if (m1 == 0.0 && m3 == 0.0) {
            // For nearly parallel oblique rays, component rounding can dominate the angle.
            double angular_scale = k1 * k3 * (
                std::abs(axis.GetX() * difference.GetX()) +
                std::abs(axis.GetY() * difference.GetY()) +
                std::abs(axis.GetZ() * difference.GetZ()));
            double gap = std::fma(-m4, m4, s);
            double energy_scale = std::abs(gap) + 2.0 * m2 * k3;
            if (energy_scale < angular_scale) {
                double from_energy = std::fma(-2.0 * m2, k3, gap);
                double tolerance = 16.0 * std::numeric_limits<double>::epsilon() * angular_scale;
                if (from_energy >= 0.0 && std::abs(from_energy - angular) <= tolerance)
                    return from_energy;
            }
        }
    }
    double k4 = p4.Momentum().magnitude();
    if (p4.Energy() > 0.0 && (k4 > 0.0 || m4 > 0.0)) {
        double t4 = k4 * (k4/(std::hypot(k4, m4) + m4));
        double recoil_term = 2.*m2*t4, mass_term = (m2-m4)*(m2-m4);
        // Use the better-conditioned transfer when the hard beam and daughter almost coincide.
        if (recoil_term + mass_term < (plus1 + plus3) * std::abs(minus_difference))
            return recoil_term - mass_term;
    }
    return radial + angular;
}

bool Q2Range(ScatteringCM const & cm, double m1, double m2, double m3, double m4,
             double & q2min, double & q2max) {
    if (!cm.Open()) return false;
    double plus1 = std::hypot(m1, cm.incoming) + cm.incoming;
    double plus3 = std::hypot(m3, cm.outgoing) + cm.outgoing;
    double minus2 = m2*(m2/(std::hypot(m2, cm.incoming) + cm.incoming));
    double minus4 = m4*(m4/(std::hypot(m4, cm.outgoing) + cm.outgoing));
    // In the CM, plus1 + minus2 = plus3 + minus4 = sqrt(s).
    double difference = plus1 + plus3 < minus2 + minus4 ? plus1 - plus3 : minus4 - minus2;
    q2min = difference * (m3*(m3/plus3) - m1*(m1/plus1));
    q2max = q2min + 4.0 * cm.incoming * cm.outgoing;
    return q2max > q2min;
}

// The propagator-shaped proposal 1/(Q^2 + m_med^2)^2 is not normalizable
// across the t-channel pole at Q^2 = -m_med^2, which lies inside the
// kinematic window for mass-changing scattering with a light mediator.
// Sample and Density apply the same restriction, so the sliver below the
// pole carries zero proposal density from this channel (a mixture's
// physical channel covers it).  Returns false when no part of the window
// lies above the pole.
bool RestrictToAbovePropagatorPole(
    double mediator_mass_squared, double & q2min, double q2max) {
    double span_above = q2max + mediator_mass_squared;
    if (!(span_above > 0.0)) return false;
    // The relative margin keeps Q^2 reconstructed from the record's
    // momenta resolvable against the pole offset; the importance weight
    // is flat in the offset because the physical amplitude shares the
    // propagator-squared shape.
    double q2_floor = -mediator_mass_squared + 1e-9 * span_above;
    if (q2min < q2_floor) q2min = q2_floor;
    return q2max > q2min;
}

} // anonymous namespace

DetectorDirectedScatteringChannel::DetectorDirectedScatteringChannel(
    std::shared_ptr<siren::geometry::Geometry const> target,
    int directed_index,
    Variable variable,
    DetectorDirected2BodyChannel::Mode mode,
    Q2Mode q2_mode,
    double mediator_mass,
    std::vector<double> q2_cdf_nodes,
    std::vector<double> q2_cdf_values,
    double volume)
    : target_(std::move(target))
    , directed_index_(directed_index)
    , variable_(variable)
    , mode_(mode)
    , q2_mode_(q2_mode)
    , mediator_mass_(mediator_mass)
{
    if (!target_) {
        throw std::runtime_error("DetectorDirectedScatteringChannel requires a target geometry");
    }
    if (directed_index_ < 0 || directed_index_ > 1) {
        throw std::invalid_argument("directed_index must be 0 or 1");
    }
    if ((variable_ != Variable::Q2 && variable_ != Variable::BjorkenY &&
         variable_ != Variable::RecoilY) ||
        (q2_mode_ != Q2Mode::Geometry && q2_mode_ != Q2Mode::Propagator &&
         q2_mode_ != Q2Mode::Tabulated) ||
        (mode_ != DetectorDirected2BodyChannel::Mode::Cone &&
         mode_ != DetectorDirected2BodyChannel::Mode::Volume)) {
        throw std::invalid_argument("Unknown directed scattering mode or variable");
    }
    target_volume_ = ResolveDetectorDirectedVolume(
        *target_, mode_ == DetectorDirected2BodyChannel::Mode::Volume, volume);

    if (q2_mode_ != Q2Mode::Geometry) {
        if (variable_ != Variable::Q2) {
            throw std::runtime_error(
                "DetectorDirectedScatteringChannel: Propagator/Tabulated Q2 mode "
                "requires Variable::Q2");
        }
        if (q2_mode_ == Q2Mode::Propagator &&
            (!std::isfinite(mediator_mass_) || !(mediator_mass_ > 0.0))) {
            throw std::runtime_error(
                "DetectorDirectedScatteringChannel: Propagator Q2 mode requires "
                "mediator_mass > 0");
        }
        if (q2_mode_ == Q2Mode::Tabulated &&
            (q2_cdf_nodes.size() < 2 || q2_cdf_nodes.size() != q2_cdf_values.size())) {
            throw std::runtime_error(
                "DetectorDirectedScatteringChannel: Tabulated Q2 mode requires "
                "matching q2_cdf_nodes / q2_cdf_values arrays of length >= 2");
        }
        if (q2_mode_ == Q2Mode::Tabulated) {
            q2_cdf_table_ = std::make_shared<TabulatedMappingTable>(
                std::move(q2_cdf_nodes), std::move(q2_cdf_values));
        }
    }
}

void DetectorDirectedScatteringChannel::SetVolume(double volume) {
    // Validated like the constructor argument.
    target_volume_ = ResolveDetectorDirectedVolume(
        *target_, mode_ == DetectorDirected2BodyChannel::Mode::Volume, volume);
}

PhaseSpaceMeasure DetectorDirectedScatteringChannel::Measure() const {
    if (variable_ == Variable::Q2) {
        return PhaseSpaceMeasure::MandelstamQ2Phi();
    }
    // BjorkenY and RecoilY are one-dimensional fixed-mass y variables. They
    // differ by an affine map with unit absolute slope and both satisfy
    // |dQ2/dy| = 2 M_target E_in. They are not the DIS dx dy measure.
    return PhaseSpaceMeasure::FixedMassYPhi();
}

bool DetectorDirectedScatteringChannel::DirectingActive(
    siren::dataclasses::InteractionRecord const & record) const
{
    auto beam = TryBeamMomentum(record);
    if (!beam) return false;
    if (!siren::dataclasses::HasSecondaryStorage(record, 2) ||
        directed_index_ < 0 || directed_index_ > 1) {
        return false;
    }

    if (q2_mode_ != Q2Mode::Geometry) return true;

    int other_index = 1 - directed_index_;
    FourMomentum const & p1 = *beam;
    double m2 = record.target_mass;
    double m3 = record.secondary_masses[directed_index_];
    double m4 = record.secondary_masses[other_index];
    auto cm = CenterOfMass(p1.Energy(), record.primary_mass, m2, m3, m4);
    if (!cm.Open()) return false;
    auto total = FourMomentum::FromMass(std::sqrt(cm.s), p1.Momentum());

    siren::math::Vector3D vertex = siren::dataclasses::InteractionVertex(record);
    auto geometry = detail::ClassifyDirectedRegime(
        total.Energy(), total.Momentum().GetX(), total.Momentum().GetY(), total.Momentum().GetZ(),
        std::sqrt(cm.s), m3, m4, vertex, *target_, cm.outgoing);
    return detail::IsDirectedStepActive(
        geometry.regime, geometry.inside_geometry);
}

void DetectorDirectedScatteringChannel::Sample(
    std::shared_ptr<siren::utilities::SIREN_random> random,
    std::shared_ptr<siren::detector::DetectorModel const>,
    siren::dataclasses::InteractionRecord & record) const
{
    siren::dataclasses::RequireSecondaryStorage(
        record, 2, "DetectorDirectedScatteringChannel");
    if (directed_index_ < 0 || directed_index_ > 1) {
        throw std::runtime_error("directed_index must be 0 or 1");
    }

    if (q2_mode_ != Q2Mode::Geometry) {
        SampleFromQ2Mapping(random, record);
        return;
    }

    int other_index = 1 - directed_index_;
    FourMomentum p1 = BeamMomentum(record);
    double m1 = record.primary_mass;
    double m2 = record.target_mass;
    double m3 = record.secondary_masses[directed_index_];
    double m4 = record.secondary_masses[other_index];

    auto cm = CenterOfMass(p1.Energy(), m1, m2, m3, m4);
    if (!cm.Open()) {
        throw siren::utilities::InjectionFailure(
            "DetectorDirectedScatteringChannel: no physical 2->2 phase space");
    }
    auto total = FourMomentum::FromMass(std::sqrt(cm.s), p1.Momentum());

    siren::math::Vector3D vertex = siren::dataclasses::InteractionVertex(record);

    // A target-at-rest 2->2 scatter is a two-body decay of the total
    // four-momentum. The shared regime machinery intersects the detector and
    // kinematic cones and uses a deterministic uniform-CM fallback when
    // pointing is impossible or adds no support restriction.
    auto step = detail::SampleDirectedStep(
        total.Energy(), total.Momentum().GetX(), total.Momentum().GetY(), total.Momentum().GetZ(),
        std::sqrt(cm.s), m3, m4,
        vertex, *target_, target_volume_, mode_, random,
        detail::DirectedBranchSelection::Uniform, cm.outgoing);

    auto directed = FourMomentum::FromMass(m3, step.lab_dir * step.p_lab);
    auto other = FourMomentum::FromMass(m4, step.partner);

    SetSecondaryMomentum(record, directed_index_, directed);
    SetSecondaryMomentum(record, other_index, other);

    double Q2 = ComputeQ2(p1, directed, other, m1, m2, m3, m4, cm.s);
    double energy_loss_y = 1.0 - directed.Energy() / p1.Energy();
    double recoil_y = (directed.Energy() - m3) / p1.Energy();
    record.interaction_parameters["energy"] = p1.Energy();
    record.interaction_parameters["Q2"] = Q2;
    record.interaction_parameters["bjorken_y"] = energy_loss_y;
    record.interaction_parameters["recoil_y"] = recoil_y;
}

double DetectorDirectedScatteringChannel::Density(
    std::shared_ptr<siren::detector::DetectorModel const>,
    siren::dataclasses::InteractionRecord const & record) const
{
    if (!siren::dataclasses::HasSecondaryStorage(record, 2) ||
        directed_index_ < 0 || directed_index_ > 1) {
        return 0.0;
    }

    if (q2_mode_ != Q2Mode::Geometry) {
        return DensityFromQ2Mapping(record);
    }

    int other_index = 1 - directed_index_;
    auto beam = TryBeamMomentum(record);
    if (!beam) return 0.0;
    FourMomentum const & p1 = *beam;
    FourMomentum directed = SecondaryMomentum(record, directed_index_);
    double p1_mag = p1.Momentum().magnitude();
    double directed_mag = directed.Momentum().magnitude();
    if (p1.Energy() <= 0.0 || p1_mag <= 0.0 || directed_mag <= 0.0) return 0.0;

    double m1 = record.primary_mass;
    double m2 = record.target_mass;
    double m3 = record.secondary_masses[directed_index_];
    double m4 = record.secondary_masses[other_index];

    auto cm = CenterOfMass(p1.Energy(), m1, m2, m3, m4);
    if (!cm.Open()) return 0.0;
    auto total = FourMomentum::FromMass(std::sqrt(cm.s), p1.Momentum());

    siren::math::Vector3D vertex = siren::dataclasses::InteractionVertex(record);

    double rest_density = detail::DensityDirectedStep(
        total.Energy(), total.Momentum().GetX(), total.Momentum().GetY(), total.Momentum().GetZ(),
        std::sqrt(cm.s), m3, m4,
        directed.Energy(),
        directed.Momentum().GetX(), directed.Momentum().GetY(), directed.Momentum().GetZ(),
        vertex, *target_, target_volume_, mode_,
        detail::DirectedBranchSelection::Uniform, cm.outgoing);
    if (rest_density <= 0.0) return 0.0;

    namespace J = siren::injection::phase_space_jacobian;
    double q2_density = rest_density / (2.0 * cm.incoming * cm.outgoing);
    if (variable_ == Variable::Q2) return q2_density;
    return J::MandelstamQ2DensityToFixedMassYDensity(
        q2_density, m2, p1.Energy());
}

void DetectorDirectedScatteringChannel::SampleFromQ2Mapping(
    std::shared_ptr<siren::utilities::SIREN_random> random,
    siren::dataclasses::InteractionRecord & record) const
{
    int other_index = 1 - directed_index_;
    FourMomentum p1 = BeamMomentum(record);
    double m1 = record.primary_mass;
    double m2 = record.target_mass;
    double m3 = record.secondary_masses[directed_index_];
    double m4 = record.secondary_masses[other_index];
    double p1_mag = p1.Momentum().magnitude();

    auto cm = CenterOfMass(p1.Energy(), m1, m2, m3, m4);
    double q2min = 0.0, q2max = 0.0;
    if (p1_mag <= 0.0 ||
        !Q2Range(cm, m1, m2, m3, m4, q2min, q2max)) {
        throw siren::utilities::InjectionFailure(
            "DetectorDirectedScatteringChannel: no valid Q2 range for mapping mode");
    }

    const double physical_min = q2min;
    double Q2;
    if (q2_mode_ == Q2Mode::Propagator) {
        double m_med2 = mediator_mass_ * mediator_mass_;
        if (!RestrictToAbovePropagatorPole(m_med2, q2min, q2max)) {
            throw siren::utilities::InjectionFailure(
                "Propagator Q2 window lies entirely at or below the "
                "t-channel pole for this event");
        }
        Q2 = PropagatorMapping(m_med2, q2min, q2max)
                 .Forward(random->Uniform(0.0, 1.0));
    } else {
        TabulatedMapping map(q2_cdf_table_, q2min, q2max);
        if (!map.HasSupport()) {
            throw siren::utilities::InjectionFailure(
                "Tabulated Q2 mapping has no support in the event's kinematic range");
        }
        Q2 = map.Forward(random->Uniform(0.0, 1.0));
    }

    double span = q2max - physical_min;
    double forward = std::clamp((Q2 - physical_min) / span, 0.0, 1.0);
    double backward = std::clamp((q2max - Q2) / span, 0.0, 1.0);
    double phi = random->Uniform(0.0, detail::kTwoPi);
    auto axis = p1.Momentum() / p1_mag;
    siren::math::Vector3D x, y;
    detail::SectorPerpFrame(axis, x, y);
    auto transverse = x * std::cos(phi) + y * std::sin(phi);
    double cm_p = cm.outgoing;
    auto rest = axis * (cm_p * (backward - forward))
              + transverse * (2.0 * cm_p * std::sqrt(forward * backward));
    auto frame = FourMomentum::FromMass(std::sqrt(cm.s), p1.Momentum());
    auto p3 = FourMomentum::FromMass(m3, rest).BoostToLab(frame);
    auto p4 = FourMomentum::FromMass(m4, -rest).BoostToLab(frame);

    SetSecondaryMomentum(record, directed_index_, p3);
    SetSecondaryMomentum(record, other_index, p4);

    double Q2_actual = ComputeQ2(p1, p3, p4, m1, m2, m3, m4, cm.s);
    record.interaction_parameters["energy"] = p1.Energy();
    record.interaction_parameters["Q2"] = Q2_actual;
    record.interaction_parameters["bjorken_y"] = 1.0 - p3.Energy() / p1.Energy();
    record.interaction_parameters["recoil_y"] = (p3.Energy() - m3) / p1.Energy();
}

double DetectorDirectedScatteringChannel::DensityFromQ2Mapping(
    siren::dataclasses::InteractionRecord const & record) const
{
    int other_index = 1 - directed_index_;
    auto beam = TryBeamMomentum(record);
    if (!beam) return 0.0;
    FourMomentum const & p1 = *beam;
    FourMomentum directed = SecondaryMomentum(record, directed_index_);
    if (p1.Energy() <= 0.0 || p1.Momentum().magnitude() <= 0.0 || directed.Momentum().magnitude() <= 0.0) {
        return 0.0;
    }

    double m1 = record.primary_mass;
    double m2 = record.target_mass;
    double m3 = record.secondary_masses[directed_index_];
    double m4 = record.secondary_masses[other_index];

    auto cm = CenterOfMass(p1.Energy(), m1, m2, m3, m4);
    double q2min = 0.0, q2max = 0.0;
    if (!Q2Range(cm, m1, m2, m3, m4, q2min, q2max)) return 0.0;

    double Q2 = ComputeQ2(p1, directed, SecondaryMomentum(record, other_index), m1, m2, m3, m4, cm.s);
    if (Q2 < q2min || Q2 > q2max) return 0.0;

    // The channel reports the full dQ2 dphi proposal density. The mapping is
    // normalized in Q2 and SampleFromQ2Mapping draws a uniform azimuth, so the
    // joint density carries the explicit 1/(2*pi) conditional.
    if (q2_mode_ == Q2Mode::Propagator) {
        double m_med2 = mediator_mass_ * mediator_mass_;
        if (!RestrictToAbovePropagatorPole(m_med2, q2min, q2max))
            return 0.0;
        return PropagatorMapping(m_med2, q2min, q2max)
                   .Density(Q2) / detail::kTwoPi;
    }
    return TabulatedMapping(q2_cdf_table_, q2min, q2max)
               .Density(Q2) / detail::kTwoPi;
}

} // namespace injection
} // namespace siren
