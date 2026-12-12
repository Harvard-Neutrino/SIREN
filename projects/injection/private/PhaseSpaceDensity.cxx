#include "SIREN/injection/PhaseSpaceDensity.h"

#include "OnShellParent.h"
#include "PhaseSpaceJacobian.h"

#include "SIREN/dataclasses/InteractionRecord.h"
#include "SIREN/math/TwoBodyKinematics.h"
#include "SIREN/utilities/Errors.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <tuple>

namespace siren {
namespace injection {

using siren::dataclasses::PhaseSpaceConvention;
using siren::dataclasses::PhaseSpaceMeasure;
using siren::dataclasses::PhaseSpaceTopology;
using siren::dataclasses::PhaseSpaceMeasureName;
using siren::dataclasses::PhaseSpaceTopologyName;
using MType = PhaseSpaceMeasure::Type;

// ================================================================ //
//  Table of allowed conversions                                      //
// ================================================================ //

int MeasureConvertibilityGroup(PhaseSpaceTopology topology,
                               PhaseSpaceMeasure const & measure)
{
    using T = PhaseSpaceMeasure::Type;
    if (measure.type == T::Unspecified) return -1;

    switch (topology) {

    case PhaseSpaceTopology::Decay2Body:
        switch (measure.type) {
            case T::CosThetaRest:
            case T::SolidAngleRest:
            case T::SolidAngleLab:
                return 0;
            default: return -1;
        }

    case PhaseSpaceTopology::Decay3Body:
        switch (measure.type) {
            case T::Recursive2Body:
            case T::DalitzPair:
            case T::HelicityAngles:
                return 0;
            case T::SolidAngleRest:
                return 1;
            default: return -1;
        }

    case PhaseSpaceTopology::DecayNBody:
        switch (measure.type) {
            case T::SolidAngleRest:
                return 0;
            default: return -1;
        }

    case PhaseSpaceTopology::Scatter2to2:
        // SolidAngleLab is excluded: ConvertPhaseSpaceDensity implements the
        // rest<->lab boost only for Decay2Body, so listing it here would
        // promise an auto-conversion that throws at evaluation time.
        switch (measure.type) {
            case T::SolidAngleRest:
            case T::MandelstamQ2:
            case T::MandelstamQ2Phi:
            case T::FixedMassY:
            case T::FixedMassYPhi:
                return 0;
            case T::BjorkenXY:
            case T::BjorkenXYPhi:
            case T::MandelstamQ2Y:
            case T::MandelstamQ2YPhi:
                return 1;
            default: return -1;
        }

    case PhaseSpaceTopology::Scatter2to3:
        switch (measure.type) {
            case T::Recursive2Body:
            case T::DalitzPair:
                return 0;
            case T::SolidAngleRest:
                return 1;
            default: return -1;
        }

    case PhaseSpaceTopology::Unspecified:
        return -1;
    }
    return -1;
}

bool MeasureHasExplicitAzimuth(PhaseSpaceMeasure const & measure) {
    using T = PhaseSpaceMeasure::Type;
    switch (measure.type) {
        case T::SolidAngleRest:
        case T::SolidAngleLab:
        case T::MandelstamQ2Phi:
        case T::FixedMassYPhi:
        case T::BjorkenXYPhi:
        case T::MandelstamQ2YPhi:
            return true;
        default:
            return false;
    }
}

bool MeasureIntegratesAzimuth(PhaseSpaceMeasure const & measure) {
    using T = PhaseSpaceMeasure::Type;
    switch (measure.type) {
        case T::CosThetaRest:
        case T::MandelstamQ2:
        case T::FixedMassY:
        case T::BjorkenXY:
        case T::MandelstamQ2Y:
            return true;
        default:
            return false;
    }
}

PhaseSpaceMeasure MeasureWithExplicitAzimuth(PhaseSpaceMeasure const & measure) {
    using T = PhaseSpaceMeasure::Type;
    switch (measure.type) {
        case T::CosThetaRest: return PhaseSpaceMeasure::SolidAngleRest();
        case T::MandelstamQ2:  return PhaseSpaceMeasure::MandelstamQ2Phi();
        case T::FixedMassY:    return PhaseSpaceMeasure::FixedMassYPhi();
        case T::BjorkenXY:     return PhaseSpaceMeasure::BjorkenXYPhi();
        case T::MandelstamQ2Y: return PhaseSpaceMeasure::MandelstamQ2YPhi();
        default:               return measure;
    }
}

bool PhaseSpaceDensityConvertible(PhaseSpaceTopology topology,
                                  PhaseSpaceMeasure const & from,
                                  PhaseSpaceMeasure const & to)
{
    if (from == to) return true;

    int from_family = MeasureConvertibilityGroup(topology, from);
    int to_family = MeasureConvertibilityGroup(topology, to);
    if (from_family < 0 || from_family != to_family) return false;

    // A pointwise conversion can lift a declared-uniform azimuth but never
    // integrate an explicit one.
    if (MeasureHasExplicitAzimuth(from) && MeasureIntegratesAzimuth(to)) {
        return false;
    }
    return true;
}

std::optional<PhaseSpaceMeasure> CommonMeasure(
    PhaseSpaceTopology topology,
    std::vector<PhaseSpaceMeasure> const & measures)
{
    if (measures.empty()) return std::nullopt;
    if (std::all_of(measures.begin(), measures.end(),
            [&](PhaseSpaceMeasure const & measure) {
                return measure == measures.front();
            })) {
        return measures.front();
    }

    // Order of preference. Within a group of convertible measures, the ones
    // with an explicit azimuth come first, because an azimuth-integrated
    // measure cannot receive them. Unspecified is absent: it converts to
    // nothing and nothing converts to it.
    static const MType preference[] = {
        MType::SolidAngleRest,
        MType::Recursive2Body,
        MType::MandelstamQ2Phi,
        MType::FixedMassYPhi,
        MType::MandelstamQ2YPhi,
        MType::BjorkenXYPhi,
        MType::MandelstamQ2,
        MType::FixedMassY,
        MType::MandelstamQ2Y,
        MType::BjorkenXY,
        MType::HelicityAngles,
        MType::DalitzPair,
        MType::SolidAngleLab,
        MType::CosThetaRest,
    };

    for (MType type : preference) {
        // Among given measures of this type, the smallest particle indices
        // win, so that the choice does not depend on the order of the list.
        std::optional<PhaseSpaceMeasure> common;
        for (PhaseSpaceMeasure const & candidate : measures) {
            if (candidate.type != type) continue;
            bool receives_all = std::all_of(measures.begin(), measures.end(),
                [&](PhaseSpaceMeasure const & source) {
                    return PhaseSpaceDensityConvertible(
                        topology, source, candidate);
                });
            if (!receives_all) continue;
            if (!common ||
                std::tie(candidate.spectator, candidate.pair_first,
                         candidate.pair_second)
                < std::tie(common->spectator, common->pair_first,
                           common->pair_second)) {
                common = candidate;
            }
        }
        if (common) return common;
    }
    return std::nullopt;
}

// The convention in which densities given in `conventions` can be compared:
// their common topology and the measure chosen by CommonMeasure. Raises if
// the list is empty, the topologies differ or no common measure exists.
PhaseSpaceConvention CommonConvention(
    std::vector<PhaseSpaceConvention> const & conventions)
{
    if (conventions.empty()) {
        throw siren::utilities::MeasureCompatibilityError(
            "CommonConvention needs at least one convention "
            "[siren-docs: errors#measure-compat]");
    }
    std::vector<PhaseSpaceMeasure> measures;
    for (PhaseSpaceConvention const & convention : conventions) {
        if (convention.topology != conventions.front().topology) {
            std::ostringstream oss;
            oss << "Final-state densities have different topologies ("
                << PhaseSpaceTopologyName(
                    conventions.front().topology)
                << " and "
                << PhaseSpaceTopologyName(
                    convention.topology)
                << "); there is no common pointwise convention "
                << "[siren-docs: errors#measure-compat]";
            throw siren::utilities::MeasureCompatibilityError(oss.str());
        }
        measures.push_back(convention.measure);
    }

    auto measure = CommonMeasure(conventions.front().topology, measures);
    if (!measure) {
        std::ostringstream oss;
        oss << "Final-state densities use incompatible measures (";
        for (std::size_t i = 0; i < measures.size(); ++i) {
            if (i > 0) oss << (i + 1 == measures.size() ? " and " : ", ");
            oss << PhaseSpaceMeasureName(measures[i]);
        }
        oss << ") within "
            << PhaseSpaceTopologyName(
                conventions.front().topology)
            << "; there is no common pointwise convention "
            << "[siren-docs: errors#measure-compat]";
        throw siren::utilities::MeasureCompatibilityError(oss.str());
    }
    return {conventions.front().topology, *measure};
}

// ================================================================ //
//  Measure conversion (density Jacobians)                            //
// ================================================================ //

namespace {

[[noreturn]] void ThrowUnconvertible(
    const char * reason,
    PhaseSpaceMeasure const & from,
    PhaseSpaceMeasure const & to,
    PhaseSpaceTopology topology)
{
    std::ostringstream oss;
    oss << "ConvertPhaseSpaceDensity: " << reason << " (from "
        << PhaseSpaceMeasureName(from) << " to " << PhaseSpaceMeasureName(to)
        << " in " << PhaseSpaceTopologyName(topology) << " topology; "
        << "from factorization indices [spectator=" << from.spectator
        << ", pair_first=" << from.pair_first
        << ", pair_second=" << from.pair_second << "], "
        << "to factorization indices [spectator=" << to.spectator
        << ", pair_first=" << to.pair_first
        << ", pair_second=" << to.pair_second << "])"
        << " [siren-docs: errors#measure-compat]";
    throw siren::utilities::MeasureCompatibilityError(oss.str());
}

} // anonymous namespace

double ConvertPhaseSpaceDensity(
    double density,
    PhaseSpaceMeasure const & from,
    PhaseSpaceMeasure const & to,
    PhaseSpaceTopology topology,
    siren::dataclasses::InteractionRecord const & record)
{
    if (from == to) return density;
    // Zero is still a density with a convention. Do not let it silently pass
    // an unsupported conversion, but avoid demanding record kinematics for a
    // supported conversion whose result is necessarily zero.
    if (density == 0.0 &&
        PhaseSpaceDensityConvertible(topology, from, to)) {
        return density;
    }
    // Recursive2Body and HelicityAngles name the spectator and the pair by
    // their index among the record's secondaries: three distinct particles.
    for (PhaseSpaceMeasure const * measure : {&from, &to}) {
        if (measure->type != MType::Recursive2Body &&
            measure->type != MType::HelicityAngles)
            continue;
        int const n = static_cast<int>(std::min(
            record.secondary_masses.size(), record.secondary_momenta.size()));
        int const i = measure->spectator;
        int const j = measure->pair_first;
        int const k = measure->pair_second;
        if (i < 0 || j < 0 || k < 0 || i >= n || j >= n || k >= n)
            ThrowUnconvertible(
                "factorization index outside the record's secondaries",
                from, to, topology);
        if (i == j || i == k || j == k)
            ThrowUnconvertible(
                "factorization indices must name three distinct secondaries",
                from, to, topology);
    }
    if (topology == PhaseSpaceTopology::Decay2Body &&
        from.type == MType::CosThetaRest &&
        (to.type == MType::SolidAngleRest || to.type == MType::SolidAngleLab)) {
        return ConvertPhaseSpaceDensity(density / (2.0 * M_PI),
            PhaseSpaceMeasure::SolidAngleRest(), to, topology, record);
    }
    namespace J = siren::injection::phase_space_jacobian;

    // ---- Decay2Body: SolidAngleRest <-> SolidAngleLab ----

    if (topology == PhaseSpaceTopology::Decay2Body &&
        from.type == MType::SolidAngleLab &&
        to.type == MType::SolidAngleLab) {
        double rest_density = ConvertPhaseSpaceDensity(
            density, from, PhaseSpaceMeasure::SolidAngleRest(),
            topology, record);
        return ConvertPhaseSpaceDensity(
            rest_density, PhaseSpaceMeasure::SolidAngleRest(), to,
            topology, record);
    }

    if (topology == PhaseSpaceTopology::Decay2Body &&
        ((from.type == MType::SolidAngleRest &&
          to.type == MType::SolidAngleLab) ||
         (from.type == MType::SolidAngleLab &&
          to.type == MType::SolidAngleRest)))
    {
        if (record.secondary_masses.size() < 2 ||
            record.secondary_momenta.size() < 2)
            ThrowUnconvertible(
                "Decay2Body rest<->lab requires 2 secondary masses and momenta",
                from, to, topology);

        PhaseSpaceMeasure const & lab_measure =
            from.type == MType::SolidAngleLab ? from : to;
        int daughter_index = lab_measure.spectator;
        if (daughter_index < 0 || daughter_index > 1)
            ThrowUnconvertible(
                "Decay2Body SolidAngleLab daughter index must be 0 or 1",
                from, to, topology);
        int other_index = 1 - daughter_index;

        double M = record.primary_mass;
        double m_A = record.secondary_masses[daughter_index];
        double m_B = record.secondary_masses[other_index];
        double p_rest = siren::math::TwoBodyRestMomentum(M, m_A, m_B);
        double E_rest = siren::math::TwoBodyRestEnergy(M, m_A, m_B);

        if (!detail::OnShellParentValid(record))
            ThrowUnconvertible("invalid on-shell two-body decay parent", from, to, topology);
        double px = record.primary_momentum[1];
        double py = record.primary_momentum[2];
        double pz = record.primary_momentum[3];
        double p_parent = std::hypot(px, py, pz);
        // Parent at rest: lab and rest frames coincide.
        if (p_parent == 0.0) return density;

        if (!(p_rest > 0.0))
            ThrowUnconvertible(
                "record's parent mass is at or below the two-body "
                "threshold for these daughter masses",
                from, to, topology);

        double E_parent = std::hypot(M, p_parent);
        double beta_parent = p_parent / E_parent;
        double gamma_parent = E_parent / M;

        auto const & daughter_momentum =
            record.secondary_momenta[daughter_index];
        double px_A = daughter_momentum[1];
        double py_A = daughter_momentum[2];
        double pz_A = daughter_momentum[3];
        double p_A = std::hypot(px_A, py_A, pz_A);
        if (!(p_A > 0.0) || !std::isfinite(p_A))
            ThrowUnconvertible(
                "daughter momentum is zero or non-finite, so the lab "
                "angle is undefined for this record",
                from, to, topology);

        if (!std::isfinite(daughter_momentum[0]))
            ThrowUnconvertible("daughter energy must be finite", from, to, topology);

        auto solutions = siren::math::SolveLabAngleFromMomenta(
            beta_parent, gamma_parent, p_rest, E_rest, m_A,
            {px, py, pz}, {px_A, py_A, pz_A});

        double best_J = 0.0;
        double best_dist = std::numeric_limits<double>::infinity();
        for (auto const & sol : solutions) {
            if (!sol.valid) continue;
            double dist = std::abs(sol.p_lab - p_A);
            if (dist < best_dist) {
                best_dist = dist;
                best_J = sol.jacobian;
            }
        }
        // An unconvertible point must not pass through unconverted.
        if (best_J <= 0.0 || !std::isfinite(best_J))
            ThrowUnconvertible(
                !std::isfinite(best_dist)
                    ? "no lab<->rest solution matches this record (lab "
                      "angle outside the kinematically allowed cone; "
                      "inconsistent record?)"
                    : "lab<->rest Jacobian is singular at this point "
                      "(record sits on the critical-angle fold)",
                from, to, topology);

        if (from.type == MType::SolidAngleRest) {
            return density / best_J;
        } else {
            return density * best_J;
        }
    }

    // ---- Scatter2to2 conversions ----

    if (topology == PhaseSpaceTopology::Scatter2to2) {
        if (MeasureHasExplicitAzimuth(from) &&
            MeasureIntegratesAzimuth(to)) {
            ThrowUnconvertible(
                "cannot marginalize an explicit azimuth pointwise; evaluate "
                "the mixture in an explicit-azimuth measure",
                from, to, topology);
        }

        // Lift an azimuth-integrated physical density using its declared
        // uniform conditional p(phi)=1/(2*pi). Opaque/nonuniform omitted
        // azimuths must use Unspecified rather than one of these measures.
        if (MeasureIntegratesAzimuth(from) &&
            MeasureHasExplicitAzimuth(to)) {
            PhaseSpaceMeasure lifted = MeasureWithExplicitAzimuth(from);
            double joint_density = density / (2.0 * M_PI);
            if (lifted == to) return joint_density;
            return ConvertPhaseSpaceDensity(
                joint_density, lifted, to, topology, record);
        }

        // Bjorken (x,y) <-> (Q2,y). These measures have two non-azimuthal
        // coordinates; they are intentionally distinct from one-dimensional
        // MandelstamQ2.
        bool bjorken_to_q2y =
            (from.type == MType::BjorkenXY &&
             to.type == MType::MandelstamQ2Y) ||
            (from.type == MType::BjorkenXYPhi &&
             to.type == MType::MandelstamQ2YPhi);
        if (bjorken_to_q2y) {
            auto it = record.interaction_parameters.find("bjorken_y");
            if (it == record.interaction_parameters.end())
                it = record.interaction_parameters.find("y");
            if (it == record.interaction_parameters.end())
                ThrowUnconvertible(
                    "requires 'bjorken_y' (or 'y') in interaction_parameters",
                    from, to, topology);
            return J::BjorkenXYDensityToQ2YDensity(
                density, it->second, record.target_mass,
                record.primary_momentum[0]);
        }
        bool q2y_to_bjorken =
            (from.type == MType::MandelstamQ2Y &&
             to.type == MType::BjorkenXY) ||
            (from.type == MType::MandelstamQ2YPhi &&
             to.type == MType::BjorkenXYPhi);
        if (q2y_to_bjorken) {
            auto it = record.interaction_parameters.find("bjorken_y");
            if (it == record.interaction_parameters.end())
                it = record.interaction_parameters.find("y");
            if (it == record.interaction_parameters.end())
                ThrowUnconvertible(
                    "requires 'bjorken_y' (or 'y') in interaction_parameters",
                    from, to, topology);
            return J::Q2YDensityToBjorkenXYDensity(
                density, it->second, record.target_mass,
                record.primary_momentum[0]);
        }

        // MandelstamQ2 <-> fixed-mass one-dimensional y. Unlike Bjorken
        // (x,y), this Jacobian has no extra factor of y.
        bool y_to_q2 =
            (from.type == MType::FixedMassY &&
             to.type == MType::MandelstamQ2) ||
            (from.type == MType::FixedMassYPhi &&
             to.type == MType::MandelstamQ2Phi);
        if (y_to_q2) {
            return J::FixedMassYDensityToMandelstamQ2Density(
                density, record.target_mass, record.primary_momentum[0]);
        }
        bool q2_to_y =
            (from.type == MType::MandelstamQ2 &&
             to.type == MType::FixedMassY) ||
            (from.type == MType::MandelstamQ2Phi &&
             to.type == MType::FixedMassYPhi);
        if (q2_to_y) {
            return J::MandelstamQ2DensityToFixedMassYDensity(
                density, record.target_mass, record.primary_momentum[0]);
        }

        // SolidAngleRest <-> MandelstamQ2Phi retains azimuth and is therefore
        // an ordinary pointwise Jacobian with no 2*pi factor.
        if (from.type == MType::SolidAngleRest &&
            to.type == MType::MandelstamQ2Phi) {
            if (record.secondary_masses.size() < 2)
                ThrowUnconvertible(
                    "SolidAngleRest<->MandelstamQ2Phi requires 2 secondary masses",
                    from, to, topology);
            double E = record.primary_momentum[0];
            double s = record.primary_mass * record.primary_mass
                     + record.target_mass * record.target_mass
                     + 2.0 * record.target_mass * E;
            return J::SolidAngleRestDensityToMandelstamQ2PhiDensity(
                density, s, record.primary_mass, record.target_mass,
                record.secondary_masses[0], record.secondary_masses[1]);
        }
        if (from.type == MType::MandelstamQ2Phi &&
            to.type == MType::SolidAngleRest) {
            if (record.secondary_masses.size() < 2)
                ThrowUnconvertible(
                    "SolidAngleRest<->MandelstamQ2Phi requires 2 secondary masses",
                    from, to, topology);
            double E = record.primary_momentum[0];
            double s = record.primary_mass * record.primary_mass
                     + record.target_mass * record.target_mass
                     + 2.0 * record.target_mass * E;
            return J::MandelstamQ2PhiDensityToSolidAngleRestDensity(
                density, s, record.primary_mass, record.target_mass,
                record.secondary_masses[0], record.secondary_masses[1]);
        }

        // Compose the remaining fixed-mass measures through a Q2 coordinate
        // with the same azimuth treatment.
        auto fixed_marginal = [](MType type) {
            return type == MType::MandelstamQ2
                || type == MType::FixedMassY;
        };
        if (fixed_marginal(from.type) && fixed_marginal(to.type)) {
            double d = ConvertPhaseSpaceDensity(density, from,
                PhaseSpaceMeasure::MandelstamQ2(), topology, record);
            return ConvertPhaseSpaceDensity(d, PhaseSpaceMeasure::MandelstamQ2(),
                to, topology, record);
        }
        auto fixed_joint = [](MType type) {
            return type == MType::SolidAngleRest
                || type == MType::MandelstamQ2Phi
                || type == MType::FixedMassYPhi;
        };
        if (fixed_joint(from.type) && fixed_joint(to.type)) {
            double d = ConvertPhaseSpaceDensity(density, from,
                PhaseSpaceMeasure::MandelstamQ2Phi(), topology, record);
            return ConvertPhaseSpaceDensity(d, PhaseSpaceMeasure::MandelstamQ2Phi(),
                to, topology, record);
        }

        if (from.type == MType::SolidAngleLab || to.type == MType::SolidAngleLab) {
            ThrowUnconvertible(
                "SolidAngleLab boost conversions are only implemented for "
                "Decay2Body topology (the rest<->lab Jacobian is the "
                "parent-rest-frame two-body boost; a topology-correct CM "
                "boost for scattering is not implemented)",
                from, to, topology);
        }
    }

    // ---- Decay3Body / Scatter2to3: 3-body measure conversions ----
    // Uses the measure's index fields to read the correct momenta.

    if (topology == PhaseSpaceTopology::Decay3Body ||
        topology == PhaseSpaceTopology::Scatter2to3) {

        // Different Dalitz pair choices are related by a linear change among
        // the three pair invariants, whose absolute Jacobian is one. Do not
        // route this through the recursive two-body Jacobians below.
        if (from.type == MType::DalitzPair &&
            to.type == MType::DalitzPair) {
            return density;
        }

        // For scattering, the parent mass in the Jacobian is the CM
        // energy sqrt(s), not the beam particle mass.
        double parent_mass = record.primary_mass;
        if (topology == PhaseSpaceTopology::Scatter2to3) {
            double E = record.primary_momentum[0];
            double m_beam = record.primary_mass;
            double m_target = record.target_mass;
            double s = m_beam * m_beam + m_target * m_target + 2.0 * m_target * E;
            if (s > 0) parent_mass = std::sqrt(s);
        }

        auto compute_s_pair = [&](PhaseSpaceMeasure const & m) -> double {
            auto const & p1 = record.secondary_momenta[m.pair_first];
            auto const & p2 = record.secondary_momenta[m.pair_second];
            double E = p1[0] + p2[0];
            double px = p1[1] + p2[1];
            double py = p1[2] + p2[2];
            double pz = p1[3] + p2[3];
            return E*E - px*px - py*py - pz*pz;
        };

        // Same recursive/helicity type, different indices:
        // cross-factorization conversion through Dalitz.
        if (from.type == to.type && from != to) {
            // Step 1: convert from's Recursive2Body to Dalitz using from's indices
            double s_pair_from = compute_s_pair(from);
            if (s_pair_from < 0)
                ThrowUnconvertible(
                    "negative 'from' pair invariant mass",
                    from, to, topology);
            double dalitz_density = J::Recursive2BodyDensityToDalitzDensity(
                density, parent_mass,
                record.secondary_masses[from.spectator],
                record.secondary_masses[from.pair_first],
                record.secondary_masses[from.pair_second], s_pair_from);

            // Step 2: convert Dalitz to to's Recursive2Body using to's indices
            double s_pair_to = compute_s_pair(to);
            if (s_pair_to < 0)
                ThrowUnconvertible(
                    "negative 'to' pair invariant mass",
                    from, to, topology);
            return J::DalitzDensityToRecursive2BodyDensity(
                dalitz_density, parent_mass,
                record.secondary_masses[to.spectator],
                record.secondary_masses[to.pair_first],
                record.secondary_masses[to.pair_second], s_pair_to);
        }

        // Recursive2Body and HelicityAngles share their coordinates, so the
        // conversion is the identity only for the same spectator and pair.
        // Other factorizations go through the Dalitz invariants as above.
        if ((from.type == MType::Recursive2Body && to.type == MType::HelicityAngles) ||
            (from.type == MType::HelicityAngles && to.type == MType::Recursive2Body)) {
            PhaseSpaceMeasure recursive_from = PhaseSpaceMeasure::Recursive2Body(
                from.spectator, from.pair_first, from.pair_second);
            PhaseSpaceMeasure recursive_to = PhaseSpaceMeasure::Recursive2Body(
                to.spectator, to.pair_first, to.pair_second);
            if (recursive_from == recursive_to) return density;
            return ConvertPhaseSpaceDensity(
                density, recursive_from, recursive_to, topology, record);
        }

        // Recursive2Body <-> DalitzPair
        if (from.type == MType::Recursive2Body && to.type == MType::DalitzPair) {
            double s_pair = compute_s_pair(from);
            if (s_pair < 0)
                ThrowUnconvertible(
                    "negative pair invariant mass",
                    from, to, topology);
            return J::Recursive2BodyDensityToDalitzDensity(
                density, parent_mass,
                record.secondary_masses[from.spectator],
                record.secondary_masses[from.pair_first],
                record.secondary_masses[from.pair_second], s_pair);
        }
        if (from.type == MType::DalitzPair && to.type == MType::Recursive2Body) {
            double s_pair = compute_s_pair(to);
            if (s_pair < 0)
                ThrowUnconvertible(
                    "negative pair invariant mass",
                    from, to, topology);
            return J::DalitzDensityToRecursive2BodyDensity(
                density, parent_mass,
                record.secondary_masses[to.spectator],
                record.secondary_masses[to.pair_first],
                record.secondary_masses[to.pair_second], s_pair);
        }

        // HelicityAngles <-> DalitzPair: compose through Recursive2Body
        if (from.type == MType::HelicityAngles && to.type == MType::DalitzPair) {
            PhaseSpaceMeasure intermediate = PhaseSpaceMeasure::Recursive2Body(
                from.spectator, from.pair_first, from.pair_second);
            return ConvertPhaseSpaceDensity(density, intermediate, to, topology, record);
        }
        if (from.type == MType::DalitzPair && to.type == MType::HelicityAngles) {
            PhaseSpaceMeasure intermediate = PhaseSpaceMeasure::Recursive2Body(
                to.spectator, to.pair_first, to.pair_second);
            return ConvertPhaseSpaceDensity(density, from, intermediate, topology, record);
        }
    }

    ThrowUnconvertible(
        "no conversion implemented for this measure pair and topology",
        from, to, topology);
}

double ConvertPhaseSpaceDensity(
    double density,
    siren::dataclasses::PhaseSpaceConvention const & from,
    siren::dataclasses::PhaseSpaceConvention const & to,
    siren::dataclasses::InteractionRecord const & record)
{
    if (from.topology != to.topology) {
        std::ostringstream oss;
        oss << "ConvertPhaseSpaceDensity: the density is given for the "
            << PhaseSpaceTopologyName(from.topology)
            << " topology (measure " << PhaseSpaceMeasureName(from.measure)
            << "), but it was requested for the "
            << PhaseSpaceTopologyName(to.topology)
            << " topology (measure " << PhaseSpaceMeasureName(to.measure)
            << ") [siren-docs: errors#measure-compat]";
        throw siren::utilities::MeasureCompatibilityError(oss.str());
    }
    return ConvertPhaseSpaceDensity(
        density, from.measure, to.measure, to.topology, record);
}

} // namespace injection
} // namespace siren
