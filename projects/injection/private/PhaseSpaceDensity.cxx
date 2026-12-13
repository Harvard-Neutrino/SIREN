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
            case T::Q2:
            case T::Q2Phi:
            case T::FixedMassY:
            case T::FixedMassYPhi:
                return 0;
            case T::BjorkenXY:
            case T::BjorkenXYPhi:
            case T::Q2Y:
            case T::Q2YPhi:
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

bool MeasureIntegratesAzimuth(PhaseSpaceMeasure const & measure) {
    return siren::dataclasses::MeasureProperties(measure.type).integrates_azimuth;
}

PhaseSpaceMeasure MeasureWithExplicitAzimuth(PhaseSpaceMeasure const & measure) {
    if (!MeasureIntegratesAzimuth(measure)) return measure;
    PhaseSpaceMeasure lifted;
    lifted.type = siren::dataclasses::MeasureProperties(measure.type).azimuth_partner;
    return lifted;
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
    // integrate one that the density keeps.
    if (!MeasureIntegratesAzimuth(from) && MeasureIntegratesAzimuth(to)) {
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
        MType::Q2Phi,
        MType::FixedMassYPhi,
        MType::Q2YPhi,
        MType::BjorkenXYPhi,
        MType::Q2,
        MType::FixedMassY,
        MType::Q2Y,
        MType::BjorkenXY,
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
                std::tie(candidate.daughter, candidate.spectator,
                         candidate.pair_first, candidate.pair_second)
                < std::tie(common->daughter, common->spectator,
                           common->pair_first, common->pair_second)) {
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

namespace J = siren::injection::phase_space_jacobian;

// s = m^2 + M^2 + 2 M E for a beam of mass m and energy E on a target of
// mass M at rest.
double FixedTargetInvariantMassSquared(
    siren::dataclasses::InteractionRecord const & record)
{
    double m = record.primary_mass;
    double M = record.target_mass;
    double E = record.primary_momentum[0];
    return m * m + M * M + 2.0 * M * E;
}

// Decay2Body: the rest-frame and the lab-frame solid angle of one daughter.
// dOmega_lab / dOmega_rest is the Jacobian of the boost out of the parent
// rest frame, read from the daughter's lab momentum.
double ConvertTwoBodyDecayDensity(
    double density,
    PhaseSpaceMeasure const & from,
    PhaseSpaceMeasure const & to,
    siren::dataclasses::InteractionRecord const & record)
{
    if (from.type == MType::SolidAngleLab && to.type == MType::SolidAngleLab) {
        double rest_density = ConvertTwoBodyDecayDensity(
            density, from, PhaseSpaceMeasure::SolidAngleRest(), record);
        return ConvertTwoBodyDecayDensity(
            rest_density, PhaseSpaceMeasure::SolidAngleRest(), to, record);
    }

    if (record.secondary_masses.size() < 2 ||
        record.secondary_momenta.size() < 2)
        ThrowUnconvertible(
            "Decay2Body rest<->lab requires 2 secondary masses and momenta",
            from, to, PhaseSpaceTopology::Decay2Body);

    PhaseSpaceMeasure const & lab_measure =
        from.type == MType::SolidAngleLab ? from : to;
    int daughter_index = lab_measure.daughter;
    if (daughter_index < 0 || daughter_index > 1)
        ThrowUnconvertible(
            "Decay2Body SolidAngleLab daughter index must be 0 or 1",
            from, to, PhaseSpaceTopology::Decay2Body);
    int other_index = 1 - daughter_index;

    double M = record.primary_mass;
    double m_A = record.secondary_masses[daughter_index];
    double m_B = record.secondary_masses[other_index];
    double p_rest = siren::math::TwoBodyRestMomentum(M, m_A, m_B);
    double E_rest = siren::math::TwoBodyRestEnergy(M, m_A, m_B);

    if (!detail::OnShellParentValid(record))
        ThrowUnconvertible("invalid on-shell two-body decay parent", from, to, PhaseSpaceTopology::Decay2Body);
    double px = record.primary_momentum[1];
    double py = record.primary_momentum[2];
    double pz = record.primary_momentum[3];
    double p_parent = std::hypot(px, py, pz);
    if (!(p_rest > 0.0))
        ThrowUnconvertible(
            "record's parent mass is at or below the two-body "
            "threshold for these daughter masses",
            from, to, PhaseSpaceTopology::Decay2Body);
    // Parent at rest: lab and rest frames coincide.
    if (p_parent == 0.0) return density;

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
            from, to, PhaseSpaceTopology::Decay2Body);

    if (!std::isfinite(daughter_momentum[0]))
        ThrowUnconvertible("daughter energy must be finite", from, to, PhaseSpaceTopology::Decay2Body);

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
            from, to, PhaseSpaceTopology::Decay2Body);

    if (from.type == MType::SolidAngleRest) {
        return density / best_J;
    } else {
        return density * best_J;
    }
}

// Scatter2to2 on a target at rest. Every measure here is a coordinate c of
// the momentum transfer, with or without the azimuth. A density per dc is a
// density per dQ^2 times |dQ^2/dc|. The azimuth is untouched, so `from` and
// `to` are mapped to their partners that keep it.
double ConvertTwoToTwoDensity(
    double density,
    PhaseSpaceMeasure const & from,
    PhaseSpaceMeasure const & to,
    siren::dataclasses::InteractionRecord const & record)
{
    double const M = record.target_mass;
    double const E = record.primary_momentum[0];
    auto q2_jacobian = [&](PhaseSpaceMeasure const & measure) -> double {
        switch (MeasureWithExplicitAzimuth(measure).type) {
            case MType::Q2Phi:
            case MType::Q2YPhi:
                return 1.0;
            case MType::FixedMassYPhi:
                return J::FixedMassYToQ2AbsJacobian(M, E);
            case MType::BjorkenXYPhi: {
                auto y = record.interaction_parameters.find("bjorken_y");
                if (y == record.interaction_parameters.end())
                    ThrowUnconvertible(
                        "requires 'bjorken_y' in interaction_parameters",
                        from, to, PhaseSpaceTopology::Scatter2to2);
                return J::BjorkenXYToQ2YAbsJacobian(y->second, M, E);
            }
            case MType::SolidAngleRest:
                if (record.secondary_masses.size() < 2)
                    ThrowUnconvertible(
                        "SolidAngleRest<->Q2Phi requires 2 secondary masses",
                        from, to, PhaseSpaceTopology::Scatter2to2);
                return J::SolidAngleRestToQ2AbsJacobian(
                    FixedTargetInvariantMassSquared(record),
                    record.primary_mass, record.target_mass,
                    record.secondary_masses[0], record.secondary_masses[1]);
            default:
                ThrowUnconvertible("no Scatter2to2 Jacobian for this measure",
                    from, to, PhaseSpaceTopology::Scatter2to2);
        }
    };
    return J::DivideByJacobian(density, q2_jacobian(from)) * q2_jacobian(to);
}

// Decay3Body and Scatter2to3: the recursive two-body and the Dalitz measures
// of the factorizations named by the measures' indices.
double ConvertThreeBodyDensity(
    double density,
    PhaseSpaceMeasure const & from,
    PhaseSpaceMeasure const & to,
    PhaseSpaceTopology topology,
    siren::dataclasses::InteractionRecord const & record)
{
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
        double s = FixedTargetInvariantMassSquared(record);
        if (!(s > 0.0))
            ThrowUnconvertible("non-positive invariant mass squared s",
                from, to, topology);
        parent_mass = std::sqrt(s);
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

    // Same type, different indices:
    // cross-factorization conversion through Dalitz.
    if (from.type == to.type && from != to) {
        // Step 1: convert from's Recursive2Body to Dalitz using from's indices
        double s_pair_from = compute_s_pair(from);
        if (s_pair_from < 0)
            ThrowUnconvertible(
                "negative 'from' pair invariant mass",
                from, to, topology);
        double dalitz_density = J::DivideByJacobian(density,
            J::Recursive2BodyToDalitzAbsJacobian(parent_mass,
                record.secondary_masses[from.spectator],
                record.secondary_masses[from.pair_first],
                record.secondary_masses[from.pair_second], s_pair_from));

        // Step 2: convert Dalitz to to's Recursive2Body using to's indices
        double s_pair_to = compute_s_pair(to);
        if (s_pair_to < 0)
            ThrowUnconvertible(
                "negative 'to' pair invariant mass",
                from, to, topology);
        return dalitz_density * J::Recursive2BodyToDalitzAbsJacobian(
            parent_mass,
            record.secondary_masses[to.spectator],
            record.secondary_masses[to.pair_first],
            record.secondary_masses[to.pair_second], s_pair_to);
    }

    // Recursive2Body <-> DalitzPair
    if (from.type == MType::Recursive2Body && to.type == MType::DalitzPair) {
        double s_pair = compute_s_pair(from);
        if (s_pair < 0)
            ThrowUnconvertible(
                "negative pair invariant mass",
                from, to, topology);
        return J::DivideByJacobian(density,
            J::Recursive2BodyToDalitzAbsJacobian(parent_mass,
                record.secondary_masses[from.spectator],
                record.secondary_masses[from.pair_first],
                record.secondary_masses[from.pair_second], s_pair));
    }
    if (from.type == MType::DalitzPair && to.type == MType::Recursive2Body) {
        double s_pair = compute_s_pair(to);
        if (s_pair < 0)
            ThrowUnconvertible(
                "negative pair invariant mass",
                from, to, topology);
        return density * J::Recursive2BodyToDalitzAbsJacobian(
            parent_mass,
            record.secondary_masses[to.spectator],
            record.secondary_masses[to.pair_first],
            record.secondary_masses[to.pair_second], s_pair);
    }

    ThrowUnconvertible(
        "no conversion implemented for this measure pair and topology",
        from, to, topology);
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
    if (!PhaseSpaceDensityConvertible(topology, from, to))
        ThrowUnconvertible(
            "no conversion between these measures in this topology",
            from, to, topology);
    // A zero density converts to zero without reading the record.
    if (density == 0.0) return density;

    // Recursive2Body names the spectator and the pair by their index among
    // the record's secondaries: three distinct particles.
    for (PhaseSpaceMeasure const * measure : {&from, &to}) {
        if (measure->type != MType::Recursive2Body)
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

    // A measure that integrates the azimuth declares it uniform:
    // p(x, phi) = p(x) / (2 pi). The reverse direction was refused above.
    PhaseSpaceMeasure source = from;
    if (MeasureIntegratesAzimuth(from) && !MeasureIntegratesAzimuth(to)) {
        density /= 2.0 * M_PI;
        source = MeasureWithExplicitAzimuth(from);
        if (source == to) return density;
    }

    switch (topology) {
        case PhaseSpaceTopology::Decay2Body:
            return ConvertTwoBodyDecayDensity(density, source, to, record);
        case PhaseSpaceTopology::Scatter2to2:
            return ConvertTwoToTwoDensity(density, source, to, record);
        case PhaseSpaceTopology::Decay3Body:
        case PhaseSpaceTopology::Scatter2to3:
            return ConvertThreeBodyDensity(density, source, to, topology, record);
        default:
            ThrowUnconvertible(
                "no conversion implemented for this measure pair and topology",
                from, to, topology);
    }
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
