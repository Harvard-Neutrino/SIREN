#pragma once
#ifndef SIREN_PhaseSpaceConvention_H
#define SIREN_PhaseSpaceConvention_H

#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

#include <cereal/cereal.hpp>

namespace siren {
namespace dataclasses {

// The shape of an interaction's final state, with its number of kinematic
// degrees of freedom.
enum class PhaseSpaceTopology {
    Decay2Body,       // P -> A + B                (2 orientational DOF)
    Decay3Body,       // P -> A + B + C            (5 DOF)
    DecayNBody,       // P -> n particles, n >= 4  (3n-4 DOF)
    Scatter2to2,      // A + B -> C + D            (2 DOF for fixed final-state masses; 3 for a
                      //   variable hadronic mass, as in deep inelastic scattering)
    Scatter2to3,      // A + B -> C + D + E        (5 DOF, assuming fixed final-state masses)
    Unspecified       // not declared; no conversions
};

std::string PhaseSpaceTopologyName(PhaseSpaceTopology topology);

bool IsPhaseSpaceMeasureType(int value);

// The coordinates in which a phase-space density is differential.
struct PhaseSpaceMeasure {
    // A density is differential in every coordinate of its measure. "Rest" is
    // the parent rest frame for a decay and the centre-of-mass frame for
    // scattering. Recursive2Body and DalitzPair cover all five coordinates of
    // P -> A + B + C, so an isotropic model includes 1/(4 pi) for each solid
    // angle and 1/(2 pi) for phi_sub. CosThetaRest, Q2, FixedMassY, BjorkenXY
    // and Q2Y omit an azimuth phi that is declared uniform,
    // p(x, phi) = p(x) / (2 pi); a density that keeps phi is not converted to
    // them. A model whose azimuth is not uniform declares Unspecified.
    //
    // Coordinates. For a factorization P -> s + (a b), with s = spectator,
    // a = pair_first, b = pair_second: s_pair = (p_a + p_b)^2,
    // s_spectator_first = (p_s + p_a)^2, Omega_pair is the direction of a + b
    // in the rest frame, and Omega_sub and phi_sub are the direction and the
    // azimuth about the pair direction of a in the a-b rest frame. For
    // scattering k + P -> k' + X on a target at rest: Q^2 = -(k - k')^2,
    // y = P.(k - k') / P.k, x = Q^2 / (2 P.(k - k')), and phi is the azimuth
    // of k' about the beam. theta_rest is the angle of a daughter to the
    // parent direction (decays), or of the outgoing particle, secondary 0, to
    // the beam in the centre-of-mass frame (scattering).
    enum class Type {
        SolidAngleRest,   // dOmega_rest
        CosThetaRest,     // dcos(theta_rest), uniform azimuth integrated out
        SolidAngleLab,    // dOmega_lab
        Recursive2Body,   // ds_pair dOmega_pair dOmega_sub
        DalitzPair,       // ds_pair ds_spectator_first dOmega_pair dphi_sub
        Q2,               // dQ^2, uniform azimuth integrated out
        Q2Phi,            // dQ^2 dphi
        FixedMassY,       // dy, uniform azimuth integrated out
        FixedMassYPhi,    // dy dphi for fixed-mass 2->2 scattering
        BjorkenXY,        // dx dy, uniform azimuth integrated out
        BjorkenXYPhi,     // dx dy dphi
        Q2Y,              // dQ^2 dy, uniform azimuth integrated out
        Q2YPhi,           // dQ^2 dy dphi
        Unspecified       // model-specific, no auto-conversion
    };

    Type type = Type::Unspecified;

    // Indices into the record's secondaries: spectator, pair_first and
    // pair_second for Recursive2Body and DalitzPair, daughter for
    // SolidAngleLab. Ignored for the other types.
    int spectator = 0;
    int pair_first = 1;
    int pair_second = 2;
    int daughter = 0;

    bool operator==(PhaseSpaceMeasure const & o) const;
    bool operator!=(PhaseSpaceMeasure const & o) const { return !(*this == o); }

    template<class Archive>
    void save(Archive & archive, std::uint32_t const version) const {
        if (version == 0) {
            archive(::cereal::make_nvp("Type", static_cast<int>(type)));
            archive(::cereal::make_nvp("Spectator", spectator));
            archive(::cereal::make_nvp("PairFirst", pair_first));
            archive(::cereal::make_nvp("PairSecond", pair_second));
            archive(::cereal::make_nvp("Daughter", daughter));
        } else {
            throw std::runtime_error(
                "PhaseSpaceMeasure only supports version <= 0!");
        }
    }

    template<class Archive>
    void load(Archive & archive, std::uint32_t const version) {
        if (version == 0) {
            int type_int;
            int loaded_spectator;
            int loaded_pair_first;
            int loaded_pair_second;
            int loaded_daughter;
            archive(::cereal::make_nvp("Type", type_int));
            archive(::cereal::make_nvp("Spectator", loaded_spectator));
            archive(::cereal::make_nvp("PairFirst", loaded_pair_first));
            archive(::cereal::make_nvp("PairSecond", loaded_pair_second));
            archive(::cereal::make_nvp("Daughter", loaded_daughter));

            if (!IsPhaseSpaceMeasureType(type_int))
                throw std::runtime_error(
                    "PhaseSpaceMeasure: invalid Type value "
                    + std::to_string(type_int) + " in archive");

            type = static_cast<Type>(type_int);
            spectator = loaded_spectator;
            pair_first = loaded_pair_first;
            pair_second = loaded_pair_second;
            daughter = loaded_daughter;
        } else {
            throw std::runtime_error(
                "PhaseSpaceMeasure only supports version <= 0!");
        }
    }

    static PhaseSpaceMeasure SolidAngleRest();
    static PhaseSpaceMeasure CosThetaRest();
    static PhaseSpaceMeasure SolidAngleLab(int daughter = 0);
    static PhaseSpaceMeasure Recursive2Body(int spectator = 0,
                                            int pair_first = 1,
                                            int pair_second = 2);
    static PhaseSpaceMeasure DalitzPair(int spectator = 0,
                                        int pair_first = 1,
                                        int pair_second = 2);
    static PhaseSpaceMeasure Q2();
    static PhaseSpaceMeasure Q2Phi();
    static PhaseSpaceMeasure FixedMassY();
    static PhaseSpaceMeasure FixedMassYPhi();
    static PhaseSpaceMeasure BjorkenXY();
    static PhaseSpaceMeasure BjorkenXYPhi();
    static PhaseSpaceMeasure Q2Y();
    static PhaseSpaceMeasure Q2YPhi();
    static PhaseSpaceMeasure Unspecified();
};

// The name, density unit and azimuth rules of one measure type.
struct PhaseSpaceMeasureProperties {
    PhaseSpaceMeasure::Type type;
    char const * name;
    // The differential of a density, e.g. "dOmega_rest", and the unit of the
    // density as text (see utilities/Unit.h), e.g. "sr^-1". The unit is "1"
    // for a density without a unit and empty for Unspecified.
    char const * differential;
    char const * unit;
    // The density omits an azimuth that is declared uniform.
    bool integrates_azimuth;
    // The same coordinates with the azimuth kept or omitted; the type itself
    // when there is no such partner.
    PhaseSpaceMeasure::Type azimuth_partner;
    // True if the measure depends on spectator, pair_first and pair_second.
    bool uses_factorization;
};

std::vector<PhaseSpaceMeasureProperties> const & PhaseSpaceMeasureTable();
PhaseSpaceMeasureProperties const & MeasureProperties(PhaseSpaceMeasure::Type type);

std::string PhaseSpaceMeasureName(PhaseSpaceMeasure const & measure);
// The differential and unit of a density for display, e.g.
// "per dOmega_rest [sr^-1]".
std::string PhaseSpaceDensityUnit(PhaseSpaceMeasure const & measure);
// The unit of a differential rate: the unit of the total rate per unit of the
// measure, e.g. "cm^2 sr^-1" for "cm^2" and SolidAngleRest. For Unspecified
// the variables are not declared, and the result is `total_unit` alone.
std::string DifferentialUnit(std::string const & total_unit, PhaseSpaceMeasure const & measure);

// A topology and a measure. A density value is meaningful only relative to
// its convention.
struct PhaseSpaceConvention {
    PhaseSpaceTopology topology = PhaseSpaceTopology::Unspecified;
    PhaseSpaceMeasure measure = PhaseSpaceMeasure::Unspecified();

    bool operator==(PhaseSpaceConvention const & o) const {
        return topology == o.topology && measure == o.measure;
    }
    bool operator!=(PhaseSpaceConvention const & o) const {
        return !(*this == o);
    }

    template<class Archive>
    void save(Archive & archive, std::uint32_t const version) const {
        if (version == 0) {
            archive(::cereal::make_nvp("Topology", static_cast<int>(topology)));
            archive(::cereal::make_nvp("Measure", measure));
        } else {
            throw std::runtime_error(
                "PhaseSpaceConvention only supports version <= 0!");
        }
    }

    template<class Archive>
    void load(Archive & archive, std::uint32_t const version) {
        if (version == 0) {
            int topology_int;
            archive(::cereal::make_nvp("Topology", topology_int));
            switch (static_cast<PhaseSpaceTopology>(topology_int)) {
                case PhaseSpaceTopology::Decay2Body:
                case PhaseSpaceTopology::Decay3Body:
                case PhaseSpaceTopology::DecayNBody:
                case PhaseSpaceTopology::Scatter2to2:
                case PhaseSpaceTopology::Scatter2to3:
                case PhaseSpaceTopology::Unspecified:
                    break;
                default:
                    throw std::runtime_error(
                        "PhaseSpaceConvention: invalid Topology value "
                        + std::to_string(topology_int) + " in archive");
            }


            PhaseSpaceMeasure loaded_measure;
            archive(::cereal::make_nvp("Measure", loaded_measure));
            topology = static_cast<PhaseSpaceTopology>(topology_int);
            measure = loaded_measure;
        } else {
            throw std::runtime_error(
                "PhaseSpaceConvention only supports version <= 0!");
        }
    }
};

} // namespace dataclasses
} // namespace siren

CEREAL_CLASS_VERSION(siren::dataclasses::PhaseSpaceMeasure, 0);
CEREAL_CLASS_VERSION(siren::dataclasses::PhaseSpaceConvention, 0);

#endif // SIREN_PhaseSpaceConvention_H
