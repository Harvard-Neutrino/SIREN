#include "SIREN/dataclasses/PhaseSpaceConvention.h"
#include <cmath>

namespace siren {
namespace dataclasses {

std::string PhaseSpaceTopologyName(PhaseSpaceTopology topology) {
    switch (topology) {
        case PhaseSpaceTopology::Decay2Body:   return "Decay2Body";
        case PhaseSpaceTopology::Decay3Body:   return "Decay3Body";
        case PhaseSpaceTopology::DecayNBody:   return "DecayNBody";
        case PhaseSpaceTopology::Scatter2to2:  return "Scatter2to2";
        case PhaseSpaceTopology::Scatter2to3:  return "Scatter2to3";
        case PhaseSpaceTopology::Unspecified:  return "Unspecified";
    }
    return "Unknown";
}

std::vector<PhaseSpaceMeasureProperties> const & PhaseSpaceMeasureTable() {
    using T = PhaseSpaceMeasure::Type;
    // type, name, unit, integrates azimuth, azimuth partner, uses factorization
    static std::vector<PhaseSpaceMeasureProperties> const table = {
        {T::SolidAngleRest, "SolidAngleRest", "per dOmega_rest [sr^-1]", false, T::CosThetaRest, false},
        {T::CosThetaRest, "CosThetaRest", "per dcos(theta_rest) [1]", true, T::SolidAngleRest, false},
        {T::SolidAngleLab, "SolidAngleLab", "per dOmega_lab [sr^-1]", false, T::SolidAngleLab, false},
        {T::Recursive2Body, "Recursive2Body", "per ds_pair dOmega_pair dOmega_sub [GeV^-2 sr^-2]", false, T::Recursive2Body, true},
        {T::DalitzPair, "DalitzPair", "per ds_pair ds_spectator_first dOmega_pair dphi_sub [GeV^-4 sr^-1 rad^-1]", false, T::DalitzPair, true},
        {T::Q2, "Q2", "per dQ^2 [GeV^-2]", true, T::Q2Phi, false},
        {T::Q2Phi, "Q2Phi", "per dQ^2 dphi [GeV^-2 rad^-1]", false, T::Q2, false},
        {T::FixedMassY, "FixedMassY", "per dy [1]", true, T::FixedMassYPhi, false},
        {T::FixedMassYPhi, "FixedMassYPhi", "per dy dphi [rad^-1]", false, T::FixedMassY, false},
        {T::BjorkenXY, "BjorkenXY", "per dx dy [1]", true, T::BjorkenXYPhi, false},
        {T::BjorkenXYPhi, "BjorkenXYPhi", "per dx dy dphi [rad^-1]", false, T::BjorkenXY, false},
        {T::Q2Y, "Q2Y", "per dQ^2 dy [GeV^-2]", true, T::Q2YPhi, false},
        {T::Q2YPhi, "Q2YPhi", "per dQ^2 dy dphi [GeV^-2 rad^-1]", false, T::Q2Y, false},
        {T::Unspecified, "Unspecified", "per the model's own variables [not declared]", false, T::Unspecified, false},
        {T::OnShellCascade, "OnShellCascade", "per dOmega_pair dOmega_sub at fixed pair mass [sr^-2]", false, T::OnShellCascade, true},
    };
    return table;
}

PhaseSpaceMeasureProperties const & MeasureProperties(PhaseSpaceMeasure::Type type) {
    for (PhaseSpaceMeasureProperties const & row : PhaseSpaceMeasureTable())
        if (row.type == type) return row;
    throw std::invalid_argument("PhaseSpaceMeasure: unknown Type value "
        + std::to_string(static_cast<int>(type)));
}

bool IsPhaseSpaceMeasureType(int value) {
    for (PhaseSpaceMeasureProperties const & row : PhaseSpaceMeasureTable())
        if (static_cast<int>(row.type) == value) return true;
    return false;
}

bool PhaseSpaceMeasure::operator==(PhaseSpaceMeasure const & o) const {
    if (type != o.type) return false;
    if (type == Type::OnShellCascade && pair_mass != o.pair_mass) return false;
    if (type == Type::SolidAngleLab) return daughter == o.daughter;
    if (!MeasureProperties(type).uses_factorization) return true;
    return spectator == o.spectator
        && pair_first == o.pair_first
        && pair_second == o.pair_second;
}

PhaseSpaceMeasure PhaseSpaceMeasure::CosThetaRest() {
    return {Type::CosThetaRest, 0, 1, 2};
}
PhaseSpaceMeasure PhaseSpaceMeasure::OnShellCascade(double mass, int s, int f, int sec) {
    if (!std::isfinite(mass) || mass <= 0 || s < 0 || f < 0 || sec < 0
        || s > 2 || f > 2 || sec > 2 || s == f || s == sec || f == sec)
        throw std::invalid_argument("OnShellCascade requires a positive finite mass and a permutation of 0,1,2");
    return {Type::OnShellCascade, s, f, sec, 0, mass};
}
PhaseSpaceMeasure PhaseSpaceMeasure::SolidAngleRest() {
    return {Type::SolidAngleRest, 0, 1, 2};
}
PhaseSpaceMeasure PhaseSpaceMeasure::SolidAngleLab(int daughter) {
    return {Type::SolidAngleLab, 0, 1, 2, daughter};
}
PhaseSpaceMeasure PhaseSpaceMeasure::Recursive2Body(int s, int f, int sec) {
    return {Type::Recursive2Body, s, f, sec};
}
PhaseSpaceMeasure PhaseSpaceMeasure::DalitzPair(int s, int f, int sec) {
    return {Type::DalitzPair, s, f, sec};
}
PhaseSpaceMeasure PhaseSpaceMeasure::Q2() {
    return {Type::Q2, 0, 1, 2};
}
PhaseSpaceMeasure PhaseSpaceMeasure::Q2Phi() {
    return {Type::Q2Phi, 0, 1, 2};
}
PhaseSpaceMeasure PhaseSpaceMeasure::FixedMassY() {
    return {Type::FixedMassY, 0, 1, 2};
}
PhaseSpaceMeasure PhaseSpaceMeasure::FixedMassYPhi() {
    return {Type::FixedMassYPhi, 0, 1, 2};
}
PhaseSpaceMeasure PhaseSpaceMeasure::BjorkenXY() {
    return {Type::BjorkenXY, 0, 1, 2};
}
PhaseSpaceMeasure PhaseSpaceMeasure::BjorkenXYPhi() {
    return {Type::BjorkenXYPhi, 0, 1, 2};
}
PhaseSpaceMeasure PhaseSpaceMeasure::Q2Y() {
    return {Type::Q2Y, 0, 1, 2};
}
PhaseSpaceMeasure PhaseSpaceMeasure::Q2YPhi() {
    return {Type::Q2YPhi, 0, 1, 2};
}
PhaseSpaceMeasure PhaseSpaceMeasure::Unspecified() {
    return {Type::Unspecified, 0, 1, 2};
}

std::string PhaseSpaceMeasureName(PhaseSpaceMeasure const & measure) {
    return MeasureProperties(measure.type).name;
}

std::string PhaseSpaceDensityUnit(PhaseSpaceMeasure const & measure) {
    return MeasureProperties(measure.type).unit;
}

} // namespace dataclasses
} // namespace siren
