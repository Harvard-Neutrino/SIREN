#include "SIREN/dataclasses/PhaseSpaceConvention.h"

namespace siren {
namespace dataclasses {

// ------------------------------------------------------------------ //
//  Topology names                                                     //
// ------------------------------------------------------------------ //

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

// ------------------------------------------------------------------ //
//  PhaseSpaceMeasure                                                  //
// ------------------------------------------------------------------ //

namespace {
bool IndicesRelevant(PhaseSpaceMeasure::Type t) {
    return t == PhaseSpaceMeasure::Type::Recursive2Body
        || t == PhaseSpaceMeasure::Type::DalitzPair
        || t == PhaseSpaceMeasure::Type::HelicityAngles;
}
} // anonymous namespace

bool PhaseSpaceMeasure::operator==(PhaseSpaceMeasure const & o) const {
    if (type != o.type) return false;
    if (type == Type::SolidAngleLab) return spectator == o.spectator;
    if (!IndicesRelevant(type)) return true;
    return spectator == o.spectator
        && pair_first == o.pair_first
        && pair_second == o.pair_second;
}

PhaseSpaceMeasure PhaseSpaceMeasure::CosThetaRest() {
    return {Type::CosThetaRest, 0, 1, 2};
}
PhaseSpaceMeasure PhaseSpaceMeasure::SolidAngleRest() {
    return {Type::SolidAngleRest, 0, 1, 2};
}
PhaseSpaceMeasure PhaseSpaceMeasure::SolidAngleLab(int daughter_index) {
    return {Type::SolidAngleLab, daughter_index, 1, 2};
}
PhaseSpaceMeasure PhaseSpaceMeasure::Recursive2Body(int s, int f, int sec) {
    return {Type::Recursive2Body, s, f, sec};
}
PhaseSpaceMeasure PhaseSpaceMeasure::DalitzPair(int s, int f, int sec) {
    return {Type::DalitzPair, s, f, sec};
}
PhaseSpaceMeasure PhaseSpaceMeasure::HelicityAngles(int s, int f, int sec) {
    return {Type::HelicityAngles, s, f, sec};
}
PhaseSpaceMeasure PhaseSpaceMeasure::MandelstamQ2() {
    return {Type::MandelstamQ2, 0, 1, 2};
}
PhaseSpaceMeasure PhaseSpaceMeasure::MandelstamQ2Phi() {
    return {Type::MandelstamQ2Phi, 0, 1, 2};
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
PhaseSpaceMeasure PhaseSpaceMeasure::MandelstamQ2Y() {
    return {Type::MandelstamQ2Y, 0, 1, 2};
}
PhaseSpaceMeasure PhaseSpaceMeasure::MandelstamQ2YPhi() {
    return {Type::MandelstamQ2YPhi, 0, 1, 2};
}
PhaseSpaceMeasure PhaseSpaceMeasure::Unspecified() {
    return {Type::Unspecified, 0, 1, 2};
}

std::string PhaseSpaceMeasureName(PhaseSpaceMeasure const & measure) {
    switch (measure.type) {
        case PhaseSpaceMeasure::Type::CosThetaRest: return "CosThetaRest";
        case PhaseSpaceMeasure::Type::SolidAngleRest:  return "SolidAngleRest";
        case PhaseSpaceMeasure::Type::SolidAngleLab:   return "SolidAngleLab";
        case PhaseSpaceMeasure::Type::Recursive2Body:  return "Recursive2Body";
        case PhaseSpaceMeasure::Type::DalitzPair:      return "DalitzPair";
        case PhaseSpaceMeasure::Type::HelicityAngles:  return "HelicityAngles";
        case PhaseSpaceMeasure::Type::MandelstamQ2:    return "MandelstamQ2";
        case PhaseSpaceMeasure::Type::MandelstamQ2Phi: return "MandelstamQ2Phi";
        case PhaseSpaceMeasure::Type::FixedMassY:      return "FixedMassY";
        case PhaseSpaceMeasure::Type::FixedMassYPhi:   return "FixedMassYPhi";
        case PhaseSpaceMeasure::Type::BjorkenXY:       return "BjorkenXY";
        case PhaseSpaceMeasure::Type::BjorkenXYPhi:    return "BjorkenXYPhi";
        case PhaseSpaceMeasure::Type::MandelstamQ2Y:   return "MandelstamQ2Y";
        case PhaseSpaceMeasure::Type::MandelstamQ2YPhi: return "MandelstamQ2YPhi";
        case PhaseSpaceMeasure::Type::Unspecified:     return "Unspecified";
    }
    return "Unknown";
}

std::string PhaseSpaceDensityUnit(PhaseSpaceMeasure const & measure) {
    using T = PhaseSpaceMeasure::Type;
    switch (measure.type) {
        case T::CosThetaRest:     return "per dcos(theta_rest) [1]";
        case T::SolidAngleRest:   return "per dOmega_rest [sr^-1]";
        case T::SolidAngleLab:    return "per dOmega_lab [sr^-1]";
        case T::Recursive2Body:   return "per ds_pair dOmega_pair dOmega_sub [GeV^-2 sr^-2]";
        case T::DalitzPair:       return "per ds_pair ds_spectator_first dOmega_pair dphi_sub [GeV^-4 sr^-1 rad^-1]";
        case T::HelicityAngles:   return "per ds_pair dOmega_hel dOmega_sub [GeV^-2 sr^-2]";
        case T::MandelstamQ2:     return "per dQ^2 [GeV^-2]";
        case T::MandelstamQ2Phi:  return "per dQ^2 dphi [GeV^-2 rad^-1]";
        case T::FixedMassY:       return "per dy [1]";
        case T::FixedMassYPhi:    return "per dy dphi [rad^-1]";
        case T::BjorkenXY:        return "per dx dy [1]";
        case T::BjorkenXYPhi:     return "per dx dy dphi [rad^-1]";
        case T::MandelstamQ2Y:    return "per dQ^2 dy [GeV^-2]";
        case T::MandelstamQ2YPhi: return "per dQ^2 dy dphi [GeV^-2 rad^-1]";
        case T::Unspecified:      return "per the model's own variables [not declared]";
    }
    return "unknown";
}

} // namespace dataclasses
} // namespace siren
