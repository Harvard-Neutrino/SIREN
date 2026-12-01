
#include <vector>
#include <type_traits>
#include "SIREN/math/FourMomentum.h"
#include <set>

#include "../../public/SIREN/dataclasses/Particle.h"
#include "../../public/SIREN/dataclasses/ParticleID.h"
#include "../../public/SIREN/dataclasses/ParticleMasses.h"
#include "../../public/SIREN/dataclasses/ParticleType.h"
#include "../../public/SIREN/dataclasses/InteractionSignature.h"
#include "../../public/SIREN/dataclasses/InteractionRecord.h"
#include "../../public/SIREN/dataclasses/InteractionTree.h"
#include "../../public/SIREN/dataclasses/PhaseSpaceConvention.h"
#include "../../../serialization/public/SIREN/serialization/ByteString.h"

#include "SIREN/dataclasses/serializable.h"

#include <pybind11/pybind11.h>
#include <pybind11/operators.h>
#include <pybind11/stl.h>


namespace {
using Measure = siren::dataclasses::PhaseSpaceMeasure;

template<class T>
void BindMeasureField(pybind11::class_<Measure> & binding, char const * name, T Measure::*field) {
    binding.def_property(name, [field](Measure const & measure) { return measure.*field; },
        [field](Measure & measure, T value) {
            if (measure.type == Measure::Type::OnShellCascade)
                throw pybind11::attribute_error("Build a new constrained measure with OnShellCascade()");
            if constexpr (std::is_same_v<T, Measure::Type>) {
                if (value == Measure::Type::OnShellCascade)
                    throw pybind11::value_error("OnShellCascade() requires a pair mass and daughter indices");
            }
            measure.*field = value;
        });
}

std::size_t SecondaryMomentumIndex(pybind11::handle index) {
    auto value = PyNumber_AsSsize_t(index.ptr(), PyExc_IndexError);
    if (value == -1 && PyErr_Occurred()) throw pybind11::error_already_set();
    if (value < 0) throw pybind11::index_error("Secondary momentum index must be nonnegative");
    return static_cast<std::size_t>(value);
}
}

PYBIND11_MODULE(dataclasses, m) {
    namespace py = pybind11;
    using namespace siren::dataclasses;

    // Create a Python class binding for siren::dataclasses::ParticleID
    py::class_<siren::dataclasses::ParticleID>(m, "ParticleID")
        .def(py::init<>())
        .def(py::init<uint64_t, int32_t>(), py::arg("major"), py::arg("minor"))
        .def(py::init<const siren::dataclasses::ParticleID &>(), py::arg("other"))
        .def(py::init<siren::dataclasses::ParticleID>(), py::arg("other"))
        .def_property_readonly("major_id", &siren::dataclasses::ParticleID::GetMajorID)
        .def_property_readonly("minor_id", &siren::dataclasses::ParticleID::GetMinorID)
        .def("__bool__", &siren::dataclasses::ParticleID::operator bool)
        .def("__repr__", [](siren::dataclasses::ParticleID const & id) { return to_repr(id); })
        .def("__str__", [](siren::dataclasses::ParticleID const & id) { return to_str(id); })
        .def("is_set", &siren::dataclasses::ParticleID::IsSet)
        .def("set", &siren::dataclasses::ParticleID::SetID, py::arg("major"), py::arg("minor"))
        .def(py::self == py::self)
        .def(py::self != py::self)
        .def(py::self < py::self)
        .def_static("generate_id", &siren::dataclasses::ParticleID::GenerateID)
        ;

    py::class_<Particle, std::shared_ptr<Particle>>(m, "Particle")
        .def(py::init<>())
        .def(py::init<Particle const &>())
        .def(py::init<ParticleID, ParticleType, double, std::array<double, 4>, std::array<double, 3>, double, double>())
        .def(py::init<ParticleType, double, std::array<double, 4>, std::array<double, 3>, double, double>())
        .def("__str__", [](Particle const & p) { return to_str(p); })
        .def("__repr__", [](Particle const & p) { return to_repr(p); })
        .def_readwrite("id",&Particle::id)
        .def_readwrite("type",&Particle::type)
        .def_readwrite("mass",&Particle::mass)
        .def_readwrite("momentum",&Particle::momentum)
        .def_readwrite("position",&Particle::position)
        .def_readwrite("length",&Particle::length)
        .def_readwrite("helicity",&Particle::helicity)
        .def("generate_id",&Particle::GenerateID)
        .def(pybind11::pickle(
            &(siren::serialization::pickle_save<Particle>),
            &(siren::serialization::pickle_load<Particle>)
        ))
        ;

    py::enum_<ParticleType>(m, "ParticleType", py::arithmetic())
#define X(a, b) .value( #a , ParticleType:: a )
#include "../../public/SIREN/dataclasses/ParticleTypes.def"
#undef X
        .export_values();

    py::class_<InteractionSignature, std::shared_ptr<InteractionSignature>>(m, "InteractionSignature")
        .def(py::init<>())
        .def("__str__", [](InteractionSignature const & s) { return to_str(s); })
        .def("__repr__", [](InteractionSignature const & s) { return to_repr(s); })
        .def_readwrite("primary_type",&InteractionSignature::primary_type)
        .def_readwrite("target_type",&InteractionSignature::target_type)
        .def_readwrite("secondary_types",&InteractionSignature::secondary_types)
        .def(py::self == py::self)
        .def(py::self != py::self)
        .def(py::self < py::self)
        .def("__hash__", [](InteractionSignature const & s) {
            std::size_t h = 146527;
            auto mix = [&h](ParticleType t) {
                h = h * 31 + static_cast<std::size_t>(
                    static_cast<uint32_t>(static_cast<int32_t>(t)));
            };
            mix(s.primary_type);
            mix(s.target_type);
            for(ParticleType const & st : s.secondary_types) mix(st);
            return h;
        })
        .def(pybind11::pickle(
            &(siren::serialization::pickle_save<InteractionSignature>),
            &(siren::serialization::pickle_load<InteractionSignature>)
        ))
        ;

    py::class_<PrimaryDistributionRecord, std::shared_ptr<PrimaryDistributionRecord>>(m, "PrimaryDistributionRecord")
        .def(py::init<ParticleType>())
        .def("__str__", [](PrimaryDistributionRecord const & pdr) { return to_str(pdr); })
        .def("__repr__", [](PrimaryDistributionRecord const & pdr) { return to_repr(pdr); })
        .def_property_readonly("id",
            [](siren::dataclasses::PrimaryDistributionRecord const & pdr) {siren::dataclasses::ParticleID id = pdr.id; return id;})
        .def_property_readonly("type",
            [](siren::dataclasses::PrimaryDistributionRecord const & pdr) {siren::dataclasses::ParticleType pt = pdr.type; return pt;})
        //.def("GetParticle", &PrimaryDistributionRecord::GetParticle)
        //.def("SetParticle", &PrimaryDistributionRecord::SetParticle)
        .def_property("mass", ((double const & (PrimaryDistributionRecord::*)())(&PrimaryDistributionRecord::GetMass)), &PrimaryDistributionRecord::SetMass)
        .def_property("energy", ((double const & (PrimaryDistributionRecord::*)())(&PrimaryDistributionRecord::GetEnergy)), &PrimaryDistributionRecord::SetEnergy)
        .def_property("kinetic_energy", ((double const & (PrimaryDistributionRecord::*)())(&PrimaryDistributionRecord::GetKineticEnergy)), &PrimaryDistributionRecord::SetKineticEnergy)
        .def_property("direction", ((std::array<double, 3> const & (PrimaryDistributionRecord::*)())(&PrimaryDistributionRecord::GetDirection)), &PrimaryDistributionRecord::SetDirection)
        .def_property("three_momentum", ((std::array<double, 3> const & (PrimaryDistributionRecord::*)())(&PrimaryDistributionRecord::GetThreeMomentum)), &PrimaryDistributionRecord::SetThreeMomentum)
        .def_property("four_momentum", ((std::array<double, 4> (PrimaryDistributionRecord::*)())(&PrimaryDistributionRecord::GetFourMomentum)), &PrimaryDistributionRecord::SetFourMomentum)
        .def_property("length", ((double const & (PrimaryDistributionRecord::*)())(&PrimaryDistributionRecord::GetLength)), &PrimaryDistributionRecord::SetLength)
        .def_property("initial_position", ((std::array<double, 3> const & (PrimaryDistributionRecord::*)())(&PrimaryDistributionRecord::GetInitialPosition)), &PrimaryDistributionRecord::SetInitialPosition)
        .def_property("interaction_vertex", ((std::array<double, 3> const & (PrimaryDistributionRecord::*)())(&PrimaryDistributionRecord::GetInteractionVertex)), &PrimaryDistributionRecord::SetInteractionVertex)
        .def_property("helicity", ((double const & (PrimaryDistributionRecord::*)())(&PrimaryDistributionRecord::GetHelicity)), &PrimaryDistributionRecord::SetHelicity)
        .def_property("initial_time", ((double const & (PrimaryDistributionRecord::*)())(&PrimaryDistributionRecord::GetInitialTime)), &PrimaryDistributionRecord::SetInitialTime)
        .def_property("interaction_time", ((double const & (PrimaryDistributionRecord::*)())(&PrimaryDistributionRecord::GetInteractionTime)), &PrimaryDistributionRecord::SetInteractionTime)
        .def("finalize", &PrimaryDistributionRecord::Finalize);

    py::class_<SecondaryParticleRecord, std::shared_ptr<SecondaryParticleRecord>>(m, "SecondaryParticleRecord")
        .def(py::init<InteractionRecord const &, size_t>())
        .def("__str__", [](SecondaryParticleRecord const & spr) { return to_str(spr); })
        .def("__repr__", [](SecondaryParticleRecord const & spr) { return to_repr(spr); })
        .def_property_readonly("id",
            [](siren::dataclasses::SecondaryParticleRecord const & spr) {siren::dataclasses::ParticleID id = spr.id; return id;})
        .def_property_readonly("type",
            [](siren::dataclasses::SecondaryParticleRecord const & spr) {siren::dataclasses::ParticleType pt = spr.type; return pt;})
        .def_property_readonly("initial_position",
            [](siren::dataclasses::SecondaryParticleRecord const & spr) {std::array<double, 3> ip = spr.initial_position; return ip;})
        //.def("GetParticle", &SecondaryParticleRecord::GetParticle)
        //.def("SetParticle", &SecondaryParticleRecord::SetParticle)
        .def_property("mass", ((double const & (SecondaryParticleRecord::*)())(&SecondaryParticleRecord::GetMass)), &SecondaryParticleRecord::SetMass)
        .def_property("energy", ((double const & (SecondaryParticleRecord::*)())(&SecondaryParticleRecord::GetEnergy)), &SecondaryParticleRecord::SetEnergy)
        .def_property("kinetic_energy", ((double const & (SecondaryParticleRecord::*)())(&SecondaryParticleRecord::GetKineticEnergy)), &SecondaryParticleRecord::SetKineticEnergy)
        .def_property("direction", ((std::array<double, 3> const & (SecondaryParticleRecord::*)())(&SecondaryParticleRecord::GetDirection)), &SecondaryParticleRecord::SetDirection)
        .def_property("three_momentum", ((std::array<double, 3> const & (SecondaryParticleRecord::*)())(&SecondaryParticleRecord::GetThreeMomentum)), &SecondaryParticleRecord::SetThreeMomentum)
        .def_property("four_momentum", ((std::array<double, 4> (SecondaryParticleRecord::*)())(&SecondaryParticleRecord::GetFourMomentum)), &SecondaryParticleRecord::SetFourMomentum)
        .def_property("helicity", ((double const & (SecondaryParticleRecord::*)())(&SecondaryParticleRecord::GetHelicity)), &SecondaryParticleRecord::SetHelicity)
        .def_property("time", ((double const & (SecondaryParticleRecord::*)())(&SecondaryParticleRecord::GetTime)), &SecondaryParticleRecord::SetTime)
        .def("finalize", &SecondaryParticleRecord::Finalize)
        ;

    py::class_<CrossSectionDistributionRecord>(m, "CrossSectionDistributionRecord")
        .def(py::init<InteractionRecord const &>())
        .def("__str__", [](CrossSectionDistributionRecord const & cdr) { return to_str(cdr); })
        .def("__repr__", [](CrossSectionDistributionRecord const & cdr) { return to_repr(cdr); })
        .def_property_readonly("record",
            [](siren::dataclasses::CrossSectionDistributionRecord const & cdr) {siren::dataclasses::InteractionRecord ir = cdr.record; return ir;})
        .def_property_readonly("signature",
            [](siren::dataclasses::CrossSectionDistributionRecord const & cdr) {siren::dataclasses::InteractionSignature is = cdr.signature; return is;})
        .def_property_readonly("primary_id",
            [](siren::dataclasses::CrossSectionDistributionRecord const & cdr) {siren::dataclasses::ParticleID id = cdr.primary_id; return id;})
        .def_property_readonly("primary_type",
            [](siren::dataclasses::CrossSectionDistributionRecord const & cdr) {siren::dataclasses::ParticleType pt = cdr.primary_type; return pt;})
        .def_property_readonly("primary_initial_position",
            [](siren::dataclasses::CrossSectionDistributionRecord const & cdr) {std::array<double, 3> ip = cdr.primary_initial_position; return ip;})
        .def_property_readonly("primary_mass",
            [](siren::dataclasses::CrossSectionDistributionRecord const & cdr) {double m = cdr.primary_mass; return m;})
        .def_property_readonly("primary_momentum",
            [](siren::dataclasses::CrossSectionDistributionRecord const & cdr) {std::array<double, 4> p = cdr.primary_momentum; return p;})
        .def_property_readonly("primary_helicity",
            [](siren::dataclasses::CrossSectionDistributionRecord const & cdr) {double h = cdr.primary_helicity; return h;})
        .def_property_readonly("interaction_vertex",
            [](siren::dataclasses::CrossSectionDistributionRecord const & cdr) {std::array<double, 3> iv = cdr.interaction_vertex; return iv;})
        .def_property("interaction_time", ((double const & (siren::dataclasses::CrossSectionDistributionRecord::*)() const)(&siren::dataclasses::CrossSectionDistributionRecord::GetInteractionTime)), &siren::dataclasses::CrossSectionDistributionRecord::SetInteractionTime)
        .def_property_readonly("target_id",
            [](siren::dataclasses::CrossSectionDistributionRecord const & cdr) {siren::dataclasses::ParticleID id = cdr.target_id; return id;})
        .def_property_readonly("target_type",
            [](siren::dataclasses::CrossSectionDistributionRecord const & cdr) {siren::dataclasses::ParticleType pt = cdr.target_type; return pt;})
        .def_property("target_mass", ((double const & (siren::dataclasses::CrossSectionDistributionRecord::*)() const)(&siren::dataclasses::CrossSectionDistributionRecord::GetTargetMass)), &siren::dataclasses::CrossSectionDistributionRecord::SetTargetMass)
        .def_property("target_helicity", ((double const & (siren::dataclasses::CrossSectionDistributionRecord::*)() const)(&siren::dataclasses::CrossSectionDistributionRecord::GetTargetHelicity)), &siren::dataclasses::CrossSectionDistributionRecord::SetTargetHelicity)
        .def_property("interaction_parameters", ((std::map<std::string, double> const & (siren::dataclasses::CrossSectionDistributionRecord::*)())(&siren::dataclasses::CrossSectionDistributionRecord::GetInteractionParameters)), &siren::dataclasses::CrossSectionDistributionRecord::SetInteractionParameters)
        .def_property_readonly("secondary_particle_records",
                [](siren::dataclasses::CrossSectionDistributionRecord & cdr) -> std::vector<siren::dataclasses::SecondaryParticleRecord> & {return cdr.GetSecondaryParticleRecords();},
            py::return_value_policy::reference_internal)
        .def("get_secondary_particle_record",
                [](siren::dataclasses::CrossSectionDistributionRecord & cdr, size_t i) -> siren::dataclasses::SecondaryParticleRecord & {return cdr.GetSecondaryParticleRecord(i);},
                py::return_value_policy::reference_internal)
        .def("get_secondary_particle_records",
                [](siren::dataclasses::CrossSectionDistributionRecord & cdr) -> std::vector<siren::dataclasses::SecondaryParticleRecord> & {return cdr.GetSecondaryParticleRecords();},
                py::return_value_policy::reference_internal)
        .def("finalize", &CrossSectionDistributionRecord::Finalize)
        ;

    py::class_<SecondaryDistributionRecord, std::shared_ptr<SecondaryDistributionRecord>>(m, "SecondaryDistributionRecord")
        .def(py::init<InteractionRecord &>())
        .def(py::init<InteractionRecord const &, size_t>())
        .def("__str__", [](SecondaryDistributionRecord const & sdr) { return to_str(sdr); })
        .def("__repr__", [](SecondaryDistributionRecord const & sdr) { return to_repr(sdr); })
        .def_property_readonly("secondary_index", &SecondaryDistributionRecord::GetSecondaryIndex)
        .def_property_readonly("id",
            [](siren::dataclasses::SecondaryDistributionRecord const & sdr) {siren::dataclasses::ParticleID id = sdr.id; return id;})
        .def_property_readonly("type",
            [](siren::dataclasses::SecondaryDistributionRecord const & sdr) {siren::dataclasses::ParticleType pt = sdr.type; return pt;})
        .def_property_readonly("mass",
            [](siren::dataclasses::SecondaryDistributionRecord const & sdr) {double m = sdr.mass; return m;})
        .def_property_readonly("direction",
            [](siren::dataclasses::SecondaryDistributionRecord const & sdr) {std::array<double, 3> d = sdr.direction; return d;})
        .def_property_readonly("momentum",
            [](siren::dataclasses::SecondaryDistributionRecord const & sdr) {std::array<double, 4> p = sdr.momentum; return p;})
        .def_property_readonly("helicity",
            [](siren::dataclasses::SecondaryDistributionRecord const & sdr) {double h = sdr.helicity; return h;})
        .def_property_readonly("initial_position",
            [](siren::dataclasses::SecondaryDistributionRecord const & sdr) {std::array<double, 3> ip = sdr.initial_position; return ip;})
        .def_property_readonly("initial_time",
            [](siren::dataclasses::SecondaryDistributionRecord const & sdr) {double t = sdr.initial_time; return t;})
        .def_property("length", ((double const & (SecondaryDistributionRecord::*)() const)(&SecondaryDistributionRecord::GetLength)), &SecondaryDistributionRecord::SetLength)
        .def_property("interaction_time", ((double const & (SecondaryDistributionRecord::*)() const)(&SecondaryDistributionRecord::GetInteractionTime)), &SecondaryDistributionRecord::SetInteractionTime)
        .def("finalize", &SecondaryDistributionRecord::Finalize)
        ;

    py::class_<InteractionRecord, std::shared_ptr<InteractionRecord>>(m, "InteractionRecord")
        .def(py::init<>())
        .def(py::init<InteractionRecord const &>())
        .def("__str__", [](InteractionRecord const & r) { return to_str(r); })
        .def("__repr__", [](InteractionRecord const & r) { return to_repr(r); })
        .def_readwrite("signature",&InteractionRecord::signature)
        .def_readwrite("primary_id",&InteractionRecord::primary_id)
        .def_readwrite("primary_initial_position",&InteractionRecord::primary_initial_position)
        .def_readwrite("primary_initial_time",&InteractionRecord::primary_initial_time)
        .def_readwrite("primary_mass",&InteractionRecord::primary_mass)
        .def("get_primary_momentum", &InteractionRecord::PrimaryFourMomentum)
        .def("set_primary_momentum",
            [](InteractionRecord & record, siren::math::FourMomentum const & momentum) {
                record.primary_momentum = momentum.Components();
            }, py::arg("momentum"))
        .def("get_secondary_momentum", [](InteractionRecord const & record, py::handle index) {
            return record.SecondaryFourMomentum(SecondaryMomentumIndex(index));
        }, py::arg("index"))
        .def("set_secondary_momentum", [](InteractionRecord & record, py::handle index,
                                          siren::math::FourMomentum const & momentum) {
            record.SetSecondaryFourMomentum(SecondaryMomentumIndex(index), momentum);
        }, py::arg("index"), py::arg("momentum"))
        .def_readwrite("primary_momentum",&InteractionRecord::primary_momentum)
        .def_readwrite("primary_helicity",&InteractionRecord::primary_helicity)
        .def_readwrite("target_id",&InteractionRecord::target_id)
        .def_readwrite("target_mass",&InteractionRecord::target_mass)
        .def_readwrite("target_helicity",&InteractionRecord::target_helicity)
        .def_readwrite("interaction_vertex",&InteractionRecord::interaction_vertex)
        .def_readwrite("interaction_time",&InteractionRecord::interaction_time)
        .def_readwrite("secondary_ids",&InteractionRecord::secondary_ids)
        .def_readwrite("secondary_masses",&InteractionRecord::secondary_masses)
        .def_readwrite("secondary_momenta",&InteractionRecord::secondary_momenta)
        .def_readwrite("secondary_helicities",&InteractionRecord::secondary_helicities)
        .def_readwrite("secondary_times",&InteractionRecord::secondary_times)
        .def_readwrite("interaction_parameters",&InteractionRecord::interaction_parameters)
        .def(pybind11::pickle(
            &(siren::serialization::pickle_save<InteractionRecord>),
            &(siren::serialization::pickle_load<InteractionRecord>)
        ))
        ;

    py::class_<InteractionTreeDatum, std::shared_ptr<InteractionTreeDatum>>(m, "InteractionTreeDatum")
        .def(py::init<InteractionRecord&>())
        .def_readwrite("record",&InteractionTreeDatum::record)
        .def_readonly("node_id",&InteractionTreeDatum::node_id)
        .def_readonly("parent_index",&InteractionTreeDatum::parent_index)
        .def_readwrite("daughter_indices",&InteractionTreeDatum::daughter_indices)
        .def("is_root",&InteractionTreeDatum::is_root)
        .def("depth",&InteractionTreeDatum::depth, pybind11::arg("tree"))
        .def("__str__", [](InteractionTreeDatum const & d){ return to_str(d); })
        .def("__repr__", [](InteractionTreeDatum const & d){ return to_repr(d); })
        .def(pybind11::pickle(
            &(siren::serialization::pickle_save<InteractionTreeDatum>),
            &(siren::serialization::pickle_load<InteractionTreeDatum>)
        ))
        ;

    py::class_<InteractionTreeHeader, std::shared_ptr<InteractionTreeHeader>>(m, "InteractionTreeHeader")
        .def(py::init<>())
        .def_readwrite("event_number", &InteractionTreeHeader::event_number)
        .def_readwrite("weights", &InteractionTreeHeader::weights)
        .def_readwrite("provenance", &InteractionTreeHeader::provenance)
        .def("__str__", [](InteractionTreeHeader const & h){ return to_str(h); })
        .def("__repr__", [](InteractionTreeHeader const & h){ return to_repr(h); })
        ;

    py::class_<InteractionTree, std::shared_ptr<InteractionTree>>(m, "InteractionTree")
        .def(py::init<>())
        .def_readwrite("tree",&InteractionTree::tree)
        .def_readwrite("header", &InteractionTree::header)
        .def("at", &InteractionTree::at, pybind11::arg("node_id"))
        .def("depth", &InteractionTree::depth, pybind11::arg("node_id"))
        .def("add_entry",static_cast<std::shared_ptr<InteractionTreeDatum> (InteractionTree::*)(InteractionTreeDatum&,std::shared_ptr<InteractionTreeDatum>)>(&InteractionTree::add_entry))
        .def("add_entry",static_cast<std::shared_ptr<InteractionTreeDatum> (InteractionTree::*)(InteractionRecord&,std::shared_ptr<InteractionTreeDatum>)>(&InteractionTree::add_entry))
        .def("__str__", [](InteractionTree const & t){ return to_str(t); })
        .def("__repr__", [](InteractionTree const & t){ return to_repr(t); })
        .def(pybind11::pickle(
            &(siren::serialization::pickle_save<InteractionTree>),
            &(siren::serialization::pickle_load<InteractionTree>)
        ))
        ;

    m.def("SaveInteractionTrees",&SaveInteractionTrees);
    m.def("LoadInteractionTrees",&LoadInteractionTrees);
    m.attr("kNoParent") = pybind11::int_(siren::dataclasses::kNoParent);

    m.def("GetParticleMass", &GetParticleMass, py::arg("particle_type"));

    // Phase-space topology, measure and convention

    py::enum_<PhaseSpaceTopology>(m, "PhaseSpaceTopology")
      .value("Decay2Body", PhaseSpaceTopology::Decay2Body,
             "Two-body final state from a single parent.")
      .value("Decay3Body", PhaseSpaceTopology::Decay3Body,
             "Three-body final state from a single parent.")
      .value("DecayNBody", PhaseSpaceTopology::DecayNBody,
             "N-body decay final state.")
      .value("Scatter2to2", PhaseSpaceTopology::Scatter2to2,
             "2->2 scattering (two incoming, two outgoing).")
      .value("Scatter2to3", PhaseSpaceTopology::Scatter2to3,
             "2->3 scattering.")
      .value("Unspecified", PhaseSpaceTopology::Unspecified,
             "Topology not declared; blocks mixing with typed proposals.");

    py::enum_<PhaseSpaceMeasure::Type>(m, "PhaseSpaceMeasureType")
      .value("CosThetaRest", PhaseSpaceMeasure::Type::CosThetaRest)
      .value("SolidAngleRest", PhaseSpaceMeasure::Type::SolidAngleRest,
             "Rest-frame solid angle.")
      .value("SolidAngleLab", PhaseSpaceMeasure::Type::SolidAngleLab,
             "Lab-frame solid angle.")
      .value("Recursive2Body", PhaseSpaceMeasure::Type::Recursive2Body,
             "Recursive two-body decomposition with spectator/pair indices.")
      .value("DalitzPair", PhaseSpaceMeasure::Type::DalitzPair,
             "Dalitz variables over a chosen pair.")
      .value("HelicityAngles", PhaseSpaceMeasure::Type::HelicityAngles,
             "Helicity-frame angles.")
      .value("MandelstamQ2", PhaseSpaceMeasure::Type::MandelstamQ2,
             "Momentum-transfer Q^2 with a uniform azimuth integrated out.")
      .value("MandelstamQ2Phi", PhaseSpaceMeasure::Type::MandelstamQ2Phi,
             "Momentum-transfer Q^2 and explicit beam-axis azimuth.")
      .value("BjorkenXY", PhaseSpaceMeasure::Type::BjorkenXY,
             "Bjorken x,y with a uniform azimuth integrated out.")
      .value("BjorkenXYPhi", PhaseSpaceMeasure::Type::BjorkenXYPhi,
             "Bjorken x,y and explicit beam-axis azimuth.")
      .value("FixedMassY", PhaseSpaceMeasure::Type::FixedMassY,
             "Fixed-mass y with a uniform azimuth integrated out.")
      .value("FixedMassYPhi", PhaseSpaceMeasure::Type::FixedMassYPhi,
             "Fixed-mass y and explicit beam-axis azimuth.")
      .value("MandelstamQ2Y", PhaseSpaceMeasure::Type::MandelstamQ2Y,
             "Momentum-transfer Q^2 and y with a uniform azimuth integrated out.")
      .value("MandelstamQ2YPhi", PhaseSpaceMeasure::Type::MandelstamQ2YPhi,
             "Momentum-transfer Q^2, y, and explicit beam-axis azimuth.")
      .value("Unspecified", PhaseSpaceMeasure::Type::Unspecified,
             "No measure declared.")
      .value("OnShellCascade", PhaseSpaceMeasure::Type::OnShellCascade);

    py::class_<PhaseSpaceMeasure> measure_class(m, "PhaseSpaceMeasure");
    BindMeasureField(measure_class, "type", &PhaseSpaceMeasure::type);
    BindMeasureField(measure_class, "spectator", &PhaseSpaceMeasure::spectator);
    BindMeasureField(measure_class, "pair_first", &PhaseSpaceMeasure::pair_first);
    BindMeasureField(measure_class, "pair_second", &PhaseSpaceMeasure::pair_second);
    measure_class
      .def(py::init<>())
      .def_readonly("pair_mass", &PhaseSpaceMeasure::pair_mass)
      .def(pybind11::pickle(
          [](PhaseSpaceMeasure const & measure) {
              return siren::serialization::pickle_save<PhaseSpaceMeasure>(
                  std::make_shared<PhaseSpaceMeasure>(measure));
          },
          [](pybind11::tuple state) {
              return *siren::serialization::pickle_load<PhaseSpaceMeasure>(state);
          }))
      .def("__eq__", &PhaseSpaceMeasure::operator==)
      .def("__ne__", &PhaseSpaceMeasure::operator!=)
      .def("__hash__", [](PhaseSpaceMeasure const & m) {
          // Mirror operator==: the factorization indices only participate in
          // equality (and therefore in the hash) for the index-relevant types.
          size_t h = std::hash<int>()(static_cast<int>(m.type));
          bool indices_relevant =
              m.type == PhaseSpaceMeasure::Type::Recursive2Body ||
              m.type == PhaseSpaceMeasure::Type::DalitzPair ||
              m.type == PhaseSpaceMeasure::Type::HelicityAngles ||
              m.type == PhaseSpaceMeasure::Type::OnShellCascade;
          if (indices_relevant) {
              h ^= std::hash<int>()(m.spectator) + 0x9e3779b9 + (h << 6) + (h >> 2);
              h ^= std::hash<int>()(m.pair_first) + 0x9e3779b9 + (h << 6) + (h >> 2);
              h ^= std::hash<int>()(m.pair_second) + 0x9e3779b9 + (h << 6) + (h >> 2);
          }
          if (m.type == PhaseSpaceMeasure::Type::OnShellCascade)
              h ^= std::hash<double>()(m.pair_mass) + 0x9e3779b9 + (h << 6) + (h >> 2);
          return h;
      })
      .def_static("CosThetaRest", &PhaseSpaceMeasure::CosThetaRest,
           "Rest-frame cos(theta) measure with uniform azimuth integrated out.")
      .def_static("SolidAngleRest", &PhaseSpaceMeasure::SolidAngleRest,
           "Rest-frame solid angle measure.")
      .def_static("SolidAngleLab", &PhaseSpaceMeasure::SolidAngleLab,
           py::arg("daughter_index") = 0,
           "Lab-frame solid angle measure of the indexed daughter.")
      .def_static("Recursive2Body", &PhaseSpaceMeasure::Recursive2Body,
           py::arg("spectator") = 0, py::arg("pair_first") = 1, py::arg("pair_second") = 2,
           "Recursive two-body decomposition measure with spectator/pair indices.")
      .def_static("DalitzPair", &PhaseSpaceMeasure::DalitzPair,
           py::arg("spectator") = 0, py::arg("pair_first") = 1, py::arg("pair_second") = 2,
           "Dalitz-variable measure over the chosen pair.")
      .def_static("HelicityAngles", &PhaseSpaceMeasure::HelicityAngles,
           py::arg("spectator") = 0, py::arg("pair_first") = 1, py::arg("pair_second") = 2,
           "Helicity-frame angle measure.")
      .def_static("MandelstamQ2", &PhaseSpaceMeasure::MandelstamQ2,
           "Momentum-transfer Q^2 measure with uniform azimuth integrated out.")
      .def_static("MandelstamQ2Phi", &PhaseSpaceMeasure::MandelstamQ2Phi,
           "Momentum-transfer Q^2 and explicit beam-axis azimuth measure.")
      .def_static("BjorkenXY", &PhaseSpaceMeasure::BjorkenXY,
           "Bjorken x,y measure with uniform azimuth integrated out.")
      .def_static("BjorkenXYPhi", &PhaseSpaceMeasure::BjorkenXYPhi,
           "Bjorken x,y and explicit beam-axis azimuth measure.")
      .def_static("FixedMassY", &PhaseSpaceMeasure::FixedMassY,
           "Fixed-mass y measure with uniform azimuth integrated out.")
      .def_static("FixedMassYPhi", &PhaseSpaceMeasure::FixedMassYPhi,
           "Fixed-mass y and explicit beam-axis azimuth measure.")
      .def_static("MandelstamQ2Y", &PhaseSpaceMeasure::MandelstamQ2Y,
           "Momentum-transfer Q^2 and y measure with uniform azimuth integrated out.")
      .def_static("MandelstamQ2YPhi", &PhaseSpaceMeasure::MandelstamQ2YPhi,
           "Momentum-transfer Q^2, y, and explicit beam-axis azimuth measure.")
      .def_static("Unspecified", &PhaseSpaceMeasure::Unspecified,
           "No measure declared.")
      .def_static("OnShellCascade", &PhaseSpaceMeasure::OnShellCascade,
           py::arg("pair_mass"), py::arg("spectator")=0, py::arg("pair_first")=1, py::arg("pair_second")=2)
      ;

    py::class_<PhaseSpaceConvention>(m, "PhaseSpaceConvention")
      .def(py::init<>())
      .def(py::init([](PhaseSpaceTopology topology, PhaseSpaceMeasure measure) {
               return PhaseSpaceConvention{topology, measure};
           }),
           py::arg("topology"), py::arg("measure"))
      .def_readwrite("topology", &PhaseSpaceConvention::topology)
      .def_readwrite("measure", &PhaseSpaceConvention::measure)
      .def("__eq__", &PhaseSpaceConvention::operator==)
      .def("__ne__", &PhaseSpaceConvention::operator!=)
      ;

}
