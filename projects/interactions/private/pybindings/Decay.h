#include <set>
#include <memory>
#include <string>

#include <pybind11/pybind11.h>
#include <pybind11/operators.h>
#include <pybind11/stl.h>

#include "../../public/SIREN/interactions/Interaction.h"
#include "../../public/SIREN/interactions/CrossSection.h"
#include "../../public/SIREN/interactions/Decay.h"
#include "../../public/SIREN/interactions/pyDecay.h"
#include "../../../dataclasses/public/SIREN/dataclasses/Particle.h"
#include "../../../geometry/public/SIREN/geometry/Geometry.h"
#include "../../../utilities/public/SIREN/utilities/Random.h"

void register_Decay(pybind11::module_ & m) {
    using namespace pybind11;
    using namespace siren::interactions;

    class_<Decay, std::shared_ptr<Decay>, pyDecay, Interaction>(m, "Decay")
        .def(init<>())
        .def("__eq__", [](const Decay &self, const Decay &other){ return self == other; })
        .def("equal", &Decay::equal)
        .def_property_readonly("width_unit", &Decay::WidthUnit,
            "The unit of the decay width as text. SIREN works in GeV. Empty if the\n"
            "model states none. A class written in Python states it as a class\n"
            "attribute of this name.")
        .def("DifferentialWidthUnit", &Decay::DifferentialWidthUnit,
            "The unit of the differential width for a signature: GeV per unit of its\n"
            "measure, for example \"GeV sr^-1\". Empty if the model states none. A\n"
            "class written in Python states it as the class attribute\n"
            "differential_width_unit.")
        .def("ParentDecayWidth", &Decay::ParentDecayWidth)
        .def("TotalDecayWidthAllFinalStates", &Decay::TotalDecayWidthAllFinalStates)
        .def("TotalDecayWidth", (double (Decay::*)(siren::dataclasses::ParticleType) const)(&Decay::TotalDecayWidth))
        .def("TotalDecayWidth", (double (Decay::*)(siren::dataclasses::InteractionRecord const &) const)(&Decay::TotalDecayWidth))
        .def("TotalDecayLengthAllFinalStates", &Decay::TotalDecayLengthAllFinalStates)
        .def("TotalDecayLength", &Decay::TotalDecayLength)
        .def("DifferentialDecayWidth", &Decay::DifferentialDecayWidth)
        .def("SampleFinalState", &Decay::SampleFinalState)
        .def("SampleDecayTime", &Decay::SampleDecayTime)
        .def("SecondaryMasses", &Decay::SecondaryMasses)
        .def("SecondaryHelicities", &Decay::SecondaryHelicities)
        .def("GetPossibleSignatures", &Decay::GetPossibleSignatures)
        .def("GetPossibleSignaturesFromParent", &Decay::GetPossibleSignaturesFromParent)
        .def("FinalStateProbability", &Decay::FinalStateProbability)
        .def("DensityVariables", &Decay::DensityVariables)
        .def("TopologyForSignature", &Decay::TopologyForSignature)
        .def("MeasureForSignature", &Decay::MeasureForSignature);

}
