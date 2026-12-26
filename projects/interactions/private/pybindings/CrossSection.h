#include <set>
#include <memory>
#include <string>

#include <pybind11/pybind11.h>
#include <pybind11/operators.h>
#include <pybind11/stl.h>

#include "../../public/SIREN/interactions/Interaction.h"
#include "../../public/SIREN/interactions/CrossSection.h"
#include "../../public/SIREN/interactions/pyCrossSection.h"
#include "../../../dataclasses/public/SIREN/dataclasses/Particle.h"
#include "../../../dataclasses/public/SIREN/dataclasses/InteractionRecord.h"
#include "../../../dataclasses/public/SIREN/dataclasses/InteractionSignature.h"
#include "../../../geometry/public/SIREN/geometry/Geometry.h"
#include "../../../utilities/public/SIREN/utilities/Random.h"

void register_CrossSection(pybind11::module_ & m) {
    using namespace pybind11;
    using namespace siren::interactions;

    class_<CrossSection, std::shared_ptr<CrossSection>, pyCrossSection, Interaction>(m, "CrossSection")
        .def(init<>())
        .def("__eq__", [](const CrossSection &self, const CrossSection &other){ return self == other; })
        .def("equal", &CrossSection::equal)
        .def_property_readonly("cross_section_unit", &CrossSection::CrossSectionUnit,
            "The unit of the cross section as text. SIREN works in cm^2. Empty if the\n"
            "model states none. A class written in Python states it as a class\n"
            "attribute of this name.")
        .def("DifferentialCrossSectionUnit", &CrossSection::DifferentialCrossSectionUnit,
            "The unit of the differential cross section for a signature: cm^2 per unit\n"
            "of its measure, for example \"cm^2 sr^-1\". Empty if the model states\n"
            "none. A class written in Python states it as the class attribute\n"
            "differential_cross_section_unit.")
        .def("TotalCrossSection", (double (CrossSection::*)(siren::dataclasses::InteractionRecord const &) const)(&CrossSection::TotalCrossSection))
        .def("TotalCrossSectionAllFinalStates", (double (CrossSection::*)(siren::dataclasses::InteractionRecord const &) const)(&CrossSection::TotalCrossSectionAllFinalStates))
        .def("TotalCrossSection", (double (CrossSection::*)(siren::dataclasses::ParticleType, double, siren::dataclasses::ParticleType) const)(&CrossSection::TotalCrossSection))
        .def("DifferentialCrossSection", &CrossSection::DifferentialCrossSection)
        .def("InteractionThreshold", &CrossSection::InteractionThreshold)
        .def("SampleFinalState", (void (CrossSection::*)(siren::dataclasses::CrossSectionDistributionRecord &, std::shared_ptr<siren::utilities::SIREN_random>) const)(&CrossSection::SampleFinalState))
        .def("SampleInteractionTime", &CrossSection::SampleInteractionTime)
        .def("SecondaryMasses", &CrossSection::SecondaryMasses)
        .def("SecondaryMassesForRecord", &CrossSection::SecondaryMassesForRecord)
        .def("SecondaryHelicities", &CrossSection::SecondaryHelicities)
        .def("GetPossibleTargets", &CrossSection::GetPossibleTargets)
        .def("GetPossibleTargetsFromPrimary", &CrossSection::GetPossibleTargetsFromPrimary)
        .def("GetPossiblePrimaries", &CrossSection::GetPossiblePrimaries)
        .def("GetPossibleSignatures", &CrossSection::GetPossibleSignatures)
        .def("GetPossibleSignaturesFromParents", &CrossSection::GetPossibleSignaturesFromParents)
        .def("FinalStateProbability", &CrossSection::FinalStateProbability)
        .def("DensityVariables", &CrossSection::DensityVariables)
        .def("TopologyForSignature", &CrossSection::TopologyForSignature)
        .def("MeasureForSignature", &CrossSection::MeasureForSignature)
        ;
}
