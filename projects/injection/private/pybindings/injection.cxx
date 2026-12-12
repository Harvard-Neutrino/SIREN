
#include <cmath>
#include <stdexcept>
#include <vector>

#include <cereal/cereal.hpp>
#include <cereal/archives/json.hpp>
#include <cereal/archives/binary.hpp>
#include <cereal/types/polymorphic.hpp>

#include <pybind11/pybind11.h>
#include <pybind11/functional.h>
#include <pybind11/stl.h>

#include "../../public/SIREN/injection/Process.h"
#include "../../public/SIREN/injection/Injector.h"
#include "../../public/SIREN/injection/Weighter.h"
#include "../../public/SIREN/injection/FinalStateProbability.h"
#include "../../public/SIREN/injection/FinalStateProposal.h"
#include "../../public/SIREN/injection/MixtureProposal.h"
#include "../../public/SIREN/injection/PhaseSpaceDensity.h"
#include "../../public/SIREN/injection/PhaseSpaceDecay.h"
#include "../../public/SIREN/injection/Isotropic2BodyProposal.h"
#include "../../public/SIREN/injection/PhysicalProposals.h"

#include "../../../geometry/public/SIREN/geometry/Geometry.h"

#include "../../../distributions/public/SIREN/distributions/primary/vertex/DepthFunction.h"
#include "../../../utilities/public/SIREN/utilities/Random.h"
#include "../../../utilities/public/SIREN/utilities/Errors.h"
#include "../../../detector/public/SIREN/detector/DetectorModel.h"
#include "../../../interactions/public/SIREN/interactions/InteractionCollection.h"
#include "../../../interactions/public/SIREN/interactions/CharmMesonDecay.h"

#include "../../../interactions/public/SIREN/interactions/pyDarkNewsCrossSection.h"
#include "../../../interactions/public/SIREN/interactions/pyDarkNewsDecay.h"

#include "../../../serialization/public/SIREN/serialization/ByteString.h"

#include "SIREN/dataclasses/serializable.h"
#include "SIREN/detector/serializable.h"
#include "SIREN/distributions/serializable.h"
#include "SIREN/geometry/serializable.h"
#include "SIREN/injection/serializable.h"
#include "SIREN/interactions/serializable.h"
#include "SIREN/math/serializable.h"
#include "SIREN/utilities/serializable.h"

PYBIND11_DECLARE_HOLDER_TYPE(T__,std::shared_ptr<T__>);

using namespace pybind11;

PYBIND11_MODULE(injection,m) {
  using namespace siren::injection;

  m.def("_detector_state",
        &(siren::serialization::pickle_save<siren::detector::DetectorModel>));

  // Probabilities of a record's signature and final state for a collection.
  m.def("SignatureAndFinalStateProbability", &SignatureAndFinalStateProbability,
        arg("detector_model"), arg("interactions"), arg("record"),
        "Physical probability; generation-only decay selection is not applied.");
  // Former name of SignatureAndFinalStateProbability, kept in Python for one release.
  m.def("CrossSectionProbability",
        [](std::shared_ptr<siren::detector::DetectorModel const> detector_model,
           std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
           siren::dataclasses::InteractionRecord const & record) {
            if (PyErr_WarnEx(PyExc_DeprecationWarning,
                    "CrossSectionProbability is deprecated; use "
                    "SignatureAndFinalStateProbability", 1) < 0)
                throw error_already_set();
            return SignatureAndFinalStateProbability(detector_model, interactions, record);
        },
        arg("detector_model"), arg("interactions"), arg("record"));
  m.def("SignatureProbability", &SignatureProbability,
        arg("detector_model"), arg("interactions"), arg("record"),
        "Physical signature probability; generation-only decay selection is not applied.");

  // Vertex weighting mode
  using VWM = siren::injection::VertexWeightingMode;

  class_<VWM>(m, "VertexWeightingMode")
    .def(init<>())
    .def_readwrite("compute_interaction_probability", &VWM::compute_interaction_probability)
    .def_readwrite("compute_position_probability", &VWM::compute_position_probability)
    .def("__eq__", &VWM::operator==)
    .def("__ne__", &VWM::operator!=)
    .def_readwrite("survival_from_creation", &VWM::survival_from_creation)
    .def("Validate", &VWM::Validate)
    .def_static("PropagatedFromCreation", &VWM::PropagatedFromCreation)
    .def_static("Propagated", &VWM::Propagated)
    .def_static("Fixed", &VWM::Fixed)
    ;

  // Final-state proposals

  m.def("PhaseSpaceDensityConvertible", &PhaseSpaceDensityConvertible,
        arg("topology"), arg("from_measure"), arg("to_measure"),
        "Return whether a density can be converted pointwise in the requested direction.");

  // Convert a sampling density between phase-space measures within a topology,
  // applying the analytic Jacobian (the same conversion the mixture uses).
  m.def("ConvertPhaseSpaceDensity",
        (double (*)(double, PhaseSpaceMeasure const &, PhaseSpaceMeasure const &,
                    PhaseSpaceTopology, siren::dataclasses::InteractionRecord const &))
            &siren::injection::ConvertPhaseSpaceDensity,
        arg("density"), arg("from_measure"), arg("to_measure"),
        arg("topology"), arg("record"));

  class_<FinalStateProposal, std::shared_ptr<FinalStateProposal>>(m, "FinalStateProposal")
    .def("Sample", &FinalStateProposal::Sample)
    .def("Density", &FinalStateProposal::Density)
    .def("Name", &FinalStateProposal::Name)
    .def("Topology", &FinalStateProposal::Topology)
    .def("Measure", &FinalStateProposal::Measure)
    .def("Convention", &FinalStateProposal::Convention,
         "Topology() and Measure() as one convention.")
    .def("DensityIn", &FinalStateProposal::DensityIn,
         arg("detector_model"), arg("record"), arg("convention"),
         "Density() converted to the given convention.")
    ;

  class_<MixtureProposal, std::shared_ptr<MixtureProposal>, FinalStateProposal> mixture_proposal(m, "MixtureProposal",
      R"pbdoc(
      A proposal that draws from proposal i with probability weights[i]. Its
      density is g(x) = sum_i weights[i] g_i(x). Every proposal's density is
      evaluated at the drawn point, whichever proposal drew it. A mixture is
      itself a proposal, so it can be one entry of another mixture.
      )pbdoc");

  // Severity-tagged compatibility diagnostic returned by MeasureDiagnostics,
  // bound as a nested type so the MeasureDiagnostics return type crosses.
  {
    class_<MixtureProposal::MeasureDiagnostic> proposal_diagnostic(
        mixture_proposal, "MeasureDiagnostic");
    enum_<MixtureProposal::MeasureDiagnostic::Severity>(proposal_diagnostic, "Severity")
      .value("Info", MixtureProposal::MeasureDiagnostic::Severity::Info)
      .value("Fatal", MixtureProposal::MeasureDiagnostic::Severity::Fatal);
    proposal_diagnostic
      .def_readonly("severity", &MixtureProposal::MeasureDiagnostic::severity)
      .def_readonly("message", &MixtureProposal::MeasureDiagnostic::message);
  }

  mixture_proposal
    .def(init<std::vector<std::shared_ptr<FinalStateProposal>>, std::vector<double>>(),
         arg("proposals"), arg("weights") = std::vector<double>{})
    .def_property_readonly("proposals", [](MixtureProposal const & mixture) {
        return mixture.Proposals();
    }, "A list of the mixture's proposals.")
    .def_property_readonly("weights", [](MixtureProposal const & mixture) {
        return mixture.Weights();
    }, "A list of normalized proposal weights.")
    .def("SetWeights", &MixtureProposal::SetWeights, arg("weights"),
         "Set and normalize weights. An empty list selects uniform weights.")
    .def("DensityBreakdown", &MixtureProposal::DensityBreakdown,
         arg("detector_model"), arg("record"),
         "The terms weights[i] * g_i(x) of the density at record, one per "
         "proposal.")
    .def("Accumulate", &MixtureProposal::Accumulate,
         arg("detector"), arg("record"), arg("weight"), arg("recurse") = true)
    .def("UpdateWeights", &MixtureProposal::UpdateWeights,
         arg("rule") = "alpha_sqrt_W", arg("damping") = 0.5,
         arg("min_weight") = 0.001, arg("recurse") = true)
    .def("ResetAccumulators", &MixtureProposal::ResetAccumulators,
         arg("recurse") = true)
    .def_property_readonly("tuning_count", &MixtureProposal::TuningCount)
    .def("MeasureDiagnostics", &MixtureProposal::MeasureDiagnostics)
    .def(pybind11::pickle(
        &(siren::serialization::pickle_save<MixtureProposal>),
        &(siren::serialization::pickle_load<MixtureProposal>)
    ))
    ;

  m.def("_copy_tuned_weights", &CopyTunedWeights, arg("destination"), arg("source"));

  m.def("ValidateMixtureDensities", &ValidateMixtureDensities,
        arg("mixture"), arg("random"), arg("detector_model"), arg("template_record"),
        arg("samples_per_proposal") = 100,
        "Probe peer densities at points sampled by each proposal.");

  class_<Isotropic2BodyProposal, std::shared_ptr<Isotropic2BodyProposal>, FinalStateProposal>(m, "Isotropic2BodyProposal",
      "Samples a two-body decay isotropically in the parent rest frame. "
      "Topology Decay2Body, measure SolidAngleRest.")
    .def(init<int>(), arg("daughter_index") = 0)
    .def(pybind11::pickle(
        &(siren::serialization::pickle_save<Isotropic2BodyProposal>),
        &(siren::serialization::pickle_load<Isotropic2BodyProposal>)
    ))
    ;

  class_<PhysicalDecayProposal, std::shared_ptr<PhysicalDecayProposal>, FinalStateProposal>(m, "PhysicalDecayProposal",
      "Samples a Decay's final state with the model's own sampler and reports "
      "its FinalStateProbability. The topology and measure are the model's "
      "declaration for the signature, or the convention passed explicitly.")
    .def(init<std::shared_ptr<siren::interactions::Decay>>())
    .def(init<std::shared_ptr<siren::interactions::Decay>,
              siren::dataclasses::InteractionSignature const &>())
    .def(init<std::shared_ptr<siren::interactions::Decay>,
              siren::dataclasses::InteractionSignature const &,
              PhaseSpaceConvention const &>(),
         arg("decay"), arg("signature"), arg("convention"))
    .def("GetDecay", &PhysicalDecayProposal::GetDecay)
    .def(pybind11::pickle(
        &(siren::serialization::pickle_save<PhysicalDecayProposal>),
        &(siren::serialization::pickle_load<PhysicalDecayProposal>)
    ))
    ;

  class_<PhysicalCrossSectionProposal, std::shared_ptr<PhysicalCrossSectionProposal>, FinalStateProposal>(m, "PhysicalCrossSectionProposal",
      "Samples a CrossSection's final state with the model's own sampler and "
      "reports its FinalStateProbability. The topology and measure are the "
      "model's declaration for the signature, or the convention passed explicitly.")
    .def(init<std::shared_ptr<siren::interactions::CrossSection>>())
    .def(init<std::shared_ptr<siren::interactions::CrossSection>,
              siren::dataclasses::InteractionSignature const &>())
    .def(init<std::shared_ptr<siren::interactions::CrossSection>,
              siren::dataclasses::InteractionSignature const &,
              PhaseSpaceConvention const &>(),
         arg("cross_section"), arg("signature"), arg("convention"))
    .def("GetCrossSection", &PhysicalCrossSectionProposal::GetCrossSection)
    .def(pybind11::pickle(
        &(siren::serialization::pickle_save<PhysicalCrossSectionProposal>),
        &(siren::serialization::pickle_load<PhysicalCrossSectionProposal>)
    ))
    ;

  class_<SecondaryExpansion, std::shared_ptr<SecondaryExpansion>>(m, "SecondaryExpansion",
      "Serializable native child/depth expansion rules; True means stop.")
    .def(init<std::vector<SecondaryExpansion::Rule>>(), arg("rules"))
    .def(init<std::vector<SecondaryExpansion::Rule>, std::vector<SecondaryExpansion::Rule>>(),
         arg("rules"), arg("primary_rules"))
    .def("__call__", &SecondaryExpansion::ShouldStop)
    .def_property_readonly("rules", &SecondaryExpansion::GetRules)
    .def_property_readonly("primary_rules", &SecondaryExpansion::GetPrimaryRules)
    .def("__eq__", &SecondaryExpansion::operator==, pybind11::is_operator())
    .def(pybind11::pickle(
        &(siren::serialization::pickle_save<SecondaryExpansion>),
        &(siren::serialization::pickle_load<SecondaryExpansion>)));

  class_<PhaseSpaceDecay, std::shared_ptr<PhaseSpaceDecay>, siren::interactions::Decay>(m, "PhaseSpaceDecay",
      "Native decay with an explicitly declared normalized physical channel. "
      "Injection bias belongs on the process, separately from this physical law.")
    .def(init<siren::dataclasses::InteractionSignature, std::vector<double>, double, double,
              std::shared_ptr<FinalStateProposal>>(),
         arg("signature"), arg("masses"), arg("partial_width"), arg("total_width"), arg("physical_channel"))
    .def("GetPhysicalChannel", &PhaseSpaceDecay::GetPhysicalChannel)
    .def(pybind11::pickle(
        &(siren::serialization::pickle_save<PhaseSpaceDecay>),
        &(siren::serialization::pickle_load<PhaseSpaceDecay>)));

  // Process

  // The keep_alive policies below tie python-defined distributions, cross
  // sections, and decays to the process, injector, or weighter consuming
  // them; a python-defined object held only by C++ shared_ptrs loses its
  // python half to garbage collection and virtual calls then fail.

  class_<Process, std::shared_ptr<Process>>(m, "Process")
    .def_property("primary_type", &Process::GetPrimaryType, &Process::SetPrimaryType)
    .def_property("interactions", &Process::GetInteractions, cpp_function(&Process::SetInteractions, keep_alive<1, 2>()))
    ;

  class_<PhysicalProcess, std::shared_ptr<PhysicalProcess>, Process>(m, "PhysicalProcess")
    .def(init<>())
    .def(init<siren::dataclasses::ParticleType, std::shared_ptr<siren::interactions::InteractionCollection>>(), keep_alive<1, 3>())
    .def_property("primary_type", &Process::GetPrimaryType, &Process::SetPrimaryType)
    .def_property("interactions", &Process::GetInteractions, cpp_function(&Process::SetInteractions, keep_alive<1, 2>()))
    .def_property("distributions", &PhysicalProcess::GetPhysicalDistributions, cpp_function(&PhysicalProcess::SetPhysicalDistributions, keep_alive<1, 2>()))
    .def("GetWeightingMode", &PhysicalProcess::GetWeightingMode)
    .def_property("weighting_mode", &PhysicalProcess::GetWeightingMode, &PhysicalProcess::SetWeightingMode)
    ;

  // Base of the two injection processes: adds the final-state proposals.
  class_<InjectionProcess, std::shared_ptr<InjectionProcess>, PhysicalProcess>(m, "InjectionProcess")
    .def("SetFinalStateProposal", &InjectionProcess::SetFinalStateProposal)
    .def("GetFinalStateProposal", &InjectionProcess::GetFinalStateProposal)
    .def("GetFinalStateProposals", &InjectionProcess::GetFinalStateProposals)
    .def("HasFinalStateProposal", &InjectionProcess::HasFinalStateProposal)
    .def("HasAnyFinalStateProposal", &InjectionProcess::HasAnyFinalStateProposal)
    ;

  class_<PrimaryInjectionProcess, std::shared_ptr<PrimaryInjectionProcess>, InjectionProcess>(m, "PrimaryInjectionProcess")
    .def(init<>())
    .def(init<siren::dataclasses::ParticleType, std::shared_ptr<siren::interactions::InteractionCollection>>(), keep_alive<1, 3>())
    .def_property("primary_type", &Process::GetPrimaryType, &Process::SetPrimaryType)
    .def_property("interactions", &Process::GetInteractions, cpp_function(&Process::SetInteractions, keep_alive<1, 2>()))
    .def_property("distributions", &PrimaryInjectionProcess::GetPrimaryInjectionDistributions, cpp_function(&PrimaryInjectionProcess::SetPrimaryInjectionDistributions, keep_alive<1, 2>()))
    ;

  class_<SecondaryInjectionProcess, std::shared_ptr<SecondaryInjectionProcess>, InjectionProcess>(m, "SecondaryInjectionProcess")
    .def(init<>())
    .def(init<siren::dataclasses::ParticleType, std::shared_ptr<siren::interactions::InteractionCollection>>(), keep_alive<1, 3>())
    .def_property("secondary_type", &SecondaryInjectionProcess::GetSecondaryType, &SecondaryInjectionProcess::SetSecondaryType)
    .def_property("interactions", &Process::GetInteractions, cpp_function(&Process::SetInteractions, keep_alive<1, 2>()))
    .def_property("distributions", &SecondaryInjectionProcess::GetSecondaryInjectionDistributions, cpp_function(&SecondaryInjectionProcess::SetSecondaryInjectionDistributions, keep_alive<1, 2>()))
    ;

  // Injection

  class_<FailureLedger>(m, "FailureLedger")
    .def(init<>())
    .def("entries", [](FailureLedger const & ledger) {
        pybind11::dict out;
        for(auto const & item : ledger.entries) {
            pybind11::tuple key = pybind11::make_tuple(
                item.first.depth, item.first.parent_pdg, item.first.reason);
            pybind11::tuple value = pybind11::make_tuple(
                item.second.count, item.second.exemplar);
            out[key] = value;
        }
        return out;
    });

  class_<Injector, std::shared_ptr<Injector>>(m, "Injector")
    .def(init<unsigned int, std::shared_ptr<siren::detector::DetectorModel>, std::shared_ptr<siren::utilities::SIREN_random>>())
    .def(init<unsigned int, std::string, std::shared_ptr<siren::utilities::SIREN_random>>())
    .def(init<unsigned int, std::shared_ptr<siren::detector::DetectorModel>, std::shared_ptr<PrimaryInjectionProcess>, std::shared_ptr<siren::utilities::SIREN_random>>(), keep_alive<1, 4>())
    .def(init<unsigned int, std::shared_ptr<siren::detector::DetectorModel>, std::shared_ptr<PrimaryInjectionProcess>, std::vector<std::shared_ptr<SecondaryInjectionProcess>>, std::shared_ptr<siren::utilities::SIREN_random>>(), keep_alive<1, 4>(), keep_alive<1, 5>())
    .def("SetStoppingCondition",&Injector::SetStoppingCondition)
    .def("SetSecondaryExpansion", &Injector::SetSecondaryExpansion)
    .def("GetSecondaryExpansion", &Injector::GetSecondaryExpansion)
    .def("HasStoppingCondition", &Injector::HasStoppingCondition)
    .def("GetStoppingConditionRevision", &Injector::GetStoppingConditionRevision)
    .def("SetSecondaryProcesses", &Injector::SetSecondaryProcesses, keep_alive<1, 2>())
    .def("_getstate_without_callback", [](Injector const & self) {
        auto snapshot = std::make_shared<Injector>(self);
        if(snapshot->HasStoppingCondition()) snapshot->SetStoppingCondition({});
        return siren::serialization::pickle_save<Injector>(snapshot);
    }, "Internal facade pickle helper; the facade stores the callback separately.")
    .def("_copy_without_callback", [](Injector const & self) {
        auto snapshot = std::make_shared<Injector>(self);
        if(snapshot->HasStoppingCondition()) snapshot->SetStoppingCondition({});
        return snapshot;
    }, "Internal graph snapshot helper; retains shared model identity before archiving.")
    .def("GetStoppingCondition",&Injector::GetStoppingCondition)
    .def("SetPrimaryProcess",&Injector::SetPrimaryProcess, keep_alive<1, 2>())
    .def("AddSecondaryProcess",&Injector::AddSecondaryProcess, keep_alive<1, 2>())
    .def("GetPrimaryProcess",&Injector::GetPrimaryProcess)
    .def("GetSecondaryProcesses",&Injector::GetSecondaryProcesses)
    .def("GetSecondaryProcessMap",&Injector::GetSecondaryProcessMap)
    .def("NewRecord",&Injector::NewRecord)
    .def("SetRandom",&Injector::SetRandom)
    .def("GetRandom",&Injector::GetRandom)
    .def("GenerateEvent",&Injector::GenerateEvent, pybind11::return_value_policy::move)
    .def("DensityVariables",&Injector::DensityVariables)
    .def("Name",&Injector::Name)
    .def("GetPrimaryInjectionDistributions",&Injector::GetPrimaryInjectionDistributions)
    .def("GetDetectorModel",&Injector::GetDetectorModel)
    .def("SetDetectorModel",&Injector::SetDetectorModel)
    .def("GetInteractions",&Injector::GetInteractions)
    .def("Attempts",&Injector::Attempts)
    .def("Events",&Injector::Events)
    .def("Failures",&Injector::Failures)
    .def("AttemptLimit",&Injector::AttemptLimit)
    .def("_set_run_attempt_limit", &Injector::SetRunAttemptLimit,
         "Replace the attempt limit for one generation run; None restores the configured limit.")
    .def("__len__", &Injector::AttemptLimit)
    .def("__bool__", [](Injector const & injector) { return bool(injector); })
    // Deprecated names of the four counters above.
    .def("InjectionAttempts",&Injector::InjectionAttempts)
    .def("InjectedEvents",&Injector::InjectedEvents)
    .def("FailedEvents",&Injector::FailedEvents)
    .def("EventsToInject",&Injector::EventsToInject)
    .def("UnregisteredSecondaryCount",&Injector::UnregisteredSecondaryCount)
    .def("GetLastFailedTree",&Injector::GetLastFailedTree, pybind11::return_value_policy::reference_internal)
    .def("GetFailureLedger",&Injector::GetFailureLedger, pybind11::return_value_policy::reference_internal)
    .def("ResetCounters",overload_cast<unsigned int>(&Injector::ResetCounters))
    .def("ResetCounters",overload_cast<>(&Injector::ResetCounters))
    // Deprecated name of ResetCounters.
    .def("ResetInjectedEvents",overload_cast<unsigned int>(&Injector::ResetInjectedEvents))
    .def("ResetInjectedEvents",overload_cast<>(&Injector::ResetInjectedEvents))
    .def("PrimaryInjectionBounds",&Injector::PrimaryInjectionBounds)
    .def("SecondaryInjectionBounds",&Injector::SecondaryInjectionBounds)
    .def("SaveInjector",&Injector::SaveInjector)
    .def("LoadInjector",&Injector::LoadInjector)
    .def(pybind11::pickle(
        &(siren::serialization::pickle_save<Injector>),
        &(siren::serialization::pickle_load<Injector>)
    ))
    ;

//  class_<RangedSIREN, std::shared_ptr<RangedSIREN>, Injector>(m, "RangedSIREN")
//    .def(init<unsigned int, std::shared_ptr<siren::detector::DetectorModel>, std::shared_ptr<PrimaryInjectionProcess>, std::vector<std::shared_ptr<SecondaryInjectionProcess>>, std::shared_ptr<siren::utilities::SIREN_random>, std::shared_ptr<siren::distributions::RangeFunction>, double, double>())
//    .def("Name",&RangedSIREN::Name);


  // Weighter classes

  class_<VertexWeightFactors>(m, "VertexWeightFactors")
    .def_readonly("injector_index", &VertexWeightFactors::injector_index)
    .def_readonly("depth", &VertexWeightFactors::depth)
    .def_readonly("vertex_pdg", &VertexWeightFactors::vertex_pdg)
    .def_readonly("generation", &VertexWeightFactors::generation)
    .def_readonly("physical", &VertexWeightFactors::physical)
    .def_readonly("interaction_prob", &VertexWeightFactors::interaction_prob)
    .def_readonly("position_prob", &VertexWeightFactors::position_prob)
    .def_readonly("survival", &VertexWeightFactors::survival)
    .def_readonly("proposal_density_topology", &VertexWeightFactors::proposal_density_topology)
    .def_readonly("proposal_density_measure", &VertexWeightFactors::proposal_density_measure)
    .def_readonly("proposal_densities", &VertexWeightFactors::proposal_densities)
    .def_readonly("cancelled", &VertexWeightFactors::cancelled)
    .def_readonly("flags", &VertexWeightFactors::flags);

  class_<EventWeightBreakdown>(m, "EventWeightBreakdown")
    .def_readonly("total", &EventWeightBreakdown::total)
    .def_readonly("vertices", &EventWeightBreakdown::vertices);

  class_<PrimaryProcessWeighter, std::shared_ptr<PrimaryProcessWeighter>>(m, "PrimaryProcessWeighter")
    .def(init<std::shared_ptr<PhysicalProcess>, std::shared_ptr<PrimaryInjectionProcess>, std::shared_ptr<siren::detector::DetectorModel>>())
    .def("InteractionProbability",&PrimaryProcessWeighter::InteractionProbability)
    .def("NormalizedPositionProbability",&PrimaryProcessWeighter::NormalizedPositionProbability)
    .def("PhysicalProbability",
         overload_cast<
             std::tuple<siren::math::Vector3D, siren::math::Vector3D> const &,
             siren::dataclasses::InteractionRecord const &>(
             &PrimaryProcessWeighter::PhysicalProbability, const_))
    .def("GenerationProbability",
         overload_cast<siren::dataclasses::InteractionTreeDatum const &>(
             &PrimaryProcessWeighter::GenerationProbability, const_))
    .def("EventWeight",&PrimaryProcessWeighter::EventWeight)
    ;

  class_<SecondaryProcessWeighter, std::shared_ptr<SecondaryProcessWeighter>>(m, "SecondaryProcessWeighter")
    .def(init<std::shared_ptr<PhysicalProcess>, std::shared_ptr<SecondaryInjectionProcess>, std::shared_ptr<siren::detector::DetectorModel>>())
    .def("InteractionProbability",&SecondaryProcessWeighter::InteractionProbability)
    .def("NormalizedPositionProbability",&SecondaryProcessWeighter::NormalizedPositionProbability)
    .def("PhysicalProbability",
         overload_cast<
             std::tuple<siren::math::Vector3D, siren::math::Vector3D> const &,
             siren::dataclasses::InteractionRecord const &>(
             &SecondaryProcessWeighter::PhysicalProbability, const_))
    .def("GenerationProbability",
         overload_cast<siren::dataclasses::InteractionTreeDatum const &>(
             &SecondaryProcessWeighter::GenerationProbability, const_))
    .def("EventWeight",&SecondaryProcessWeighter::EventWeight)
    ;

  class_<Weighter, std::shared_ptr<Weighter>>(m, "Weighter")
    .def(init<std::vector<std::shared_ptr<Injector>>, std::shared_ptr<siren::detector::DetectorModel>, std::shared_ptr<PhysicalProcess>, std::vector<std::shared_ptr<PhysicalProcess>>>(), keep_alive<1, 2>(), keep_alive<1, 4>(), keep_alive<1, 5>())
    .def(init<std::vector<std::shared_ptr<Injector>>, std::shared_ptr<siren::detector::DetectorModel>, std::shared_ptr<PhysicalProcess>>(), keep_alive<1, 2>(), keep_alive<1, 4>())
    .def(init<std::vector<std::shared_ptr<Injector>>, std::string>(), keep_alive<1, 2>())
    .def("EventWeight",&Weighter::EventWeight)
    .def("EventWeightWithBreakdown",&Weighter::EventWeightWithBreakdown)
    .def("GetInjectors",&Weighter::GetInjectors)
    .def("GetDetectorModel",&Weighter::GetDetectorModel)
    .def("GetPrimaryPhysicalProcess",&Weighter::GetPrimaryPhysicalProcess)
    .def("GetSecondaryPhysicalProcesses",&Weighter::GetSecondaryPhysicalProcesses)
    .def("GetInteractionProbabilities",&Weighter::GetInteractionProbabilities, arg("tree"), arg("i_inj")=0)
    .def("GetSurvivalProbabilities",&Weighter::GetSurvivalProbabilities, arg("tree"), arg("i_inj")=0)
    .def("SaveWeighter",&Weighter::SaveWeighter)
    .def("LoadWeighter",&Weighter::LoadWeighter)
    .def(pybind11::pickle(
        &(siren::serialization::pickle_save<Weighter>),
        &(siren::serialization::pickle_load<Weighter>)
    ))
    ;
}
