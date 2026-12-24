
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
#include "../../public/SIREN/injection/Isotropic2BodyProposal.h"
#include "../../public/SIREN/injection/PhysicalProposals.h"

#include "../../../utilities/public/SIREN/utilities/Random.h"
#include "../../../utilities/public/SIREN/utilities/Errors.h"
#include "../../../detector/public/SIREN/detector/DetectorModel.h"
#include "../../../interactions/public/SIREN/interactions/InteractionCollection.h"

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

  m.def("SignatureAndFinalStateProbability", &SignatureAndFinalStateProbability,
        arg("detector_model"), arg("interactions"), arg("record"),
        "Physical probability of the signature and final state of the record. All signatures of the models are candidates.");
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
        "Physical probability of the signature of the record. All signatures of the models are candidates.");

  using VWM = siren::injection::VertexWeightingMode;

  // The fields are read-only in Python. process.weighting_mode returns a copy,
  // so an assignment to a field would not reach the process.
  class_<VWM>(m, "VertexWeightingMode")
    .def(init<>())
    .def_readonly("compute_interaction_probability", &VWM::compute_interaction_probability)
    .def_readonly("compute_position_probability", &VWM::compute_position_probability)
    .def_readonly("survival_from_creation", &VWM::survival_from_creation)
    .def("__eq__", &VWM::operator==)
    .def("__ne__", &VWM::operator!=)
    .def("__repr__", [](VWM const & mode) {
        auto flag = [](bool value) { return value ? std::string("True") : std::string("False"); };
        return "VertexWeightingMode(compute_interaction_probability="
            + flag(mode.compute_interaction_probability) + ", compute_position_probability="
            + flag(mode.compute_position_probability) + ", survival_from_creation="
            + flag(mode.survival_from_creation) + ")";
    })
    .def_static("PropagatedFromCreation", &VWM::PropagatedFromCreation)
    .def_static("Propagated", &VWM::Propagated)
    .def_static("Fixed", &VWM::Fixed)
    ;

  m.def("PhaseSpaceDensityConvertible", &PhaseSpaceDensityConvertible,
        arg("topology"), arg("from_measure"), arg("to_measure"),
        "Return whether a density can be converted pointwise in the requested direction.");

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
      density at a final state x is g(x) = sum_i weights[i] g_i(x). Each proposal
      must therefore return its density, possibly zero, at every point the
      others can draw. A mixture is itself a proposal, so these may be nested.
      )pbdoc");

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
    .def(pybind11::pickle(
        &(siren::serialization::pickle_save<MixtureProposal>),
        &(siren::serialization::pickle_load<MixtureProposal>)
    ))
    ;

  m.def("ProbeMixtureDensities", &ProbeMixtureDensities,
        arg("mixture"), arg("random"), arg("detector_model"), arg("template_record"),
        arg("samples_per_proposal") = 100,
        "Evaluate each proposal's density at points drawn by the others. "
        "Returns one message per problem; empty if there is none.");

  class_<Isotropic2BodyProposal, std::shared_ptr<Isotropic2BodyProposal>, FinalStateProposal>(m, "Isotropic2BodyProposal",
      "Samples a two-body decay isotropically in the parent rest frame. "
      "Topology Decay2Body, measure SolidAngleRest.")
    .def(init<>())
    .def(pybind11::pickle(
        &(siren::serialization::pickle_save<Isotropic2BodyProposal>),
        &(siren::serialization::pickle_load<Isotropic2BodyProposal>)
    ))
    ;

  class_<PhysicalDecayProposal, std::shared_ptr<PhysicalDecayProposal>, FinalStateProposal>(m, "PhysicalDecayProposal",
      "Samples a Decay's final state with the model's own sampler and reports "
      "its FinalStateProbability. The topology and measure are the model's "
      "declaration for the signature, or the convention passed explicitly.")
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

  // SecondaryExpansion(rules) and SecondaryExpansion(rules, primary_rules).
  // Calling it gives True for a daughter that ends.
  class_<SecondaryExpansion, std::shared_ptr<SecondaryExpansion>> expansion(m, "SecondaryExpansion",
      "Rules that state which daughters continue to an interaction of their own.");
  class_<SecondaryExpansion::Rule>(expansion, "Rule",
      "The matching daughters of `parent` continue.")
    .def(init([](siren::dataclasses::ParticleType parent, siren::dataclasses::ParticleType child,
                 std::int64_t child_index, std::int64_t max_parent_depth, bool any_child) {
        SecondaryExpansion::Rule rule;
        rule.parent = parent;
        rule.child = child;
        rule.child_index = child_index;
        rule.max_parent_depth = max_parent_depth;
        rule.any_child = any_child;
        return rule;
    }), arg("parent"), arg("child") = siren::dataclasses::ParticleType::unknown,
        arg("child_index") = -1, arg("max_parent_depth") = -1, arg("any_child") = false)
    .def_readonly("parent", &SecondaryExpansion::Rule::parent)
    .def_readonly("child", &SecondaryExpansion::Rule::child)
    .def_readonly("child_index", &SecondaryExpansion::Rule::child_index)
    .def_readonly("max_parent_depth", &SecondaryExpansion::Rule::max_parent_depth)
    .def_readonly("any_child", &SecondaryExpansion::Rule::any_child)
    .def("__eq__", &SecondaryExpansion::Rule::operator==, pybind11::is_operator());
  expansion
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
    ;

  class_<InjectionProcess, std::shared_ptr<InjectionProcess>, PhysicalProcess>(m, "InjectionProcess")
    .def("SetFinalStateProposal", &InjectionProcess::SetFinalStateProposal)
    // Each setter clears the other list, and warns in Python if that list
    // was not empty.
    .def("SetGeneratedSignatures",
         [](InjectionProcess & self, std::optional<std::vector<siren::dataclasses::InteractionSignature>> signatures) {
            bool const discards = !self.GetSkippedSignatures().empty();
            self.SetGeneratedSignatures(std::move(signatures));
            if (discards && PyErr_WarnEx(PyExc_UserWarning,
                    "SetGeneratedSignatures discards the skipped signatures", 1) < 0)
                throw error_already_set();
         },
         arg("signatures"),
         "Generates only these signatures, or all signatures for None. Clears the skipped list.")
    .def("GetGeneratedSignatures", &InjectionProcess::GetGeneratedSignatures)
    .def("SetSkippedSignatures",
         [](InjectionProcess & self, std::vector<siren::dataclasses::InteractionSignature> signatures) {
            bool const discards = self.GetGeneratedSignatures().has_value();
            self.SetSkippedSignatures(std::move(signatures));
            if (discards && PyErr_WarnEx(PyExc_UserWarning,
                    "SetSkippedSignatures discards the generated signatures", 1) < 0)
                throw error_already_set();
         },
         arg("signatures"),
         "Generates all signatures except these. Clears the generated list.")
    .def("GetSkippedSignatures", &InjectionProcess::GetSkippedSignatures)
    .def("GeneratesSignature", &InjectionProcess::GeneratesSignature)
    .def("GetFinalStateProposal", &InjectionProcess::GetFinalStateProposal)
    .def("GetFinalStateProposals", &InjectionProcess::GetFinalStateProposals)
    .def("HasFinalStateProposal", &InjectionProcess::HasFinalStateProposal)
    .def_property("weighting_mode", &InjectionProcess::GetWeightingMode, &InjectionProcess::SetWeightingMode)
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
                item.first.depth, item.first.parent_or_primary_pdg, item.first.reason);
            pybind11::tuple value = pybind11::make_tuple(
                item.second.count, item.second.first_message);
            out[key] = value;
        }
        return out;
    });

  // Given when an unfinished plan of attempts is weighted or saved.
  static PyObject * const unfinished_run_warning = PyErr_NewExceptionWithDoc(
      "siren.injection.UnfinishedRunWarning",
      "A plan of attempts that is not complete was weighted or saved; its events"
      " are weighted as if all planned attempts had been made.",
      PyExc_RuntimeWarning, nullptr);
  m.attr("UnfinishedRunWarning") = pybind11::reinterpret_borrow<pybind11::object>(unfinished_run_warning);
  auto warn_if_unfinished = [](Injector const & injector, bool saving) {
      if(not injector.ClaimUnfinishedRunWarning(saving))
          return;
      std::string const message = injector.UnfinishedRunWarning();
      if(PyErr_WarnEx(unfinished_run_warning, message.c_str(), 1) == -1)
          throw pybind11::error_already_set();
  };

  // Given once per weighter when an event weight underflows to zero.
  static PyObject * const weight_underflow_warning = PyErr_NewExceptionWithDoc(
      "siren.injection.WeightUnderflowWarning",
      "The weight of an event is below the smallest double and is set to zero.",
      PyExc_RuntimeWarning, nullptr);
  m.attr("WeightUnderflowWarning") = pybind11::reinterpret_borrow<pybind11::object>(weight_underflow_warning);
  // Runs a Weighter call and gives its warnings as Python warnings.
  auto with_weighter_warnings = [](auto && call) {
      std::vector<std::string> texts;
      Weighter::WarningSink sink = [&texts](std::string const & text) { texts.push_back(text); };
      struct Restore {
          Weighter::WarningSink * previous;
          ~Restore() { Weighter::ThreadWarningSink() = previous; }
      } restore{Weighter::ThreadWarningSink()};
      Weighter::ThreadWarningSink() = &sink;
      auto result = call();
      for(auto const & text : texts)
          if(PyErr_WarnEx(weight_underflow_warning, text.c_str(), 1) == -1)
              throw pybind11::error_already_set();
      return result;
  };

  class_<RunPlan>(m, "RunPlan",
      "The plan of a run: what the user requests. It does not change during a run.\n"
      "Either attempts=N, or events=N with max_attempts. A bare number is a plan of attempts.")
    .def(init<unsigned int>(), arg("attempts"))
    .def_static("Attempts", &RunPlan::Attempts, arg("attempts"))
    .def_static("Events", &RunPlan::Events, arg("events"), arg("max_attempts"))
    // A field that does not apply to the kind of plan is None.
    .def_property_readonly("attempts", [](RunPlan const & plan) -> pybind11::object {
        if(plan.CountsEvents()) return pybind11::none();
        return pybind11::int_(plan.attempt_limit); },
        "The number of attempts of a plan of attempts, else None.")
    .def_property_readonly("events", [](RunPlan const & plan) -> pybind11::object {
        if(not plan.CountsEvents()) return pybind11::none();
        return pybind11::int_(plan.events); },
        "The number of events of a plan of events, else None.")
    .def_property_readonly("max_attempts", [](RunPlan const & plan) -> pybind11::object {
        if(not plan.CountsEvents()) return pybind11::none();
        return pybind11::int_(plan.attempt_limit); },
        "The limit of attempts of a plan of events, else None.")
    .def("CountsEvents", &RunPlan::CountsEvents)
    .def("AttemptLimit", &RunPlan::AttemptLimit)
    .def("__eq__", &RunPlan::operator==, pybind11::is_operator())
    .def("__repr__", [](RunPlan const & plan) {
        if(plan.CountsEvents())
            return "RunPlan(events=" + std::to_string(plan.events)
                + ", max_attempts=" + std::to_string(plan.attempt_limit) + ")";
        return "RunPlan(attempts=" + std::to_string(plan.attempt_limit) + ")";
    })
    .def(pybind11::pickle(
        [](RunPlan const & plan) { return pybind11::make_tuple(plan.CountsEvents(), plan.attempt_limit, plan.events); },
        [](pybind11::tuple t) {
            unsigned int const attempt_limit = t[1].cast<unsigned int>();
            if(t[0].cast<bool>())
                return RunPlan::Events(t[2].cast<unsigned int>(), attempt_limit);
            return RunPlan::Attempts(attempt_limit);
        }));
  implicitly_convertible<unsigned int, RunPlan>();

  class_<RunProgress>(m, "RunProgress",
      "What the present run has made: attempts = events + failures.\n"
      "finished is true once the run has reached its plan.")
    .def(init<>())
    .def_readonly("attempts", &RunProgress::attempts)
    .def_readonly("events", &RunProgress::events)
    .def_readonly("failures", &RunProgress::failures)
    .def_readonly("finished", &RunProgress::finished)
    .def("__eq__", &RunProgress::operator==, pybind11::is_operator())
    .def("__repr__", [](RunProgress const & progress) {
        return "RunProgress(attempts=" + std::to_string(progress.attempts)
            + ", events=" + std::to_string(progress.events)
            + ", failures=" + std::to_string(progress.failures)
            + ", finished=" + (progress.finished ? "True" : "False") + ")";
    });

  class_<Injector, std::shared_ptr<Injector>>(m, "Injector")
    .def(init<RunPlan, std::shared_ptr<siren::detector::DetectorModel>, std::shared_ptr<siren::utilities::SIREN_random>>())
    .def(init<RunPlan, std::string, std::shared_ptr<siren::utilities::SIREN_random>>())
    .def(init<RunPlan, std::shared_ptr<siren::detector::DetectorModel>, std::shared_ptr<PrimaryInjectionProcess>, std::shared_ptr<siren::utilities::SIREN_random>>(), keep_alive<1, 4>())
    .def(init<RunPlan, std::shared_ptr<siren::detector::DetectorModel>, std::shared_ptr<PrimaryInjectionProcess>, std::vector<std::shared_ptr<SecondaryInjectionProcess>>, std::shared_ptr<siren::utilities::SIREN_random>>(), keep_alive<1, 4>(), keep_alive<1, 5>())
    .def("SetStoppingCondition",&Injector::SetStoppingCondition)
    .def("SetSecondaryExpansion", &Injector::SetSecondaryExpansion)
    .def("GetSecondaryExpansion", &Injector::GetSecondaryExpansion)
    .def("HasStoppingCondition", &Injector::HasStoppingCondition)
    .def("GetStoppingConditionRevision", &Injector::GetStoppingConditionRevision)
    .def("SetSecondaryProcesses", &Injector::SetSecondaryProcesses, keep_alive<1, 2>())
    // For the Python Injector pickle, which keeps the callback itself. Counts as a save.
    .def("_getstate_without_callback", [warn_if_unfinished](std::shared_ptr<Injector> injector) {
        warn_if_unfinished(*injector, true);
        auto callback = injector->TakeStoppingCallback();
        pybind11::tuple state;
        try {
            state = siren::serialization::pickle_save<Injector>(injector);
        } catch(...) {
            injector->PutStoppingCallback(callback);
            throw;
        }
        injector->PutStoppingCallback(callback);
        injector->MarkSaved();
        return state;
    })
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
    .def("InjectedEvents",&Injector::InjectedEvents)
    .def("InjectionAttempts",&Injector::InjectionAttempts)
    .def("FailedEvents",&Injector::FailedEvents)
    .def("EventsToInject",&Injector::EventsToInject)
    .def("UnregisteredSecondaryCount",&Injector::UnregisteredSecondaryCount)
    .def("GetLastFailedTree",&Injector::GetLastFailedTree, pybind11::return_value_policy::reference_internal)
    .def("GetFailureLedger",&Injector::GetFailureLedger, pybind11::return_value_policy::reference_internal)
    .def("ResetInjectedEvents",overload_cast<unsigned int>(&Injector::ResetInjectedEvents))
    .def("ResetInjectedEvents",overload_cast<>(&Injector::ResetInjectedEvents))
    .def("Plan", &Injector::Plan)
    .def("Progress", &Injector::Progress)
    .def("Finished", &Injector::Finished)
    .def("UnstatedUnits", &Injector::UnstatedUnits,
        "The generation densities, cross sections and decay widths of this\n"
        "injector that state no unit, by name. Raises ConfigurationError for a\n"
        "stated unit that SIREN does not work in.")
    .def("TotalAttempts", &Injector::TotalAttempts)
    .def("RunID", &Injector::RunID)
    .def("RunIndex", &Injector::RunIndex)
    .def("RunRecorded", &Injector::RunRecorded)
    .def("RenewRunID", &Injector::RenewRunID)
    .def("Reset", [](Injector & injector, RunPlan const & plan) {
        if(not injector.RunRecorded()) {
            std::string const message = "the run that ends made "
                + std::to_string(injector.Progress().attempts)
                + " attempts and was neither saved nor weighted, so the number of"
                  " attempts that divides the weights of its events is lost";
            if(PyErr_WarnEx(PyExc_RuntimeWarning, message.c_str(), 1) == -1)
                throw pybind11::error_already_set();
        }
        injector.Reset(plan, false);
    }, arg("plan"))
    .def("__bool__", &Injector::operator bool)
    .def("PrimaryInjectionBounds",&Injector::PrimaryInjectionBounds)
    .def("SecondaryInjectionBounds",&Injector::SecondaryInjectionBounds)
    .def("SaveInjector", [warn_if_unfinished](Injector const & injector, std::string const & filename) {
        warn_if_unfinished(injector, true);
        injector.SaveInjector(filename);
    }, arg("filename"))
    .def("LoadInjector",&Injector::LoadInjector)
    // A pickle stores the same injector, so it keeps the run number.
    .def(pybind11::pickle(
        [warn_if_unfinished](std::shared_ptr<Injector const> injector) {
            warn_if_unfinished(*injector, true);
            auto state = siren::serialization::pickle_save<Injector>(injector);
            injector->MarkSaved();
            return state;
        },
        &(siren::serialization::pickle_load<Injector>)
    ))
    // copy.copy shares the models and the random stream; copy.deepcopy does not.
    .def("__copy__", [](Injector const & injector) {
        return std::make_shared<Injector>(injector);
    })
    .def("__deepcopy__", [](std::shared_ptr<Injector> injector, pybind11::dict) {
        auto callback = injector->TakeStoppingCallback();
        std::vector<char> bytes;
        try {
            bytes = siren::serialization::to_byte_string<Injector>(injector);
        } catch(...) {
            injector->PutStoppingCallback(callback);
            throw;
        }
        injector->PutStoppingCallback(callback);
        auto copy = std::make_shared<Injector>(*siren::serialization::from_byte_string<Injector>(bytes));
        copy->PutStoppingCallback(callback);
        return copy;
    }, arg("memo"))
    ;

//  class_<RangedSIREN, std::shared_ptr<RangedSIREN>, Injector>(m, "RangedSIREN")
//    .def(init<unsigned int, std::shared_ptr<siren::detector::DetectorModel>, std::shared_ptr<PrimaryInjectionProcess>, std::vector<std::shared_ptr<SecondaryInjectionProcess>>, std::shared_ptr<siren::utilities::SIREN_random>, std::shared_ptr<siren::distributions::RangeFunction>, double, double>())
//    .def("Name",&RangedSIREN::Name);

  // Weighter classes

  class_<WeightTerm>(m, "WeightTerm")
    .def_readonly("name", &WeightTerm::name)
    .def_readonly("value", &WeightTerm::value)
    .def_readonly("unit", &WeightTerm::unit);

  class_<ProposalDensity>(m, "ProposalDensity")
    .def_readonly("name", &ProposalDensity::name)
    .def_readonly("mixture_weight", &ProposalDensity::mixture_weight)
    .def_readonly("convention", &ProposalDensity::convention)
    .def_readonly("density", &ProposalDensity::density)
    .def_readonly("density_in_weighting", &ProposalDensity::density_in_weighting);

  class_<VertexWeightFactors>(m, "VertexWeightFactors")
    .def_readonly("injector_index", &VertexWeightFactors::injector_index)
    .def_readonly("depth", &VertexWeightFactors::depth)
    .def_readonly("vertex_pdg", &VertexWeightFactors::vertex_pdg)
    .def_readonly("generation", &VertexWeightFactors::generation)
    .def_readonly("physical", &VertexWeightFactors::physical)
    .def_readonly("interaction_prob", &VertexWeightFactors::interaction_prob)
    .def_readonly("position_prob", &VertexWeightFactors::position_prob)
    .def_readonly("survival_from_creation", &VertexWeightFactors::survival_from_creation)
    .def_readonly("survival_underflow", &VertexWeightFactors::survival_underflow)
    .def_readonly("weighting_convention", &VertexWeightFactors::weighting_convention)
    .def_readonly("generation_terms", &VertexWeightFactors::generation_terms)
    .def_readonly("physical_terms", &VertexWeightFactors::physical_terms)
    .def_readonly("proposal_convention", &VertexWeightFactors::proposal_convention)
    .def_readonly("proposal_densities", &VertexWeightFactors::proposal_densities)
    .def_readonly("cancelled", &VertexWeightFactors::cancelled)
    .def_readonly("flags", &VertexWeightFactors::flags)
    .def("__str__", &VertexWeightFactors::Print);

  class_<WeightUnit>(m, "WeightUnit",
      "The unit of the event weight, from the units that the distributions and\n"
      "the normalizations state.")
    .def_readonly("unit", &WeightUnit::unit,
        "In m, GeV and sr, for example \"m^2\"; \"1\" for a number of events.")
    .def_readonly("unstated", &WeightUnit::unstated,
        "The densities, normalizations, cross sections and decay widths that\n"
        "state no unit.")
    .def_readonly("notes", &WeightUnit::notes,
        "Cases in which the unit does not hold for every event.")
    .def("__str__", &WeightUnit::Text);

  class_<EventWeightBreakdown>(m, "EventWeightBreakdown")
    .def_readonly("total", &EventWeightBreakdown::total)
    .def_readonly("unit", &EventWeightBreakdown::unit)
    .def_readonly("vertices", &EventWeightBreakdown::vertices)
    .def("__str__", &EventWeightBreakdown::Print);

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
    .def("EventWeight", [warn_if_unfinished, with_weighter_warnings](Weighter const & weighter, siren::dataclasses::InteractionTree const & tree) {
        for(auto const & injector : weighter.GetInjectors())
            warn_if_unfinished(*injector, false);
        return with_weighter_warnings([&]() { return weighter.EventWeight(tree); });
    }, arg("tree"))
    .def("EventWeightWithBreakdown", [warn_if_unfinished, with_weighter_warnings](Weighter const & weighter, siren::dataclasses::InteractionTree const & tree) {
        for(auto const & injector : weighter.GetInjectors())
            warn_if_unfinished(*injector, false);
        return with_weighter_warnings([&]() { return weighter.EventWeightWithBreakdown(tree); });
    }, arg("tree"))
    .def("GetWeightUnit",&Weighter::GetWeightUnit)
    .def("GetInjectors",&Weighter::GetInjectors)
    .def("GetDetectorModel",&Weighter::GetDetectorModel)
    .def("GetPrimaryPhysicalProcess",&Weighter::GetPrimaryPhysicalProcess)
    .def("GetSecondaryPhysicalProcesses",&Weighter::GetSecondaryPhysicalProcesses)
    .def("GetInteractionProbabilities",&Weighter::GetInteractionProbabilities, arg("tree"), arg("i_inj")=0)
    .def("GetSurvivalProbabilities",&Weighter::GetSurvivalProbabilities, arg("tree"), arg("i_inj")=0)
    .def("SaveWeighter", [warn_if_unfinished](Weighter const & weighter, std::string const & filename) {
        for(auto const & injector : weighter.GetInjectors())
            warn_if_unfinished(*injector, true);
        weighter.SaveWeighter(filename);
    }, arg("filename"))
    .def("LoadWeighter",&Weighter::LoadWeighter)
    .def(pybind11::pickle(
        [warn_if_unfinished](std::shared_ptr<Weighter const> weighter) {
            for(auto const & injector : weighter->GetInjectors())
                warn_if_unfinished(*injector, true);
            auto state = siren::serialization::pickle_save<Weighter>(weighter);
            for(auto const & injector : weighter->GetInjectors())
                injector->MarkSaved();
            return state;
        },
        &(siren::serialization::pickle_load<Weighter>)
    ))
    ;
}
