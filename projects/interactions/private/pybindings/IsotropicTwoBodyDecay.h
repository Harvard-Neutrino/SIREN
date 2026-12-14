#include <memory>
#include <optional>
#include <vector>

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "../../public/SIREN/interactions/Decay.h"
#include "../../public/SIREN/interactions/IsotropicTwoBodyDecay.h"
#include "../../../dataclasses/public/SIREN/dataclasses/InteractionSignature.h"
#include "../../../serialization/public/SIREN/serialization/ByteString.h"

void register_IsotropicTwoBodyDecay(pybind11::module_ & m) {
    using namespace pybind11;
    using namespace siren::interactions;

    class_<IsotropicTwoBodyDecay, std::shared_ptr<IsotropicTwoBodyDecay>, Decay>(m, "IsotropicTwoBodyDecay",
        "Two-body decay of one signature, isotropic in the parent rest frame, with "
        "its widths given as numbers. partial_width [GeV] is the width of this "
        "signature. parent_width [GeV] is the inclusive width of the parent; if "
        "None, the lifetime is the sum of the widths of the models in the "
        "collection. masses [GeV] default to the particle table, helicities to zero.")
        .def(init<siren::dataclasses::InteractionSignature, double, std::optional<double>,
                  std::optional<std::vector<double>>, std::optional<std::vector<double>>>(),
             arg("signature"), arg("partial_width"), arg("parent_width") = pybind11::none(),
             arg("masses") = pybind11::none(), arg("helicities") = pybind11::none())
        .def(pybind11::pickle(
            &(siren::serialization::pickle_save<IsotropicTwoBodyDecay>),
            &(siren::serialization::pickle_load<IsotropicTwoBodyDecay>)));
}
