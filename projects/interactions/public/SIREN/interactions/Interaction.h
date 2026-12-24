#pragma once
#ifndef SIREN_Interaction_H
#define SIREN_Interaction_H

#include <cereal/cereal.hpp>
#include <cereal/archives/json.hpp>
#include <cereal/archives/binary.hpp>
#include <cereal/types/polymorphic.hpp>
#include <cereal/types/base_class.hpp>
#include <cereal/details/util.hpp>

#include <string>
#include <typeinfo>

namespace siren {
namespace interactions {

class Interaction {
public:
    virtual ~Interaction() = default;
    // The name of the model in messages: its class name without the
    // namespace, for example "DISFromSpline". A class written in Python gives
    // the name of the Python class.
    virtual std::string Name() const {
        std::string const name = cereal::util::demangle(typeid(*this).name());
        // rfind gives npos if there is no namespace, and npos + 1 is 0.
        return name.substr(name.rfind(':') + 1);
    }
};

};
};

CEREAL_CLASS_VERSION(siren::interactions::Interaction, 0);

#endif // SIREN_Interaction_H
