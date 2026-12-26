#ifndef SIREN_serialization_ByteString_H
#define SIREN_serialization_ByteString_H

#include <string>
#include <vector>
#include <iostream>
#include <iomanip>
#include <sstream>

#include <pybind11/pybind11.h>
#include <pybind11/functional.h>
#include <pybind11/stl.h>

#include <cereal/cereal.hpp>
#include <cereal/types/vector.hpp>
#include <cereal/types/string.hpp>
#include <cereal/archives/binary.hpp>
#include <cereal/archives/json.hpp>

namespace siren {
namespace serialization {

template<typename T>
std::vector<char> to_byte_string(std::shared_ptr<T const> obj) {
    std::ostringstream oss(std::ios::binary);
    {
        cereal::BinaryOutputArchive oarchive(oss);
        oarchive(obj);
    }
    size_t n_bytes = oss.tellp();
    std::string str = oss.str();
    if(not (str.size() == n_bytes))
        throw std::runtime_error("str.size() != n_bytes");
    std::vector<char> vec(str.begin(), str.end());
    if(not (vec.size() == n_bytes))
        throw std::runtime_error("vec.size() != n_bytes");
    return vec;
}

template<typename T>
std::shared_ptr<T> from_byte_string(std::vector<char> const & byte_string) {
    std::string str(byte_string.begin(), byte_string.end());
    if(not (str.size() == byte_string.size()))
        throw std::runtime_error("str.size() != byte_string.size()");
    std::istringstream iss(str, std::ios::binary);
    std::shared_ptr<T> obj;
    {
        cereal::BinaryInputArchive iarchive(iss);
        iarchive(obj);
    }
    size_t n_bytes = iss.tellg();
    if(not (n_bytes == str.size()))
        throw std::runtime_error("n_bytes != str.size()");
    return obj;
}

std::vector<char> hex_string_to_bytes(std::string const & hex_string) {
    std::vector<char> bytes;
    for (size_t i = 0; i < hex_string.size(); i += 2) {
        std::string byte_string = hex_string.substr(i, 2);
        char byte = static_cast<char>(std::stoi(byte_string, nullptr, 16));
        bytes.push_back(byte);
    }
    if(not (bytes.size() == hex_string.size() / 2))
        throw std::runtime_error("bytes.size() != hex_string.size() / 2");
    return bytes;
}

// The pickle state of a C++ object is its binary cereal archive as Python bytes.
template<typename T>
pybind11::tuple pickle_save(std::shared_ptr<T const> cpp_obj) {
    std::vector<char> byte_string = to_byte_string(cpp_obj);
    return pybind11::make_tuple(pybind11::bytes(byte_string.data(), byte_string.size()));
}

template<typename T>
std::shared_ptr<T> pickle_load(pybind11::tuple t) {
    if (t.size() != 1) {
        throw std::runtime_error("Invalid state!");
    }
    // Pickles of released versions hold the archive as hexadecimal text.
    std::vector<char> byte_string;
    if (pybind11::isinstance<pybind11::bytes>(t[0])) {
        std::string raw = t[0].cast<std::string>();
        byte_string.assign(raw.begin(), raw.end());
    } else {
        byte_string = hex_string_to_bytes(t[0].cast<std::string>());
    }
    return from_byte_string<T>(byte_string);
}

} // namespace serialization
} // namespace siren

#endif // SIREN_serialization_ByteString_H
