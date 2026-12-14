#ifndef SIREN_InjectionFailure_H
#define SIREN_InjectionFailure_H

#include <string>
#include <stdexcept>

// Default visibility lets the pybind11 modules, built with hidden visibility,
// catch these exceptions by type across shared libraries.
#if defined(_WIN32)
#define SIREN_EXCEPTION_EXPORT
#else
#define SIREN_EXCEPTION_EXPORT __attribute__((visibility("default")))
#endif

namespace siren {
namespace utilities {

// The cause of an InjectionFailure.
enum class FailureReason {
    Unspecified,
    NoPathThroughVolume,
    NoTargetsOnPath,
    NoColumnDepthSolution,
    KinematicallyForbidden,
    UnregisteredSecondaryType = 5
};

class SIREN_EXCEPTION_EXPORT InjectionFailure : public std::runtime_error {
public:
    InjectionFailure() : std::runtime_error(""), reason_(FailureReason::Unspecified) {};
    InjectionFailure(const std::string& s) : std::runtime_error(s), reason_(FailureReason::Unspecified) {};
    InjectionFailure(const char * s) : std::runtime_error(s), reason_(FailureReason::Unspecified) {};
    InjectionFailure(FailureReason reason, const std::string& s) : std::runtime_error(s), reason_(reason) {};
    FailureReason reason() const { return reason_; }
private:
    FailureReason reason_;
};

class SIREN_EXCEPTION_EXPORT AddProcessFailure : public std::runtime_error {
public:
    AddProcessFailure() : std::runtime_error("") {};
    AddProcessFailure(const std::string& s) : std::runtime_error(s) {};
    AddProcessFailure(const char * s) : std::runtime_error(s) {};
};

class SIREN_EXCEPTION_EXPORT SecondaryProcessFailure : public std::runtime_error {
public:
    SecondaryProcessFailure() : std::runtime_error("") {};
    SecondaryProcessFailure(const std::string& s) : std::runtime_error(s) {};
    SecondaryProcessFailure(const char * s) : std::runtime_error(s) {};
};

class SIREN_EXCEPTION_EXPORT PythonImplementationError : public std::runtime_error {
public:
    PythonImplementationError() : std::runtime_error("") {};
    PythonImplementationError(const std::string& s) : std::runtime_error(s) {};
    PythonImplementationError(const char * s) : std::runtime_error(s) {};
};

// A process, proposal or weighter is set up inconsistently.
class SIREN_EXCEPTION_EXPORT ConfigurationError : public std::runtime_error {
public:
    ConfigurationError(const std::string& s) : std::runtime_error(s) {};
};

// Two final-state densities cannot be compared: different topologies or no
// common measure.
class SIREN_EXCEPTION_EXPORT MeasureCompatibilityError : public std::runtime_error {
public:
    MeasureCompatibilityError(const std::string& s) : std::runtime_error(s) {};
};

// An event weight cannot be computed: invalid densities, overflow, or no
// injector that can produce the event.
class SIREN_EXCEPTION_EXPORT WeightCalculationError : public std::runtime_error {
public:
    WeightCalculationError(const std::string& s) : std::runtime_error(s) {};
};

}
}

#undef SIREN_EXCEPTION_EXPORT

#endif
