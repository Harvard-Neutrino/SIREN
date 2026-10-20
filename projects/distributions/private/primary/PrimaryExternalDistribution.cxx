#include "SIREN/distributions/primary/PrimaryExternalDistribution.h"

#include <algorithm>                                       // for min
#include <array>                                           // for array
#include <fstream>                                         // for ifstream
#include <set>                                             // for set
#include <sstream>                                         // for stringstream
#include <string>                                          // for basic_string
#include <stdexcept>                                       // for runtime_error
#include <tuple>                                           // for tie

#include "SIREN/dataclasses/InteractionRecord.h"  // for Interactio...
#include "SIREN/utilities/Random.h"               // for SIREN_random

namespace siren {
namespace distributions {

//---------------
// class PrimaryExternalDistribution : PrimaryExternalDistribution
//---------------

static std::string trim(std::string const & s) {
    size_t start = s.find_first_not_of(" \t\r\n");
    if (start == std::string::npos) return "";
    size_t end = s.find_last_not_of(" \t\r\n");
    return s.substr(start, end - start + 1);
}

void PrimaryExternalDistribution::LoadInputFile(std::string const & _filename) {
    filename = _filename;
    keys.clear();
    input_data.clear();
    init_pos_set = false;
    vertex_set = false;
    mom_set = false;

    std::ifstream input_file(filename);
    if (!input_file.is_open()) {
        throw std::runtime_error("error: file open failed " + filename);
    }

    std::string line;
    std::getline(input_file, line);

    std::stringstream ss(line);
    std::string key;
    bool has_x0 = false, has_y0 = false, has_z0 = false;
    bool has_x = false, has_y = false, has_z = false;
    bool has_px = false, has_py = false, has_pz = false;
    while (std::getline(ss, key, ',')) {
        key = trim(key);
        keys.push_back(key);
        if (key == "x0") has_x0 = true;
        else if (key == "y0") has_y0 = true;
        else if (key == "z0") has_z0 = true;
        else if (key == "x") has_x = true;
        else if (key == "y") has_y = true;
        else if (key == "z") has_z = true;
        else if (key == "px") has_px = true;
        else if (key == "py") has_py = true;
        else if (key == "pz") has_pz = true;
    }
    init_pos_set = has_x0 && has_y0 && has_z0;
    vertex_set = has_x && has_y && has_z;
    mom_set = has_px && has_py && has_pz;

    if((has_x0 || has_y0 || has_z0) && !init_pos_set) {
        throw std::runtime_error("Incomplete initial position header in " + filename + ": need all of x0, y0, z0");
    }
    if((has_x || has_y || has_z) && !vertex_set) {
        throw std::runtime_error("Incomplete vertex header in " + filename + ": need all of x, y, z");
    }
    if((has_px || has_py || has_pz) && !mom_set) {
        throw std::runtime_error("Incomplete momentum header in " + filename + ": need all of px, py, pz");
    }

    std::string value;
    while (std::getline(input_file, line)) {
        std::string trimmed = trim(line);
        if (trimmed.empty() || trimmed[0] == '#') continue;
        std::vector<double> tmp_data;
        std::stringstream _ss(line);
        size_t ikey = 0;
        bool passed = true;
        while (std::getline(_ss, value, ',')) {
            if (ikey >= keys.size()) {
                throw std::runtime_error("CSV row has more columns than header in " + filename);
            }
            if (keys[ikey] == "E") {
                if (stod(value) < emin) passed = false;
            }
            ++ikey;
            tmp_data.push_back(stod(value));
        }
        if (ikey != keys.size()) {
            throw std::runtime_error("CSV row has fewer columns than header in " + filename);
        }
        if (passed) input_data.push_back(tmp_data);
    }

    if (input_data.empty()) {
        throw std::runtime_error("No valid data rows in " + filename);
    }

    ComputeProvidedVariables();
}

void PrimaryExternalDistribution::ComputeProvidedVariables() {
    // Compute provided_variables_ from the CSV columns
    provided_variables_.clear();
    for (auto const & k : keys) {
        if (k == "E") {
            provided_variables_.insert(DistributionVariable::PrimaryEnergy);
        } else if (k == "m") {
            provided_variables_.insert(DistributionVariable::PrimaryMass);
        } else if (k == "px" || k == "py" || k == "pz") {
            provided_variables_.insert(DistributionVariable::PrimaryDirection);
            provided_variables_.insert(DistributionVariable::PrimaryEnergy);
        } else if (k == "x" || k == "y" || k == "z") {
            provided_variables_.insert(DistributionVariable::InteractionVertex);
        } else if (k == "x0" || k == "y0" || k == "z0") {
            provided_variables_.insert(DistributionVariable::InitialPosition);
        } else {
            provided_variables_.insert(DistributionVariable::InteractionParameters);
        }
    }
}

PrimaryExternalDistribution::PrimaryExternalDistribution(std::string _filename) : emin(0)
{
    LoadInputFile(_filename);
}

PrimaryExternalDistribution::PrimaryExternalDistribution(std::string _filename, double emin) : emin(emin)
{
    LoadInputFile(_filename);
}

// Accounts for events above threshold only!
size_t PrimaryExternalDistribution::GetPhysicalNumEvents() const
{
    return input_data.size();
}

void PrimaryExternalDistribution::Sample(
        std::shared_ptr<siren::utilities::SIREN_random> rand,
        std::shared_ptr<siren::detector::DetectorModel const> detector_model,
        std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
        siren::dataclasses::PrimaryDistributionRecord & record) const {
    size_t i = std::min(size_t(rand->Uniform() * input_data.size()), input_data.size() - 1);
    std::array<double, 3> _initial_position;
    std::array<double, 3> _vertex;
    std::array<double, 3> _momentum;
    for(size_t i_key = 0; i_key < keys.size(); ++i_key) {
        double value = input_data[i][i_key];
        if (keys[i_key] == "x0") {
            _initial_position[0] = value;
        }
        else if (keys[i_key] == "y0") {
            _initial_position[1] = value;
        }
        else if (keys[i_key] == "z0") {
            _initial_position[2] = value;
        }
        else if (keys[i_key] == "x") {
            _vertex[0] = value;
        }
        else if (keys[i_key] == "y") {
            _vertex[1] = value;
        }
        else if (keys[i_key] == "z") {
            _vertex[2] = value;
        }
        else if (keys[i_key] == "px") {
            _momentum[0] = value;
        }
        else if (keys[i_key] == "py") {
            _momentum[1] = value;
        }
        else if (keys[i_key] == "pz") {
            _momentum[2] = value;
        }
        else if (keys[i_key] == "t0") {
            record.SetInitialTime(value);
        }
        else if (keys[i_key] == "E") {
            record.SetEnergy(value);
        }
        else if (keys[i_key] == "m") {
            record.SetMass(value);
        }
        else {
            record.SetInteractionParameter(keys[i_key], value);
        }
    }
    if(mom_set) record.SetThreeMomentum(_momentum);
    if(init_pos_set) record.SetInitialPosition(_initial_position);
    if(vertex_set) {
        record.SetInteractionVertex(_vertex);
        if(!init_pos_set) record.SetInitialPosition(_vertex);
    }
}

std::tuple<siren::math::Vector3D, siren::math::Vector3D> PrimaryExternalDistribution::SamplePosition(
        std::shared_ptr<siren::utilities::SIREN_random> rand,
        std::shared_ptr<siren::detector::DetectorModel const> detector_model,
        std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
        siren::dataclasses::PrimaryDistributionRecord & record) const {
    Sample(rand, detector_model, interactions, record);
    return {siren::math::Vector3D(record.GetInitialPosition()),
            siren::math::Vector3D(record.GetInteractionVertex())};
}

std::tuple<siren::math::Vector3D, siren::math::Vector3D> PrimaryExternalDistribution::InjectionBounds(
        std::shared_ptr<siren::detector::DetectorModel const>,
        std::shared_ptr<siren::interactions::InteractionCollection const>,
        siren::dataclasses::InteractionRecord const & record) const {
    siren::math::Vector3D vertex(record.interaction_vertex);
    return {vertex, vertex};
}

bool PrimaryExternalDistribution::AreEquivalent(
        std::shared_ptr<siren::detector::DetectorModel const>,
        std::shared_ptr<siren::interactions::InteractionCollection const>,
        std::shared_ptr<WeightableDistribution const> distribution,
        std::shared_ptr<siren::detector::DetectorModel const>,
        std::shared_ptr<siren::interactions::InteractionCollection const>) const {
    return *this == *distribution;
}

std::set<DistributionVariable> PrimaryExternalDistribution::ProvidedVariables() const {
    return provided_variables_;
}

std::vector<std::string> PrimaryExternalDistribution::DensityVariables() const {
    return std::vector<std::string>{"External"};
}

std::string PrimaryExternalDistribution::Name() const {
    return "PrimaryExternalDistribution";
}

double PrimaryExternalDistribution::GenerationProbability(std::shared_ptr<siren::detector::DetectorModel const> detector_model,
                                                          std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
                                                          siren::dataclasses::InteractionRecord const & record) const {
    double energy = record.primary_momentum[0];
    if (energy >= emin) return 1;
    return 0;
}

std::shared_ptr<PrimaryInjectionDistribution> PrimaryExternalDistribution::clone() const {
    return std::shared_ptr<PrimaryInjectionDistribution>(new PrimaryExternalDistribution(*this));
}

bool PrimaryExternalDistribution::equal(WeightableDistribution const & other) const {
    const PrimaryExternalDistribution* x = dynamic_cast<const PrimaryExternalDistribution*>(&other);
    if(!x)
        return false;
    return emin == x->emin
        && keys == x->keys
        && input_data == x->input_data;
}

bool PrimaryExternalDistribution::less(WeightableDistribution const & other) const {
    const PrimaryExternalDistribution* x = dynamic_cast<const PrimaryExternalDistribution*>(&other);
    if(!x)
        return false;
    return std::tie(emin, keys, input_data)
        < std::tie(x->emin, x->keys, x->input_data);
}


std::set<DistributionVariable> PrimaryExternalDistribution::RequiredVariables() const {
    return {};
}

} // namespace distributions
} // namespace siren
