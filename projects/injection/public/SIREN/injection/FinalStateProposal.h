#pragma once
#ifndef SIREN_FinalStateProposal_H
#define SIREN_FinalStateProposal_H

#include <cstdint>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <cereal/access.hpp>
#include <cereal/archives/binary.hpp>
#include <cereal/archives/json.hpp>
#include <cereal/cereal.hpp>
#include <cereal/types/base_class.hpp>
#include <cereal/types/memory.hpp>
#include <cereal/types/polymorphic.hpp>
#include <cereal/types/string.hpp>
#include <cereal/types/vector.hpp>

#include "SIREN/dataclasses/PhaseSpaceConvention.h"
#include "SIREN/injection/PhaseSpaceDensity.h"

namespace siren { namespace dataclasses { class InteractionRecord; } }
namespace siren { namespace detector { class DetectorModel; } }
namespace siren { namespace utilities { class SIREN_random; } }

namespace siren {
namespace injection {

// The convention types live in dataclasses.
using PhaseSpaceTopology = siren::dataclasses::PhaseSpaceTopology;
using PhaseSpaceMeasure = siren::dataclasses::PhaseSpaceMeasure;
using PhaseSpaceConvention = siren::dataclasses::PhaseSpaceConvention;
using siren::dataclasses::PhaseSpaceTopologyName;
using siren::dataclasses::PhaseSpaceMeasureName;

// A distribution from which the injector draws the final state of one
// signature. Sample() fills the secondary momenta of the record, and Density()
// gives the probability density of a filled record. Inside a mixture, a
// proposal must also give its density at points drawn by the other proposals.
class FinalStateProposal {
public:
    virtual ~FinalStateProposal() = default;

    template<class Archive>
    void save(Archive &, std::uint32_t const version) const {
        if (version != 0) {
            throw std::runtime_error(
                "FinalStateProposal only supports version <= 0!");
        }
    }

    template<class Archive>
    void load(Archive &, std::uint32_t const version) {
        if (version != 0) {
            throw std::runtime_error(
                "FinalStateProposal only supports version <= 0!");
        }
    }

    virtual void Sample(
        std::shared_ptr<siren::utilities::SIREN_random> random,
        std::shared_ptr<siren::detector::DetectorModel const> detector_model,
        siren::dataclasses::InteractionRecord & record
    ) const = 0;

    // Probability density of the final state in `record`, per unit of
    // Measure().
    virtual double Density(
        std::shared_ptr<siren::detector::DetectorModel const> detector_model,
        siren::dataclasses::InteractionRecord const & record
    ) const = 0;

    virtual std::string Name() const = 0;

    // The topology and the measure of a proposal are fixed once it is
    // constructed: a mixture and the weighter read them once.

    // Structural shape of the final state.
    virtual PhaseSpaceTopology Topology() const = 0;

    // What variables the density is differential in.
    virtual PhaseSpaceMeasure Measure() const = 0;

    // Topology() and Measure() as one convention.
    PhaseSpaceConvention Convention() const {
        return {Topology(), Measure()};
    }

    // Density() converted to `convention`. Throws MeasureCompatibilityError
    // if the topology differs or the measure cannot be converted.
    double DensityIn(
        std::shared_ptr<siren::detector::DetectorModel const> detector_model,
        siren::dataclasses::InteractionRecord const & record,
        PhaseSpaceConvention const & convention
    ) const {
        return ConvertPhaseSpaceDensity(
            Density(detector_model, record), Convention(), convention, record);
    }
};

} // namespace injection
} // namespace siren

CEREAL_CLASS_VERSION(siren::injection::FinalStateProposal, 0);

#endif // SIREN_FinalStateProposal_H
