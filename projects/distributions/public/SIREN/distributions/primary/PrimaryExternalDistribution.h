#pragma once
#ifndef SIREN_PrimaryExternalDistribution_H
#define SIREN_PrimaryExternalDistribution_H

#include <memory>                                        // for shared_ptr
#include <set>                                           // for set
#include <string>                                        // for string
#include <tuple>
#include <vector>                                        // for vector
#include <cstdint>                                       // for uint32_t
#include <stdexcept>                                     // for runtime_error

#include <cereal/access.hpp>
#include <cereal/types/polymorphic.hpp>
#include <cereal/types/base_class.hpp>
#include <cereal/types/utility.hpp>
#include <cereal/types/vector.hpp>
#include <cereal/types/set.hpp>
#include <cereal/types/string.hpp>

#include "SIREN/distributions/Distributions.h"       // for WeightableDi...
#include "SIREN/distributions/primary/vertex/VertexPositionDistribution.h"
#include "SIREN/distributions/DistributionVariable.h" // for DistributionVariable

namespace siren { namespace interactions { class InteractionCollection; } }
namespace siren { namespace dataclasses { class InteractionRecord; } }
namespace siren { namespace detector { class DetectorModel; } }
namespace siren { namespace utilities { class SIREN_random; } }
namespace cereal { class access; }

namespace siren {
namespace distributions {

class PrimaryExternalDistribution : virtual public VertexPositionDistribution {
friend cereal::access;
protected:
    PrimaryExternalDistribution() {};
    void LoadInputFile(std::string const & _filename);
private:
    std::string filename;
    std::vector<std::vector<double>> input_data;
    std::vector<std::string> keys;
    bool init_pos_set = false;
    bool vertex_set = false;
    bool mom_set = false;
    double emin = 0;
    std::set<DistributionVariable> provided_variables_;
    void ComputeProvidedVariables();
    std::tuple<siren::math::Vector3D, siren::math::Vector3D> SamplePosition(
            std::shared_ptr<siren::utilities::SIREN_random> rand,
            std::shared_ptr<siren::detector::DetectorModel const> detector_model,
            std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
            siren::dataclasses::PrimaryDistributionRecord & record) const override;
public:
    PrimaryExternalDistribution(std::string _filename);
    PrimaryExternalDistribution(std::string _filename, double emin);
    PrimaryExternalDistribution(PrimaryExternalDistribution const & other) = default;
    size_t GetPhysicalNumEvents() const;
    void Sample(std::shared_ptr<siren::utilities::SIREN_random> rand, std::shared_ptr<siren::detector::DetectorModel const> detector_model, std::shared_ptr<siren::interactions::InteractionCollection const> interactions, siren::dataclasses::PrimaryDistributionRecord & record) const override;
    virtual double GenerationProbability(std::shared_ptr<siren::detector::DetectorModel const> detector_model, std::shared_ptr<siren::interactions::InteractionCollection const> interactions, siren::dataclasses::InteractionRecord const & record) const override;
    std::tuple<siren::math::Vector3D, siren::math::Vector3D> InjectionBounds(
            std::shared_ptr<siren::detector::DetectorModel const> detector_model,
            std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
            siren::dataclasses::InteractionRecord const & record) const override;
    bool AreEquivalent(std::shared_ptr<siren::detector::DetectorModel const> detector_model,
            std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
            std::shared_ptr<WeightableDistribution const> distribution,
            std::shared_ptr<siren::detector::DetectorModel const> second_detector_model,
            std::shared_ptr<siren::interactions::InteractionCollection const> second_interactions) const override;
    virtual std::set<DistributionVariable> ProvidedVariables() const override;
    virtual std::set<DistributionVariable> RequiredVariables() const override;
    virtual std::vector<std::string> DensityVariables() const override;
    virtual std::string Name() const override;
    // Points from a table: a probability.
    std::string DensityUnit() const override { return "1"; }
    virtual std::shared_ptr<PrimaryInjectionDistribution> clone() const override;
    template<typename Archive>
    void save(Archive & archive, std::uint32_t const version) const {
        if(version == 0) {
            archive(cereal::virtual_base_class<PrimaryInjectionDistribution>(this));
            archive(::cereal::make_nvp("Emin", emin));
            archive(::cereal::make_nvp("Keys", keys));
            archive(::cereal::make_nvp("InputData", input_data));
            archive(::cereal::make_nvp("InitPosSet", init_pos_set));
            archive(::cereal::make_nvp("VertexSet", vertex_set));
            archive(::cereal::make_nvp("MomSet", mom_set));
        } else {
            throw std::runtime_error("PrimaryExternalDistribution only supports version <= 0!");
        }
    }
    template<typename Archive>
    void load(Archive & archive, std::uint32_t const version) {
        if(version == 0) {
            archive(cereal::virtual_base_class<PrimaryInjectionDistribution>(this));
            archive(::cereal::make_nvp("Emin", emin));
            archive(::cereal::make_nvp("Keys", keys));
            archive(::cereal::make_nvp("InputData", input_data));
            archive(::cereal::make_nvp("InitPosSet", init_pos_set));
            archive(::cereal::make_nvp("VertexSet", vertex_set));
            archive(::cereal::make_nvp("MomSet", mom_set));
            ComputeProvidedVariables();
        } else {
            throw std::runtime_error("PrimaryExternalDistribution only supports version <= 0!");
        }
    }
protected:
    virtual bool equal(WeightableDistribution const & distribution) const override;
    virtual bool less(WeightableDistribution const & distribution) const override;
};

} // namespace distributions
} // namespace siren

CEREAL_CLASS_VERSION(siren::distributions::PrimaryExternalDistribution, 0);
CEREAL_REGISTER_TYPE(siren::distributions::PrimaryExternalDistribution);
CEREAL_REGISTER_POLYMORPHIC_RELATION(siren::distributions::VertexPositionDistribution, siren::distributions::PrimaryExternalDistribution);

#endif // SIREN_PrimaryExternalDistribution_H
