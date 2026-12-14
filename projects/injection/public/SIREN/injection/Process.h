#pragma once
#ifndef SIREN_Process_H
#define SIREN_Process_H

#include <map>                                           // for map
#include <optional>
#include <memory>                                        // for shared_ptr
#include <string>
#include <vector>                                        // for vector
#include <cstdint>                                       // for uint32_t
#include <stdexcept>                                     // for runtime_error

#include <cereal/cereal.hpp>
#include <cereal/archives/json.hpp>
#include <cereal/archives/binary.hpp>
#include <cereal/types/vector.hpp>
#include <cereal/types/array.hpp>
#include <cereal/types/map.hpp>
#include <cereal/types/memory.hpp>
#include <cereal/types/polymorphic.hpp>
#include <cereal/types/base_class.hpp>
#include <cereal/types/utility.hpp>
#include <cereal/types/optional.hpp>

#include "SIREN/dataclasses/Particle.h"         // for Particle
#include "SIREN/utilities/Errors.h"
#include "SIREN/dataclasses/InteractionSignature.h"
#include "SIREN/injection/VertexWeightingMode.h"
#include "SIREN/distributions/Distributions.h"  // for InjectionDis...
#include "SIREN/interactions/InteractionCollection.h"
#include "SIREN/injection/FinalStateProposal.h"

namespace siren {
namespace injection {

class Process {
private:
    siren::dataclasses::ParticleType primary_type;
    std::shared_ptr<interactions::InteractionCollection> interactions;
public:
    Process() = default;
    Process(siren::dataclasses::ParticleType _primary_type, std::shared_ptr<interactions::InteractionCollection> _interactions);
    Process(Process const & other);
    Process(Process && other);
    Process & operator=(Process const & other);
    Process & operator=(Process && other);
    virtual ~Process() = default;

    void SetInteractions(std::shared_ptr<interactions::InteractionCollection> _interactions);
    std::shared_ptr<interactions::InteractionCollection> GetInteractions() const;
    void SetPrimaryType(siren::dataclasses::ParticleType _primary_type);
    siren::dataclasses::ParticleType GetPrimaryType() const;

    bool operator==(Process const & other) const;
    bool MatchesHead(std::shared_ptr<Process> const & other) const; // required to compared instances of derived classs
    template<class Archive>
    void serialize(Archive & archive, std::uint32_t const version) {
        if(version == 0) {
            archive(::cereal::make_nvp("PrimaryType", primary_type));
            archive(::cereal::make_nvp("Interactions", interactions));
        } else {
            throw std::runtime_error("Process only supports version <= 0!");
        }
    };
};

class PhysicalProcess : public Process {
protected:
    std::vector<std::shared_ptr<distributions::WeightableDistribution>> physical_distributions;
    siren::injection::VertexWeightingMode weighting_mode_;
public:
    PhysicalProcess() = default;
    PhysicalProcess(siren::dataclasses::ParticleType _primary_type, std::shared_ptr<interactions::InteractionCollection> _interactions);
    PhysicalProcess(PhysicalProcess const & other);
    PhysicalProcess(PhysicalProcess && other);
    PhysicalProcess & operator=(PhysicalProcess const & other);
    PhysicalProcess & operator=(PhysicalProcess && other);
    virtual ~PhysicalProcess() = default;
    virtual void AddPhysicalDistribution(std::shared_ptr<distributions::WeightableDistribution> dist);
    std::vector<std::shared_ptr<distributions::WeightableDistribution>> const & GetPhysicalDistributions() const;
    virtual void SetPhysicalDistributions(std::vector<std::shared_ptr<distributions::WeightableDistribution>> const & distributions);

    // Used by the Weighter for physical processes only; the mode of an
    // injection process is ignored.
    void SetWeightingMode(siren::injection::VertexWeightingMode mode) { mode.Validate(); weighting_mode_ = mode; }
    siren::injection::VertexWeightingMode GetWeightingMode() const { return weighting_mode_; }

    template<class Archive>
    void serialize(Archive & archive, std::uint32_t const version) {
        if(version <= 1) {
            archive(::cereal::make_nvp("PhysicalDistributions", physical_distributions));
            archive(cereal::virtual_base_class<Process>(this));
            // Version 0 has no weighting mode; it loads as Propagated, so that a
            // saved weighter keeps the weights it had.
            if(version >= 1) {
                archive(::cereal::make_nvp("WeightingMode", weighting_mode_));
            } else if(Archive::is_loading::value) {
                weighting_mode_ = VertexWeightingMode::Propagated();
            }
        } else {
            throw std::runtime_error("PhysicalProcess only supports version <= 1!");
        }
    };
};

// A physical process together with the settings that affect only generation:
// the proposals that draw final states, and the choice of signatures that are
// generated. The physical weight does not depend on these settings.
class InjectionProcess : public PhysicalProcess {
protected:
    std::map<siren::dataclasses::InteractionSignature,
             std::shared_ptr<FinalStateProposal>> final_state_proposals_;
    // If set, only these signatures are generated.
    std::optional<std::vector<siren::dataclasses::InteractionSignature>> generated_signatures_;
    // Signatures that are not generated. Empty if generated_signatures_ is set.
    std::vector<siren::dataclasses::InteractionSignature> skipped_signatures_;
    // Throws a ConfigurationError if `signatures` cannot be used with the
    // models of this process. `kind` is "generated" or "skipped" and names the
    // list in the error message.
    void CheckSignatureList(std::vector<siren::dataclasses::InteractionSignature> const & signatures,
                            std::string const & kind) const;
public:
    InjectionProcess() = default;
    InjectionProcess(siren::dataclasses::ParticleType _primary_type, std::shared_ptr<interactions::InteractionCollection> _interactions);
    virtual ~InjectionProcess() = default;

    // Sets the proposal that draws the final state for a signature; a null
    // proposal removes it. A signature without one is drawn from its
    // interaction model.
    void SetFinalStateProposal(siren::dataclasses::InteractionSignature const & sig,
                               std::shared_ptr<FinalStateProposal> proposal);
    std::shared_ptr<FinalStateProposal> GetFinalStateProposal(
        siren::dataclasses::InteractionSignature const & sig) const;
    bool HasFinalStateProposal(siren::dataclasses::InteractionSignature const & sig) const;

    std::map<siren::dataclasses::InteractionSignature,
             std::shared_ptr<FinalStateProposal>> const &
    GetFinalStateProposals() const { return final_state_proposals_; }

    // Choice of the signatures (decay and scattering) that the injector
    // generates at a vertex of this particle. The injector draws among them in
    // proportion to their interaction densities. The lifetime, the interaction
    // length and the physical weight use all signatures of the models, so an
    // event keeps the physical probability of its signature.
    //
    // The choice is one of two lists, and setting one clears the other.
    // SetGeneratedSignatures: only the listed signatures are generated;
    // nullopt generates all.
    // SetSkippedSignatures: all signatures except the listed ones are generated.
    //
    // A setter throws a ConfigurationError and leaves the choice unchanged if
    // the list names a signature twice, names a signature that no model of
    // this process has, or leaves nothing to generate. An empty generated list
    // is also refused. If the process has no interaction models, only the empty
    // generated list is detected here.
    void SetGeneratedSignatures(std::optional<std::vector<siren::dataclasses::InteractionSignature>> signatures);
    std::optional<std::vector<siren::dataclasses::InteractionSignature>> const &
    GetGeneratedSignatures() const { return generated_signatures_; }
    void SetSkippedSignatures(std::vector<siren::dataclasses::InteractionSignature> signatures);
    std::vector<siren::dataclasses::InteractionSignature> const &
    GetSkippedSignatures() const { return skipped_signatures_; }
    bool GeneratesSignature(siren::dataclasses::InteractionSignature const & signature) const;
    // Throws a ConfigurationError if the choice does not fit the interaction
    // models of this process. The models can be replaced after the choice is
    // made, so the injector and the Weighter call this at every vertex.
    void ValidateGeneratedSignatures() const;

    template<class Archive>
    void serialize(Archive & archive, std::uint32_t const version) {
        if(version <= 1) {
            archive(::cereal::make_nvp("FinalStateProposals", final_state_proposals_));
            // Version 0 has no generated or skipped signatures: all are generated.
            if(version == 1) {
                archive(::cereal::make_nvp("GeneratedSignatures", generated_signatures_));
                archive(::cereal::make_nvp("SkippedSignatures", skipped_signatures_));
                if(Archive::is_loading::value && generated_signatures_ && !skipped_signatures_.empty())
                    throw siren::utilities::ConfigurationError(
                        "The archive of an InjectionProcess sets both the generated and the skipped "
                        "signatures [siren-docs: errors#configuration]");
            }
            archive(cereal::virtual_base_class<PhysicalProcess>(this));
        } else {
            throw std::runtime_error("InjectionProcess only supports version <= 1!");
        }
    };
};

class PrimaryInjectionProcess : public InjectionProcess {
protected:
    std::vector<std::shared_ptr<distributions::PrimaryInjectionDistribution>> primary_injection_distributions;
public:
    typedef distributions::PrimaryInjectionDistribution InjectionType;
    PrimaryInjectionProcess() = default;
    PrimaryInjectionProcess(siren::dataclasses::ParticleType _primary_type, std::shared_ptr<interactions::InteractionCollection> _interactions);
    PrimaryInjectionProcess(PrimaryInjectionProcess const & other);
    PrimaryInjectionProcess(PrimaryInjectionProcess && other);
    PrimaryInjectionProcess & operator=(PrimaryInjectionProcess const & other);
    PrimaryInjectionProcess & operator=(PrimaryInjectionProcess && other);
    virtual ~PrimaryInjectionProcess() = default;
    virtual void AddPhysicalDistribution(std::shared_ptr<distributions::WeightableDistribution> dist) override;
    virtual void AddPrimaryInjectionDistribution(std::shared_ptr<distributions::PrimaryInjectionDistribution> dist);
    void SetPrimaryInjectionDistributions(std::vector<std::shared_ptr<distributions::PrimaryInjectionDistribution>> const & distributions);
    std::vector<std::shared_ptr<distributions::PrimaryInjectionDistribution>> const & GetPrimaryInjectionDistributions() const;
    template<class Archive>
    void serialize(Archive & archive, std::uint32_t const version) {
        // Version 0 has no proposals and derives from PhysicalProcess.
        if(version == 0) {
            archive(::cereal::make_nvp("PrimaryInjectionDistributions", primary_injection_distributions));
            archive(cereal::virtual_base_class<PhysicalProcess>(this));
        } else if(version == 1) {
            archive(::cereal::make_nvp("PrimaryInjectionDistributions", primary_injection_distributions));
            archive(cereal::virtual_base_class<InjectionProcess>(this));
        } else {
            throw std::runtime_error("PrimaryInjectionProcess only supports version <= 1!");
        }
    };
};

class SecondaryInjectionProcess : public InjectionProcess {
protected:
    std::vector<std::shared_ptr<distributions::SecondaryInjectionDistribution>> secondary_injection_distributions;
public:
    typedef distributions::SecondaryInjectionDistribution InjectionType;
    SecondaryInjectionProcess() = default;
    SecondaryInjectionProcess(siren::dataclasses::ParticleType _primary_type, std::shared_ptr<interactions::InteractionCollection> _interactions);
    SecondaryInjectionProcess(SecondaryInjectionProcess const & other);
    SecondaryInjectionProcess(SecondaryInjectionProcess && other);
    SecondaryInjectionProcess & operator=(SecondaryInjectionProcess const & other);
    SecondaryInjectionProcess & operator=(SecondaryInjectionProcess && other);
    void SetSecondaryType(siren::dataclasses::ParticleType _primary_type);
    siren::dataclasses::ParticleType GetSecondaryType() const;

    virtual ~SecondaryInjectionProcess() = default;
    virtual void AddPhysicalDistribution(std::shared_ptr<distributions::WeightableDistribution> dist) override;
    virtual void AddSecondaryInjectionDistribution(std::shared_ptr<distributions::SecondaryInjectionDistribution> dist);
    void SetSecondaryInjectionDistributions(std::vector<std::shared_ptr<distributions::SecondaryInjectionDistribution>> const & distributions);
    std::vector<std::shared_ptr<distributions::SecondaryInjectionDistribution>> const & GetSecondaryInjectionDistributions() const;
    template<class Archive>
    void serialize(Archive & archive, std::uint32_t const version) {
        // Version 0 has no proposals and derives from PhysicalProcess.
        if(version == 0) {
            archive(::cereal::make_nvp("SecondaryInjectionDistributions", secondary_injection_distributions));
            archive(cereal::virtual_base_class<PhysicalProcess>(this));
        } else if(version == 1) {
            archive(::cereal::make_nvp("SecondaryInjectionDistributions", secondary_injection_distributions));
            archive(cereal::virtual_base_class<InjectionProcess>(this));
        } else {
            throw std::runtime_error("SecondaryInjectionProcess only supports version <= 1!");
        }
    };
};

} // namespace injection
} // namespace siren

CEREAL_CLASS_VERSION(siren::injection::Process, 0);

CEREAL_CLASS_VERSION(siren::injection::PhysicalProcess, 1);
CEREAL_REGISTER_TYPE(siren::injection::PhysicalProcess);
CEREAL_REGISTER_POLYMORPHIC_RELATION(siren::injection::Process, siren::injection::PhysicalProcess);

CEREAL_CLASS_VERSION(siren::injection::InjectionProcess, 1);
CEREAL_REGISTER_TYPE(siren::injection::InjectionProcess);
CEREAL_REGISTER_POLYMORPHIC_RELATION(siren::injection::PhysicalProcess, siren::injection::InjectionProcess);

CEREAL_CLASS_VERSION(siren::injection::SecondaryInjectionProcess, 1);
CEREAL_REGISTER_TYPE(siren::injection::SecondaryInjectionProcess);
CEREAL_REGISTER_POLYMORPHIC_RELATION(siren::injection::InjectionProcess, siren::injection::SecondaryInjectionProcess);

CEREAL_CLASS_VERSION(siren::injection::PrimaryInjectionProcess, 1);
CEREAL_REGISTER_TYPE(siren::injection::PrimaryInjectionProcess);
CEREAL_REGISTER_POLYMORPHIC_RELATION(siren::injection::InjectionProcess, siren::injection::PrimaryInjectionProcess);

#endif // SIREN_Process_H
