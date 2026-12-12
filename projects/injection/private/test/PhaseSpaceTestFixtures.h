#pragma once

#include "SIREN/dataclasses/InteractionRecord.h"
#include "SIREN/dataclasses/InteractionSignature.h"
#include "SIREN/dataclasses/ParticleType.h"
#include "SIREN/injection/FinalStateProposal.h"
#include "SIREN/interactions/CrossSection.h"
#include "SIREN/interactions/Decay.h"
#include "SIREN/utilities/Random.h"

#include <memory>
#include <string>
#include <vector>

namespace siren::injection::test {

using siren::dataclasses::InteractionRecord;

inline InteractionRecord TwoBodyDecayRecord() {
    InteractionRecord record;
    record.signature.secondary_types = {
        siren::dataclasses::ParticleType::unknown,
        siren::dataclasses::ParticleType::unknown};
    record.primary_mass = 2.0;
    record.primary_momentum = {2.0, 0.0, 0.0, 0.0};
    record.interaction_vertex = {0.0, 0.0, 0.0};
    record.secondary_masses = {0.5, 0.5};
    record.secondary_momenta = {
        {11.0, 12.0, 13.0, 14.0},
        {21.0, 22.0, 23.0, 24.0}};
    return record;
}

class ConstantProposal final : public FinalStateProposal {
public:
    explicit ConstantProposal(
        double density = 1.0,
        PhaseSpaceTopology topology = PhaseSpaceTopology::Decay2Body,
        PhaseSpaceMeasure measure = PhaseSpaceMeasure::SolidAngleRest())
        : density_(density), topology_(topology), measure_(measure) {}

    void Sample(
        std::shared_ptr<siren::utilities::SIREN_random>,
        std::shared_ptr<siren::detector::DetectorModel const>,
        InteractionRecord &) const override {}

    double Density(
        std::shared_ptr<siren::detector::DetectorModel const>,
        InteractionRecord const &) const override
    {
        return density_;
    }

    std::string Name() const override { return "Constant"; }
    PhaseSpaceTopology Topology() const override { return topology_; }
    PhaseSpaceMeasure Measure() const override { return measure_; }
    void SetConvention(PhaseSpaceTopology topology, PhaseSpaceMeasure measure) {
        topology_ = topology;
        measure_ = measure;
    }

private:
    double density_;
    PhaseSpaceTopology topology_;
    PhaseSpaceMeasure measure_;
};

inline InteractionRecord ScatteringRecord(
    double beam_energy,
    double target_mass,
    double outgoing_mass,
    double recoil_mass)
{
    InteractionRecord record;
    record.signature.secondary_types = {
        siren::dataclasses::ParticleType::unknown,
        siren::dataclasses::ParticleType::unknown};
    record.primary_mass = 0.0;
    record.primary_momentum = {beam_energy, 0.0, 0.0, beam_energy};
    record.target_mass = target_mass;
    record.interaction_vertex = {0.0, 0.0, -100.0};
    record.secondary_masses = {outgoing_mass, recoil_mass};
    record.secondary_momenta.resize(2);
    return record;
}

inline siren::dataclasses::InteractionSignature SignatureWithSecondaries(size_t count) {
    siren::dataclasses::InteractionSignature signature;
    signature.secondary_types.assign(
        count, siren::dataclasses::ParticleType::unknown);
    return signature;
}

class MixedSignatureDecay final : public siren::interactions::Decay {
public:
    MixedSignatureDecay()
        : signatures_{SignatureWithSecondaries(2), SignatureWithSecondaries(3)} {}

    bool equal(siren::interactions::Decay const & other) const override {
        return dynamic_cast<MixedSignatureDecay const *>(&other) != nullptr;
    }
    double TotalDecayWidthAllFinalStates(InteractionRecord const &) const override {
        return 1.0;
    }
    double TotalDecayWidth(siren::dataclasses::ParticleType) const override {
        return 1.0;
    }
    double TotalDecayWidth(InteractionRecord const &) const override {
        return 1.0;
    }
    double DifferentialDecayWidth(InteractionRecord const &) const override {
        return 1.0;
    }
    void SampleFinalState(
        siren::dataclasses::CrossSectionDistributionRecord &,
        std::shared_ptr<siren::utilities::SIREN_random>) const override {}
    std::vector<siren::dataclasses::InteractionSignature>
    GetPossibleSignatures() const override {
        return signatures_;
    }
    std::vector<siren::dataclasses::InteractionSignature>
    GetPossibleSignaturesFromParent(
        siren::dataclasses::ParticleType) const override {
        return signatures_;
    }
    double FinalStateProbability(InteractionRecord const &) const override {
        return 1.0;
    }
    std::vector<std::string> DensityVariables() const override {
        return {"cos_theta"};
    }
    PhaseSpaceMeasure MeasureForSignature(
        siren::dataclasses::InteractionSignature const & signature) const override {
        return signature.secondary_types.size() == 2
            ? PhaseSpaceMeasure::SolidAngleRest()
            : PhaseSpaceMeasure::HelicityAngles();
    }

private:
    std::vector<siren::dataclasses::InteractionSignature> signatures_;
};

class MixedSignatureCrossSection final
    : public siren::interactions::CrossSection {
public:
    explicit MixedSignatureCrossSection(
        PhaseSpaceMeasure measure = PhaseSpaceMeasure::MandelstamQ2())
        : signatures_{SignatureWithSecondaries(2), SignatureWithSecondaries(3)}
        , measure_(measure) {}

    bool equal(siren::interactions::CrossSection const & other) const override {
        return dynamic_cast<MixedSignatureCrossSection const *>(&other) != nullptr;
    }
    double TotalCrossSection(InteractionRecord const &) const override {
        return 1.0;
    }
    double DifferentialCrossSection(InteractionRecord const &) const override {
        return 1.0;
    }
    double InteractionThreshold(InteractionRecord const &) const override {
        return 0.0;
    }
    void SampleFinalState(
        siren::dataclasses::CrossSectionDistributionRecord &,
        std::shared_ptr<siren::utilities::SIREN_random>) const override {}
    std::vector<siren::dataclasses::ParticleType> GetPossibleTargets() const override {
        return {siren::dataclasses::ParticleType::Nucleon};
    }
    std::vector<siren::dataclasses::ParticleType> GetPossibleTargetsFromPrimary(
        siren::dataclasses::ParticleType) const override {
        return GetPossibleTargets();
    }
    std::vector<siren::dataclasses::ParticleType> GetPossiblePrimaries() const override {
        return {siren::dataclasses::ParticleType::unknown};
    }
    std::vector<siren::dataclasses::InteractionSignature>
    GetPossibleSignatures() const override {
        return signatures_;
    }
    std::vector<siren::dataclasses::InteractionSignature>
    GetPossibleSignaturesFromParents(
        siren::dataclasses::ParticleType,
        siren::dataclasses::ParticleType) const override {
        return signatures_;
    }
    double FinalStateProbability(InteractionRecord const &) const override {
        return 1.0;
    }
    std::vector<std::string> DensityVariables() const override {
        return {};
    }
    PhaseSpaceMeasure MeasureForSignature(
        siren::dataclasses::InteractionSignature const &) const override {
        return measure_;
    }

private:
    std::vector<siren::dataclasses::InteractionSignature> signatures_;
    PhaseSpaceMeasure measure_;
};

// A proposal that reports a caller-chosen topology and measure (constant
// density), for driving MixtureProposal::Density's measure-conversion
// path directly.
class ConfigurableProposal : public siren::injection::FinalStateProposal {
public:
    ConfigurableProposal(PhaseSpaceTopology topo, PhaseSpaceMeasure meas)
        : topo_(topo), meas_(meas) {}
    void Sample(
        std::shared_ptr<siren::utilities::SIREN_random>,
        std::shared_ptr<siren::detector::DetectorModel const>,
        InteractionRecord &) const override {}
    double Density(
        std::shared_ptr<siren::detector::DetectorModel const>,
        InteractionRecord const &) const override { return 1.0; }
    std::string Name() const override { return "Configurable"; }
    PhaseSpaceTopology Topology() const override { return topo_; }
    PhaseSpaceMeasure Measure() const override { return meas_; }
    void SetConvention(PhaseSpaceTopology topology, PhaseSpaceMeasure measure) {
        topo_ = topology;
        meas_ = measure;
    }
private:
    PhaseSpaceTopology topo_;
    PhaseSpaceMeasure meas_;
};

} // namespace siren::injection::test
