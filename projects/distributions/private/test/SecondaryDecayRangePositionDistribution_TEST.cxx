#include <cmath>
#include <functional>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include <cereal/archives/binary.hpp>
#include <cereal/archives/json.hpp>
#include <gtest/gtest.h>

#include "SIREN/dataclasses/InteractionRecord.h"
#include "SIREN/dataclasses/InteractionSignature.h"
#include "SIREN/dataclasses/Particle.h"
#include "SIREN/detector/CartesianAxis1D.h"
#include "SIREN/detector/CartesianAxisPolynomialDensityDistribution.h"
#include "SIREN/detector/ConstantDensityDistribution.h"
#include "SIREN/detector/Coordinates.h"
#include "SIREN/detector/DetectorModel.h"
#include "SIREN/detector/MaterialModel.h"
#include "SIREN/detector/Path.h"
#include "SIREN/detector/PolynomialDistribution1D.h"
#include "SIREN/distributions/secondary/vertex/SecondaryDecayRangePositionDistribution.h"
#include "SIREN/distributions/secondary/vertex/SecondaryPhysicalVertexDistribution.h"
#include "SIREN/distributions/serializable.h"
#include "SIREN/geometry/BooleanGeometry.h"
#include "SIREN/geometry/Box.h"
#include "SIREN/geometry/Placement.h"
#include "SIREN/geometry/Sphere.h"
#include "SIREN/interactions/Decay.h"
#include "SIREN/interactions/InteractionCollection.h"
#include "SIREN/interactions/HNLDipoleDecay.h"
#include "SIREN/interactions/DummyCrossSection.h"
#include "SIREN/interactions/TrivialCrossSection.h"
#include "SIREN/math/Vector3D.h"
#include "SIREN/utilities/Errors.h"
#include "SIREN/utilities/Random.h"

namespace {

using siren::dataclasses::InteractionRecord;
using siren::dataclasses::InteractionSignature;
using siren::dataclasses::ParticleType;

class FixedLengthDecay : public siren::interactions::Decay {
public:
    explicit FixedLengthDecay(double length) : length_(length) {}

    bool equal(siren::interactions::Decay const & other) const override {
        auto const * decay = dynamic_cast<FixedLengthDecay const *>(&other);
        return decay && decay->length_ == length_;
    }
    double TotalDecayWidthAllFinalStates(InteractionRecord const &) const override {
        return 1.0;
    }
    double TotalDecayWidth(ParticleType) const override { return 1.0; }
    double TotalDecayWidth(InteractionRecord const &) const override { return 1.0; }
    double TotalDecayLengthAllFinalStates(InteractionRecord const &) const override {
        return length_;
    }
    double TotalDecayLength(InteractionRecord const &) const override {
        return length_;
    }
    double DifferentialDecayWidth(InteractionRecord const &) const override {
        return 1.0;
    }
    void SampleFinalState(
        siren::dataclasses::CrossSectionDistributionRecord &,
        std::shared_ptr<siren::utilities::SIREN_random>) const override {}
    std::vector<InteractionSignature> GetPossibleSignatures() const override {
        return {};
    }
    std::vector<InteractionSignature> GetPossibleSignaturesFromParent(
        ParticleType) const override {
        return {};
    }
    double FinalStateProbability(InteractionRecord const &) const override {
        return 1.0;
    }
    std::vector<std::string> DensityVariables() const override { return {}; }

private:
    double length_;
};

std::shared_ptr<siren::detector::DetectorModel> UniformDetector() {
    auto detector = std::make_shared<siren::detector::DetectorModel>();
    detector->ClearSectors();
    siren::detector::DetectorSector world;
    world.name = "world";
    world.material_id = 0;
    world.level = 0;
    world.geo = siren::geometry::Sphere(100.0, 0.0).create();
    world.density = siren::detector::ConstantDensityDistribution(1.0).create();
    detector->AddSector(world);
    return detector;
}

std::shared_ptr<siren::detector::DetectorModel> LayeredDetector(double layer_density = 10.0) {
    auto detector = std::make_shared<siren::detector::DetectorModel>();
    detector->ClearSectors();
    siren::detector::MaterialModel materials;
    materials.AddMaterial("hydrogen", {{1000010010, 1.0}});
    detector->SetMaterials(materials);

    siren::detector::DetectorSector world;
    world.name = "world";
    world.material_id = materials.GetMaterialId("hydrogen");
    world.level = 0;
    world.geo = siren::geometry::Sphere(100.0, 0.0).create();
    world.density = siren::detector::ConstantDensityDistribution(1.0).create();
    detector->AddSector(world);

    siren::detector::DetectorSector dense_layer;
    dense_layer.name = "dense_layer";
    dense_layer.material_id = materials.GetMaterialId("hydrogen");
    dense_layer.level = 1;
    dense_layer.geo = siren::geometry::Box(
        siren::geometry::Placement(siren::math::Vector3D(3.0, 0.0, 0.0)),
        2.0, 10.0, 10.0).create();
    dense_layer.density =
        siren::detector::ConstantDensityDistribution(layer_density).create();
    detector->AddSector(dense_layer);
    return detector;
}

std::shared_ptr<siren::detector::DetectorModel> PolynomialDensityDetector() {
    auto detector = std::make_shared<siren::detector::DetectorModel>();
    detector->ClearSectors();
    siren::detector::MaterialModel materials;
    materials.AddMaterial("hydrogen", {{1000010010, 1.0}});
    detector->SetMaterials(materials);

    siren::detector::DetectorSector world;
    world.name = "world";
    world.material_id = materials.GetMaterialId("hydrogen");
    world.level = 0;
    world.geo = siren::geometry::Sphere(100.0, 0.0).create();
    siren::detector::CartesianAxis1D axis(
        siren::math::Vector3D(1.0, 0.0, 0.0),
        siren::math::Vector3D(0.0, 0.0, 0.0));
    // rho(x) = 1 + 0.04 x^2 makes depth a nonlinear function of distance.
    siren::detector::PolynomialDistribution1D density({1.0, 0.0, 0.04});
    world.density =
        siren::detector::CartesianAxisPolynomialDensityDistribution(
            axis, density).create();
    detector->AddSector(world);
    return detector;
}

std::shared_ptr<siren::geometry::Geometry> FiducialBox() {
    return siren::geometry::Box(
        siren::geometry::Placement(siren::math::Vector3D(6.0, 0.0, 0.0)),
        4.0, 10.0, 10.0).create();
}

// Two boxes spanning x in [4, 8] and [12, 16].
std::shared_ptr<siren::geometry::Geometry> TwoBoxFiducial() {
    auto near_box = siren::geometry::Box(
        siren::geometry::Placement(siren::math::Vector3D(6.0, 0.0, 0.0)),
        4.0, 10.0, 10.0).create();
    auto far_box = siren::geometry::Box(
        siren::geometry::Placement(siren::math::Vector3D(14.0, 0.0, 0.0)),
        4.0, 10.0, 10.0).create();
    return siren::geometry::BooleanGeometry(
        siren::geometry::BooleanOperation::UNION, near_box, far_box).create();
}

double SimpsonIntegral(std::function<double(double)> const & function,
                       double lower, double upper, std::size_t intervals);

// Decay length proportional to the momentum, so the tests can read the momentum
// the distribution assigns to the daughter.
class MomentumScaledDecay : public FixedLengthDecay {
public:
    explicit MomentumScaledDecay(double length_per_momentum)
        : FixedLengthDecay(length_per_momentum), length_per_momentum_(length_per_momentum) {}
    double TotalDecayLengthAllFinalStates(InteractionRecord const & record) const override {
        return length_per_momentum_ * Momentum(record);
    }
    double TotalDecayLength(InteractionRecord const & record) const override {
        return length_per_momentum_ * Momentum(record);
    }

private:
    static double Momentum(InteractionRecord const & record) {
        auto const & p = record.primary_momentum;
        return std::sqrt(p[1] * p[1] + p[2] * p[2] + p[3] * p[3]);
    }
    double length_per_momentum_;
};

std::shared_ptr<siren::interactions::InteractionCollection> Decays(
    ParticleType type, double length) {
    std::vector<std::shared_ptr<siren::interactions::Decay>> decays{
        std::make_shared<FixedLengthDecay>(length)};
    return std::make_shared<siren::interactions::InteractionCollection>(
        type, decays);
}

InteractionRecord ParentRecord(double energy = 2.0) {
    InteractionRecord record;
    record.signature.primary_type = ParticleType::NuMu;
    record.primary_initial_position = {0.0, 0.0, 0.0};
    record.primary_mass = 1.0;
    record.primary_momentum = {
        energy, std::sqrt(energy * energy - 1.0), 0.0, 0.0};
    return record;
}

double SimpsonIntegral(std::function<double(double)> const & function,
                       double lower, double upper, std::size_t intervals) {
    if(intervals % 2 != 0) {
        ++intervals;
    }
    double step = (upper - lower) / static_cast<double>(intervals);
    double sum = function(lower) + function(upper);
    for(std::size_t i = 1; i < intervals; ++i) {
        sum += (i % 2 == 0 ? 2.0 : 4.0)
            * function(lower + static_cast<double>(i) * step);
    }
    return sum * step / 3.0;
}


using siren::distributions::SecondaryDecayRangePositionDistribution;

// Parent along +x from (0, offset, 0).
InteractionRecord ParentRecordAt(double offset, double energy = 2.0) {
    InteractionRecord record = ParentRecord(energy);
    record.primary_initial_position = {0.0, offset, 0.0};
    return record;
}

// The density at distance s along the parent ray of record.
double DensityAt(SecondaryDecayRangePositionDistribution const & distribution,
                 std::shared_ptr<siren::detector::DetectorModel> const & detector,
                 std::shared_ptr<siren::interactions::InteractionCollection> const & parent,
                 InteractionRecord record, double s) {
    record.interaction_vertex = {record.primary_initial_position[0] + s,
        record.primary_initial_position[1], record.primary_initial_position[2]};
    return distribution.GenerationProbability(detector, parent, record);
}

// Simpson integral of the density from 0 to the last break, split at the breaks,
// where the density may jump (sector boundaries).
double DensityIntegral(SecondaryDecayRangePositionDistribution const & distribution,
                       std::shared_ptr<siren::detector::DetectorModel> const & detector,
                       std::shared_ptr<siren::interactions::InteractionCollection> const & parent,
                       InteractionRecord const & record, std::vector<double> const & breaks) {
    double result = 0.0;
    double lower = 0.0;
    for(double upper : breaks) {
        // just inside the piece, so that no end takes the value across a jump
        double margin = 1e-9 * (upper - lower);
        result += SimpsonIntegral([&](double s) { return DensityAt(distribution, detector, parent, record, s); },
                                  lower + margin, upper - margin, 4000);
        lower = upper;
    }
    return result;
}

// Draws vertices with the given seed and checks the fraction below each threshold
// against the integral of the density, within 5 standard errors.
void ExpectSamplesFollowDensity(SecondaryDecayRangePositionDistribution const & distribution,
                                std::shared_ptr<siren::detector::DetectorModel> const & detector,
                                std::shared_ptr<siren::interactions::InteractionCollection> const & parent,
                                InteractionRecord const & record, std::vector<double> const & breaks,
                                std::vector<double> const & thresholds, unsigned seed) {
    constexpr std::size_t samples = 20000;
    auto random = std::make_shared<siren::utilities::SIREN_random>(seed);
    std::vector<double> lengths;
    for(std::size_t i = 0; i < samples; ++i) {
        InteractionRecord copy = record;
        siren::dataclasses::SecondaryDistributionRecord secondary(copy);
        distribution.SampleVertex(random, detector, parent, secondary);
        lengths.push_back(secondary.GetLength());
    }
    for(double threshold : thresholds) {
        std::vector<double> below;
        for(double b : breaks) if(b < threshold) below.push_back(b);
        below.push_back(threshold);
        double expected = DensityIntegral(distribution, detector, parent, record, below);
        double observed = 0.0;
        for(double length : lengths) observed += length < threshold ? 1.0 : 0.0;
        observed /= samples;
        double error = std::sqrt(expected * (1.0 - expected) / samples);
        EXPECT_NEAR(observed, expected, 5.0 * error + 1e-4) << "threshold = " << threshold;
    }
}

std::shared_ptr<siren::interactions::InteractionCollection> ScatteringParent() {
    std::vector<std::shared_ptr<siren::interactions::CrossSection>> xs{
        std::make_shared<siren::interactions::DummyCrossSection>()};
    return std::make_shared<siren::interactions::InteractionCollection>(ParticleType::NuMu, xs);
}

} // namespace

// On rays through and beside the volume, in uniform, layered and polynomial
// material, the density integrates to 1 over the support [0, 20] m.
TEST(SecondaryDecayRangePositionDistribution, DensityIntegratesToOne) {
    SecondaryDecayRangePositionDistribution distribution(FiducialBox(), Decays(ParticleType::N4, 2.5), 1.0, 1.0, 20.0);
    auto decaying_parent = Decays(ParticleType::NuMu, 12.0);
    for(double offset : {0.0, 3.0, 8.0, 30.0}) {
        EXPECT_NEAR(DensityIntegral(distribution, UniformDetector(), decaying_parent, ParentRecordAt(offset), {20.0}),
                    1.0, 1e-6) << "uniform, offset = " << offset;
        EXPECT_NEAR(DensityIntegral(distribution, LayeredDetector(), ScatteringParent(), ParentRecordAt(offset, 1e11),
                    {2.0, 4.0, 20.0}), 1.0, 1e-6) << "layered, offset = " << offset;
        EXPECT_NEAR(DensityIntegral(distribution, PolynomialDensityDetector(), ScatteringParent(),
                    ParentRecordAt(offset, 1e11), {20.0}), 1.0, 1e-6) << "polynomial, offset = " << offset;
    }
}

TEST(SecondaryDecayRangePositionDistribution, SamplesFollowTheDensity) {
    SecondaryDecayRangePositionDistribution distribution(FiducialBox(), Decays(ParticleType::N4, 2.5), 1.0, 1.0, 20.0);
    ExpectSamplesFollowDensity(distribution, UniformDetector(), Decays(ParticleType::NuMu, 12.0),
                               ParentRecord(), {20.0}, {2.0, 4.0, 6.0, 8.0, 12.0}, 101);
    ExpectSamplesFollowDensity(distribution, LayeredDetector(), ScatteringParent(),
                               ParentRecord(1e11), {2.0, 4.0, 20.0}, {1.0, 3.0, 5.0, 7.0, 12.0}, 102);
    ExpectSamplesFollowDensity(distribution, PolynomialDensityDetector(), ScatteringParent(),
                               ParentRecord(1e11), {20.0}, {1.0, 3.0, 5.0, 7.0, 12.0}, 103);
}

// A ray that misses the volume also has a positive density, and its largest
// values are near the closest approach to the volume.
TEST(SecondaryDecayRangePositionDistribution, RaysThatMissTheVolumeHaveAPositiveDensity) {
    SecondaryDecayRangePositionDistribution distribution(FiducialBox(), Decays(ParticleType::N4, 2.5), 1.0, 1.0, 20.0);
    auto detector = UniformDetector();
    auto parent = Decays(ParticleType::NuMu, 1e6);
    auto record = ParentRecordAt(8.0);
    for(double s : {0.5, 6.0, 19.5}) {
        EXPECT_GT(DensityAt(distribution, detector, parent, record, s), 0.0) << "s = " << s;
    }
    EXPECT_GT(DensityAt(distribution, detector, parent, record, 6.0),
              DensityAt(distribution, detector, parent, record, 19.5));
    ExpectSamplesFollowDensity(distribution, detector, parent, record, {20.0}, {3.0, 6.0, 9.0, 15.0}, 104);
}

// With physical_share = 1 the density is the plain physical vertex density.
TEST(SecondaryDecayRangePositionDistribution, FullPhysicalShareIsThePhysicalDensity) {
    SecondaryDecayRangePositionDistribution distribution(
        FiducialBox(), Decays(ParticleType::N4, 2.5), 1.0, 1.0, std::numeric_limits<double>::infinity(), 1.0, 1.0);
    siren::distributions::SecondaryPhysicalVertexDistribution physical;
    struct Case { std::string name; std::shared_ptr<siren::detector::DetectorModel> detector;
                  std::shared_ptr<siren::interactions::InteractionCollection> parent; double energy; };
    std::vector<std::shared_ptr<siren::interactions::CrossSection>> xs{
        std::make_shared<siren::interactions::DummyCrossSection>()};
    std::vector<std::shared_ptr<siren::interactions::Decay>> decays{std::make_shared<FixedLengthDecay>(30.0)};
    auto scattering_and_decaying = std::make_shared<siren::interactions::InteractionCollection>(ParticleType::NuMu, xs, decays);
    std::vector<Case> cases{
        {"uniform, decaying parent", UniformDetector(), Decays(ParticleType::NuMu, 12.0), 2.0},
        {"layered, scattering parent", LayeredDetector(), ScatteringParent(), 1e11},
        {"layered, scattering and decaying parent", LayeredDetector(), scattering_and_decaying, 1e11},
        {"polynomial, scattering parent", PolynomialDensityDetector(), ScatteringParent(), 1e11},
    };
    for(auto const & c : cases) {
        InteractionRecord record = ParentRecordAt(3.0, c.energy);
        for(double s : {0.37, 2.61, 3.3, 7.9, 15.3}) {
            record.interaction_vertex = {s, 3.0, 0.0};
            double expected = physical.GenerationProbability(c.detector, c.parent, record);
            ASSERT_GT(expected, 0.0) << c.name;
            EXPECT_NEAR(distribution.GenerationProbability(c.detector, c.parent, record), expected, 1e-9 * expected)
                << c.name << ", s = " << s;
        }
    }
}

// A daughter that scatters on hydrogen as well as decaying: the density changes
// and is still normalized and sampled correctly.
TEST(SecondaryDecayRangePositionDistribution, InteractingDaughter) {
    std::vector<std::shared_ptr<siren::interactions::CrossSection>> xs{
        std::make_shared<siren::interactions::TrivialCrossSection>(
            1e-26, std::vector<ParticleType>{ParticleType::N4}, std::vector<ParticleType>{ParticleType::HNucleus})};
    std::vector<std::shared_ptr<siren::interactions::Decay>> decays{std::make_shared<FixedLengthDecay>(2.5)};
    auto scattering = std::make_shared<siren::interactions::InteractionCollection>(ParticleType::N4, xs, decays);
    SecondaryDecayRangePositionDistribution distribution(FiducialBox(), scattering, 1.0, 1.0, 20.0);
    SecondaryDecayRangePositionDistribution decay_only(FiducialBox(), Decays(ParticleType::N4, 2.5), 1.0, 1.0, 20.0);
    auto detector = LayeredDetector();
    auto parent = ScatteringParent();
    for(double offset : {0.0, 8.0}) {
        auto record = ParentRecordAt(offset, 1e11);
        EXPECT_NEAR(DensityIntegral(distribution, detector, parent, record, {2.0, 4.0, 20.0}), 1.0, 1e-6);
        EXPECT_NE(DensityAt(distribution, detector, parent, record, 1.0),
                  DensityAt(decay_only, detector, parent, record, 1.0));
    }
    ExpectSamplesFollowDensity(distribution, detector, parent, ParentRecord(1e11), {2.0, 4.0, 20.0}, {1.0, 3.0, 5.0, 9.0}, 105);
}

// A parent interaction depth of about 1e-10 over the whole ray: the pieces are
// thin in depth and their slopes large, and the density must stay normalized.
TEST(SecondaryDecayRangePositionDistribution, ThinParentDepthIsStable) {
    std::vector<std::shared_ptr<siren::interactions::CrossSection>> xs{
        std::make_shared<siren::interactions::TrivialCrossSection>(
            1e-36, std::vector<ParticleType>{ParticleType::NuMu}, std::vector<ParticleType>{ParticleType::HNucleus})};
    auto parent = std::make_shared<siren::interactions::InteractionCollection>(ParticleType::NuMu, xs);
    SecondaryDecayRangePositionDistribution distribution(FiducialBox(), Decays(ParticleType::N4, 0.3), 1.0, 1.0, 20.0);
    auto detector = LayeredDetector();
    for(double offset : {0.0, 8.0}) {
        EXPECT_NEAR(DensityIntegral(distribution, detector, parent, ParentRecordAt(offset), {2.0, 4.0, 20.0}),
                    1.0, 1e-6) << "offset = " << offset;
    }
    ExpectSamplesFollowDensity(distribution, detector, parent, ParentRecord(), {2.0, 4.0, 20.0}, {3.0, 4.5, 6.0, 8.0}, 106);
}

TEST(SecondaryDecayRangePositionDistribution, FollowsLayeredMaterialDensity) {
    auto detector = LayeredDetector();
    SecondaryDecayRangePositionDistribution distribution(FiducialBox(), Decays(ParticleType::N4, 2.0), 1.0, 1.0, 20.0);
    InteractionRecord record = ParentRecord();
    double sparse_density = DensityAt(distribution, detector, ScatteringParent(), record, 1.05);
    double dense_density = DensityAt(distribution, detector, ScatteringParent(), record, 3.05);
    EXPECT_GT(sparse_density, 0.0);
    EXPECT_GT(dense_density, 5.0 * sparse_density);
}

// The support is the parent ray inside the detector up to max_length, also
// past the volume; a vertex off the ray has no density.
TEST(SecondaryDecayRangePositionDistribution, SupportIsTheRayInTheDetector) {
    SecondaryDecayRangePositionDistribution distribution(TwoBoxFiducial(), Decays(ParticleType::N4, 2.5), 1.0, 1.0, 20.0);
    auto detector = UniformDetector();
    auto parent = Decays(ParticleType::NuMu, 12.0);
    InteractionRecord record = ParentRecord();
    record.interaction_vertex = {5.0, 0.5, 0.0};
    EXPECT_EQ(distribution.GenerationProbability(detector, parent, record), 0.0);
    EXPECT_EQ(DensityAt(distribution, detector, parent, record, -1e-6), 0.0);
    EXPECT_GT(DensityAt(distribution, detector, parent, record, 18.0), 0.0);
    EXPECT_EQ(DensityAt(distribution, detector, parent, record, 20.0 + 1e-6), 0.0);

    auto bounds = distribution.InjectionBounds(detector, parent, record);
    EXPECT_NEAR((std::get<0>(bounds) - siren::math::Vector3D(0.0, 0.0, 0.0)).magnitude(), 0.0, 1e-9);
    EXPECT_NEAR((std::get<1>(bounds) - siren::math::Vector3D(20.0, 0.0, 0.0)).magnitude(), 0.0, 1e-9);
    EXPECT_NEAR(DensityIntegral(distribution, detector, parent, record, {20.0}), 1.0, 1e-6);
}

TEST(SecondaryDecayRangePositionDistribution, ComparisonOperatorsAreMutuallyConsistent) {
    auto shared_daughter = Decays(ParticleType::N4, 2.5);
    SecondaryDecayRangePositionDistribution first(FiducialBox(), shared_daughter, 1.0, 1.0, 20.0);
    SecondaryDecayRangePositionDistribution second(FiducialBox(), shared_daughter, 1.0, 1.0, 20.0);
    EXPECT_TRUE(first == second);
    EXPECT_FALSE(first < second);
    EXPECT_FALSE(second < first);

    // Equal but distinct daughter collections are unequal, with a definite order.
    SecondaryDecayRangePositionDistribution third(FiducialBox(), Decays(ParticleType::N4, 2.5), 1.0, 1.0, 20.0);
    EXPECT_FALSE(first == third);
    EXPECT_NE(first < third, third < first);

    for(auto const & other : {SecondaryDecayRangePositionDistribution(FiducialBox(), shared_daughter, 1.0, 1.0, 20.0, 0.5),
                              SecondaryDecayRangePositionDistribution(FiducialBox(), shared_daughter, 1.0, 1.0, 20.0, 1.0, 0.2)}) {
        EXPECT_FALSE(first == other);
        EXPECT_NE(first < other, other < first);
    }
}

// Short parent and daughter lengths give steep pieces; the density stays
// normalized and the samples lie near the start.
TEST(SecondaryDecayRangePositionDistribution, SamplesWhenBothInteractionLengthsAreVeryShort) {
    auto detector = UniformDetector();
    auto parent = Decays(ParticleType::NuMu, 0.005);
    SecondaryDecayRangePositionDistribution distribution(FiducialBox(), Decays(ParticleType::N4, 0.01), 1.0, 1.0, 20.0);
    InteractionRecord record = ParentRecord();
    EXPECT_NEAR(DensityIntegral(distribution, detector, parent, record, {0.25}), 1.0, 1e-6);

    auto random = std::make_shared<siren::utilities::SIREN_random>(8675309);
    InteractionRecord sample_record = ParentRecord();
    siren::dataclasses::SecondaryDistributionRecord secondary(sample_record);
    EXPECT_NO_THROW(distribution.SampleVertex(random, detector, parent, secondary));
    EXPECT_LT(secondary.GetLength(), 0.2);
}

// The density of a generated event is the same after a binary archive round trip.
TEST(SecondaryDecayRangePositionDistribution, DensityIsEqualAfterArchiveRoundTrip) {
    auto detector = LayeredDetector();
    auto parent = ScatteringParent();
    SecondaryDecayRangePositionDistribution distribution(FiducialBox(), Decays(ParticleType::N4, 2.0), 1.0, 1.0, 20.0);
    auto initial = ParentRecord();
    siren::dataclasses::SecondaryDistributionRecord secondary(initial);
    distribution.SampleVertex(std::make_shared<siren::utilities::SIREN_random>(1234), detector, parent, secondary);
    InteractionRecord event;
    secondary.Finalize(event);
    double density = distribution.GenerationProbability(detector, parent, event);
    ASSERT_GT(density, 0.0);
    std::stringstream stream;
    { cereal::BinaryOutputArchive archive(stream); archive(event); }
    InteractionRecord restored;
    { cereal::BinaryInputArchive archive(stream); archive(restored); }
    EXPECT_EQ(density, distribution.GenerationProbability(detector, parent, restored));
}

// The restored distribution, with its stored volume moments, gives exactly the same density.
TEST(SecondaryDecayRangePositionDistribution, SerializationRoundTrip) {
    std::vector<std::shared_ptr<siren::interactions::Decay>> decays{
        std::make_shared<siren::interactions::HNLDipoleDecay>(
            0.1, 2.5e-6, siren::interactions::HNLDipoleDecay::ChiralNature::Dirac)};
    auto daughter = std::make_shared<siren::interactions::InteractionCollection>(ParticleType::N4, decays);
    std::shared_ptr<siren::distributions::SecondaryInjectionDistribution> original =
        std::make_shared<SecondaryDecayRangePositionDistribution>(FiducialBox(), daughter, 0.1, 0.9, 20.0, 0.7, 0.1);

    std::stringstream buffer;
    {
        cereal::JSONOutputArchive archive(buffer);
        archive(cereal::make_nvp("Distribution", original));
    }
    EXPECT_NE(buffer.str().find("FiducialMoments"), std::string::npos);

    std::shared_ptr<siren::distributions::SecondaryInjectionDistribution> restored;
    {
        cereal::JSONInputArchive archive(buffer);
        archive(cereal::make_nvp("Distribution", restored));
    }
    ASSERT_NE(restored, nullptr);
    EXPECT_EQ(restored->Name(), "SecondaryDecayRangePositionDistribution");
    auto restored_distribution = std::dynamic_pointer_cast<SecondaryDecayRangePositionDistribution>(restored);
    ASSERT_NE(restored_distribution, nullptr);

    auto detector = UniformDetector();
    auto parent = Decays(ParticleType::NuMu, 12.0);
    for(double offset : {0.0, 8.0}) {
        InteractionRecord record = ParentRecordAt(offset);
        record.interaction_vertex = {5.0, offset, 0.0};
        double density = original->GenerationProbability(detector, parent, record);
        ASSERT_GT(density, 0.0);
        EXPECT_EQ(density, restored_distribution->GenerationProbability(detector, parent, record));
    }
}

TEST(SecondaryDecayRangePositionDistribution, WrongSettingsRaiseConfigurationError) {
    using siren::utilities::ConfigurationError;
    auto daughter = Decays(ParticleType::N4, 1.0);
    EXPECT_THROW(SecondaryDecayRangePositionDistribution(nullptr, daughter, 0.1), ConfigurationError);
    EXPECT_THROW(SecondaryDecayRangePositionDistribution(FiducialBox(), nullptr, 0.1), ConfigurationError);
    EXPECT_THROW(SecondaryDecayRangePositionDistribution(FiducialBox(), daughter, 0.0), ConfigurationError);
    EXPECT_THROW(SecondaryDecayRangePositionDistribution(FiducialBox(), daughter, 0.1, 1.5), ConfigurationError);
    EXPECT_THROW(SecondaryDecayRangePositionDistribution(FiducialBox(), daughter, 0.1, 1.0, -1.0), ConfigurationError);
    EXPECT_THROW(SecondaryDecayRangePositionDistribution(FiducialBox(), daughter, 0.1, 1.0, 20.0, 0.0), ConfigurationError);
    EXPECT_THROW(SecondaryDecayRangePositionDistribution(FiducialBox(), daughter, 0.1, 1.0, 20.0, 1.0, 0.0), ConfigurationError);
    EXPECT_THROW(SecondaryDecayRangePositionDistribution(FiducialBox(), daughter, 0.1, 1.0, 20.0, 1.0, 1.5), ConfigurationError);
    try {
        SecondaryDecayRangePositionDistribution(FiducialBox(), daughter, -0.25);
        FAIL();
    } catch(ConfigurationError const & e) {
        EXPECT_NE(std::string(e.what()).find("daughter_mass in GeV must be finite and positive, got -0.25"), std::string::npos);
    }
}

// With daughter mass m_d = 1 GeV and momentum fraction f = 0.5, a parent of 1.5 GeV
// gives p_d = f sqrt(E_p^2 - m_d^2). A decay length proportional to the momentum
// must then give the density of the fixed decay length at p_d.
TEST(SecondaryDecayRangePositionDistribution, ProxyMomentumIsAFractionOfTheLargestMomentum) {
    constexpr double length_per_momentum = 4.0; // m / GeV
    constexpr double fraction = 0.5;
    constexpr double parent_energy = 1.5;       // below m_d / f = 2 GeV
    double momentum = fraction * std::sqrt(parent_energy * parent_energy - 1.0);
    std::vector<std::shared_ptr<siren::interactions::Decay>> scaled{
        std::make_shared<MomentumScaledDecay>(length_per_momentum)};
    auto daughter = std::make_shared<siren::interactions::InteractionCollection>(ParticleType::N4, scaled);
    SecondaryDecayRangePositionDistribution distribution(FiducialBox(), daughter, 1.0, fraction, 20.0);
    // The same momentum fraction, so the same angular width, with the decay length fixed.
    SecondaryDecayRangePositionDistribution reference(
        FiducialBox(), Decays(ParticleType::N4, length_per_momentum * momentum), 1.0, fraction, 20.0);
    auto detector = UniformDetector();
    auto parent = Decays(ParticleType::NuMu, 12.0);

    auto random = std::make_shared<siren::utilities::SIREN_random>(4321);
    for(int i = 0; i < 20; ++i) {
        InteractionRecord record = ParentRecord(parent_energy);
        siren::dataclasses::SecondaryDistributionRecord secondary(record);
        distribution.SampleVertex(random, detector, parent, secondary);
        secondary.Finalize(record);
        double density = distribution.GenerationProbability(detector, parent, record);
        EXPECT_GT(density, 0.0);
        EXPECT_NEAR(density, reference.GenerationProbability(detector, parent, record), 1e-12 * density);
    }
}

// The moments come from a grid over the volume's own bounding box: a small sphere
// and a small box far from the origin give their analytic centers and variances.
TEST(SecondaryDecayRangePositionDistribution, MomentsOfSmallVolumesFarFromTheOrigin) {
    auto daughter = Decays(ParticleType::N4, 1.0);
    struct Case { std::string name; std::shared_ptr<siren::geometry::Geometry> volume;
                  std::array<double, 3> center; std::array<double, 3> variance; };
    std::vector<Case> cases{
        // a sphere of radius R has variance R^2 / 5 per axis
        {"sphere", siren::geometry::Sphere(siren::geometry::Placement(siren::math::Vector3D(40.0, -7.0, 3.0)), 0.5, 0.0).create(),
         {40.0, -7.0, 3.0}, {0.05, 0.05, 0.05}},
        // a box of side a has variance a^2 / 12 along it
        {"box", siren::geometry::Box(siren::geometry::Placement(siren::math::Vector3D(-30.0, 12.0, 5.0)), 0.4, 1.2, 2.0).create(),
         {-30.0, 12.0, 5.0}, {0.4 * 0.4 / 12.0, 1.2 * 1.2 / 12.0, 2.0 * 2.0 / 12.0}},
    };
    for(auto const & c : cases) {
        SecondaryDecayRangePositionDistribution distribution(c.volume, daughter, 0.1);
        auto const & center = distribution.FiducialCenter();
        std::array<double, 3> found{center.GetX(), center.GetY(), center.GetZ()};
        for(unsigned a = 0; a < 3; ++a) {
            EXPECT_NEAR(found[a], c.center[a], 1e-6) << c.name << ", axis " << a;
            for(unsigned b = 0; b < 3; ++b) {
                double expected = a == b ? c.variance[a] : 0.0;
                double moment = distribution.FiducialMoments()[{a, b}];
                EXPECT_NEAR(moment, expected, 2e-3 * c.variance[a])
                    << c.name << ", element " << a << b;
            }
        }
    }
}

// A parent with E_p <= m_d cannot produce the daughter.
TEST(SecondaryDecayRangePositionDistribution, ParentBelowTheDaughterMassIsKinematicallyForbidden) {
    SecondaryDecayRangePositionDistribution distribution(
        FiducialBox(), Decays(ParticleType::N4, 2.0), 1.0, 0.5, 20.0);
    auto detector = UniformDetector();
    auto parent = Decays(ParticleType::NuMu, 12.0);
    InteractionRecord record;
    record.signature.primary_type = ParticleType::NuMu;
    record.primary_initial_position = {0.0, 0.0, 0.0};
    record.primary_mass = 0.0;
    record.primary_momentum = {0.9, 0.9, 0.0, 0.0};
    record.interaction_vertex = {5.0, 0.0, 0.0};

    auto random = std::make_shared<siren::utilities::SIREN_random>(1);
    siren::dataclasses::SecondaryDistributionRecord secondary(record);
    try {
        distribution.SampleVertex(random, detector, parent, secondary);
        FAIL() << "SampleVertex should fail below the daughter mass";
    } catch(siren::utilities::InjectionFailure const & failure) {
        EXPECT_EQ(failure.reason(), siren::utilities::FailureReason::KinematicallyForbidden);
        EXPECT_EQ(std::string(failure.what()),
                  "The parent energy 0.9 GeV does not exceed the daughter mass 1 GeV, "
                  "so the daughter cannot be produced");
    }
    EXPECT_EQ(distribution.GenerationProbability(detector, parent, record), 0.0);
    auto bounds = distribution.InjectionBounds(detector, parent, record);
    EXPECT_EQ((std::get<1>(bounds) - std::get<0>(bounds)).magnitude(), 0.0);
}

int main(int argc, char ** argv) {
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
