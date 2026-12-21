#pragma once
#ifndef SIREN_Path_H
#define SIREN_Path_H

#include <vector>                                 // for vector
#include <memory>                                 // for shared_ptr
#include <cstdint>                                // for uint32_t
#include <stdexcept>                              // for runtime_error

#include <cereal/cereal.hpp>
#include <cereal/archives/json.hpp>
#include <cereal/archives/binary.hpp>
#include <cereal/types/vector.hpp>
#include <cereal/types/array.hpp>
#include <cereal/types/set.hpp>
#include <cereal/types/map.hpp>
#include <cereal/types/polymorphic.hpp>
#include <cereal/types/base_class.hpp>
#include <cereal/types/utility.hpp>

#include "SIREN/serialization/array.h"

#include "SIREN/dataclasses/Particle.h"  // for Particle
#include "SIREN/geometry/Geometry.h"     // for Geometry
#include "SIREN/detector/DetectorModel.h"   // for DetectorModel
#include "SIREN/detector/Coordinates.h"
#include "SIREN/math/Vector3D.h"         // for Vector3D

namespace siren {
namespace detector {

class Path {
private:
    std::shared_ptr<const DetectorModel> detector_model_;
    bool set_detector_model_ = false;

    GeometryPosition first_point_;
    GeometryPosition last_point_;
    GeometryDirection direction_;
    double distance_ = 0;
    bool set_points_ = false;
    bool first_inf_ = false;
    bool last_inf_ = false;

    DetectorPosition first_point_det_;
    DetectorPosition last_point_det_;
    DetectorDirection direction_det_;
    bool set_det_points_ = false;

    geometry::Geometry::IntersectionList intersections_;
    bool set_intersections_ = false;
    unsigned intersections_version_ = 0; // changes whenever intersections_ is set

    // Interaction depth along the path for one set of targets, cross sections and
    // decay length, from one walk over the sectors. It is not archived, and it is
    // rebuilt when the targets, the points, the intersections or the model change.
    struct DepthSegment {
        double start;           // m from first_point_
        double end;             // m from first_point_, at most the path length
        double walk_end;        // m from first_point_ where the sector ends
        double depth_before;    // interaction depth at start, decay included
        double scatter_before;  // interaction depth at start from targets only
        double composition;     // cm^2 g^-1: sum of particle fraction times cross section
        // A sector of detector_model (held by the profile); valid while that model keeps its sectors.
        DetectorSector const * sector;
    };
    struct DepthProfile {
        std::shared_ptr<const DetectorModel> detector_model; // null until built
        std::vector<siren::dataclasses::ParticleType> targets;
        std::vector<double> total_cross_sections;
        double total_decay_length = 0;
        GeometryPosition first_point;
        GeometryDirection direction;
        double distance = 0;
        unsigned intersections_version = 0;
        std::vector<DepthSegment> segments;
        double scatter_total = 0;  // depth from targets over the whole path
    };
    // Two profiles, so that two particles on one ray (a parent and its daughter) keep theirs.
    DepthProfile depth_profiles_[2];
    unsigned last_profile_ = 0;     // index of the profile used last
    // The profile for these inputs, or nullptr where the full sector walk must be used.
    DepthProfile const * GetDepthProfile(std::vector<siren::dataclasses::ParticleType> const & targets,
            std::vector<double> const & total_cross_sections, double total_decay_length);
    double ProfileDepth(DepthProfile const & profile, double distance) const;
    double ProfileDistance(DepthProfile const & profile, double interaction_depth) const;

    void UpdatePoints();
    static bool IsInfinite(siren::math::Vector3D const & vec);
    void RequireFirstFinite();
    void RequireLastFinite();
    void RequireBothFinite();
    void RequireOneFinite();
public:
    Path();
    Path(std::shared_ptr<const DetectorModel> detector_model);
    Path(std::shared_ptr<const DetectorModel> detector_model, GeometryPosition const & first_point, GeometryPosition const & last_point);
    Path(std::shared_ptr<const DetectorModel> detector_model, GeometryPosition const & first_point, GeometryDirection const & direction, double distance);
    Path(std::shared_ptr<const DetectorModel> detector_model, DetectorPosition const & first_point, DetectorPosition const & last_point);
    Path(std::shared_ptr<const DetectorModel> detector_model, DetectorPosition const & first_point, DetectorDirection const & direction, double distance);

    template<class Archive>
    void serialize(Archive & archive, std::uint32_t const version) {
        if(version == 0) {
            archive(cereal::make_nvp("DetectorModel", detector_model_));
            archive(cereal::make_nvp("SetDetectorModel", set_detector_model_));
            archive(cereal::make_nvp("FirstPoint", first_point_));
            archive(cereal::make_nvp("LastPoint", last_point_));
            archive(cereal::make_nvp("Distance", distance_));
            archive(cereal::make_nvp("Intersections", intersections_));
        } else {
            throw std::runtime_error("Path only supports version <= 0!");
        }
    }

    bool HasDetectorModel();
    bool HasPoints();
    bool HasIntersections();

    std::shared_ptr<const DetectorModel> GetDetectorModel();
    DetectorPosition const & GetFirstPoint();
    DetectorPosition const & GetLastPoint();
    DetectorDirection const & GetDirection();
    GeometryPosition const & GetGeoFirstPoint();
    GeometryPosition const & GetGeoLastPoint();
    GeometryDirection const & GetGeoDirection();
    double GetDistance();
    geometry::Geometry::IntersectionList const & GetIntersections();

    void SetDetectorModel(std::shared_ptr<const DetectorModel> detector_model);
    void EnsureDetectorModel();

    void SetPoints(GeometryPosition first_point, GeometryPosition last_point);
    void SetPointsWithRay(GeometryPosition first_point, GeometryDirection direction, double distance);
    void SetPoints(DetectorPosition first_point, DetectorPosition last_point);
    void SetPointsWithRay(DetectorPosition first_point, DetectorDirection direction, double distance);
    void EnsurePoints();

    void SetIntersections(geometry::Geometry::IntersectionList const & intersections);
    void ComputeIntersections();
    void EnsureIntersections();

    void ClipToOuterBounds();
    bool ClipToVolume(geometry::Geometry const & volume, DetectorPosition const & start,
            DetectorDirection const & direction, double max_length);

    void Flip();

    // Extend/Shrink By
    void ExtendFromEndByDistance(double distance);
    void ExtendFromStartByDistance(double distance);
    void ShrinkFromEndByDistance(double distance);
    void ShrinkFromStartByDistance(double distance);

    void ExtendFromEndByColumnDepth(double column_depth);
    void ExtendFromStartByColumnDepth(double column_depth);
    void ShrinkFromEndByColumnDepth(double column_depth);
    void ShrinkFromStartByColumnDepth(double column_depth);

    void ExtendFromEndByInteractionDepth(double interaction_depth,
            std::vector<siren::dataclasses::ParticleType> const & targets,
            std::vector<double> const & total_cross_sections,
            double const & total_decay_length);
    void ExtendFromStartByInteractionDepth(double interaction_depth,
            std::vector<siren::dataclasses::ParticleType> const & targets,
            std::vector<double> const & total_cross_sections,
            double const & total_decay_length);
    void ShrinkFromEndByInteractionDepth(double interaction_depth,
            std::vector<siren::dataclasses::ParticleType> const & targets,
            std::vector<double> const & total_cross_sections,
            double const & total_decay_length);
    void ShrinkFromStartByInteractionDepth(double interaction_depth,
            std::vector<siren::dataclasses::ParticleType> const & targets,
            std::vector<double> const & total_cross_sections,
            double const & total_decay_length);

    // Extend/Shrink To
    void ExtendFromEndToDistance(double distance);
    void ExtendFromStartToDistance(double distance);
    void ShrinkFromEndToDistance(double distance);
    void ShrinkFromStartToDistance(double distance);

    void ExtendFromEndToColumnDepth(double column_depth);
    void ExtendFromStartToColumnDepth(double column_depth);
    void ShrinkFromEndToColumnDepth(double column_depth);
    void ShrinkFromStartToColumnDepth(double column_depth);

    void ExtendFromEndToInteractionDepth(double interaction_depth,
            std::vector<siren::dataclasses::ParticleType> const & targets,
            std::vector<double> const & total_cross_sections,
            double const & total_decay_length);
    void ExtendFromStartToInteractionDepth(double interaction_depth,
            std::vector<siren::dataclasses::ParticleType> const & targets,
            std::vector<double> const & total_cross_sections,
            double const & total_decay_length);
    void ShrinkFromEndToInteractionDepth(double interaction_depth,
            std::vector<siren::dataclasses::ParticleType> const & targets,
            std::vector<double> const & total_cross_sections,
            double const & total_decay_length);
    void ShrinkFromStartToInteractionDepth(double interaction_depth,
            std::vector<siren::dataclasses::ParticleType> const & targets,
            std::vector<double> const & total_cross_sections,
            double const & total_decay_length);
    //

    // Get
    double GetColumnDepthInBounds();
    double GetInteractionDepthInBounds(
            std::vector<siren::dataclasses::ParticleType> const & targets,
            std::vector<double> const & total_cross_sections,
            double const & total_decay_length);
    //

    // Get * From
    double GetColumnDepthFromStartInBounds(double distance);
    double GetColumnDepthFromEndInBounds(double distance);
    double GetColumnDepthFromStartAlongPath(double distance);
    double GetColumnDepthFromEndAlongPath(double distance);
    double GetColumnDepthFromStartInReverse(double distance);
    double GetColumnDepthFromEndInReverse(double distance);

    double GetInteractionDepthFromStartInBounds(double distance,
            std::vector<siren::dataclasses::ParticleType> const & targets,
            std::vector<double> const & total_cross_sections,
            double const & total_decay_length);
    double GetInteractionDepthFromEndInBounds(double distance,
            std::vector<siren::dataclasses::ParticleType> const & targets,
            std::vector<double> const & total_cross_sections,
            double const & total_decay_length);
    double GetInteractionDepthFromStartAlongPath(double distance,
            std::vector<siren::dataclasses::ParticleType> const & targets,
            std::vector<double> const & total_cross_sections,
            double const & total_decay_length);
    double GetInteractionDepthFromEndAlongPath(double distance,
            std::vector<siren::dataclasses::ParticleType> const & targets,
            std::vector<double> const & total_cross_sections,
            double const & total_decay_length);
    double GetInteractionDepthFromStartInReverse(double distance,
            std::vector<siren::dataclasses::ParticleType> const & targets,
            std::vector<double> const & total_cross_sections,
            double const & total_decay_length);
    double GetInteractionDepthFromEndInReverse(double distance,
            std::vector<siren::dataclasses::ParticleType> const & targets,
            std::vector<double> const & total_cross_sections,
            double const & total_decay_length);
    //

    // Get Distance From
    double GetDistanceFromStartInBounds(double column_depth);
    double GetDistanceFromEndInBounds(double column_depth);
    double GetDistanceFromStartAlongPath(double column_depth);
    double GetDistanceFromEndAlongPath(double column_depth);
    double GetDistanceFromStartInReverse(double column_depth);
    double GetDistanceFromEndInReverse(double column_depth);

    double GetDistanceFromStartInBounds(double interaction_depth,
            std::vector<siren::dataclasses::ParticleType> const & targets,
            std::vector<double> const & total_cross_sections,
            double const & total_decay_length);
    double GetDistanceFromEndInBounds(double interaction_depth,
            std::vector<siren::dataclasses::ParticleType> const & targets,
            std::vector<double> const & total_cross_sections,
            double const & total_decay_length);
    double GetDistanceFromStartAlongPath(double interaction_depth,
            std::vector<siren::dataclasses::ParticleType> const & targets,
            std::vector<double> const & total_cross_sections,
            double const & total_decay_length);
    double GetDistanceFromEndAlongPath(double interaction_depth,
            std::vector<siren::dataclasses::ParticleType> const & targets,
            std::vector<double> const & total_cross_sections,
            double const & total_decay_length);
    double GetDistanceFromStartInReverse(double interaction_depth,
            std::vector<siren::dataclasses::ParticleType> const & targets,
            std::vector<double> const & total_cross_sections,
            double const & total_decay_length);
    double GetDistanceFromEndInReverse(double interaction_depth,
            std::vector<siren::dataclasses::ParticleType> const & targets,
            std::vector<double> const & total_cross_sections,
            double const & total_decay_length);
    //

    bool IsWithinBounds(GeometryPosition point);
    double GetDistanceFromStartInBounds(GeometryPosition point);
    bool IsWithinBounds(DetectorPosition point);
    double GetDistanceFromStartInBounds(DetectorPosition point);
};

} // namespace detector
} // namespace siren

CEREAL_CLASS_VERSION(siren::detector::Path, 0);

# endif // SIREN_Path_H

