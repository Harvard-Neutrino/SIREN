#include "SIREN/detector/Path.h"

#include <cmath>                                  // for copysign, abs
#include <vector>                                 // for vector
#include <utility>                                // for swap
#include <assert.h>                               // for assert
#include <stdlib.h>                               // for abs
#include <algorithm>                              // for max

#include "SIREN/dataclasses/Particle.h"  // for Particle
#include "SIREN/detector/DetectorModel.h"   // for DetectorModel
#include "SIREN/geometry/Geometry.h"     // for Geometry
#include "SIREN/utilities/Constants.h"   // for m, cm

namespace siren {
namespace detector {

void Path::UpdatePoints() {
    if((not set_points_) and set_det_points_ and set_detector_model_) {
        first_point_ = detector_model_->ToGeo(first_point_det_);
        last_point_ = detector_model_->ToGeo(last_point_det_);
        direction_ = detector_model_->ToGeo(direction_det_);
        set_points_ = true;
    } else if ((not set_det_points_) and set_points_ and set_detector_model_) {
        first_point_det_ = detector_model_->ToDet(first_point_);
        last_point_det_ = detector_model_->ToDet(last_point_);
        direction_det_ = detector_model_->ToDet(direction_);
        set_det_points_ = true;
    }
}

bool Path::IsInfinite(siren::math::Vector3D const & vec) {
    return std::isinf(vec.GetX()) or std::isinf(vec.GetY()) or std::isinf(vec.GetZ());
}

void Path::RequireFirstFinite() {
    if(first_inf_)
        throw std::runtime_error("First point is required to be finite here");
}

void Path::RequireLastFinite() {
    if(last_inf_)
        throw std::runtime_error("Last point is required to be finite here");
}

void Path::RequireBothFinite() {
    if(first_inf_ or last_inf_)
        throw std::runtime_error("Both points are required to be finite here");
}

void Path::RequireOneFinite() {
    if(first_inf_ and last_inf_)
        throw std::runtime_error("At least one point is required to be finite here");
}

Path::Path() {

}

Path::Path(std::shared_ptr<const DetectorModel> detector_model) {
    SetDetectorModel(detector_model);
}

Path::Path(std::shared_ptr<const DetectorModel> detector_model, GeometryPosition const & first_point, GeometryPosition const & last_point) {
    SetDetectorModel(detector_model);
    SetPoints(first_point, last_point);
}

Path::Path(std::shared_ptr<const DetectorModel> detector_model, GeometryPosition const & first_point, GeometryDirection const & direction, double distance) {
    SetDetectorModel(detector_model);
    SetPointsWithRay(first_point, direction, distance);
}

Path::Path(std::shared_ptr<const DetectorModel> detector_model, DetectorPosition const & first_point, DetectorPosition const & last_point) {
    SetDetectorModel(detector_model);
    SetPoints(first_point, last_point);
}

Path::Path(std::shared_ptr<const DetectorModel> detector_model, DetectorPosition const & first_point, DetectorDirection const & direction, double distance) {
    SetDetectorModel(detector_model);
    SetPointsWithRay(first_point, direction, distance);
}

bool Path::HasDetectorModel() {
    return set_detector_model_;
}

bool Path::HasPoints() {
    return set_points_;
}

bool Path::HasIntersections() {
    return set_intersections_;
}


std::shared_ptr<const DetectorModel> Path::GetDetectorModel() {
    return detector_model_;
}

DetectorPosition const & Path::GetFirstPoint() {
    UpdatePoints();
    return first_point_det_;
}

DetectorPosition const & Path::GetLastPoint() {
    UpdatePoints();
    return last_point_det_;
}

DetectorDirection const & Path::GetDirection() {
    UpdatePoints();
    return direction_det_;
}

GeometryPosition const & Path::GetGeoFirstPoint() {
    UpdatePoints();
    return first_point_;
}

GeometryPosition const & Path::GetGeoLastPoint() {
    UpdatePoints();
    return last_point_;
}

GeometryDirection const & Path::GetGeoDirection() {
    UpdatePoints();
    return direction_;
}

double Path::GetDistance() {
    return distance_;
}

geometry::Geometry::IntersectionList const & Path::GetIntersections() {
    return intersections_;
}

void Path::SetDetectorModel(std::shared_ptr<const DetectorModel> detector_model) {
    if(set_detector_model_ and set_det_points_) {
        set_points_ = false;
    }
    detector_model_ = detector_model;
    set_detector_model_ = true;
    UpdatePoints();
}

void Path::EnsureDetectorModel() {
    if(not set_detector_model_) {
        throw(std::runtime_error("Detector model not set!"));
    }
}

void Path::SetPoints(GeometryPosition first_point, GeometryPosition last_point) {
    first_point_ = first_point;
    last_point_ = last_point;
    direction_ = GeometryDirection(last_point_ - first_point_);
    distance_ = direction_->magnitude();
    direction_->normalize();
    set_points_ = true;
    set_det_points_ = false;
    set_intersections_ = false;
    first_inf_ = IsInfinite(first_point);
    last_inf_ = IsInfinite(last_point);
    RequireBothFinite();
    UpdatePoints();
}

void Path::SetPoints(DetectorPosition first_point, DetectorPosition last_point) {
    first_point_det_ = first_point;
    last_point_det_ = last_point;
    direction_det_ = DetectorDirection(last_point_det_ - first_point_det_);
    distance_ = direction_det_->magnitude();
    direction_det_->normalize();
    set_points_ = false;
    set_det_points_ = true;
    set_intersections_ = false;
    first_inf_ = IsInfinite(first_point);
    last_inf_ = IsInfinite(last_point);
    RequireBothFinite();
    UpdatePoints();
}

void Path::SetPointsWithRay(GeometryPosition first_point, GeometryDirection direction, double distance) {
    // Check if the new ray is collinear with the cached intersections.
    // Intersections along the same line are reusable: SectorLoop compensates
    // for origin shifts via the offset calculation.
    bool can_reuse_intersections = false;
    if(set_intersections_) {
        math::Vector3D new_dir = direction;
        new_dir.normalize();
        double dot = std::abs(new_dir * intersections_.direction);
        if(dot > 1.0 - 1e-9) {
            math::Vector3D offset = math::Vector3D(first_point) - intersections_.position;
            math::Vector3D perp = math::cross_product(offset, intersections_.direction);
            if(perp.magnitude() < 1e-6 * (1.0 + offset.magnitude())) {
                can_reuse_intersections = true;
            }
        }
    }

    first_point_ = first_point;
    direction_ = direction;
    direction_->normalize();
    distance_ = distance;
    last_point_ = first_point + GeometryPosition(direction_ * distance);
    set_points_ = true;
    set_det_points_ = false;
    if(!can_reuse_intersections) {
        set_intersections_ = false;
    }
    first_inf_ = IsInfinite(first_point_); // Set using GeometryPosition
    last_inf_ = IsInfinite(last_point_); // Set using GeometryPosition
    RequireFirstFinite();
    UpdatePoints();
}

void Path::SetPointsWithRay(DetectorPosition first_point, DetectorDirection direction, double distance) {
    // Check if the new ray is collinear with the cached intersections.
    // intersections_ are stored in geometry frame, so we must convert the
    // detector-frame arguments before comparing.
    bool can_reuse_intersections = false;
    if(set_intersections_ && set_detector_model_) {
        GeometryDirection geo_dir = detector_model_->ToGeo(direction);
        GeometryPosition geo_pos = detector_model_->ToGeo(first_point);
        math::Vector3D new_dir = geo_dir;
        new_dir.normalize();
        double dot = std::abs(new_dir * intersections_.direction);
        if(dot > 1.0 - 1e-9) {
            math::Vector3D offset = math::Vector3D(geo_pos) - intersections_.position;
            math::Vector3D perp = math::cross_product(offset, intersections_.direction);
            if(perp.magnitude() < 1e-6 * (1.0 + offset.magnitude())) {
                can_reuse_intersections = true;
            }
        }
    }

    first_point_det_ = first_point;
    direction_det_ = direction;
    direction_det_->normalize();
    distance_ = distance;
    last_point_det_ = first_point + DetectorPosition(direction_det_ * distance);
    set_points_ = false;
    set_det_points_ = true;
    if(!can_reuse_intersections) {
        set_intersections_ = false;
    }
    first_inf_ = IsInfinite(first_point_det_); // Set using DetectorPosition
    last_inf_ = IsInfinite(last_point_det_); // Set using DetectorPosition
    RequireFirstFinite();
    UpdatePoints();
}

void Path::EnsurePoints() {
    UpdatePoints();
    if(not set_points_) {
        throw(std::runtime_error("Points not set!"));
    }
}

void Path::SetIntersections(geometry::Geometry::IntersectionList const & intersections) {
    intersections_ = intersections;
    set_intersections_ = true;
    ++intersections_version_;
}

void Path::ComputeIntersections() {
    EnsureDetectorModel();
    EnsurePoints();
    intersections_ = detector_model_->GetIntersections(first_point_, direction_);
    set_intersections_ = true;
    ++intersections_version_;
}

void Path::EnsureIntersections() {
    if(not set_intersections_) {
        ComputeIntersections();
    }
}

void Path::ClipToOuterBounds() {
    EnsureIntersections();
    EnsurePoints();
    geometry::Geometry::IntersectionList bounds = DetectorModel::GetOuterBounds(intersections_);
    if(bounds.intersections.size() > 0) {
        assert(bounds.intersections.size() == 2);
        math::Vector3D p0 = bounds.intersections[0].position;
        math::Vector3D p1 = bounds.intersections[1].position;
        math::Vector3D direction = p1 - p0;
        direction.normalize();
        double dot = direction_ * direction;
        assert(std::abs(1.0 - std::abs(dot)) < 1e-6);
        if(dot < 0) {
            p0.swap(p1);
        }
        bool clip_0 = (first_inf_) || ((p0 - first_point_) * direction_ > 0);
        bool clip_1 = (last_inf_) || ((p1 - last_point_) * direction_ < 0);
        bool clip = clip_0 or clip_1;
        if(clip_0) {
            first_point_ = GeometryPosition(p0);
            first_inf_ = IsInfinite(first_point_); // re-check infinite
        }
        if(clip_1) {
            last_point_ = GeometryPosition(p1);
            last_inf_ = IsInfinite(last_point_); // re-check infinite
        }
        if(clip) {
            distance_ = (last_point_ - first_point_)->magnitude();
        }
        set_det_points_ = false;
    } else {
        return;
    }
}

bool Path::ClipToVolume(geometry::Geometry const & volume, DetectorPosition const & start,
        DetectorDirection const & direction, double max_length) {
    std::vector<geometry::Geometry::Intersection> crossings = volume.Intersections(start.get(), direction.get());
    bool crosses = !crossings.empty()
            && crossings.front().distance < max_length
            && crossings.back().distance > 0;
    if(!crosses)
        return false;
    math::Vector3D end = start.get() + max_length * direction.get();
    math::Vector3D first = (crossings.front().distance > 0) ? crossings.front().position : start.get();
    math::Vector3D last = (crossings.back().distance < max_length) ? crossings.back().position : end;
    SetPoints(DetectorPosition(first), DetectorPosition(last));
    return true;
}

void Path::Flip() {
    std::swap(first_point_, last_point_);
    std::swap(first_point_det_, last_point_det_);
    std::swap(first_inf_, last_inf_);
    direction_ *= -1;
    direction_det_ *= -1;
}


////
// Extend / Shrink By Distance
////
void Path::ExtendFromEndByDistance(double distance) {
    EnsurePoints();
    RequireLastFinite();
    distance_ += distance;
    last_point_ += direction_ * distance;
    if(distance_ < 0) {
        distance_ = 0;
        last_point_ = first_point_;
    }
    set_det_points_ = false;
}

void Path::ExtendFromStartByDistance(double distance) {
    EnsurePoints();
    RequireFirstFinite();
    distance_ += distance;
    first_point_ += direction_ * -distance;
    if(distance_ < 0) {
        distance_ = 0;
        first_point_ = last_point_;
    }
    set_det_points_ = false;
}

void Path::ShrinkFromEndByDistance(double distance) {
    ExtendFromEndByDistance(-distance);
}

void Path::ShrinkFromStartByDistance(double distance) {
    ExtendFromStartByDistance(-distance);
}


////
// Extend / Shrink By ColumnDepth
////
void Path::ExtendFromEndByColumnDepth(double column_depth) {
    double distance = GetDistanceFromEndAlongPath(column_depth);
    ExtendFromEndByDistance(distance);
}

void Path::ExtendFromStartByColumnDepth(double column_depth) {
    double distance = GetDistanceFromStartInReverse(column_depth);
    ExtendFromStartByDistance(distance);
}

void Path::ShrinkFromEndByColumnDepth(double column_depth) {
    double distance = GetDistanceFromEndInReverse(column_depth);
    ShrinkFromEndByDistance(distance);
}

void Path::ShrinkFromStartByColumnDepth(double column_depth) {
    double distance = GetDistanceFromStartAlongPath(column_depth);
    ShrinkFromStartByDistance(distance);
}


////
// Extend / Shrink By InteractionDepth
////
void Path::ExtendFromEndByInteractionDepth(double interaction_depth,
        std::vector<siren::dataclasses::ParticleType> const & targets,
        std::vector<double> const & total_cross_sections,
        double const & total_decay_length) {
    double distance = GetDistanceFromEndAlongPath(interaction_depth, targets, total_cross_sections, total_decay_length);
    ExtendFromEndByDistance(distance);
}

void Path::ExtendFromStartByInteractionDepth(double interaction_depth,
        std::vector<siren::dataclasses::ParticleType> const & targets,
        std::vector<double> const & total_cross_sections,
        double const & total_decay_length) {
    double distance = GetDistanceFromStartInReverse(interaction_depth, targets, total_cross_sections, total_decay_length);
    ExtendFromStartByDistance(distance);
}

void Path::ShrinkFromEndByInteractionDepth(double interaction_depth,
        std::vector<siren::dataclasses::ParticleType> const & targets,
        std::vector<double> const & total_cross_sections,
        double const & total_decay_length) {
    double distance = GetDistanceFromEndInReverse(interaction_depth, targets, total_cross_sections, total_decay_length);
    ShrinkFromEndByDistance(distance);
}

void Path::ShrinkFromStartByInteractionDepth(double interaction_depth,
        std::vector<siren::dataclasses::ParticleType> const & targets,
        std::vector<double> const & total_cross_sections,
        double const & total_decay_length) {
    double distance = GetDistanceFromStartAlongPath(interaction_depth, targets, total_cross_sections, total_decay_length);
    ShrinkFromStartByDistance(distance);
}


////
// Extend / Shrink To Distance
////
void Path::ExtendFromEndToDistance(double distance) {
    double shift = distance - distance_;
    if(shift > 0) {
        ExtendFromEndByDistance(shift);
    }
}

void Path::ExtendFromStartToDistance(double distance) {
    double shift = distance - distance_;
    if(shift > 0) {
        ExtendFromStartByDistance(shift);
    }
}

void Path::ShrinkFromEndToDistance(double distance) {
    double shift = distance_ - distance;
    if(shift > 0) {
        ShrinkFromEndByDistance(shift);
    }
}

void Path::ShrinkFromStartToDistance(double distance) {
    double shift = distance_ - distance;
    if(shift > 0) {
        ShrinkFromStartByDistance(shift);
    }
}


////
// Extend / Shrink To ColumnDepth
////
void Path::ExtendFromEndToColumnDepth(double column_depth) {
    double shift = column_depth - GetColumnDepthInBounds();
    if(shift > 0) {
        ExtendFromEndByColumnDepth(shift);
    }
}

void Path::ExtendFromStartToColumnDepth(double column_depth) {
    double shift = column_depth - GetColumnDepthInBounds();
    if(shift > 0) {
        ExtendFromStartByColumnDepth(shift);
    }
}

void Path::ShrinkFromEndToColumnDepth(double column_depth) {
    double shift = GetColumnDepthInBounds() - column_depth;
    if(shift > 0) {
        ShrinkFromEndByColumnDepth(shift);
    }
}

void Path::ShrinkFromStartToColumnDepth(double column_depth) {
    double shift = GetColumnDepthInBounds() - column_depth;
    if(shift > 0) {
        ShrinkFromStartByColumnDepth(shift);
    }
}


////
// Extend / Shrink To InteractionDepth
////
void Path::ExtendFromEndToInteractionDepth(double interaction_depth,
        std::vector<siren::dataclasses::ParticleType> const & targets,
        std::vector<double> const & total_cross_sections,
        double const & total_decay_length) {
    double shift = interaction_depth - GetInteractionDepthInBounds(targets, total_cross_sections, total_decay_length);
    if(shift > 0) {
        ExtendFromEndByInteractionDepth(shift, targets, total_cross_sections, total_decay_length);
    }
}

void Path::ExtendFromStartToInteractionDepth(double interaction_depth,
        std::vector<siren::dataclasses::ParticleType> const & targets,
        std::vector<double> const & total_cross_sections,
        double const & total_decay_length) {
    double shift = interaction_depth - GetInteractionDepthInBounds(targets, total_cross_sections, total_decay_length);
    if(shift > 0) {
        ExtendFromStartByInteractionDepth(shift, targets, total_cross_sections, total_decay_length);
    }
}

void Path::ShrinkFromEndToInteractionDepth(double interaction_depth,
        std::vector<siren::dataclasses::ParticleType> const & targets,
        std::vector<double> const & total_cross_sections,
        double const & total_decay_length) {
    double shift = GetInteractionDepthInBounds(targets, total_cross_sections, total_decay_length) - interaction_depth;
    if(shift > 0) {
        ShrinkFromEndByInteractionDepth(shift, targets, total_cross_sections, total_decay_length);
    }
}

void Path::ShrinkFromStartToInteractionDepth(double interaction_depth,
        std::vector<siren::dataclasses::ParticleType> const & targets,
        std::vector<double> const & total_cross_sections,
        double const & total_decay_length) {
    double shift = GetInteractionDepthInBounds(targets, total_cross_sections, total_decay_length) - interaction_depth;
    if(shift > 0) {
        ShrinkFromStartByInteractionDepth(shift, targets, total_cross_sections, total_decay_length);
    }
}


////
// Get ColumnDepth
////
double Path::GetColumnDepthInBounds() {
    EnsureIntersections();
    EnsurePoints();
    RequireBothFinite();
    return detector_model_->GetColumnDepthInCGS(intersections_, first_point_, last_point_);
}


////
// Get InteractionDepth
////
double Path::GetInteractionDepthInBounds(
            std::vector<siren::dataclasses::ParticleType> const & targets,
            std::vector<double> const & total_cross_sections,
            double const & total_decay_length) {
    EnsureIntersections();
    EnsurePoints();
    RequireBothFinite();
    if(first_point_ != last_point_) {
        if(DepthProfile const * profile = GetDepthProfile(targets, total_cross_sections, total_decay_length)) {
            return ProfileDepth(*profile, distance_);
        }
    }
    double interaction_depth = detector_model_->GetInteractionDepthInCGS(intersections_, first_point_, last_point_, targets, total_cross_sections, total_decay_length);
    return interaction_depth;
}


////
// Get ColumnDepth From
////
double Path::GetColumnDepthFromStartInBounds(double distance) {
    if(distance > distance_) {
        distance = distance_;
    } else if(distance <= 0) {
        return 0.0;
    }
    EnsureIntersections();
    EnsurePoints();
    RequireFirstFinite();
    return detector_model_->GetColumnDepthInCGS(intersections_, first_point_, GeometryPosition(first_point_ + direction_ * distance));
}

double Path::GetColumnDepthFromEndInBounds(double distance) {
    if(distance > distance_) {
        distance = distance_;
    } else if(distance <= 0) {
        return 0.0;
    }
    EnsureIntersections();
    EnsurePoints();
    RequireLastFinite();
    return detector_model_->GetColumnDepthInCGS(intersections_, last_point_, GeometryPosition(last_point_ + direction_ * -distance));
}

double Path::GetColumnDepthFromStartAlongPath(double distance) {
    EnsureIntersections();
    EnsurePoints();
    RequireFirstFinite();
    return std::copysign(detector_model_->GetColumnDepthInCGS(intersections_, first_point_, GeometryPosition(first_point_ + direction_ * distance)), distance);
}

double Path::GetColumnDepthFromEndAlongPath(double distance) {
    EnsureIntersections();
    EnsurePoints();
    RequireLastFinite();
    return std::copysign(detector_model_->GetColumnDepthInCGS(intersections_, last_point_, GeometryPosition(last_point_ + direction_ * distance)), distance);
}

double Path::GetColumnDepthFromStartInReverse(double distance) {
    EnsureIntersections();
    EnsurePoints();
    RequireFirstFinite();
    return std::copysign(detector_model_->GetColumnDepthInCGS(intersections_, first_point_, GeometryPosition(first_point_ + direction_ * -distance)), distance);
}

double Path::GetColumnDepthFromEndInReverse(double distance) {
    EnsureIntersections();
    EnsurePoints();
    RequireLastFinite();
    return std::copysign(detector_model_->GetColumnDepthInCGS(intersections_, last_point_, GeometryPosition(last_point_ + direction_ * -distance)), distance);
}



////
// Interaction depth profile
////
Path::DepthProfile const * Path::GetDepthProfile(std::vector<siren::dataclasses::ParticleType> const & targets,
        std::vector<double> const & total_cross_sections, double total_decay_length) {
    // Without targets the depth is distance / decay length, which needs no walk.
    if(targets.empty() or not std::isfinite(distance_)) {
        return nullptr;
    }
    for(unsigned i = 0; i < 2; ++i) {
        DepthProfile const & profile = depth_profiles_[i];
        if(profile.detector_model == detector_model_ and profile.detector_model != nullptr
                and profile.intersections_version == intersections_version_
                and profile.first_point == first_point_ and profile.direction == direction_
                and profile.distance == distance_ and profile.total_decay_length == total_decay_length
                and profile.targets == targets and profile.total_cross_sections == total_cross_sections) {
            last_profile_ = i;
            return profile.segments.empty() ? nullptr : &profile;
        }
    }
    // Rebuild the profile not used last, so the one in use stays valid.
    last_profile_ = 1 - last_profile_;
    DepthProfile & profile = depth_profiles_[last_profile_];

    profile.detector_model = detector_model_;
    profile.intersections_version = intersections_version_;
    profile.first_point = first_point_;
    profile.direction = direction_;
    profile.distance = distance_;
    profile.total_decay_length = total_decay_length;
    profile.targets = targets;
    profile.total_cross_sections = total_cross_sections;
    profile.segments.clear();
    profile.scatter_total = 0.0;

    // The walk needs intersections that run forward along the path.
    if(intersections_.direction * direction_ < 1.0 - 1e-6) {
        return nullptr;
    }
    double offset = (intersections_.position - first_point_) * direction_;
    double depth = 0.0;
    double scatter = 0.0;
    // The arithmetic of each segment is that of DetectorModel::DistanceForInteractionDepthFromPoint,
    // so distances from the profile equal those of the full walk.
    auto callback = [&](std::vector<geometry::Geometry::Intersection>::const_iterator current,
            std::vector<geometry::Geometry::Intersection>::const_iterator next, double last_point) {
        double walk_end = offset + next->distance;
        if(walk_end > 0) {
            double start_point = std::max(std::max(offset + current->distance, 0.0), offset + last_point);
            double end_point = std::min(walk_end, distance_);
            double length = end_point - start_point;
            DetectorSector const & sector = detector_model_->SectorAt(current->hierarchy);
            double composition = 0.0;
            for(unsigned int i = 0; i < targets.size(); ++i) {
                // Product and sum are separate statements, as in the full walk, so both round alike.
                double term = detector_model_->GetMaterials().GetTargetParticleFraction(sector.material_id, targets[i])
                    * total_cross_sections[i];
                composition += term;
            }
            profile.segments.push_back({start_point, end_point, walk_end, depth, scatter, composition, &sector});
            double integral = sector.density->Integral(first_point_ + start_point * direction_, direction_, length);
            integral *= (composition * siren::utilities::Constants::m / siren::utilities::Constants::cm);
            depth += integral;
            scatter += integral;
            if(std::isfinite(total_decay_length)) {
                depth += length / total_decay_length;
            }
        }
        return offset + next->distance >= distance_;
    };
    DetectorModel::SectorLoop(callback, intersections_, false);
    profile.scatter_total = scatter;
    if(not std::isfinite(depth)) {
        profile.segments.clear();
    }
    return profile.segments.empty() ? nullptr : &profile;
}

// Interaction depth from first_point_ to a distance in [0, distance_]. Decay counts
// along the whole distance, as in DetectorModel::GetInteractionDepthInCGS.
double Path::ProfileDepth(DepthProfile const & profile, double distance) const {
    if(distance <= DetectorModel::distance_threshold) {
        return distance / profile.total_decay_length;
    }
    auto const & segments = profile.segments;
    auto segment = std::upper_bound(segments.begin(), segments.end(), distance,
        [](double value, DepthSegment const & s) { return value < s.end; });
    double scatter = profile.scatter_total;
    if(segment != segments.end()) {
        scatter = segment->scatter_before;
        double length = distance - segment->start;
        if(length > 0) {
            double integral = segment->sector->density->Integral(first_point_ + segment->start * direction_, direction_, length);
            scatter += integral * (segment->composition * siren::utilities::Constants::m / siren::utilities::Constants::cm);
        }
    }
    return scatter + distance / profile.total_decay_length;
}

// Distance from first_point_ at which the interaction depth is reached, inverting one
// segment as DetectorModel::DistanceForInteractionDepthFromPoint does; -1 if the depth
// is not reached on the path.
double Path::ProfileDistance(DepthProfile const & profile, double interaction_depth) const {
    auto const & segments = profile.segments;
    // the last segment that starts below the depth
    auto segment = std::lower_bound(segments.begin(), segments.end(), interaction_depth,
        [](DepthSegment const & s, double value) { return s.depth_before < value; });
    if(segment != segments.begin()) {
        --segment;
    }
    double const decay_length = profile.total_decay_length;
    for(; segment != segments.end(); ++segment) {
        // the whole sector, as the full walk inverts it
        double length = segment->walk_end - segment->start;
        double remaining = interaction_depth - segment->depth_before;
        double distance = -1.0;
        if(segment->composition > 0.0) {
            // the remaining depth in g cm^-3 m, which InverseIntegral solves for
            double target = remaining / 100 / segment->composition;
            GeometryPosition start = GeometryPosition(first_point_ + segment->start * direction_);
            if(std::isfinite(decay_length)) {
                double decay_constant = 1.0 / (100.0 * decay_length * segment->composition);
                distance = segment->sector->density->InverseIntegral(start, direction_, decay_constant, target, length);
            } else {
                distance = segment->sector->density->InverseIntegral(start, direction_, target, length);
            }
        } else if(std::isfinite(decay_length)) {
            distance = remaining * decay_length;
            if(distance > length) {
                distance = -1.0;
            }
        }
        if(distance >= 0) {
            return segment->start + distance;
        }
    }
    return -1.0;
}

////
// Get InteractionDepth From
////
double Path::GetInteractionDepthFromStartInBounds(double distance,
            std::vector<siren::dataclasses::ParticleType> const & targets,
            std::vector<double> const & total_cross_sections,
            double const & total_decay_length) {
    if(distance > distance_) {
        distance = distance_;
    } else if(distance <= 0) {
        return 0.0;
    }
    EnsureIntersections();
    EnsurePoints();
    RequireFirstFinite();
    if(DepthProfile const * profile = GetDepthProfile(targets, total_cross_sections, total_decay_length)) {
        return ProfileDepth(*profile, distance);
    }
    return detector_model_->GetInteractionDepthInCGS(intersections_, first_point_, GeometryPosition(first_point_ + direction_ * distance), targets, total_cross_sections, total_decay_length);
}

double Path::GetInteractionDepthFromEndInBounds(double distance,
            std::vector<siren::dataclasses::ParticleType> const & targets,
            std::vector<double> const & total_cross_sections,
            double const & total_decay_length) {
    if(distance > distance_) {
        distance = distance_;
    } else if(distance <= 0) {
        return 0.0;
    }
    EnsureIntersections();
    EnsurePoints();
    RequireLastFinite();
    return detector_model_->GetInteractionDepthInCGS(intersections_, last_point_, GeometryPosition(last_point_ + direction_ * -distance), targets, total_cross_sections, total_decay_length);
}

double Path::GetInteractionDepthFromStartAlongPath(double distance,
            std::vector<siren::dataclasses::ParticleType> const & targets,
            std::vector<double> const & total_cross_sections,
            double const & total_decay_length) {
    EnsureIntersections();
    EnsurePoints();
    RequireFirstFinite();
    if(distance > 0 and distance <= distance_) {
        if(DepthProfile const * profile = GetDepthProfile(targets, total_cross_sections, total_decay_length)) {
            return ProfileDepth(*profile, distance);
        }
    }
    return std::copysign(detector_model_->GetInteractionDepthInCGS(intersections_, first_point_, GeometryPosition(first_point_ + direction_ * distance), targets, total_cross_sections, total_decay_length), distance);
}

double Path::GetInteractionDepthFromEndAlongPath(double distance,
            std::vector<siren::dataclasses::ParticleType> const & targets,
            std::vector<double> const & total_cross_sections,
            double const & total_decay_length) {
    EnsureIntersections();
    EnsurePoints();
    RequireLastFinite();
    return std::copysign(detector_model_->GetInteractionDepthInCGS(intersections_, last_point_, GeometryPosition(last_point_ + direction_ * distance), targets, total_cross_sections, total_decay_length), distance);
}

double Path::GetInteractionDepthFromStartInReverse(double distance,
            std::vector<siren::dataclasses::ParticleType> const & targets,
            std::vector<double> const & total_cross_sections,
            double const & total_decay_length) {
    EnsureIntersections();
    EnsurePoints();
    RequireFirstFinite();
    return std::copysign(detector_model_->GetInteractionDepthInCGS(intersections_, first_point_, GeometryPosition(first_point_ + direction_ * -distance), targets, total_cross_sections, total_decay_length), distance);
}

double Path::GetInteractionDepthFromEndInReverse(double distance,
            std::vector<siren::dataclasses::ParticleType> const & targets,
            std::vector<double> const & total_cross_sections,
            double const & total_decay_length) {
    EnsureIntersections();
    EnsurePoints();
    RequireLastFinite();
    return std::copysign(detector_model_->GetInteractionDepthInCGS(intersections_, last_point_, GeometryPosition(last_point_ + direction_ * -distance), targets, total_cross_sections, total_decay_length), distance);
}


////
// Get Distance From (ColumnDepth)
///
double Path::GetDistanceFromStartInBounds(double column_depth) {
    EnsureIntersections();
    EnsurePoints();
    RequireFirstFinite();
    double distance = detector_model_->DistanceForColumnDepthFromPoint(intersections_, first_point_, direction_, column_depth);
    if(distance > distance_) {
        distance = distance_;
    } else if(column_depth <= 0) {
        return 0.0;
    }
    return distance;
}

double Path::GetDistanceFromEndInBounds(double column_depth) {
    EnsureIntersections();
    EnsurePoints();
    RequireLastFinite();
    double distance = detector_model_->DistanceForColumnDepthFromPoint(intersections_, last_point_, -direction_, column_depth);
    if(distance > distance_) {
        distance = distance_;
    } else if(column_depth <= 0) {
        return 0.0;
    }
    return distance;
}

double Path::GetDistanceFromStartAlongPath(double column_depth) {
    EnsureIntersections();
    EnsurePoints();
    RequireFirstFinite();
    double distance = detector_model_->DistanceForColumnDepthFromPoint(intersections_, first_point_, direction_, column_depth);
    return distance;
}

double Path::GetDistanceFromEndAlongPath(double column_depth) {
    EnsureIntersections();
    EnsurePoints();
    RequireLastFinite();
    double distance = detector_model_->DistanceForColumnDepthFromPoint(intersections_, last_point_, direction_, column_depth);
    return distance;
}

double Path::GetDistanceFromStartInReverse(double column_depth) {
    EnsureIntersections();
    EnsurePoints();
    RequireFirstFinite();
    double distance = detector_model_->DistanceForColumnDepthFromPoint(intersections_, first_point_, -direction_, column_depth);
    return distance;
}

double Path::GetDistanceFromEndInReverse(double column_depth) {
    EnsureIntersections();
    EnsurePoints();
    RequireLastFinite();
    double distance = detector_model_->DistanceForColumnDepthFromPoint(intersections_, last_point_, -direction_, column_depth);
    return distance;
}


////
// Get Distance From (InteractionDepth)
///
double Path::GetDistanceFromStartInBounds(double interaction_depth,
            std::vector<siren::dataclasses::ParticleType> const & targets,
            std::vector<double> const & total_cross_sections,
            double const & total_decay_length) {
    EnsureIntersections();
    EnsurePoints();
    RequireFirstFinite();
    double distance = -1.0;
    if(interaction_depth >= 0) {
        if(DepthProfile const * profile = GetDepthProfile(targets, total_cross_sections, total_decay_length)) {
            distance = ProfileDistance(*profile, interaction_depth);
        }
    }
    if(distance < 0) {
        distance = detector_model_->DistanceForInteractionDepthFromPoint(intersections_, first_point_, direction_, interaction_depth, targets, total_cross_sections, total_decay_length);
    }
    if(distance > distance_) {
        distance = distance_;
    } else if(interaction_depth <= 0) {
        return 0.0;
    }
    return distance;
}

double Path::GetDistanceFromEndInBounds(double interaction_depth,
            std::vector<siren::dataclasses::ParticleType> const & targets,
            std::vector<double> const & total_cross_sections,
            double const & total_decay_length) {
    EnsureIntersections();
    EnsurePoints();
    RequireLastFinite();
    double distance = detector_model_->DistanceForInteractionDepthFromPoint(intersections_, last_point_, -direction_, interaction_depth, targets, total_cross_sections, total_decay_length);
    if(distance > distance_) {
        distance = distance_;
    } else if(interaction_depth <= 0) {
        return 0.0;
    }
    return distance;
}

double Path::GetDistanceFromStartAlongPath(double interaction_depth,
            std::vector<siren::dataclasses::ParticleType> const & targets,
            std::vector<double> const & total_cross_sections,
            double const & total_decay_length) {
    EnsureIntersections();
    EnsurePoints();
    RequireFirstFinite();
    if(interaction_depth >= 0) {
        if(DepthProfile const * profile = GetDepthProfile(targets, total_cross_sections, total_decay_length)) {
            double distance = ProfileDistance(*profile, interaction_depth);
            if(distance >= 0) {
                return distance;
            }
        }
    }
    double distance = detector_model_->DistanceForInteractionDepthFromPoint(intersections_, first_point_, direction_, interaction_depth, targets, total_cross_sections, total_decay_length);
    return distance;
}

double Path::GetDistanceFromEndAlongPath(double interaction_depth,
            std::vector<siren::dataclasses::ParticleType> const & targets,
            std::vector<double> const & total_cross_sections,
            double const & total_decay_length) {
    EnsureIntersections();
    EnsurePoints();
    RequireLastFinite();
    double distance = detector_model_->DistanceForInteractionDepthFromPoint(intersections_, last_point_, direction_, interaction_depth, targets, total_cross_sections, total_decay_length);
    return distance;
}

double Path::GetDistanceFromStartInReverse(double interaction_depth,
            std::vector<siren::dataclasses::ParticleType> const & targets,
            std::vector<double> const & total_cross_sections,
            double const & total_decay_length) {
    EnsureIntersections();
    EnsurePoints();
    RequireFirstFinite();
    double distance = detector_model_->DistanceForInteractionDepthFromPoint(intersections_, first_point_, -direction_, interaction_depth, targets, total_cross_sections, total_decay_length);
    return distance;
}

double Path::GetDistanceFromEndInReverse(double interaction_depth,
            std::vector<siren::dataclasses::ParticleType> const & targets,
            std::vector<double> const & total_cross_sections,
            double const & total_decay_length) {
    EnsureIntersections();
    EnsurePoints();
    RequireLastFinite();
    double distance = detector_model_->DistanceForInteractionDepthFromPoint(intersections_, last_point_, -direction_, interaction_depth, targets, total_cross_sections, total_decay_length);
    return distance;
}


bool Path::IsWithinBounds(GeometryPosition point) {
    UpdatePoints();
    RequireBothFinite();
    if(set_points_) {
        double d0 = siren::math::scalar_product(direction_, first_point_ - point);
        double d1 = siren::math::scalar_product(direction_, last_point_ - point);
        return d0 <= 0 and d1 >= 0;
    } else {
        EnsurePoints();
        return false;
    }
}

double Path::GetDistanceFromStartInBounds(GeometryPosition point) {
    UpdatePoints();
    RequireFirstFinite();
    if(set_points_) {
        double d0 = siren::math::scalar_product(direction_, point - first_point_);
        return std::max(0.0, d0);
    } else {
        EnsurePoints();
        return false;
    }
}

bool Path::IsWithinBounds(DetectorPosition point) {
    UpdatePoints();
    RequireBothFinite();
    if(set_det_points_) {
        double d0 = siren::math::scalar_product(direction_det_, first_point_det_ - point);
        double d1 = siren::math::scalar_product(direction_det_, last_point_det_ - point);
        // Tolerance on the projected distance along the path direction.
        // Allows points that are within 1mm (in projection) of either
        // endpoint to be treated as on-boundary, avoiding rounding errors
        // for very short paths (e.g. sub-mm decay lengths).
        constexpr double kBoundsTolerance = 1e-3; // meters
        if(d0 > 0 && d0 < kBoundsTolerance) d0 = 0;
        if(d1 < 0 && d1 > -kBoundsTolerance) d1 = 0;
        return d0 <= 0 and d1 >= 0;
    } else if(set_points_ and set_detector_model_) {
        return IsWithinBounds(detector_model_->ToGeo(point));
    } else {
        throw(std::runtime_error("Detector points not set!"));
    }
}

double Path::GetDistanceFromStartInBounds(DetectorPosition point) {
    UpdatePoints();
    RequireFirstFinite();
    if(set_det_points_) {
        double d0 = siren::math::scalar_product(direction_det_, point - first_point_det_);
        return std::max(0.0, d0);
    } else if (set_points_ and set_detector_model_) {
        return GetDistanceFromStartInBounds(detector_model_->ToGeo(point));
    } else {
        throw(std::runtime_error("Detector points not set!"));
    }
}

} // namespace detector
} // namespace siren
