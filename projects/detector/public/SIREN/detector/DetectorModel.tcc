#pragma once
#ifndef SIREN_DetectorModel_TCC
#define SIREN_DetectorModel_TCC

#include <numeric>
#include <algorithm>
#include <iostream>
#include <utility>
#include <atomic>
#include <cassert>

#include "SIREN/detector/Coordinates.h"
#include "SIREN/detector/DetectorModel.h"
#include "SIREN/detector/DensityDistribution.h"

namespace siren {
namespace detector {

template<typename Iterator, class>
double DetectorModel::GetMassDensity(geometry::Geometry::IntersectionList const & intersections, GeometryPosition const & p0, Iterator begin, Iterator end) const {
    math::Vector3D direction = p0 - intersections.position;
    if(direction.magnitude() == 0) {
        direction = intersections.direction;
    } else {
        direction.normalize();
    }
    double dot = direction * intersections.direction;
    assert(std::abs(1.0 - std::abs(dot)) < 1e-6);
    double offset = (intersections.position - p0) * direction;

    if(dot < 0) {
        dot = -1;
    } else {
        dot = 1;
    }
    double density = std::numeric_limits<double>::quiet_NaN();

    auto callback =
        [&] (std::vector<geometry::Geometry::Intersection>::const_iterator current_intersection, std::vector<geometry::Geometry::Intersection>::const_iterator intersection, double last_point) {
        // The local integration is bounded on the upper end by the intersection
        double end_point = offset + dot * intersection->distance;
        // whereas the lower end is bounded by the end of the last line segment, and the entry into the sector
        double start_point = std::max(offset + dot * current_intersection->distance, offset + dot * last_point);
        if(start_point <= 0 and end_point >= 0) {
            DetectorSector const & sector = SectorAt(current_intersection->hierarchy);
            density = sector.density->Evaluate(p0);
            std::vector<double> mass_fractions = materials_.GetTargetMassFraction(sector.material_id, begin, end);
            density *= std::accumulate(mass_fractions.begin(), mass_fractions.end(), 0.0);
            return true;
        } else {
            return false;
        }
    };

    SectorLoop(callback, intersections, dot < 0);

    assert(density >= 0);

    return density;
}

template<typename Iterator, class>
double DetectorModel::GetMassDensity(GeometryPosition const & p0, Iterator begin, Iterator end) const {
    math::Vector3D direction(1,0,0); // Any direction will work for determining the sector heirarchy
    geometry::Geometry::IntersectionList intersections = GetIntersections(p0, GeometryDirection(direction));
    return GetMassDensity(intersections, p0, begin, end);
}


template<typename Iterator, class>
std::vector<double> DetectorModel::GetParticleDensity(geometry::Geometry::IntersectionList const & intersections, GeometryPosition const & p0, Iterator begin, Iterator end) const {
    math::Vector3D direction = p0 - intersections.position;
    if(direction.magnitude() == 0) {
        direction = intersections.direction;
    } else {
        direction.normalize();
    }
    double dot = direction * intersections.direction;
    assert(std::abs(1.0 - std::abs(dot)) < 1e-6);
    double offset = (intersections.position - p0) * direction;

    if(dot < 0) {
        dot = -1;
    } else {
        dot = 1;
    }
    double density = std::numeric_limits<double>::quiet_NaN();
    std::vector<double> particle_fractions;

    auto callback =
        [&] (std::vector<geometry::Geometry::Intersection>::const_iterator current_intersection, std::vector<geometry::Geometry::Intersection>::const_iterator intersection, double last_point) {
        // The local integration is bounded on the upper end by the intersection
        double end_point = offset + dot * intersection->distance;
        // whereas the lower end is bounded by the end of the last line segment, and the entry into the sector
        double start_point = std::max(offset + dot * current_intersection->distance, offset + dot * last_point);
        if(start_point <= 0 and end_point >= 0) {
            DetectorSector const & sector = SectorAt(current_intersection->hierarchy);
            density = sector.density->Evaluate(p0);
            particle_fractions = materials_.GetTargetParticleFraction(sector.material_id, begin, end);
            return true;
        } else {
            return false;
        }
    };

    SectorLoop(callback, intersections, dot < 0);

    for(unsigned int i=0; i<particle_fractions.size(); ++i) {
        particle_fractions[i] *= density;
    }

    assert(density >= 0);

    return particle_fractions;
}

template<typename Iterator, typename>
std::vector<double> DetectorModel::GetParticleDensity(GeometryPosition const & p0, Iterator begin, Iterator end) const {
    math::Vector3D direction(1,0,0); // Any direction will work for determining the sector heirarchy
    geometry::Geometry::IntersectionList intersections = GetIntersections(p0, GeometryDirection(direction));
    return GetParticleDensity(intersections, p0, begin, end);
}

template<typename Iterator, class>
double DetectorModel::GetMassDensity(geometry::Geometry::IntersectionList const & intersections, DetectorPosition const & p0, Iterator begin, Iterator end) const {
    return GetMassDensity(intersections, ToGeo(p0), begin, end);
}

template<typename Iterator, class>
double DetectorModel::GetMassDensity(DetectorPosition const & p0, Iterator begin, Iterator end) const {
    return GetMassDensity(ToGeo(p0), begin, end);
}

template<typename Iterator, class>
std::vector<double> DetectorModel::GetParticleDensity(geometry::Geometry::IntersectionList const & intersections, DetectorPosition const & p0, Iterator begin, Iterator end) const {
    return GetParticleDensity(intersections, ToGeo(p0), begin, end);
}

template<typename Iterator, typename>
std::vector<double> DetectorModel::GetParticleDensity(DetectorPosition const & p0, Iterator begin, Iterator end) const {
    return GetParticleDensity(ToGeo(p0), begin, end);
}

template<typename Callback>
void DetectorModel::SectorLoop(Callback const & callback, geometry::Geometry::IntersectionList const & intersections, bool reverse) {
    using Iterator = std::vector<geometry::Geometry::Intersection>::const_iterator;
    // Keep track of the integral progress
    double last_point;

    // Sectors the ray is inside, as (hierarchy, entry) sorted by hierarchy; a few entries, so a vector
    std::vector<std::pair<int, Iterator>> stack;
    stack.reserve(8);
    auto stack_insert = [&](int hierarchy, Iterator entry) {
        auto it = std::lower_bound(stack.begin(), stack.end(), hierarchy, [](std::pair<int, Iterator> const & s, int h) { return s.first < h; });
        if(it == stack.end() || it->first != hierarchy)
            stack.insert(it, {hierarchy, entry});
    };

    // Keep track of the entry point to the relevant sector
    Iterator current_intersection = intersections.intersections.begin();

    if(current_intersection == intersections.intersections.end()) {
        return;
    }

    int start_index;
    int end_index;
    int increment;
    if(reverse) {
        end_index = -1;
        start_index = std::max(int(intersections.intersections.size()-2), int(end_index));
        increment = -1;
        current_intersection = intersections.intersections.begin() + start_index + 1;
    } else {
        end_index = intersections.intersections.size();
        start_index = std::min(int(1), int(end_index));
        increment = 1;
        current_intersection = intersections.intersections.begin() + start_index - 1;
    }

    last_point = current_intersection->distance;

    // Integration only begins once we are inside a sector
    stack_insert(current_intersection->hierarchy, current_intersection);

    for(int i=start_index; i!=end_index; i += increment) {
        // The transition point into the next sector
        Iterator intersection = intersections.intersections.begin() + i;
        if(intersection == intersections.intersections.end())
            throw(std::runtime_error("Reached end of intersections! Should never reach this point!"));
        if(intersection->entering ^ reverse) {
            // Entering a sector means it is added to the stack
            stack_insert(intersection->hierarchy, intersection);
            // A sector transition only occurs if the intersection is with a sector of larger hierarchy
            if(intersection->hierarchy > current_intersection->hierarchy) {
                bool done = callback(current_intersection, intersection, last_point);
                last_point = intersection->distance;
                if(done) {
                    break;
                }
                current_intersection = intersection;
            }
        }
        else {
            if(intersection->hierarchy <= current_intersection->hierarchy) {
                // Exiting a sector means we remove it from the stack
                auto exited = std::lower_bound(stack.begin(), stack.end(), intersection->hierarchy, [](std::pair<int, Iterator> const & s, int h) { return s.first < h; });
                if(exited != stack.end() && exited->first == intersection->hierarchy)
                    stack.erase(exited);
                // If the intersection boundary is from the same hierarchy, we perform the integral
                if(intersection->hierarchy == current_intersection->hierarchy) {
                    bool done = callback(current_intersection, intersection, last_point);
                    last_point = intersection->distance;
                    if(done) {
                        break;
                    }
                    if(stack.size() > 0) {
                        // Exiting the current sector means we need to move one level down and grab the entry to that sector
                        auto lb = std::lower_bound(stack.begin(), stack.end(), intersection->hierarchy, [](std::pair<int, Iterator> const & s, int h) { return s.first < h; });
                        assert(lb != stack.begin());
                        current_intersection = (--lb)->second;
                    } else {
                        // An empty stack means we have no intersections left to work with
                        break;
                    }
                }
                // If the intersection boundary is from a lower hierarchy,
                // then we can wait to perform the integration,
                // since this intersection does not represent a physical transition to a different sector
            }
            else {
                // We have exited a hierarchy we never entered!
                // Skip this exit intersection and warn
                // This is likely an issue with the geometry intersection calculation
                static std::atomic<bool> parity_warning_issued{false};
                if(!parity_warning_issued.exchange(true)) {
                    std::cerr << "SIREN DetectorModel::SectorLoop: ignoring an exit intersection for hierarchy "
                              << intersection->hierarchy << " with no matching entry "
                              << "(geometry seam artifact); further occurrences are silent." << std::endl;
                }
            }
        }
    }
}

} // namespace detector
} // namespace siren

#endif
