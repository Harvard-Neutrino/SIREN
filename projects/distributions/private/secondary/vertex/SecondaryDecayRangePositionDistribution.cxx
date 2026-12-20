#include "SIREN/distributions/secondary/vertex/SecondaryDecayRangePositionDistribution.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <tuple>
#include <typeinfo>
#include <utility>
#include <vector>

#include "SIREN/dataclasses/InteractionSignature.h"
#include "SIREN/dataclasses/Particle.h"
#include "SIREN/detector/ConstantDensityDistribution.h"
#include "SIREN/detector/Coordinates.h"
#include "SIREN/detector/DetectorModel.h"
#include "SIREN/detector/Path.h"
#include "SIREN/geometry/Geometry.h"
#include "SIREN/interactions/CrossSection.h"
#include "SIREN/interactions/InteractionCollection.h"
#include "SIREN/utilities/Constants.h"
#include "SIREN/utilities/Errors.h"
#include "SIREN/utilities/Random.h"

namespace siren {
namespace distributions {

using detector::DetectorDirection;
using detector::DetectorPosition;
using siren::math::Vector3D;

namespace {

constexpr double negative_infinity = -std::numeric_limits<double>::infinity();

// Distances along a ray, in m, where it is inside the fiducial volume.
struct Interval {
    double lower;
    double upper;
};

// Total cross section per target (cm^2) and total decay length (m) of a particle.
struct TransportParameters {
    std::vector<siren::dataclasses::ParticleType> targets;
    std::vector<double> total_cross_sections;
    double total_decay_length = std::numeric_limits<double>::infinity();
};

double LogOneMinusExpNegative(double depth) {
    if(!(depth > 0.0)) {
        return -std::numeric_limits<double>::infinity();
    }
    if(depth < std::log(2.0)) {
        return std::log(-std::expm1(-depth));
    }
    return std::log1p(-std::exp(-depth));
}

double LogAddExp(double left, double right) {
    if(left == -std::numeric_limits<double>::infinity()) {
        return right;
    }
    if(right == -std::numeric_limits<double>::infinity()) {
        return left;
    }
    double high = std::max(left, right);
    double low = std::min(left, right);
    return high + std::log1p(std::exp(low - high));
}

// log of (exp(x) - 1) / x, the integral of exp(x v) over v in [0, 1]; finite for any x.
double LogExpm1OverX(double x) {
    if(std::abs(x) < 1e-8) return 0.5 * x;
    if(x > 0.0) return x + std::log(-std::expm1(-x) / x);
    return std::log(std::expm1(x) / x);
}

std::vector<Interval> FiducialIntervals(
    std::shared_ptr<siren::geometry::Geometry> const & fiducial_volume,
    siren::math::Vector3D const & origin,
    siren::math::Vector3D const & direction,
    double max_length) {
    std::vector<Interval> intervals;
    if(!fiducial_volume || !(max_length > 0.0)) {
        return intervals;
    }

    auto intersections = fiducial_volume->Intersections(origin, direction);
    std::sort(intersections.begin(), intersections.end(),
        [](auto const & left, auto const & right) {
            return left.distance < right.distance;
        });

    bool active = fiducial_volume->IsInside(origin, direction);
    double lower = 0.0;
    constexpr double distance_tolerance = 1e-9;

    for(auto const & intersection : intersections) {
        double distance = intersection.distance;
        if(distance <= distance_tolerance) {
            continue;
        }
        if(distance >= max_length) {
            break;
        }

        if(intersection.entering) {
            if(!active) {
                lower = distance;
                active = true;
            }
        } else if(active) {
            if(distance > lower) {
                intervals.push_back({lower, distance});
            }
            active = false;
        }
    }

    if(active && std::isfinite(max_length) && max_length > lower) {
        intervals.push_back({lower, max_length});
    }
    return intervals;
}

TransportParameters MakeTransportParameters(
    std::shared_ptr<siren::detector::DetectorModel const> const & detector_model,
    std::shared_ptr<siren::interactions::InteractionCollection const> const & interactions,
    siren::dataclasses::InteractionRecord const & record) {
    TransportParameters result;
    if(!interactions) {
        return result;
    }

    result.targets.assign(
        interactions->TargetTypes().begin(), interactions->TargetTypes().end());
    result.total_cross_sections.assign(result.targets.size(), 0.0);
    result.total_decay_length = interactions->TotalDecayLengthAllFinalStates(record);

    siren::dataclasses::InteractionRecord target_record = record;
    for(std::size_t i = 0; i < result.targets.size(); ++i) {
        auto target = result.targets[i];
        target_record.signature.target_type = target;
        target_record.target_mass = detector_model->GetTargetMass(target);
        for(auto const & cross_section : interactions->GetCrossSectionsForTarget(target)) {
            double value = cross_section->TotalCrossSectionAllFinalStates(target_record);
            if(std::isfinite(value) && value > 0.0) {
                result.total_cross_sections[i] += value;
            }
        }
    }
    return result;
}

siren::dataclasses::InteractionRecord MakeDaughterRecord(
    siren::dataclasses::InteractionRecord const & parent_record,
    std::shared_ptr<siren::interactions::InteractionCollection> const & daughter_interactions,
    double daughter_mass,
    double daughter_momentum_fraction,
    siren::math::Vector3D const & direction) {
    siren::dataclasses::InteractionRecord daughter_record;
    daughter_record.signature.primary_type = daughter_interactions->GetPrimaryType();
    daughter_record.primary_initial_position = parent_record.primary_initial_position;
    daughter_record.interaction_vertex = parent_record.primary_initial_position;
    daughter_record.primary_mass = daughter_mass;
    daughter_record.primary_helicity = parent_record.primary_helicity;

    // A fraction of the largest daughter momentum, sqrt(E_p^2 - m_d^2).
    double parent_energy = parent_record.primary_momentum[0];
    double momentum = daughter_momentum_fraction * std::sqrt(std::max(
        0.0, parent_energy * parent_energy - daughter_mass * daughter_mass));
    double daughter_energy = std::sqrt(momentum * momentum + daughter_mass * daughter_mass);
    daughter_record.primary_momentum = {
        daughter_energy,
        momentum * direction.GetX(),
        momentum * direction.GetY(),
        momentum * direction.GetZ()};
    return daughter_record;
}

// Interaction depth along a path from its first point. One walk over the sectors
// keeps the depth at each sector boundary; inside a sector it is the density
// integral from the boundary, linear in distance for a constant density.
class RayDepth {
    struct Segment {
        double start;       // m from the path start
        double end;
        double before;      // depth at start
        double after;       // depth at end
        double composition; // sum over targets of particle fraction times cross section
        bool constant;
        std::shared_ptr<const detector::DensityDistribution> density;
    };
    detector::Path & path_;
    TransportParameters const & transport_;
    std::vector<Segment> segments_;
    bool walked_ = false;   // false if the sector walk did not apply; the path is asked instead

public:
    RayDepth(detector::Path & path, TransportParameters const & transport)
        : path_(path), transport_(transport) {
        auto const & hits = path_.GetIntersections();
        auto const & direction = path_.GetGeoDirection();
        auto const & first = path_.GetGeoFirstPoint();
        if(hits.direction * direction <= 0.0) {
            return;
        }
        double offset = (hits.position - first) * direction;
        double length = path_.GetDistance();
        double depth = 0.0;
        auto model = path_.GetDetectorModel();
        model->SectorLoop([&](auto current, auto next, double previous) {
            if(offset + next->distance <= 0.0) {
                return false;
            }
            double start = std::max({0.0, offset + current->distance, offset + previous});
            double end = std::min(length, offset + next->distance);
            if(start >= length) {
                return true;
            }
            auto sector = model->GetSector(current->hierarchy);
            double composition = 0.0;
            for(std::size_t i = 0; i < transport.targets.size(); ++i) {
                composition += model->GetMaterials().GetTargetParticleFraction(
                    sector.material_id, transport.targets[i]) * transport.total_cross_sections[i];
            }
            // depth = (m/cm) composition * integral of the mass density + length / decay length
            double increment = utilities::Constants::m / utilities::Constants::cm * composition
                * sector.density->Integral(first + start * direction, direction, end - start)
                + (end - start) / transport.total_decay_length;
            bool constant = typeid(*sector.density) == typeid(detector::ConstantDensityDistribution);
            segments_.push_back({start, end, depth, depth + increment, composition, constant, sector.density});
            depth += increment;
            return end >= length;
        }, hits);
        walked_ = std::isfinite(depth) && !segments_.empty();
    }

    double Total() {
        if(!walked_) {
            return path_.GetInteractionDepthInBounds(transport_.targets,
                transport_.total_cross_sections, transport_.total_decay_length);
        }
        return segments_.back().after;
    }

    double Depth(double distance) {
        if(!walked_) {
            return path_.GetInteractionDepthFromStartInBounds(distance, transport_.targets,
                transport_.total_cross_sections, transport_.total_decay_length);
        }
        auto segment = std::lower_bound(segments_.begin(), segments_.end(), distance,
            [](Segment const & s, double value) { return s.end < value; });
        if(segment == segments_.end()) return segments_.back().after;
        if(distance <= segment->start) return segment->before;
        double length = distance - segment->start;
        if(segment->constant) {
            return segment->before + (segment->after - segment->before) * length / (segment->end - segment->start);
        }
        auto const & direction = path_.GetGeoDirection();
        return segment->before + utilities::Constants::m / utilities::Constants::cm * segment->composition
            * segment->density->Integral(path_.GetGeoFirstPoint() + segment->start * direction, direction, length)
            + length / transport_.total_decay_length;
    }

    double Distance(double depth) {
        if(walked_) {
            auto segment = std::lower_bound(segments_.begin(), segments_.end(), depth,
                [](Segment const & s, double value) { return s.after < value; });
            if(segment != segments_.end() && segment->constant && segment->after > segment->before) {
                double fraction = (depth - segment->before) / (segment->after - segment->before);
                return segment->start + (segment->end - segment->start) * std::clamp(fraction, 0.0, 1.0);
            }
        }
        return path_.GetDistanceFromStartInBounds(depth, transport_.targets,
            transport_.total_cross_sections, transport_.total_decay_length);
    }
};

// One piece of the interpolated proposal between neighbouring points, in parent depth.
struct Piece {
    double depth;          // t_k
    double width;          // t_(k+1) - t_k, positive
    double log_p;          // log P at t_k
    double log_p_change;   // log P(t_(k+1)) - log P(t_k)
    double log_mass;       // log of the integral of exp(-t) P_K(t) over the piece
};

// The part of the parent ray inside the detector, in m from the parent initial position.
std::pair<double, double> Support(
    std::shared_ptr<siren::detector::DetectorModel const> const & detector_model,
    Vector3D const & origin, Vector3D const & direction, double max_length) {
    detector::Path ray(detector_model, DetectorPosition(origin), DetectorDirection(direction), max_length);
    ray.ClipToOuterBounds();
    double lower = std::max(0.0, (ray.GetFirstPoint().get() - origin) * direction);
    double upper = std::min(max_length, (ray.GetLastPoint().get() - origin) * direction);
    return {lower, upper};
}

} // namespace

// The density on one parent ray. Distances s are in m from the parent initial
// position; depths t are parent interaction depths from the support start.
struct SecondaryDecayRangePositionDistribution::DensityContext {
    Vector3D origin;
    Vector3D direction;
    double support_lower = 0.0;
    double support_upper = 0.0;
    std::shared_ptr<detector::Path> path;
    TransportParameters parent_transport;
    std::shared_ptr<RayDepth> parent_depth;
    double total_depth = 0.0;
    std::vector<Piece> pieces;
    double log_proposal_normalization = negative_infinity;   // log N_P
    double log_physical_normalization = negative_infinity;   // log(1 - exp(-T))
    double log_proposal_share = negative_infinity;           // log(1 - eps)
    double log_physical_share = 0.0;                         // log eps

    bool HasSupport() const { return total_depth > 0.0 && std::isfinite(total_depth); }

    // log of the density per unit parent depth:
    // -t + log[(1 - eps) P_K(t) / N_P + eps / (1 - exp(-T))]
    double LogDensityPerDepth(double depth) const {
        double log_proposal = negative_infinity;
        if(!pieces.empty() && std::isfinite(log_proposal_normalization)) {
            auto piece = std::lower_bound(pieces.begin(), pieces.end(), depth,
                [](Piece const & p, double value) { return p.depth + p.width < value; });
            if(piece == pieces.end()) --piece;
            double fraction = std::clamp((depth - piece->depth) / piece->width, 0.0, 1.0);
            log_proposal = log_proposal_share + piece->log_p + piece->log_p_change * fraction
                - log_proposal_normalization;
        }
        return -depth + LogAddExp(log_proposal, log_physical_share - log_physical_normalization);
    }
};

SecondaryDecayRangePositionDistribution::
SecondaryDecayRangePositionDistribution() = default;

SecondaryDecayRangePositionDistribution::
SecondaryDecayRangePositionDistribution(
    std::shared_ptr<siren::geometry::Geometry> fiducial_volume,
    std::shared_ptr<siren::interactions::InteractionCollection> daughter_interactions,
    double daughter_mass,
    double daughter_momentum_fraction,
    double max_length,
    double daughter_angle_scale,
    double physical_share)
    : fiducial_volume_(std::move(fiducial_volume)),
      daughter_interactions_(std::move(daughter_interactions)),
      daughter_mass_(daughter_mass),
      daughter_momentum_fraction_(daughter_momentum_fraction),
      max_length_(max_length),
      daughter_angle_scale_(daughter_angle_scale),
      physical_share_(physical_share) {
    CheckSettings();

    // Center and second moments of the fiducial volume from the cells of a 64^3 grid
    // over its bounding box whose centers are inside it; each cell adds h^2 / 12 per axis.
    auto box = fiducial_volume_->GetWorldBoundingBox();
    std::array<double, 3> low{box.min_corner.GetX(), box.min_corner.GetY(), box.min_corner.GetZ()};
    std::array<double, 3> high{box.max_corner.GetX(), box.max_corner.GetY(), box.max_corner.GetZ()};
    constexpr int cells = 64;
    std::array<double, 3> cell{};
    std::array<double, 3> middle{};
    for(int a = 0; a < 3; ++a) {
        if(!std::isfinite(low[a]) || !std::isfinite(high[a]) || !(high[a] >= low[a])) {
            throw siren::utilities::ConfigurationError(
                "SecondaryDecayRangePositionDistribution: fiducial_volume has no finite bounding box");
        }
        cell[a] = (high[a] - low[a]) / cells;
        middle[a] = 0.5 * (low[a] + high[a]);
    }
    double count = 0.0;
    std::array<double, 3> sum{};
    std::array<double, 9> sum_squares{};
    for(int i = 0; i < cells; ++i) {
        for(int j = 0; j < cells; ++j) {
            for(int k = 0; k < cells; ++k) {
                std::array<double, 3> point{low[0] + (i + 0.5) * cell[0],
                    low[1] + (j + 0.5) * cell[1], low[2] + (k + 0.5) * cell[2]};
                if(!fiducial_volume_->IsInside(Vector3D(point), Vector3D(0.0, 0.0, 1.0))) continue;
                count += 1.0;
                for(int a = 0; a < 3; ++a) {
                    double x = point[a] - middle[a];
                    sum[a] += x;
                    for(int b = 0; b < 3; ++b) sum_squares[3 * a + b] += x * (point[b] - middle[b]);
                }
            }
        }
    }
    if(count == 0.0) {
        throw siren::utilities::ConfigurationError(
            "SecondaryDecayRangePositionDistribution: no cell center of a 64^3 grid over the "
            "bounding box of fiducial_volume is inside it");
    }
    for(int a = 0; a < 3; ++a) {
        fiducial_center_[a] = middle[a] + sum[a] / count;
        for(int b = 0; b < 3; ++b) {
            fiducial_moments_[3 * a + b] = sum_squares[3 * a + b] / count
                - (sum[a] / count) * (sum[b] / count) + (a == b ? cell[a] * cell[a] / 12.0 : 0.0);
        }
    }
}

SecondaryDecayRangePositionDistribution::
SecondaryDecayRangePositionDistribution(
    std::shared_ptr<siren::geometry::Geometry> fiducial_volume,
    std::shared_ptr<siren::interactions::InteractionCollection> daughter_interactions,
    double daughter_mass, double daughter_momentum_fraction, double max_length,
    double daughter_angle_scale, double physical_share,
    std::array<double, 3> const & fiducial_center,
    std::array<double, 9> const & fiducial_moments)
    : fiducial_volume_(std::move(fiducial_volume)),
      daughter_interactions_(std::move(daughter_interactions)),
      daughter_mass_(daughter_mass),
      daughter_momentum_fraction_(daughter_momentum_fraction),
      max_length_(max_length),
      daughter_angle_scale_(daughter_angle_scale),
      physical_share_(physical_share),
      fiducial_center_(fiducial_center),
      fiducial_moments_(fiducial_moments) {
    CheckSettings();
}

void SecondaryDecayRangePositionDistribution::CheckSettings() const {
    using siren::utilities::ConfigurationError;
    char const * name = "SecondaryDecayRangePositionDistribution: ";
    auto text = [name](char const * what, double value) {
        std::ostringstream out;
        out << name << what << value;
        return out.str();
    };
    if(!fiducial_volume_) {
        throw ConfigurationError(std::string(name) + "fiducial_volume is null");
    }
    if(!daughter_interactions_) {
        throw ConfigurationError(std::string(name) + "daughter_interactions is null");
    }
    if(!(daughter_mass_ > 0.0) || !std::isfinite(daughter_mass_)) {
        throw ConfigurationError(text("daughter_mass in GeV must be finite and positive, got ", daughter_mass_));
    }
    if(!(daughter_momentum_fraction_ > 0.0) || !(daughter_momentum_fraction_ <= 1.0)) {
        throw ConfigurationError(text("daughter_momentum_fraction must be in (0, 1], got ", daughter_momentum_fraction_));
    }
    if(!(max_length_ > 0.0)) {
        throw ConfigurationError(text("max_length in m must be positive, got ", max_length_));
    }
    if(!(daughter_angle_scale_ > 0.0) || !std::isfinite(daughter_angle_scale_)) {
        throw ConfigurationError(text("daughter_angle_scale must be finite and positive, got ", daughter_angle_scale_));
    }
    if(!(physical_share_ > 0.0) || !(physical_share_ <= 1.0)) {
        throw ConfigurationError(text("physical_share must be in (0, 1], got ", physical_share_));
    }
}

std::shared_ptr<SecondaryDecayRangePositionDistribution::DensityContext>
SecondaryDecayRangePositionDistribution::BuildDensityContext(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record) const {
    auto context = std::make_shared<DensityContext>();
    context->log_proposal_share = std::log1p(-physical_share_);
    context->log_physical_share = std::log(physical_share_);

    // 1. The parent ray. A parent at or below the daughter mass gives no density.
    Vector3D const origin(record.primary_initial_position);
    Vector3D direction(record.primary_momentum[1], record.primary_momentum[2], record.primary_momentum[3]);
    double const parent_energy = record.primary_momentum[0];
    if(!detector_model || !interactions || direction.magnitude() == 0.0 || !(parent_energy > daughter_mass_)) {
        return context;
    }
    direction.normalize();
    context->origin = origin;
    context->direction = direction;

    // 2. Support: the ray inside the detector, up to max_length.
    std::tie(context->support_lower, context->support_upper) =
        Support(detector_model, origin, direction, max_length_);
    double const lower = context->support_lower;
    double const upper = context->support_upper;
    if(!(upper > lower)) {
        return context;
    }
    context->path = std::make_shared<detector::Path>(detector_model,
        DetectorPosition(origin + lower * direction), DetectorPosition(origin + upper * direction));
    context->path->EnsureIntersections();

    // 3. Parent depth t(s) from the support start, and its total T.
    context->parent_transport = MakeTransportParameters(detector_model, interactions, record);
    context->parent_depth = std::make_shared<RayDepth>(*context->path, context->parent_transport);
    context->total_depth = context->parent_depth->Total();
    if(!context->HasSupport()) {
        return context;
    }
    context->log_physical_normalization = LogOneMinusExpNegative(context->total_depth);

    // 4. The daughter: momentum p_d = f sqrt(E_p^2 - m_d^2), angular width theta, transport.
    auto daughter_record = MakeDaughterRecord(record, daughter_interactions_, daughter_mass_,
        daughter_momentum_fraction_, direction);
    TransportParameters daughter = MakeTransportParameters(detector_model, daughter_interactions_, daughter_record);
    double const daughter_momentum = daughter_momentum_fraction_
        * std::sqrt(parent_energy * parent_energy - daughter_mass_ * daughter_mass_);
    // Above about 86 degrees the daughter is close to isotropic, so theta stops there.
    double const theta = std::min(1.5, daughter_angle_scale_ * std::atan2(daughter_mass_, daughter_momentum));
    double const tan2 = std::tan(theta) * std::tan(theta);
    double const decay_length = daughter.total_decay_length;
    bool const decay_only = daughter.targets.empty();
    std::shared_ptr<RayDepth> daughter_depth;
    if(!decay_only) {
        daughter_depth = std::make_shared<RayDepth>(*context->path, daughter);
    }
    // daughter depth along the parent ray from the support start
    auto daughter_depth_on_ray = [&](double s) {
        return decay_only ? (s - lower) / decay_length : daughter_depth->Depth(s - lower);
    };

    // 5. The volume seen from the ray: center C, moments S, transverse variance
    // sigma_V^2 = (tr S - u.S.u) / 2, distance s_c of closest approach, impact parameter b.
    Vector3D const center(fiducial_center_);
    auto moment = [this](Vector3D const & a, Vector3D const & b) {
        std::array<double, 3> x{a.GetX(), a.GetY(), a.GetZ()};
        std::array<double, 3> y{b.GetX(), b.GetY(), b.GetZ()};
        double value = 0.0;
        for(int i = 0; i < 3; ++i) for(int j = 0; j < 3; ++j) value += x[i] * fiducial_moments_[3 * i + j] * y[j];
        return value;
    };
    double const trace = fiducial_moments_[0] + fiducial_moments_[4] + fiducial_moments_[8];
    double const sigma_v2 = 0.5 * (trace - moment(direction, direction));
    Vector3D const to_center = center - origin;
    double const closest = to_center * direction;
    double const b2 = std::max(0.0, to_center * to_center - closest * closest);
    std::vector<Interval> intervals;
    for(auto const & interval : FiducialIntervals(fiducial_volume_, origin, direction, max_length_)) {
        double a = std::max(interval.lower, lower);
        double b = std::min(interval.upper, upper);
        if(b > a) intervals.push_back({a, b});
    }
    std::vector<std::pair<double, double>> interval_depths;   // daughter depth at each interval edge
    for(auto const & interval : intervals) {
        interval_depths.push_back({daughter_depth_on_ray(interval.lower), daughter_depth_on_ray(interval.upper)});
    }

    // 6. Points: support ends, sector boundaries, fiducial edges, closest approach, and
    // s_c -/+ l 2^(j/2) for j = -2..16, with l = sqrt(tr S) the rms radius of the volume.
    std::vector<double> points{lower, upper};
    auto add = [&](double s) { if(s > lower && s < upper && std::isfinite(s)) points.push_back(s); };
    auto const & hits = context->path->GetIntersections();
    double const hit_offset = (hits.position - context->path->GetGeoFirstPoint()) * context->path->GetGeoDirection();
    for(auto const & hit : hits.intersections) add(lower + hit_offset + hit.distance);
    for(auto const & interval : intervals) { add(interval.lower); add(interval.upper); }
    add(closest);
    for(int j = -2; j <= 16; ++j) {
        double step = std::sqrt(trace) * std::exp2(0.5 * j);
        add(closest - step);
        add(closest + step);
    }
    std::sort(points.begin(), points.end());
    double const tolerance = 1e-12 * std::max(1.0, upper - lower);
    points.erase(std::unique(points.begin(), points.end(),
        [tolerance](double a, double b) { return std::abs(a - b) <= tolerance; }), points.end());

    // 7. At each point, the parent depth and log P = log A + log D.
    std::vector<double> point_depth(points.size());
    std::vector<double> point_log_p(points.size());
    for(std::size_t k = 0; k < points.size(); ++k) {
        double const s = points[k];
        Vector3D const vertex = origin + s * direction;
        Vector3D const line = center - vertex;
        double const d = line.magnitude();
        double const w2 = sigma_v2 + d * d * tan2;
        double const log_c = std::log(sigma_v2 / w2);
        double const log_one_minus_c = std::log(d * d * tan2 / w2);
        // P_2: reach a fiducial interval ahead on the parent ray, then decay or interact in it
        double const vertex_daughter_depth = daughter_depth_on_ray(s);
        double log_p2 = negative_infinity;
        for(std::size_t i = 0; i < intervals.size(); ++i) {
            if(!(intervals[i].upper > s)) continue;
            double entry = intervals[i].lower > s ? interval_depths[i].first : vertex_daughter_depth;
            log_p2 = LogAddExp(log_p2, -(entry - vertex_daughter_depth)
                + LogOneMinusExpNegative(interval_depths[i].second - entry));
        }
        // D_line: reach the sphere of radius r = sqrt(3 n.S.n) about C, then decay or interact in it
        Vector3D const n = d > 0.0 ? line / d : direction;
        double const r = std::sqrt(3.0 * moment(n, n));
        double const reach = std::max(0.0, d - r);
        double reach_depth = reach / decay_length;
        double inside_depth = (d + r - reach) / decay_length;
        if(!decay_only) {
            detector::Path to_center_path(detector_model, DetectorPosition(vertex), DetectorDirection(n), d + r);
            reach_depth = to_center_path.GetInteractionDepthFromStartInBounds(
                reach, daughter.targets, daughter.total_cross_sections, decay_length);
            inside_depth = to_center_path.GetInteractionDepthFromStartInBounds(
                d + r, daughter.targets, daughter.total_cross_sections, decay_length) - reach_depth;
        }
        double const log_line = -reach_depth + LogOneMinusExpNegative(inside_depth);
        // log A = log c - b^2 / (2 w^2);  log D = log[c P_2 + (1 - c) D_line]
        double const log_a = log_c - b2 / (2.0 * w2);
        double const log_d = LogAddExp(log_c + log_p2, log_one_minus_c + log_line);
        point_log_p[k] = log_a + log_d;
        point_depth[k] = context->parent_depth->Depth(s - lower);
    }
    // P = 0 everywhere only for a daughter that neither decays nor interacts: then the density is the physical one.
    double const log_p_max = *std::max_element(point_log_p.begin(), point_log_p.end());
    if(!std::isfinite(log_p_max)) {
        context->log_physical_share = 0.0;
        return context;
    }
    // Points far below the largest are raised to exp(-700) of it, so every slope is finite.
    for(double & log_p : point_log_p) log_p = std::max(log_p, log_p_max - 700.0);

    // 8. Pieces: log P linear in t between points. The mass of a piece is
    // exp(log P_k - t_k) h (exp(x) - 1) / x, with h its width and x = Delta log P - h.
    for(std::size_t k = 0; k + 1 < points.size(); ++k) {
        double const width = point_depth[k + 1] - point_depth[k];
        if(!(width > 0.0)) continue;
        double const change = point_log_p[k + 1] - point_log_p[k];
        double const log_mass = point_log_p[k] - point_depth[k] + std::log(width) + LogExpm1OverX(change - width);
        context->pieces.push_back({point_depth[k], width, point_log_p[k], change, log_mass});
        context->log_proposal_normalization = LogAddExp(context->log_proposal_normalization, log_mass);
    }
    return context;
}

void SecondaryDecayRangePositionDistribution::SampleVertex(
    std::shared_ptr<siren::utilities::SIREN_random> rand,
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::SecondaryDistributionRecord & record) const {
    double parent_energy = record.record.primary_momentum[0];
    if(!(parent_energy > daughter_mass_)) {
        std::ostringstream message;
        message << "The parent energy " << parent_energy
                << " GeV does not exceed the daughter mass " << daughter_mass_
                << " GeV, so the daughter cannot be produced";
        throw siren::utilities::InjectionFailure(
            siren::utilities::FailureReason::KinematicallyForbidden, message.str());
    }
    auto context = BuildDensityContext(detector_model, interactions, record.record);
    if(!context->HasSupport()) {
        throw siren::utilities::InjectionFailure(
            siren::utilities::FailureReason::NoTargetsOnPath,
            "The parent ray has no interaction depth in the detector");
    }

    double depth;
    bool const physical = context->pieces.empty() || rand->Uniform() < physical_share_;
    if(physical) {
        // t from exp(-t) on [0, T]
        depth = -std::log1p(rand->Uniform() * std::expm1(-context->total_depth));
    } else {
        // a piece by its mass, then t from exp(x v) on the piece, v in [0, 1], x = Delta log P - h
        double draw = rand->Uniform();
        double cumulative = 0.0;
        Piece const * piece = &context->pieces.back();
        for(auto const & candidate : context->pieces) {
            cumulative += std::exp(candidate.log_mass - context->log_proposal_normalization);
            if(draw <= cumulative) {
                piece = &candidate;
                break;
            }
        }
        double const v = rand->Uniform();
        double const x = piece->log_p_change - piece->width;
        double fraction = v;
        if(x > 1e-8) {
            fraction = 1.0 + std::log(v + (1.0 - v) * std::exp(-x)) / x;
        } else if(x < -1e-8) {
            fraction = std::log1p(v * std::expm1(x)) / x;
        }
        depth = piece->depth + piece->width * std::clamp(fraction, 0.0, 1.0);
    }
    record.SetLength(context->support_lower + context->parent_depth->Distance(depth));
}

double SecondaryDecayRangePositionDistribution::GenerationProbability(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record) const {
    auto context = BuildDensityContext(detector_model, interactions, record);
    if(!context->HasSupport()) {
        return 0.0;
    }

    Vector3D vertex(record.interaction_vertex);
    Vector3D displacement = vertex - context->origin;
    double distance = displacement * context->direction;
    Vector3D transverse = displacement - distance * context->direction;
    if(transverse.magnitude() > 1e-6
       || distance < context->support_lower
       || distance > context->support_upper) {
        return 0.0;
    }

    // q = kappa exp(log density per depth)
    double depth = context->parent_depth->Depth(distance - context->support_lower);
    double parent_density = detector_model->GetInteractionDensity(
        context->path->GetIntersections(), DetectorPosition(vertex),
        context->parent_transport.targets,
        context->parent_transport.total_cross_sections,
        context->parent_transport.total_decay_length);
    if(!(parent_density > 0.0) || !std::isfinite(parent_density) || !std::isfinite(depth)) {
        return 0.0;
    }
    return parent_density * std::exp(context->LogDensityPerDepth(depth));
}

std::string SecondaryDecayRangePositionDistribution::Name() const {
    return "SecondaryDecayRangePositionDistribution";
}

std::shared_ptr<SecondaryInjectionDistribution>
SecondaryDecayRangePositionDistribution::clone() const {
    return std::make_shared<SecondaryDecayRangePositionDistribution>(*this);
}

std::tuple<siren::math::Vector3D, siren::math::Vector3D>
SecondaryDecayRangePositionDistribution::InjectionBounds(
    std::shared_ptr<siren::detector::DetectorModel const> detector_model,
    std::shared_ptr<siren::interactions::InteractionCollection const> interactions,
    siren::dataclasses::InteractionRecord const & record) const {
    Vector3D origin(record.primary_initial_position);
    Vector3D direction(record.primary_momentum[1], record.primary_momentum[2], record.primary_momentum[3]);
    if(!detector_model || !interactions || direction.magnitude() == 0.0
       || !(record.primary_momentum[0] > daughter_mass_)) {
        return {Vector3D(), Vector3D()};
    }
    direction.normalize();
    auto [lower, upper] = Support(detector_model, origin, direction, max_length_);
    if(!(upper > lower)) {
        return {Vector3D(), Vector3D()};
    }
    return {origin + lower * direction, origin + upper * direction};
}

bool SecondaryDecayRangePositionDistribution::equal(
    WeightableDistribution const & other) const {
    auto const * distribution =
        dynamic_cast<SecondaryDecayRangePositionDistribution const *>(&other);
    if(!distribution) {
        return false;
    }
    bool same_fiducial = (!fiducial_volume_ && !distribution->fiducial_volume_)
        || (fiducial_volume_ && distribution->fiducial_volume_
            && *fiducial_volume_ == *distribution->fiducial_volume_);
    // InteractionCollection has no ordering, so equal() and less() compare it by identity.
    bool same_daughter =
        daughter_interactions_ == distribution->daughter_interactions_;
    return same_fiducial && same_daughter
        && std::tie(daughter_mass_, daughter_momentum_fraction_, max_length_,
                    daughter_angle_scale_, physical_share_)
           == std::tie(distribution->daughter_mass_,
                       distribution->daughter_momentum_fraction_,
                       distribution->max_length_,
                       distribution->daughter_angle_scale_,
                       distribution->physical_share_);
}

bool SecondaryDecayRangePositionDistribution::less(
    WeightableDistribution const & other) const {
    auto const * distribution =
        dynamic_cast<SecondaryDecayRangePositionDistribution const *>(&other);
    if(!distribution) {
        return false;
    }
    auto values = std::tie(
        daughter_mass_, daughter_momentum_fraction_, max_length_,
        daughter_angle_scale_, physical_share_);
    auto other_values = std::tie(
        distribution->daughter_mass_,
        distribution->daughter_momentum_fraction_,
        distribution->max_length_,
        distribution->daughter_angle_scale_,
        distribution->physical_share_);
    if(values != other_values) {
        return values < other_values;
    }
    if(static_cast<bool>(fiducial_volume_)
       != static_cast<bool>(distribution->fiducial_volume_)) {
        return static_cast<bool>(fiducial_volume_)
            < static_cast<bool>(distribution->fiducial_volume_);
    }
    if(fiducial_volume_ && *fiducial_volume_ != *distribution->fiducial_volume_) {
        return *fiducial_volume_ < *distribution->fiducial_volume_;
    }
    return std::owner_less<
        std::shared_ptr<siren::interactions::InteractionCollection>>()(
            daughter_interactions_, distribution->daughter_interactions_);
}

} // namespace distributions
} // namespace siren

