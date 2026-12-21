
#include <math.h>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <algorithm>
#include <limits>
#include <random>

#include <gtest/gtest.h>

#include "SIREN/detector/Path.h"
#include "SIREN/geometry/Geometry.h"
#include "SIREN/geometry/Sphere.h"
#include "SIREN/math/Vector3D.h"
#include "SIREN/detector/DetectorModel.h"
#include "SIREN/detector/Coordinates.h"
#include "SIREN/detector/DensityDistribution.h"
#include "SIREN/detector/DensityDistribution1D.h"
#include "SIREN/detector/Distribution1D.h"
#include "SIREN/detector/Axis1D.h"
#include "SIREN/detector/RadialAxis1D.h"
#include "SIREN/detector/CartesianAxis1D.h"
#include "SIREN/detector/ConstantDistribution1D.h"
#include "SIREN/detector/PolynomialDistribution1D.h"
#include "SIREN/detector/ExponentialDistribution1D.h"

#include "SIREN/dataclasses/Particle.h"

#include "FakeMaterialModel.h"
#include "FakeDetectorModel.h"

using namespace siren::detector;
using namespace siren::geometry;

#define EXPECT_NEAR_REL(A, B, C) \
    EXPECT_NEAR(A, B, C * std::max(std::abs(A), std::abs(B)));

#define EXPECT_VECTOR3D_NEAR_REL(A, B, C) \
    EXPECT_NEAR(A.GetX(), B.GetX(), C * std::max(std::abs(A.GetX()), std::abs(B.GetX()))); \
    EXPECT_NEAR(A.GetY(), B.GetY(), C * std::max(std::abs(A.GetY()), std::abs(B.GetY()))); \
    EXPECT_NEAR(A.GetZ(), B.GetZ(), C * std::max(std::abs(A.GetZ()), std::abs(B.GetZ())));

TEST(DefaultConstructor, NoThrow)
{
    EXPECT_NO_THROW(Path());
}

TEST(DefaultConstructor, HasNone)
{
    Path A;
    EXPECT_FALSE(A.HasDetectorModel());
    EXPECT_FALSE(A.HasPoints());
    EXPECT_FALSE(A.HasIntersections());
}

TEST(DefaultConstructor, MembersAreDefault)
{
    Path A;
    EXPECT_EQ(std::shared_ptr<const DetectorModel>(), A.GetDetectorModel());
    EXPECT_EQ(Vector3D(), A.GetFirstPoint());
    EXPECT_EQ(Vector3D(), A.GetLastPoint());
    EXPECT_EQ(Vector3D(), A.GetDirection());
    EXPECT_EQ(0, A.GetDistance());
    EXPECT_EQ(Geometry::IntersectionList(), A.GetIntersections());
}

TEST(DetectorModelConstructor, NoThrow)
{
    std::shared_ptr<const DetectorModel> EMp(new DetectorModel());
    EXPECT_NO_THROW(Path A(EMp));
}

TEST(DetectorModelConstructor, MemberValues)
{
    std::shared_ptr<const DetectorModel> EMp(new DetectorModel());
    Path A(EMp);
    EXPECT_EQ(EMp, A.GetDetectorModel());
    EXPECT_EQ(Vector3D(), A.GetFirstPoint());
    EXPECT_EQ(Vector3D(), A.GetLastPoint());
    EXPECT_EQ(Vector3D(), A.GetDirection());
    EXPECT_EQ(0, A.GetDistance());
    EXPECT_EQ(Geometry::IntersectionList(), A.GetIntersections());
}

TEST(PointsConstructor, NoThrow)
{
    std::shared_ptr<const DetectorModel> EMp(new DetectorModel());
    Vector3D B(1, 2, 3);
    Vector3D C(4, 6, 8);
    EXPECT_NO_THROW(Path A(EMp, DetectorPosition(B), DetectorPosition(C)));
}

TEST(PointsConstructor, MemberValues)
{
    std::shared_ptr<const DetectorModel> EMp(new DetectorModel());
    Vector3D B(1, 2, 3);
    Vector3D C(4, 6, 8);
    Vector3D direction = C - B;
    double distance = direction.magnitude();
    direction.normalize();
    Path A(EMp, DetectorPosition(B), DetectorPosition(C));
    EXPECT_EQ(EMp, A.GetDetectorModel());
    EXPECT_EQ(B, A.GetFirstPoint());
    EXPECT_EQ(C, A.GetLastPoint());
    EXPECT_EQ(direction, A.GetDirection());
    EXPECT_EQ(distance, A.GetDistance());
    EXPECT_EQ(Geometry::IntersectionList(), A.GetIntersections());
}

TEST(RayConstructor, NoThrow)
{
    std::shared_ptr<const DetectorModel> EMp(new DetectorModel());
    Vector3D B(1, 2, 3);
    Vector3D C(4, 6, 8);
    Vector3D direction = C - B;
    double distance = direction.magnitude();
    direction.normalize();
    EXPECT_NO_THROW(Path A(EMp, DetectorPosition(B), DetectorDirection(direction), distance));
}

TEST(RayConstructor, MemberValues)
{
    std::shared_ptr<const DetectorModel> EMp(new DetectorModel());
    Vector3D B(1, 2, 3);
    Vector3D C(4, 6, 8);
    Vector3D direction = C - B;
    double distance = direction.magnitude();
    direction.normalize();
    direction.normalize();
    direction.normalize();
    direction.normalize();
    direction.normalize();
    direction.normalize();
    Path A(EMp, DetectorPosition(B), DetectorDirection(direction), distance);
    EXPECT_EQ(EMp, A.GetDetectorModel());
    EXPECT_EQ(B, A.GetFirstPoint());
    EXPECT_EQ(B + direction * distance, A.GetLastPoint());
    EXPECT_EQ(direction, A.GetDirection());
    EXPECT_EQ(distance, A.GetDistance());
    EXPECT_EQ(Geometry::IntersectionList(), A.GetIntersections());
}

TEST(DetectorModel, SetGet) {
    std::shared_ptr<const DetectorModel> EMp(new DetectorModel());
    Path A;
    A.SetDetectorModel(EMp);
    EXPECT_EQ(EMp, A.GetDetectorModel());
}

TEST(EnsureDetectorModel, Throw) {
    Path A;
    EXPECT_THROW(A.EnsureDetectorModel(), std::runtime_error);
}

TEST(EnsureDetectorModel, NoThrow) {
    std::shared_ptr<const DetectorModel> EMp(new DetectorModel());
    Path A(EMp);
    EXPECT_NO_THROW(A.EnsureDetectorModel());
}

TEST(Points, SetGet) {
    Vector3D A(1,2,3);
    Vector3D B(4,6,8);
    Vector3D direction = B - A;
    double distance = direction.magnitude();
    direction.normalize();
    Path C;
    C.SetPoints(DetectorPosition(A), DetectorPosition(B));
    EXPECT_EQ(A, C.GetFirstPoint());
    EXPECT_EQ(B, C.GetLastPoint());
    EXPECT_EQ(direction, C.GetDirection());
    EXPECT_EQ(distance, C.GetDistance());
}

TEST(Points, SetGetRay) {
    Vector3D B(1, 2, 3);
    Vector3D C(4, 6, 8);
    Vector3D direction = C - B;
    double distance = direction.magnitude();
    direction.normalize();
    direction.normalize();
    direction.normalize();
    direction.normalize();
    direction.normalize();
    direction.normalize();
    Path A;
    A.SetPointsWithRay(DetectorPosition(B), DetectorDirection(direction), distance);
    EXPECT_EQ(B, A.GetFirstPoint());
    EXPECT_EQ(B + direction * distance, A.GetLastPoint());
    EXPECT_EQ(direction, A.GetDirection());
    EXPECT_EQ(distance, A.GetDistance());
}

TEST(EnsurePoints, ThrowDefault) {
    Path A;
    EXPECT_THROW(A.EnsurePoints(), std::runtime_error);
}

TEST(EnsurePoints, ThrowDetectorPositions) {
    Vector3D A(1,2,3);
    Vector3D B(4,6,8);
    Vector3D direction = B - A;
    direction.normalize();
    Path C;
    C.SetPoints(DetectorPosition(A), DetectorPosition(B));
    EXPECT_THROW(C.EnsurePoints(), std::runtime_error);
}

TEST(EnsurePoints, NoThrowGeometryPositions) {
    Vector3D A(1,2,3);
    Vector3D B(4,6,8);
    Vector3D direction = B - A;
    direction.normalize();
    Path C;
    C.SetPoints(GeometryPosition(A), GeometryPosition(B));
    EXPECT_NO_THROW(C.EnsurePoints());
}

TEST(EnsurePoints, ThrowRayDetectorPositions) {
    Vector3D B(1, 2, 3);
    Vector3D C(4, 6, 8);
    Vector3D direction = C - B;
    double distance = direction.magnitude();
    direction.normalize();
    direction.normalize();
    direction.normalize();
    direction.normalize();
    direction.normalize();
    direction.normalize();
    Path A;
    A.SetPointsWithRay(DetectorPosition(B), DetectorDirection(direction), distance);
    EXPECT_THROW(A.EnsurePoints(), std::runtime_error);
}

TEST(EnsurePoints, NoThrowRayGeometryPositions) {
    Vector3D B(1, 2, 3);
    Vector3D C(4, 6, 8);
    Vector3D direction = C - B;
    double distance = direction.magnitude();
    direction.normalize();
    direction.normalize();
    direction.normalize();
    direction.normalize();
    direction.normalize();
    direction.normalize();
    Path A;
    A.SetPointsWithRay(GeometryPosition(B), GeometryDirection(direction), distance);
    EXPECT_NO_THROW(A.EnsurePoints());
}

TEST(EnsureIntersections, Throw) {
    Path A;
    EXPECT_THROW(A.EnsureIntersections(), std::runtime_error);

    std::shared_ptr<const DetectorModel> EMp(new DetectorModel());
    A = Path(EMp);
    EXPECT_THROW(A.EnsureIntersections(), std::runtime_error);

    Vector3D B(1,2,3);
    Vector3D C(4,6,8);
    Vector3D direction = C - B;
    double distance = direction.magnitude();
    direction.normalize();
    A = Path();
    A.SetPoints(DetectorPosition(B), DetectorPosition(C));
    EXPECT_THROW(A.EnsureIntersections(), std::runtime_error);

    A = Path();
    A.SetPointsWithRay(DetectorPosition(B), DetectorDirection(direction), distance);
    EXPECT_THROW(A.EnsureIntersections(), std::runtime_error);

    A = Path();
    A.SetPoints(GeometryPosition(B), GeometryPosition(C));
    EXPECT_THROW(A.EnsureIntersections(), std::runtime_error);

    A = Path();
    A.SetPointsWithRay(GeometryPosition(B), GeometryDirection(direction), distance);
    EXPECT_THROW(A.EnsureIntersections(), std::runtime_error);
}

TEST(EnsureIntersections, NoThrow) {
    std::shared_ptr<const DetectorModel> EMp(new DetectorModel());
    Vector3D B(1,2,3);
    Vector3D C(4,6,8);
    Vector3D direction = C - B;
    double distance = direction.magnitude();
    direction.normalize();

    Path A;

    A = Path();
    A.SetDetectorModel(EMp);
    A.SetPoints(DetectorPosition(B), DetectorPosition(C));
    EXPECT_NO_THROW(A.EnsureIntersections());

    A = Path();
    A.SetDetectorModel(EMp);
    A.SetPointsWithRay(DetectorPosition(B), DetectorDirection(direction), distance);
    EXPECT_NO_THROW(A.EnsureIntersections());

    A = Path();
    A.SetDetectorModel(EMp);
    A.SetPoints(GeometryPosition(B), GeometryPosition(C));
    EXPECT_NO_THROW(A.EnsureIntersections());

    A = Path();
    A.SetDetectorModel(EMp);
    A.SetPointsWithRay(GeometryPosition(B), GeometryDirection(direction), distance);
    EXPECT_NO_THROW(A.EnsureIntersections());

    A = Path(EMp);
    A.SetPoints(DetectorPosition(B), DetectorPosition(C));
    EXPECT_NO_THROW(A.EnsureIntersections());

    A = Path(EMp);
    A.SetPointsWithRay(DetectorPosition(B), DetectorDirection(direction), distance);
    EXPECT_NO_THROW(A.EnsureIntersections());

    A = Path(EMp);
    A.SetPoints(GeometryPosition(B), GeometryPosition(C));
    EXPECT_NO_THROW(A.EnsureIntersections());

    A = Path(EMp);
    A.SetPointsWithRay(GeometryPosition(B), GeometryDirection(direction), distance);
    EXPECT_NO_THROW(A.EnsureIntersections());

    A = Path(EMp, DetectorPosition(B), DetectorPosition(C));
    EXPECT_NO_THROW(A.EnsureIntersections());

    A = Path(EMp, DetectorPosition(B), DetectorDirection(direction), distance);
    EXPECT_NO_THROW(A.EnsureIntersections());

    A = Path(EMp, GeometryPosition(B), GeometryPosition(C));
    EXPECT_NO_THROW(A.EnsureIntersections());

    A = Path(EMp, GeometryPosition(B), GeometryDirection(direction), distance);
    EXPECT_NO_THROW(A.EnsureIntersections());
}

TEST(PointManipulation, Flip) {
    std::shared_ptr<const DetectorModel> EMp(new DetectorModel());
    Vector3D B(1,2,3);
    Vector3D C(4,6,8);
    Vector3D direction = C - B;
    Vector3D reverse = -direction;
    double distance = direction.magnitude();
    direction.normalize();
    reverse.normalize();

    Path A(EMp, DetectorPosition(B), DetectorPosition(C));
    EXPECT_EQ(B, A.GetFirstPoint());
    EXPECT_EQ(C, A.GetLastPoint());
    EXPECT_EQ(direction, A.GetDirection());
    EXPECT_EQ(distance, A.GetDistance());

    A.Flip();
    EXPECT_EQ(C, A.GetFirstPoint());
    EXPECT_EQ(B, A.GetLastPoint());
    EXPECT_EQ(reverse, A.GetDirection());
    EXPECT_EQ(distance, A.GetDistance());

    A.Flip();
    EXPECT_EQ(B, A.GetFirstPoint());
    EXPECT_EQ(C, A.GetLastPoint());
    EXPECT_EQ(direction, A.GetDirection());
    EXPECT_EQ(distance, A.GetDistance());
}

TEST(PointManipulation, ExtendFromEndByDistance) {
    std::shared_ptr<const DetectorModel> EMp(new DetectorModel());
    Vector3D B(1,2,3);
    Vector3D C(4,6,8);
    Vector3D direction = C - B;
    double distance = direction.magnitude();
    direction.normalize();

    Path A(EMp, DetectorPosition(B), DetectorPosition(C));

    double extra_distance = 101;
    A.ExtendFromEndByDistance(extra_distance);

    Vector3D end = C + direction * extra_distance;
    EXPECT_EQ(end, A.GetLastPoint());
    EXPECT_EQ(distance + extra_distance, A.GetDistance());

    A = Path(EMp, DetectorPosition(B), DetectorPosition(C));
    extra_distance = -1;
    end = C + direction * extra_distance;
    A.ExtendFromEndByDistance(extra_distance);
    EXPECT_EQ(end, A.GetLastPoint());
    EXPECT_EQ(distance + extra_distance, A.GetDistance());

    A = Path(EMp, DetectorPosition(B), DetectorPosition(C));
    extra_distance = -101;
    end = C + direction * extra_distance;
    A.ExtendFromEndByDistance(extra_distance);
    EXPECT_EQ(B, A.GetLastPoint());
    EXPECT_EQ(0, A.GetDistance());
}

TEST_F(FakeLegacyDetectorModelTest, ExtendFromEndByColumnDepth) {
    unsigned int N_rand = 1000;
    for(unsigned int i=0; i<N_rand; ++i) {
        ASSERT_NO_THROW(reset(1, 1));
        std::shared_ptr<DetectorModel> A(new DetectorModel());
        ASSERT_NO_THROW(A->LoadMaterialModel(materials_file));
        double max_depth = 5000;
        max_depth = std::min(max_depth, *std::max_element(layer_radii.begin(), layer_radii.end()));
        double depth = FakeLegacyDetectorModelFile::RandomDouble()*max_depth;
        double ice_angle = -1;
        ASSERT_NO_THROW(A->LoadConcentricShellsFromLegacyFile(model_file, depth, ice_angle));
        std::vector<DetectorSector> sectors = A->GetSectors();
        ASSERT_EQ(2, sectors.size());
        DetectorSector sector = sectors[1];
        Sphere const * sphere = dynamic_cast<Sphere const *>(sector.geo.get());
        ASSERT_TRUE(sphere);
        double max_radius = sphere->GetRadius();
        double min_radius = sphere->GetInnerRadius();
        Vector3D p0 = RandomVector(max_radius, min_radius);
        Vector3D p1 = RandomVector(max_radius, min_radius);
        Vector3D direction = p1 - p0;
        DetectorPosition p0_det = A->ToDet(GeometryPosition(p0));
        DetectorPosition p1_det = A->ToDet(GeometryPosition(p1));
        double distance = direction.magnitude();
        direction.normalize();
        Vector3D inner_p0 = p0 + direction * distance / 4.0;
        Vector3D inner_p1 = p1 - direction * distance / 4.0;
        DetectorPosition inner_p0_det = A->ToDet(GeometryPosition(inner_p0));
        DetectorPosition inner_p1_det = A->ToDet(GeometryPosition(inner_p1));
        ASSERT_TRUE(p0.magnitude() < max_radius);
        ASSERT_TRUE(p1.magnitude() < max_radius);
        ASSERT_TRUE(inner_p0.magnitude() < max_radius);
        ASSERT_TRUE(inner_p1.magnitude() < max_radius);
        direction = inner_p1 - inner_p0;
        distance = direction.magnitude();
        direction.normalize();
        DetectorDirection direction_det = A->ToDet(GeometryDirection(direction));
        Path P(A, GeometryPosition(inner_p0), GeometryPosition(inner_p1));
        DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const * density = dynamic_cast<DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const *>(sector.density.get());
        ASSERT_TRUE(density);
        double rho = density->Evaluate(Vector3D());
        double sum = P.GetColumnDepthInBounds();
        EXPECT_NEAR_REL((inner_p1 - inner_p0).magnitude() * rho * 100, sum, 1e-8);
        P = Path(A, GeometryPosition(p0), GeometryPosition(p1));
        sum = P.GetColumnDepthInBounds();
        EXPECT_NEAR_REL((p1 - p0).magnitude() * rho * 100, sum, 1e-8);

        P = Path(A, GeometryPosition(inner_p0), GeometryPosition(inner_p1));
        P.EnsureIntersections();
        double extra_distance = distance/3.0;
        double extra_column_depth = extra_distance * rho * 100;
        P.ExtendFromEndByColumnDepth(extra_column_depth);
        extra_distance = A->DistanceForColumnDepthFromPoint(inner_p1_det, direction_det, extra_column_depth);
        EXPECT_NEAR_REL(distance/3.0, extra_distance, 1e-8);
        Vector3D end = inner_p1_det + direction_det.get() * extra_distance;
        EXPECT_NEAR((end - P.GetLastPoint()).magnitude(), 0, 1e-8);
        EXPECT_EQ(distance + extra_distance, P.GetDistance());

        P = Path(A, GeometryPosition(inner_p0), GeometryPosition(inner_p1));
        P.EnsureIntersections();
        extra_distance = -distance/3.0;
        extra_column_depth = extra_distance * rho * 100;
        P.ExtendFromEndByColumnDepth(extra_column_depth);
        extra_distance = A->DistanceForColumnDepthFromPoint(inner_p1_det, direction_det, extra_column_depth);
        EXPECT_NEAR_REL(-distance/3.0, extra_distance, 1e-8);
        end = inner_p1_det + direction_det.get() * extra_distance;
        EXPECT_NEAR((end - P.GetLastPoint()).magnitude(), 0, 1e-8);
        EXPECT_EQ(distance + extra_distance, P.GetDistance());

        P = Path(A, GeometryPosition(inner_p0), GeometryPosition(inner_p1));
        P.EnsureIntersections();
        extra_distance = -distance*1.5;
        extra_column_depth = extra_distance * rho * 100;
        P.ExtendFromEndByColumnDepth(extra_column_depth);
        extra_distance = A->DistanceForColumnDepthFromPoint(inner_p1_det, direction_det, extra_column_depth);
        EXPECT_NEAR_REL(-distance*1.5, extra_distance, 1e-8);
        end = inner_p1_det + direction_det.get() * extra_distance;
        EXPECT_NEAR((inner_p0_det - P.GetLastPoint())->magnitude(), 0, 1e-8);
        EXPECT_EQ(0, P.GetDistance());
    }
}

TEST(PointManipulation, ExtendFromStartByDistance) {
    std::shared_ptr<const DetectorModel> EMp(new DetectorModel());
    Vector3D B(1,2,3);
    Vector3D C(4,6,8);
    Vector3D direction = C - B;
    double distance = direction.magnitude();
    Vector3D reverse = -direction;
    direction.normalize();
    reverse.normalize();

    Path A(EMp, DetectorPosition(B), DetectorPosition(C));

    double extra_distance = 101;
    A.ExtendFromStartByDistance(extra_distance);
    Vector3D end = B + reverse * extra_distance;
    EXPECT_EQ(end, A.GetFirstPoint());
    EXPECT_EQ(distance + extra_distance, A.GetDistance());

    A = Path(EMp, DetectorPosition(B), DetectorPosition(C));
    extra_distance = -1;
    end = B + reverse * extra_distance;
    A.ExtendFromStartByDistance(extra_distance);
    EXPECT_EQ(end, A.GetFirstPoint());
    EXPECT_EQ(distance + extra_distance, A.GetDistance());

    A = Path(EMp, DetectorPosition(B), DetectorPosition(C));
    extra_distance = -101;
    end = B + reverse * extra_distance;
    A.ExtendFromStartByDistance(extra_distance);
    EXPECT_EQ(C, A.GetFirstPoint());
    EXPECT_EQ(0, A.GetDistance());
}

TEST_F(FakeLegacyDetectorModelTest, ExtendFromStartByColumnDepth) {
    unsigned int N_rand = 1000;
    for(unsigned int i=0; i<N_rand; ++i) {
        ASSERT_NO_THROW(reset(1, 1));
        std::shared_ptr<DetectorModel> A(new DetectorModel());
        ASSERT_NO_THROW(A->LoadMaterialModel(materials_file));
        double max_depth = 5000;
        max_depth = std::min(max_depth, *std::max_element(layer_radii.begin(), layer_radii.end()));
        double depth = FakeLegacyDetectorModelFile::RandomDouble()*max_depth;
        double ice_angle = -1;
        ASSERT_NO_THROW(A->LoadConcentricShellsFromLegacyFile(model_file, depth, ice_angle));
        std::vector<DetectorSector> sectors = A->GetSectors();
        ASSERT_EQ(2, sectors.size());
        DetectorSector sector = sectors[1];
        Sphere const * sphere = dynamic_cast<Sphere const *>(sector.geo.get());
        ASSERT_TRUE(sphere);
        double max_radius = sphere->GetRadius();
        double min_radius = sphere->GetInnerRadius();
        Vector3D p0 = RandomVector(max_radius, min_radius);
        Vector3D p1 = RandomVector(max_radius, min_radius);
        Vector3D p0_det = A->ToDet(GeometryPosition(p0));
        Vector3D p1_det = A->ToDet(GeometryPosition(p1));
        Vector3D direction = p1_det - p0_det;
        double distance = direction.magnitude();
        direction.normalize();
        Vector3D inner_p0 = p0 + direction * distance / 4.0;
        Vector3D inner_p1 = p1 - direction * distance / 4.0;
        Vector3D inner_p0_det = A->ToDet(GeometryPosition(inner_p0));
        Vector3D inner_p1_det = A->ToDet(GeometryPosition(inner_p1));
        ASSERT_TRUE(p0.magnitude() < max_radius);
        ASSERT_TRUE(p1.magnitude() < max_radius);
        ASSERT_TRUE(inner_p0.magnitude() < max_radius);
        ASSERT_TRUE(inner_p1.magnitude() < max_radius);
        direction = inner_p1_det - inner_p0_det;
        distance = direction.magnitude();
        direction.normalize();
        Path P(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const * density = dynamic_cast<DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const *>(sector.density.get());
        ASSERT_TRUE(density);
        double rho = density->Evaluate(Vector3D());
        double sum = P.GetColumnDepthInBounds();
        EXPECT_NEAR_REL((inner_p1 - inner_p0).magnitude() * rho * 100, sum, 1e-8);
        P = Path(A, DetectorPosition(p0_det), DetectorPosition(p1_det));
        sum = P.GetColumnDepthInBounds();
        EXPECT_NEAR_REL((p1 - p0).magnitude() * rho * 100, sum, 1e-8);

        P = Path(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        P.EnsureIntersections();
        double extra_distance = distance/3.0;
        double extra_column_depth = extra_distance * rho * 100;
        extra_distance = A->DistanceForColumnDepthFromPoint(DetectorPosition(inner_p0_det), DetectorDirection(-direction), extra_column_depth);
        EXPECT_NEAR_REL(distance/3.0, extra_distance, 1e-8);
        EXPECT_NEAR_REL(A->DistanceForColumnDepthFromPoint(P.GetFirstPoint(), DetectorDirection(-direction), extra_column_depth), A->DistanceForColumnDepthFromPoint(P.GetIntersections(), P.GetFirstPoint(), DetectorDirection(-direction), extra_column_depth), 1e-8);
        EXPECT_NEAR_REL(extra_distance, P.GetDistanceFromStartInReverse(extra_column_depth), 1e-8);
        P.ExtendFromStartByColumnDepth(extra_column_depth);
        Vector3D end = inner_p0_det - direction * extra_distance;
        EXPECT_VECTOR3D_NEAR_REL(end, Vector3D(P.GetFirstPoint()), 1e-8);
        ASSERT_EQ(distance + extra_distance, P.GetDistance());

        P = Path(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        P.EnsureIntersections();
        extra_distance = -distance/3.0;
        extra_column_depth = extra_distance * rho * 100;
        P.ExtendFromStartByColumnDepth(extra_column_depth);
        extra_distance = A->DistanceForColumnDepthFromPoint(DetectorPosition(inner_p0_det), DetectorDirection(-direction), extra_column_depth);
        EXPECT_NEAR_REL(-distance/3.0, extra_distance, 1e-8);
        end = inner_p0_det - direction * extra_distance;
        EXPECT_VECTOR3D_NEAR_REL(end, Vector3D(P.GetFirstPoint()), 1e-8);
        EXPECT_EQ(distance + extra_distance, P.GetDistance());

        P = Path(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        P.EnsureIntersections();
        extra_distance = -distance*1.5;
        extra_column_depth = extra_distance * rho * 100;
        P.ExtendFromStartByColumnDepth(extra_column_depth);
        extra_distance = A->DistanceForColumnDepthFromPoint(DetectorPosition(inner_p0_det), DetectorDirection(-direction), extra_column_depth);
        EXPECT_NEAR_REL(-distance*1.5, extra_distance, 1e-8);
        end = inner_p0_det - direction * extra_distance;
        EXPECT_EQ(inner_p1_det, P.GetFirstPoint());
        EXPECT_EQ(0, P.GetDistance());
    }
}

TEST(PointManipulation, ShrinkFromEndByDistance) {
    std::shared_ptr<const DetectorModel> EMp(new DetectorModel());
    Vector3D B(1,2,3);
    Vector3D C(4,6,8);
    Vector3D direction = C - B;
    double distance = direction.magnitude();
    direction.normalize();

    Path A(EMp, DetectorPosition(B), DetectorPosition(C));

    double extra_distance = -101;
    A.ShrinkFromEndByDistance(extra_distance);

    Vector3D end = C - direction * extra_distance;
    EXPECT_EQ(end, A.GetLastPoint());
    EXPECT_EQ(distance - extra_distance, A.GetDistance());

    A = Path(EMp, DetectorPosition(B), DetectorPosition(C));
    extra_distance = 1;
    end = C - direction * extra_distance;
    A.ShrinkFromEndByDistance(extra_distance);
    EXPECT_EQ(end, A.GetLastPoint());
    EXPECT_EQ(distance - extra_distance, A.GetDistance());

    A = Path(EMp, DetectorPosition(B), DetectorPosition(C));
    extra_distance = 101;
    end = C - direction * extra_distance;
    A.ShrinkFromEndByDistance(extra_distance);
    EXPECT_EQ(B, A.GetLastPoint());
    EXPECT_EQ(0, A.GetDistance());
}

TEST_F(FakeLegacyDetectorModelTest, ShrinkFromEndByColumnDepth) {
    unsigned int N_rand = 1000;
    for(unsigned int i=0; i<N_rand; ++i) {
        ASSERT_NO_THROW(reset(1, 1));
        std::shared_ptr<DetectorModel> A(new DetectorModel());
        ASSERT_NO_THROW(A->LoadMaterialModel(materials_file));
        double max_depth = 5000;
        max_depth = std::min(max_depth, *std::max_element(layer_radii.begin(), layer_radii.end()));
        double depth = FakeLegacyDetectorModelFile::RandomDouble()*max_depth;
        double ice_angle = -1;
        ASSERT_NO_THROW(A->LoadConcentricShellsFromLegacyFile(model_file, depth, ice_angle));
        std::vector<DetectorSector> sectors = A->GetSectors();
        ASSERT_EQ(2, sectors.size());
        DetectorSector sector = sectors[1];
        Sphere const * sphere = dynamic_cast<Sphere const *>(sector.geo.get());
        ASSERT_TRUE(sphere);
        double max_radius = sphere->GetRadius();
        double min_radius = sphere->GetInnerRadius();
        Vector3D p0 = RandomVector(max_radius, min_radius);
        Vector3D p1 = RandomVector(max_radius, min_radius);
        Vector3D p0_det = A->ToDet(GeometryPosition(p0));
        Vector3D p1_det = A->ToDet(GeometryPosition(p1));
        Vector3D direction = p1 - p0;
        double distance = direction.magnitude();
        direction.normalize();
        Vector3D inner_p0 = p0 + direction * distance / 4.0;
        Vector3D inner_p1 = p1 - direction * distance / 4.0;
        Vector3D inner_p0_det = A->ToDet(GeometryPosition(inner_p0));
        Vector3D inner_p1_det = A->ToDet(GeometryPosition(inner_p1));
        ASSERT_TRUE(p0.magnitude() < max_radius);
        ASSERT_TRUE(p1.magnitude() < max_radius);
        ASSERT_TRUE(inner_p0.magnitude() < max_radius);
        ASSERT_TRUE(inner_p1.magnitude() < max_radius);
        direction = inner_p1 - inner_p0;
        distance = direction.magnitude();
        direction.normalize();
        Path P(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const * density = dynamic_cast<DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const *>(sector.density.get());
        ASSERT_TRUE(density);
        double rho = density->Evaluate(Vector3D());
        double sum = P.GetColumnDepthInBounds();
        EXPECT_NEAR_REL((inner_p1 - inner_p0).magnitude() * rho * 100, sum, 1e-8);
        P = Path(A, DetectorPosition(p0_det), DetectorPosition(p1_det));
        sum = P.GetColumnDepthInBounds();
        EXPECT_NEAR_REL((p1 - p0).magnitude() * rho * 100, sum, 1e-8);

        P = Path(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        P.EnsureIntersections();
        double extra_distance = distance/3.0;
        double extra_column_depth = extra_distance * rho * 100;
        P.ShrinkFromEndByColumnDepth(extra_column_depth);
        extra_distance = A->DistanceForColumnDepthFromPoint(DetectorPosition(inner_p1_det), DetectorDirection(-direction), extra_column_depth);
        EXPECT_NEAR_REL(distance/3.0, extra_distance, 1e-8);
        Vector3D end = inner_p1_det - direction * extra_distance;
        EXPECT_VECTOR3D_NEAR_REL(end, Vector3D(P.GetLastPoint()), 1e-8);
        EXPECT_NEAR_REL(distance - extra_distance, P.GetDistance(), 1e-8);

        P = Path(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        P.EnsureIntersections();
        extra_distance = -distance/3.0;
        extra_column_depth = extra_distance * rho * 100;
        P.ShrinkFromEndByColumnDepth(extra_column_depth);
        extra_distance = A->DistanceForColumnDepthFromPoint(DetectorPosition(inner_p1_det), DetectorDirection(-direction), extra_column_depth);
        EXPECT_NEAR_REL(-distance/3.0, extra_distance, 1e-8);
        end = inner_p1_det - direction * extra_distance;
        EXPECT_VECTOR3D_NEAR_REL(end, Vector3D(P.GetLastPoint()), 1e-8);
        EXPECT_NEAR_REL(distance - extra_distance, P.GetDistance(), 1e-8);

        P = Path(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        P.EnsureIntersections();
        extra_distance = distance*1.5;
        extra_column_depth = extra_distance * rho * 100;
        P.ShrinkFromEndByColumnDepth(extra_column_depth);
        extra_distance = A->DistanceForColumnDepthFromPoint(DetectorPosition(inner_p1_det), DetectorDirection(-direction), extra_column_depth);
        EXPECT_NEAR_REL(distance*1.5, extra_distance, 1e-8);
        end = inner_p1_det - direction * extra_distance;
        EXPECT_VECTOR3D_NEAR_REL(inner_p0_det, Vector3D(P.GetLastPoint()), 1e-8);
        EXPECT_NEAR_REL(0.0, P.GetDistance(), 1e-8);
    }
}

TEST(PointManipulation, ShrinkFromStartByDistance) {
    std::shared_ptr<const DetectorModel> EMp(new DetectorModel());
    Vector3D B(1,2,3);
    Vector3D C(4,6,8);
    Vector3D direction = C - B;
    double distance = direction.magnitude();
    Vector3D reverse = -direction;
    direction.normalize();
    reverse.normalize();

    Path A(EMp, DetectorPosition(B), DetectorPosition(C));

    double extra_distance = -101;
    A.ShrinkFromStartByDistance(extra_distance);
    Vector3D end = B - reverse * extra_distance;
    EXPECT_EQ(end, A.GetFirstPoint());
    EXPECT_EQ(distance - extra_distance, A.GetDistance());

    A = Path(EMp, DetectorPosition(B), DetectorPosition(C));
    extra_distance = 1;
    end = B - reverse * extra_distance;
    A.ShrinkFromStartByDistance(extra_distance);
    EXPECT_EQ(end, A.GetFirstPoint());
    EXPECT_EQ(distance - extra_distance, A.GetDistance());

    A = Path(EMp, DetectorPosition(B), DetectorPosition(C));
    extra_distance = 101;
    end = B - reverse * extra_distance;
    A.ShrinkFromStartByDistance(extra_distance);
    EXPECT_EQ(C, A.GetFirstPoint());
    EXPECT_EQ(0, A.GetDistance());
}

TEST_F(FakeLegacyDetectorModelTest, ShrinkFromStartByColumnDepth) {
    unsigned int N_rand = 1000;
    for(unsigned int i=0; i<N_rand; ++i) {
        ASSERT_NO_THROW(reset(1, 1));
        std::shared_ptr<DetectorModel> A(new DetectorModel());
        ASSERT_NO_THROW(A->LoadMaterialModel(materials_file));
        double max_depth = 5000;
        max_depth = std::min(max_depth, *std::max_element(layer_radii.begin(), layer_radii.end()));
        double depth = FakeLegacyDetectorModelFile::RandomDouble()*max_depth;
        double ice_angle = -1;
        ASSERT_NO_THROW(A->LoadConcentricShellsFromLegacyFile(model_file, depth, ice_angle));
        std::vector<DetectorSector> sectors = A->GetSectors();
        ASSERT_EQ(2, sectors.size());
        DetectorSector sector = sectors[1];
        Sphere const * sphere = dynamic_cast<Sphere const *>(sector.geo.get());
        ASSERT_TRUE(sphere);
        double max_radius = sphere->GetRadius();
        double min_radius = sphere->GetInnerRadius();
        Vector3D p0 = RandomVector(max_radius, min_radius);
        Vector3D p1 = RandomVector(max_radius, min_radius);
        Vector3D p0_det = A->ToDet(GeometryPosition(p0));
        Vector3D p1_det = A->ToDet(GeometryPosition(p1));
        Vector3D direction = p1_det - p0_det;
        double distance = direction.magnitude();
        direction.normalize();
        Vector3D inner_p0 = p0 + direction * distance / 4.0;
        Vector3D inner_p1 = p1 - direction * distance / 4.0;
        Vector3D inner_p0_det = A->ToDet(GeometryPosition(inner_p0));
        Vector3D inner_p1_det = A->ToDet(GeometryPosition(inner_p1));
        ASSERT_TRUE(p0.magnitude() < max_radius);
        ASSERT_TRUE(p1.magnitude() < max_radius);
        ASSERT_TRUE(inner_p0.magnitude() < max_radius);
        ASSERT_TRUE(inner_p1.magnitude() < max_radius);
        direction = inner_p1 - inner_p0;
        distance = direction.magnitude();
        direction.normalize();
        Path P(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const * density = dynamic_cast<DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const *>(sector.density.get());
        ASSERT_TRUE(density);
        double rho = density->Evaluate(Vector3D());
        double sum = P.GetColumnDepthInBounds();
        EXPECT_NEAR_REL((inner_p1 - inner_p0).magnitude() * rho * 100, sum, 1e-8);
        P = Path(A, DetectorPosition(p0_det), DetectorPosition(p1_det));
        sum = P.GetColumnDepthInBounds();
        EXPECT_NEAR_REL((p1 - p0).magnitude() * rho * 100, sum, 1e-8);

        P = Path(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        P.EnsureIntersections();
        double extra_distance = distance/3.0;
        double extra_column_depth = extra_distance * rho * 100;
        extra_distance = A->DistanceForColumnDepthFromPoint(DetectorPosition(inner_p0_det), DetectorDirection(direction), extra_column_depth);
        EXPECT_NEAR_REL(distance/3.0, extra_distance, 1e-8);
        EXPECT_NEAR_REL(extra_distance, P.GetDistanceFromStartInReverse(extra_column_depth), 1e-8);
        P.ShrinkFromStartByColumnDepth(extra_column_depth);
        Vector3D end = inner_p0_det + direction * extra_distance;
        EXPECT_VECTOR3D_NEAR_REL(end, Vector3D(P.GetFirstPoint()), 1e-8);
        EXPECT_NEAR_REL(distance - extra_distance, P.GetDistance(), 1e-8);

        P = Path(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        P.EnsureIntersections();
        extra_distance = -distance/3.0;
        extra_column_depth = extra_distance * rho * 100;
        P.ShrinkFromStartByColumnDepth(extra_column_depth);
        extra_distance = A->DistanceForColumnDepthFromPoint(DetectorPosition(inner_p0_det), DetectorDirection(direction), extra_column_depth);
        EXPECT_NEAR_REL(-distance/3.0, extra_distance, 1e-8);
        end = inner_p0_det + direction * extra_distance;
        EXPECT_VECTOR3D_NEAR_REL(end, Vector3D(P.GetFirstPoint()), 1e-8);
        EXPECT_NEAR_REL(distance - extra_distance, P.GetDistance(), 1e-8);

        P = Path(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        P.EnsureIntersections();
        extra_distance = distance*1.5;
        extra_column_depth = extra_distance * rho * 100;
        P.ShrinkFromStartByColumnDepth(extra_column_depth);
        extra_distance = A->DistanceForColumnDepthFromPoint(DetectorPosition(inner_p0_det), DetectorDirection(direction), extra_column_depth);
        EXPECT_NEAR_REL(distance*1.5, extra_distance, 1e-8);
        end = inner_p0_det + direction * extra_distance;
        EXPECT_VECTOR3D_NEAR_REL(inner_p1_det, Vector3D(P.GetFirstPoint()), 1e-8);
        EXPECT_NEAR_REL(0.0, P.GetDistance(), 1e-8);
    }
}

TEST(PointManipulation, ExtendFromEndToDistance) {
    std::shared_ptr<const DetectorModel> EMp(new DetectorModel());
    Vector3D B(1,2,3);
    Vector3D C(4,6,8);
    Vector3D direction = C - B;
    double distance = direction.magnitude();
    direction.normalize();

    Path A(EMp, DetectorPosition(B), DetectorPosition(C));

    double target_distance = 101;
    double extra_distance = target_distance - distance;
    A.ExtendFromEndToDistance(target_distance);

    Vector3D end = C + direction * extra_distance;
    EXPECT_EQ(end, A.GetLastPoint());
    EXPECT_EQ(distance + extra_distance, A.GetDistance());

    A = Path(EMp, DetectorPosition(B), DetectorPosition(C));
    target_distance = 1;
    extra_distance = target_distance - distance;
    end = C + direction * extra_distance;
    A.ExtendFromEndToDistance(target_distance);
    EXPECT_EQ(C, A.GetLastPoint());
    EXPECT_EQ(distance, A.GetDistance());

    A = Path(EMp, DetectorPosition(B), DetectorPosition(C));
    target_distance = -101;
    extra_distance = target_distance - distance;
    end = C + direction * extra_distance;
    A.ExtendFromEndToDistance(target_distance);
    EXPECT_EQ(C, A.GetLastPoint());
    EXPECT_EQ(distance, A.GetDistance());
}

TEST_F(FakeLegacyDetectorModelTest, ExtendFromEndToColumnDepth) {
    unsigned int N_rand = 1000;
    for(unsigned int i=0; i<N_rand; ++i) {
        ASSERT_NO_THROW(reset(1, 1));
        std::shared_ptr<DetectorModel> A(new DetectorModel());
        ASSERT_NO_THROW(A->LoadMaterialModel(materials_file));
        double max_depth = 5000;
        max_depth = std::min(max_depth, *std::max_element(layer_radii.begin(), layer_radii.end()));
        double depth = FakeLegacyDetectorModelFile::RandomDouble()*max_depth;
        double ice_angle = -1;
        ASSERT_NO_THROW(A->LoadConcentricShellsFromLegacyFile(model_file, depth, ice_angle));
        std::vector<DetectorSector> sectors = A->GetSectors();
        ASSERT_EQ(2, sectors.size());
        DetectorSector sector = sectors[1];
        Sphere const * sphere = dynamic_cast<Sphere const *>(sector.geo.get());
        ASSERT_TRUE(sphere);
        double max_radius = sphere->GetRadius();
        double min_radius = sphere->GetInnerRadius();
        Vector3D p0 = RandomVector(max_radius, min_radius);
        Vector3D p1 = RandomVector(max_radius, min_radius);
        Vector3D p0_det = A->ToDet(GeometryPosition(p0));
        Vector3D p1_det = A->ToDet(GeometryPosition(p1));
        Vector3D direction = p1 - p0;
        double distance = direction.magnitude();
        direction.normalize();
        Vector3D inner_p0 = p0 + direction * distance / 4.0;
        Vector3D inner_p1 = p1 - direction * distance / 4.0;
        Vector3D inner_p0_det = A->ToDet(GeometryPosition(inner_p0));
        Vector3D inner_p1_det = A->ToDet(GeometryPosition(inner_p1));
        ASSERT_TRUE(p0.magnitude() < max_radius);
        ASSERT_TRUE(p1.magnitude() < max_radius);
        ASSERT_TRUE(inner_p0.magnitude() < max_radius);
        ASSERT_TRUE(inner_p1.magnitude() < max_radius);
        direction = inner_p1 - inner_p0;
        distance = direction.magnitude();
        direction.normalize();
        Path P(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const * density = dynamic_cast<DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const *>(sector.density.get());
        ASSERT_TRUE(density);
        double rho = density->Evaluate(Vector3D());
        double sum = P.GetColumnDepthInBounds();
        EXPECT_NEAR_REL((inner_p1 - inner_p0).magnitude() * rho * 100, sum, 1e-8);
        P = Path(A, DetectorPosition(p0_det), DetectorPosition(p1_det));
        sum = P.GetColumnDepthInBounds();
        EXPECT_NEAR_REL((p1 - p0).magnitude() * rho * 100, sum, 1e-8);

        P = Path(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        P.EnsureIntersections();
        double extra_distance = distance/3.0;
        double target_distance = distance + extra_distance;
        double target_column_depth = target_distance * rho * 100;
        target_distance = A->DistanceForColumnDepthFromPoint(DetectorPosition(inner_p0_det), DetectorDirection(direction), target_column_depth);
        EXPECT_NEAR_REL(distance + distance/3.0, target_distance, 1e-8);
        EXPECT_NEAR_REL(target_distance, P.GetDistanceFromStartAlongPath(target_column_depth), 1e-8);
        P.ExtendFromEndToColumnDepth(target_column_depth);
        Vector3D end = inner_p0_det + direction * target_distance;
        ASSERT_TRUE((end - P.GetLastPoint()).magnitude() < 1e-6 * std::max(end.magnitude(), P.GetLastPoint()->magnitude()));
        EXPECT_NEAR_REL(distance + extra_distance, P.GetDistance(), 1e-8);

        P = Path(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        P.EnsureIntersections();
        extra_distance = -distance/3.0;
        target_distance = distance + extra_distance;
        target_column_depth = target_distance * rho * 100;
        target_distance = A->DistanceForColumnDepthFromPoint(DetectorPosition(inner_p0_det), DetectorDirection(direction), target_column_depth);
        P.ExtendFromEndToColumnDepth(target_column_depth);
        EXPECT_NEAR_REL(distance - distance/3.0, target_distance, 1e-8);
        EXPECT_NEAR_REL(target_distance, P.GetDistanceFromStartAlongPath(target_column_depth), 1e-8);
        end = inner_p0_det + direction * target_distance;
        EXPECT_VECTOR3D_NEAR_REL(inner_p1_det, Vector3D(P.GetLastPoint()), 1e-8);
        EXPECT_NEAR_REL(distance, P.GetDistance(), 1e-8);

        P = Path(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        P.EnsureIntersections();
        extra_distance = -distance*1.5;
        target_distance = distance + extra_distance;
        target_column_depth = target_distance * rho * 100;
        target_distance = A->DistanceForColumnDepthFromPoint(DetectorPosition(inner_p0_det), DetectorDirection(direction), target_column_depth);
        P.ExtendFromEndToColumnDepth(target_column_depth);
        EXPECT_NEAR_REL(distance - distance*1.5, target_distance, 1e-8);
        EXPECT_NEAR_REL(target_distance, P.GetDistanceFromStartAlongPath(target_column_depth), 1e-8);
        end = inner_p0_det + direction * target_distance;
        ASSERT_EQ(inner_p1_det, P.GetLastPoint());
        EXPECT_NEAR_REL(distance, P.GetDistance(), 1e-8);
    }
}


TEST(PointManipulation, ExtendFromStartToDistance) {
    std::shared_ptr<const DetectorModel> EMp(new DetectorModel());
    Vector3D B(1,2,3);
    Vector3D C(4,6,8);
    Vector3D direction = C - B;
    double distance = direction.magnitude();
    Vector3D reverse = -direction;
    direction.normalize();
    reverse.normalize();

    Path A(EMp, DetectorPosition(B), DetectorPosition(C));

    double target_distance = 101;
    double extra_distance = target_distance - distance;
    A.ExtendFromStartToDistance(target_distance);
    Vector3D end = B + reverse * extra_distance;
    EXPECT_EQ(end, A.GetFirstPoint());
    EXPECT_EQ(distance + extra_distance, A.GetDistance());

    A = Path(EMp, DetectorPosition(B), DetectorPosition(C));
    target_distance = 1;
    extra_distance = target_distance - distance;
    end = B + reverse * extra_distance;
    A.ExtendFromStartToDistance(target_distance);
    EXPECT_EQ(B, A.GetFirstPoint());
    EXPECT_EQ(distance , A.GetDistance());

    A = Path(EMp, DetectorPosition(B), DetectorPosition(C));
    target_distance = -101;
    extra_distance = target_distance - distance;
    end = B + reverse * extra_distance;
    A.ExtendFromStartToDistance(target_distance);
    EXPECT_EQ(B, A.GetFirstPoint());
    EXPECT_EQ(distance, A.GetDistance());
}

TEST_F(FakeLegacyDetectorModelTest, ExtendFromStartToColumnDepth) {
    unsigned int N_rand = 1000;
    for(unsigned int i=0; i<N_rand; ++i) {
        ASSERT_NO_THROW(reset(1, 1));
        std::shared_ptr<DetectorModel> A(new DetectorModel());
        ASSERT_NO_THROW(A->LoadMaterialModel(materials_file));
        double max_depth = 5000;
        max_depth = std::min(max_depth, *std::max_element(layer_radii.begin(), layer_radii.end()));
        double depth = FakeLegacyDetectorModelFile::RandomDouble()*max_depth;
        double ice_angle = -1;
        ASSERT_NO_THROW(A->LoadConcentricShellsFromLegacyFile(model_file, depth, ice_angle));
        std::vector<DetectorSector> sectors = A->GetSectors();
        ASSERT_EQ(2, sectors.size());
        DetectorSector sector = sectors[1];
        Sphere const * sphere = dynamic_cast<Sphere const *>(sector.geo.get());
        ASSERT_TRUE(sphere);
        double max_radius = sphere->GetRadius();
        double min_radius = sphere->GetInnerRadius();
        Vector3D p0 = RandomVector(max_radius, min_radius);
        Vector3D p1 = RandomVector(max_radius, min_radius);
        Vector3D p0_det = A->ToDet(GeometryPosition(p0));
        Vector3D p1_det = A->ToDet(GeometryPosition(p1));
        Vector3D direction = p1 - p0;
        double distance = direction.magnitude();
        direction.normalize();
        Vector3D inner_p0 = p0 + direction * distance / 4.0;
        Vector3D inner_p1 = p1 - direction * distance / 4.0;
        Vector3D inner_p0_det = A->ToDet(GeometryPosition(inner_p0));
        Vector3D inner_p1_det = A->ToDet(GeometryPosition(inner_p1));
        ASSERT_TRUE(p0.magnitude() < max_radius);
        ASSERT_TRUE(p1.magnitude() < max_radius);
        ASSERT_TRUE(inner_p0.magnitude() < max_radius);
        ASSERT_TRUE(inner_p1.magnitude() < max_radius);
        direction = inner_p1 - inner_p0;
        distance = direction.magnitude();
        direction.normalize();
        Path P(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const * density = dynamic_cast<DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const *>(sector.density.get());
        ASSERT_TRUE(density);
        double rho = density->Evaluate(Vector3D());
        double sum = P.GetColumnDepthInBounds();
        EXPECT_NEAR_REL((inner_p1 - inner_p0).magnitude() * rho * 100, sum, 1e-8);
        P = Path(A, DetectorPosition(p0_det), DetectorPosition(p1_det));
        sum = P.GetColumnDepthInBounds();
        EXPECT_NEAR_REL((p1 - p0).magnitude() * rho * 100, sum, 1e-8);

        P = Path(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        P.EnsureIntersections();
        double extra_distance = distance/3.0;
        double target_distance = distance + extra_distance;
        double target_column_depth = target_distance * rho * 100;
        target_distance = A->DistanceForColumnDepthFromPoint(DetectorPosition(inner_p1_det), DetectorDirection(-direction), target_column_depth);
        EXPECT_NEAR_REL(distance + distance/3.0, target_distance, 1e-8);
        EXPECT_NEAR_REL(target_distance, P.GetDistanceFromEndInReverse(target_column_depth), 1e-8);
        P.ExtendFromStartToColumnDepth(target_column_depth);
        sum = P.GetColumnDepthInBounds();
        EXPECT_NEAR_REL(target_column_depth, sum, 1e-8);
        Vector3D end = inner_p1_det - direction * target_distance;
        EXPECT_NEAR_REL(target_distance, P.GetDistance(), 1e-8);
        ASSERT_TRUE((end - P.GetFirstPoint()).magnitude() < 1e-6 * std::max(end.magnitude(), P.GetFirstPoint()->magnitude()));

        P = Path(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        P.EnsureIntersections();
        extra_distance = -distance/3.0;
        target_distance = distance + extra_distance;
        target_column_depth = target_distance * rho * 100;
        target_distance = A->DistanceForColumnDepthFromPoint(DetectorPosition(inner_p1_det), DetectorDirection(-direction), target_column_depth);
        P.ExtendFromStartToColumnDepth(target_column_depth);
        EXPECT_NEAR_REL(distance - distance/3.0, target_distance, 1e-8);
        EXPECT_NEAR_REL(target_distance, P.GetDistanceFromEndInReverse(target_column_depth), 1e-8);
        end = inner_p1_det - direction * target_distance;
        EXPECT_VECTOR3D_NEAR_REL(inner_p0_det, Vector3D(P.GetFirstPoint()), 1e-8);
        EXPECT_NEAR_REL(distance, P.GetDistance(), 1e-8);

        P = Path(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        P.EnsureIntersections();
        extra_distance = -distance*1.5;
        target_distance = distance + extra_distance;
        target_column_depth = target_distance * rho * 100;
        target_distance = A->DistanceForColumnDepthFromPoint(DetectorPosition(inner_p1_det), DetectorDirection(-direction), target_column_depth);
        P.ExtendFromStartToColumnDepth(target_column_depth);
        EXPECT_NEAR_REL(distance - distance*1.5, target_distance, 1e-8);
        EXPECT_NEAR_REL(target_distance, P.GetDistanceFromEndAlongPath(target_column_depth), 1e-8);
        end = inner_p1_det - direction * target_distance;
        EXPECT_VECTOR3D_NEAR_REL(inner_p0_det, Vector3D(P.GetFirstPoint()), 1e-8);
        EXPECT_NEAR_REL(distance, P.GetDistance(), 1e-8);
    }
}

TEST(PointManipulation, ShrinkFromEndToDistance) {
    std::shared_ptr<const DetectorModel> EMp(new DetectorModel());
    Vector3D B(1,2,3);
    Vector3D C(4,6,8);
    Vector3D direction = C - B;
    double distance = direction.magnitude();
    direction.normalize();

    Path A(EMp, DetectorPosition(B), DetectorPosition(C));

    double target_distance = 101;
    double extra_distance = distance - target_distance;
    A.ShrinkFromEndToDistance(target_distance);

    Vector3D end = C - direction * extra_distance;
    EXPECT_EQ(C, A.GetLastPoint());
    EXPECT_EQ(distance, A.GetDistance());

    A = Path(EMp, DetectorPosition(B), DetectorPosition(C));
    target_distance = 1;
    extra_distance = distance - target_distance;
    end = C - direction * extra_distance;
    A.ShrinkFromEndToDistance(target_distance);
    EXPECT_EQ(end, A.GetLastPoint());
    EXPECT_EQ(distance - extra_distance, A.GetDistance());

    A = Path(EMp, DetectorPosition(B), DetectorPosition(C));
    target_distance = -101;
    extra_distance = distance - target_distance;
    end = C - direction * extra_distance;
    A.ShrinkFromEndToDistance(target_distance);
    EXPECT_EQ(B, A.GetLastPoint());
    EXPECT_EQ(0, A.GetDistance());
}

TEST_F(FakeLegacyDetectorModelTest, ShrinkFromEndToColumnDepth) {
    unsigned int N_rand = 1000;
    for(unsigned int i=0; i<N_rand; ++i) {
        ASSERT_NO_THROW(reset(1, 1));
        std::shared_ptr<DetectorModel> A(new DetectorModel());
        ASSERT_NO_THROW(A->LoadMaterialModel(materials_file));
        double max_depth = 5000;
        max_depth = std::min(max_depth, *std::max_element(layer_radii.begin(), layer_radii.end()));
        double depth = FakeLegacyDetectorModelFile::RandomDouble()*max_depth;
        double ice_angle = -1;
        ASSERT_NO_THROW(A->LoadConcentricShellsFromLegacyFile(model_file, depth, ice_angle));
        std::vector<DetectorSector> sectors = A->GetSectors();
        ASSERT_EQ(2, sectors.size());
        DetectorSector sector = sectors[1];
        Sphere const * sphere = dynamic_cast<Sphere const *>(sector.geo.get());
        ASSERT_TRUE(sphere);
        double max_radius = sphere->GetRadius();
        double min_radius = sphere->GetInnerRadius();
        Vector3D p0 = RandomVector(max_radius, min_radius);
        Vector3D p1 = RandomVector(max_radius, min_radius);
        Vector3D p0_det = A->ToDet(GeometryPosition(p0));
        Vector3D p1_det = A->ToDet(GeometryPosition(p1));
        Vector3D direction = p1 - p0;
        double distance = direction.magnitude();
        direction.normalize();
        Vector3D inner_p0 = p0 + direction * distance / 4.0;
        Vector3D inner_p1 = p1 - direction * distance / 4.0;
        Vector3D inner_p0_det = A->ToDet(GeometryPosition(inner_p0));
        Vector3D inner_p1_det = A->ToDet(GeometryPosition(inner_p1));
        ASSERT_TRUE(p0.magnitude() < max_radius);
        ASSERT_TRUE(p1.magnitude() < max_radius);
        ASSERT_TRUE(inner_p0.magnitude() < max_radius);
        ASSERT_TRUE(inner_p1.magnitude() < max_radius);
        direction = inner_p1 - inner_p0;
        distance = direction.magnitude();
        direction.normalize();
        Path P(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const * density = dynamic_cast<DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const *>(sector.density.get());
        ASSERT_TRUE(density);
        double rho = density->Evaluate(Vector3D());
        double sum = P.GetColumnDepthInBounds();
        EXPECT_NEAR_REL((inner_p1 - inner_p0).magnitude() * rho * 100, sum, 1e-8);
        P = Path(A, DetectorPosition(p0_det), DetectorPosition(p1_det));
        sum = P.GetColumnDepthInBounds();
        EXPECT_NEAR_REL((p1 - p0).magnitude() * rho * 100, sum, 1e-8);

        P = Path(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        P.EnsureIntersections();
        double extra_distance = distance/3.0;
        double extra_column_depth = extra_distance * rho * 100;
        double target_distance = distance - extra_distance;
        double target_column_depth = target_distance * rho * 100;
        P.ShrinkFromEndToColumnDepth(target_column_depth);
        extra_distance = A->DistanceForColumnDepthFromPoint(DetectorPosition(inner_p1_det), DetectorDirection(-direction), extra_column_depth);
        EXPECT_NEAR_REL(distance/3.0, extra_distance, 1e-8);
        Vector3D end = inner_p1_det - direction * extra_distance;
        ASSERT_TRUE((end - P.GetLastPoint()).magnitude() < 1e-6 * std::max(end.magnitude(), P.GetLastPoint()->magnitude()));
        EXPECT_NEAR_REL(distance - extra_distance, P.GetDistance(), 1e-8);

        P = Path(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        P.EnsureIntersections();
        extra_distance = -distance/3.0;
        extra_column_depth = extra_distance * rho * 100;
        target_distance = distance - extra_distance;
        target_column_depth = target_distance * rho * 100;
        P.ShrinkFromEndToColumnDepth(target_column_depth);
        extra_distance = A->DistanceForColumnDepthFromPoint(DetectorPosition(inner_p1_det), DetectorDirection(-direction), extra_column_depth);
        EXPECT_NEAR_REL(-distance/3.0, extra_distance, 1e-8);
        end = inner_p1_det - direction * extra_distance;
        EXPECT_VECTOR3D_NEAR_REL(inner_p1_det, Vector3D(P.GetLastPoint()), 1e-8);
        EXPECT_NEAR_REL(distance, P.GetDistance(), 1e-8);

        P = Path(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        P.EnsureIntersections();
        extra_distance = distance*1.5;
        extra_column_depth = extra_distance * rho * 100;
        target_distance = distance - extra_distance;
        target_column_depth = target_distance * rho * 100;
        P.ShrinkFromEndToColumnDepth(target_column_depth);
        extra_distance = A->DistanceForColumnDepthFromPoint(DetectorPosition(inner_p1_det), DetectorDirection(-direction), extra_column_depth);
        EXPECT_NEAR_REL(distance*1.5, extra_distance, 1e-8);
        end = inner_p1_det - direction * extra_distance;
        EXPECT_VECTOR3D_NEAR_REL(inner_p0_det, Vector3D(P.GetLastPoint()), 1e-8);
        EXPECT_NEAR_REL(0.0, P.GetDistance(), 1e-8);
    }
}

TEST(PointManipulation, ShrinkFromStartToDistance) {
    std::shared_ptr<const DetectorModel> EMp(new DetectorModel());
    Vector3D B(1,2,3);
    Vector3D C(4,6,8);
    Vector3D direction = C - B;
    double distance = direction.magnitude();
    Vector3D reverse = -direction;
    direction.normalize();
    reverse.normalize();

    Path A(EMp, DetectorPosition(B), DetectorPosition(C));

    double target_distance = 101;
    double extra_distance = distance - target_distance;
    A.ShrinkFromStartToDistance(target_distance);
    Vector3D end = B - reverse * extra_distance;
    EXPECT_EQ(B, A.GetFirstPoint());
    EXPECT_EQ(distance, A.GetDistance());

    A = Path(EMp, DetectorPosition(B), DetectorPosition(C));
    target_distance = 1;
    extra_distance = distance - target_distance;
    end = B - reverse * extra_distance;
    A.ShrinkFromStartToDistance(target_distance);
    EXPECT_EQ(end, A.GetFirstPoint());
    EXPECT_EQ(distance - extra_distance, A.GetDistance());

    A = Path(EMp, DetectorPosition(B), DetectorPosition(C));
    target_distance = -101;
    extra_distance = distance - target_distance;
    end = B - reverse * extra_distance;
    A.ShrinkFromStartToDistance(target_distance);
    EXPECT_EQ(C, A.GetFirstPoint());
    EXPECT_EQ(0, A.GetDistance());
}

TEST_F(FakeLegacyDetectorModelTest, ShrinkFromStartToColumnDepth) {
    unsigned int N_rand = 1000;
    for(unsigned int i=0; i<N_rand; ++i) {
        ASSERT_NO_THROW(reset(1, 1));
        std::shared_ptr<DetectorModel> A(new DetectorModel());
        ASSERT_NO_THROW(A->LoadMaterialModel(materials_file));
        double max_depth = 5000;
        max_depth = std::min(max_depth, *std::max_element(layer_radii.begin(), layer_radii.end()));
        double depth = FakeLegacyDetectorModelFile::RandomDouble()*max_depth;
        double ice_angle = -1;
        ASSERT_NO_THROW(A->LoadConcentricShellsFromLegacyFile(model_file, depth, ice_angle));
        std::vector<DetectorSector> sectors = A->GetSectors();
        ASSERT_EQ(2, sectors.size());
        DetectorSector sector = sectors[1];
        Sphere const * sphere = dynamic_cast<Sphere const *>(sector.geo.get());
        ASSERT_TRUE(sphere);
        double max_radius = sphere->GetRadius();
        double min_radius = sphere->GetInnerRadius();
        Vector3D p0 = RandomVector(max_radius, min_radius);
        Vector3D p1 = RandomVector(max_radius, min_radius);
        Vector3D p0_det = A->ToDet(GeometryPosition(p0));
        Vector3D p1_det = A->ToDet(GeometryPosition(p1));
        Vector3D direction = p1 - p0;
        double distance = direction.magnitude();
        direction.normalize();
        Vector3D inner_p0 = p0 + direction * distance / 4.0;
        Vector3D inner_p1 = p1 - direction * distance / 4.0;
        Vector3D inner_p0_det = A->ToDet(GeometryPosition(inner_p0));
        Vector3D inner_p1_det = A->ToDet(GeometryPosition(inner_p1));
        ASSERT_TRUE(p0.magnitude() < max_radius);
        ASSERT_TRUE(p1.magnitude() < max_radius);
        ASSERT_TRUE(inner_p0.magnitude() < max_radius);
        ASSERT_TRUE(inner_p1.magnitude() < max_radius);
        direction = inner_p1 - inner_p0;
        distance = direction.magnitude();
        direction.normalize();
        Path P(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const * density = dynamic_cast<DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const *>(sector.density.get());
        ASSERT_TRUE(density);
        double rho = density->Evaluate(Vector3D());
        double sum = P.GetColumnDepthInBounds();
        EXPECT_NEAR_REL((inner_p1 - inner_p0).magnitude() * rho * 100, sum, 1e-8);
        P = Path(A, DetectorPosition(p0_det), DetectorPosition(p1_det));
        sum = P.GetColumnDepthInBounds();
        EXPECT_NEAR_REL((p1 - p0).magnitude() * rho * 100, sum, 1e-8);

        P = Path(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        P.EnsureIntersections();
        double extra_distance = distance/3.0;
        double target_distance = distance + extra_distance;
        double extra_column_depth = extra_distance * rho * 100;
        double target_column_depth = target_distance * rho * 100;
        extra_distance = A->DistanceForColumnDepthFromPoint(DetectorPosition(inner_p0_det), DetectorDirection(-direction), extra_column_depth);
        EXPECT_NEAR_REL(distance/3.0, extra_distance, 1e-8);
        EXPECT_NEAR_REL(extra_distance, P.GetDistanceFromStartInReverse(extra_column_depth), 1e-8);
        P.ShrinkFromStartToColumnDepth(target_column_depth);
        Vector3D end = inner_p0_det + direction * extra_distance;
        EXPECT_VECTOR3D_NEAR_REL(inner_p0_det, Vector3D(P.GetFirstPoint()), 1e-8);
        EXPECT_NEAR_REL(distance, P.GetDistance(), 1e-8);

        P = Path(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        P.EnsureIntersections();
        extra_distance = -distance/3.0;
        target_distance = distance + extra_distance;
        extra_column_depth = extra_distance * rho * 100;
        target_column_depth = target_distance * rho * 100;
        P.ShrinkFromStartToColumnDepth(target_column_depth);
        extra_distance = A->DistanceForColumnDepthFromPoint(DetectorPosition(inner_p0_det), DetectorDirection(-direction), extra_column_depth);
        EXPECT_NEAR_REL(-distance/3.0, extra_distance, 1e-8);
        end = inner_p0_det - direction * extra_distance;
        ASSERT_TRUE((end - P.GetFirstPoint()).magnitude() < 1e-6 * std::max(end.magnitude(), P.GetFirstPoint()->magnitude()));
        EXPECT_NEAR_REL(distance + extra_distance, P.GetDistance(), 1e-8);

        P = Path(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        P.EnsureIntersections();
        extra_distance = distance*1.5;
        target_distance = distance + extra_distance;
        extra_column_depth = extra_distance * rho * 100;
        target_column_depth = target_distance * rho * 100;
        P.ShrinkFromStartToColumnDepth(target_column_depth);
        extra_distance = A->DistanceForColumnDepthFromPoint(DetectorPosition(inner_p0_det), DetectorDirection(direction), extra_column_depth);
        EXPECT_NEAR_REL(distance*1.5, extra_distance, 1e-8);
        end = inner_p0_det + direction * extra_distance;
        ASSERT_TRUE((inner_p0_det - P.GetFirstPoint()).magnitude() < 1e-6 * std::max(inner_p0.magnitude(), P.GetFirstPoint()->magnitude()));
        EXPECT_NEAR_REL(distance, P.GetDistance(), 1e-8);
    }
}

TEST_F(FakeLegacyDetectorModelTest, GetColumnDepthInBounds)
{
    unsigned int N_rand = 1000;
    for(unsigned int i=0; i<N_rand; ++i) {
        ASSERT_NO_THROW(reset(1, 1));
        std::shared_ptr<DetectorModel> A(new DetectorModel());
        ASSERT_NO_THROW(A->LoadMaterialModel(materials_file));
        double max_depth = 5000;
        max_depth = std::min(max_depth, *std::max_element(layer_radii.begin(), layer_radii.end()));
        double depth = FakeLegacyDetectorModelFile::RandomDouble()*max_depth;
        double ice_angle = -1;
        ASSERT_NO_THROW(A->LoadConcentricShellsFromLegacyFile(model_file, depth, ice_angle));
        std::vector<DetectorSector> sectors = A->GetSectors();
        ASSERT_EQ(2, sectors.size());
        DetectorSector sector = sectors[1];
        Sphere const * sphere = dynamic_cast<Sphere const *>(sector.geo.get());
        ASSERT_TRUE(sphere);
        double max_radius = sphere->GetRadius();
        double min_radius = sphere->GetInnerRadius();
        Vector3D p0 = RandomVector(max_radius, min_radius);
        Vector3D p1 = RandomVector(max_radius, min_radius);
        Vector3D p0_det = A->ToDet(GeometryPosition(p0));
        Vector3D p1_det = A->ToDet(GeometryPosition(p1));
        Vector3D direction = p1 - p0;
        double distance = direction.magnitude();
        direction.normalize();
        Vector3D inner_p0 = p0 + direction * distance / 4.0;
        Vector3D inner_p1 = p1 - direction * distance / 4.0;
        Vector3D inner_p0_det = A->ToDet(GeometryPosition(inner_p0));
        Vector3D inner_p1_det = A->ToDet(GeometryPosition(inner_p1));
        Path P(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const * density = dynamic_cast<DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const *>(sector.density.get());
        ASSERT_TRUE(density);
        double rho = density->Evaluate(Vector3D());
        double sum = P.GetColumnDepthInBounds();
        EXPECT_NEAR_REL((inner_p1 - inner_p0).magnitude() * rho * 100, sum, 1e-8);
    }
}

TEST_F(FakeLegacyDetectorModelTest, GetColumnDepthFromStartInBounds)
{
    unsigned int N_rand = 1000;
    for(unsigned int i=0; i<N_rand; ++i) {
        ASSERT_NO_THROW(reset(1, 1));
        std::shared_ptr<DetectorModel> A(new DetectorModel());
        ASSERT_NO_THROW(A->LoadMaterialModel(materials_file));
        double max_depth = 5000;
        max_depth = std::min(max_depth, *std::max_element(layer_radii.begin(), layer_radii.end()));
        double depth = FakeLegacyDetectorModelFile::RandomDouble()*max_depth;
        double ice_angle = -1;
        ASSERT_NO_THROW(A->LoadConcentricShellsFromLegacyFile(model_file, depth, ice_angle));
        std::vector<DetectorSector> sectors = A->GetSectors();
        ASSERT_EQ(2, sectors.size());
        DetectorSector sector = sectors[1];
        Sphere const * sphere = dynamic_cast<Sphere const *>(sector.geo.get());
        ASSERT_TRUE(sphere);
        double max_radius = sphere->GetRadius();
        double min_radius = sphere->GetInnerRadius();
        Vector3D p0 = RandomVector(max_radius, min_radius);
        Vector3D p1 = RandomVector(max_radius, min_radius);
        Vector3D p0_det = A->ToDet(GeometryPosition(p0));
        Vector3D p1_det = A->ToDet(GeometryPosition(p1));
        Vector3D direction = p1 - p0;
        double distance = direction.magnitude();
        direction.normalize();
        Vector3D inner_p0 = p0 + direction * distance / 4.0;
        Vector3D inner_p1 = p1 - direction * distance / 4.0;
        Vector3D inner_p0_det = A->ToDet(GeometryPosition(inner_p0));
        Vector3D inner_p1_det = A->ToDet(GeometryPosition(inner_p1));
        direction = inner_p1 - inner_p0;
        distance = direction.magnitude();
        direction.normalize();
        Path P(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const * density = dynamic_cast<DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const *>(sector.density.get());
        ASSERT_TRUE(density);
        double rho = density->Evaluate(Vector3D());

        double target_distance = distance / 3.0;
        double target_column_depth = target_distance * rho * 100;
        double sum = P.GetColumnDepthFromStartInBounds(target_distance);
        EXPECT_NEAR(target_column_depth, sum, 1e-6 * std::max(target_column_depth, sum));

        target_distance = -distance / 3.0;
        target_column_depth = target_distance * rho * 100;
        sum = P.GetColumnDepthFromStartInBounds(target_distance);
        EXPECT_NEAR_REL(0.0, sum, 1e-8);

        target_distance = distance * 1.5;
        target_column_depth = target_distance * rho * 100;
        sum = P.GetColumnDepthFromStartInBounds(target_distance);
        EXPECT_NEAR_REL(distance * rho * 100, sum, 1e-8);
    }
}

TEST_F(FakeLegacyDetectorModelTest, GetColumnDepthFromEndInBounds)
{
    unsigned int N_rand = 1000;
    for(unsigned int i=0; i<N_rand; ++i) {
        ASSERT_NO_THROW(reset(1, 1));
        std::shared_ptr<DetectorModel> A(new DetectorModel());
        ASSERT_NO_THROW(A->LoadMaterialModel(materials_file));
        double max_depth = 5000;
        max_depth = std::min(max_depth, *std::max_element(layer_radii.begin(), layer_radii.end()));
        double depth = FakeLegacyDetectorModelFile::RandomDouble()*max_depth;
        double ice_angle = -1;
        ASSERT_NO_THROW(A->LoadConcentricShellsFromLegacyFile(model_file, depth, ice_angle));
        std::vector<DetectorSector> sectors = A->GetSectors();
        ASSERT_EQ(2, sectors.size());
        DetectorSector sector = sectors[1];
        Sphere const * sphere = dynamic_cast<Sphere const *>(sector.geo.get());
        ASSERT_TRUE(sphere);
        double max_radius = sphere->GetRadius();
        double min_radius = sphere->GetInnerRadius();
        Vector3D p0 = RandomVector(max_radius, min_radius);
        Vector3D p1 = RandomVector(max_radius, min_radius);
        Vector3D p0_det = A->ToDet(GeometryPosition(p0));
        Vector3D p1_det = A->ToDet(GeometryPosition(p1));
        Vector3D direction = p1 - p0;
        double distance = direction.magnitude();
        direction.normalize();
        Vector3D inner_p0 = p0 + direction * distance / 4.0;
        Vector3D inner_p1 = p1 - direction * distance / 4.0;
        Vector3D inner_p0_det = A->ToDet(GeometryPosition(inner_p0));
        Vector3D inner_p1_det = A->ToDet(GeometryPosition(inner_p1));
        direction = inner_p1 - inner_p0;
        distance = direction.magnitude();
        direction.normalize();
        Path P(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const * density = dynamic_cast<DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const *>(sector.density.get());
        ASSERT_TRUE(density);
        double rho = density->Evaluate(Vector3D());

        double target_distance = distance / 3.0;
        double target_column_depth = target_distance * rho * 100;
        double sum = P.GetColumnDepthFromEndInBounds(target_distance);
        EXPECT_NEAR(target_column_depth, sum, 1e-6 * std::max(target_column_depth, sum));

        target_distance = -distance / 3.0;
        target_column_depth = target_distance * rho * 100;
        sum = P.GetColumnDepthFromEndInBounds(target_distance);
        EXPECT_NEAR_REL(0.0, sum, 1e-8);

        target_distance = distance * 1.5;
        target_column_depth = target_distance * rho * 100;
        sum = P.GetColumnDepthFromEndInBounds(target_distance);
        EXPECT_NEAR_REL(distance * rho * 100, sum, 1e-8);
    }
}

TEST_F(FakeLegacyDetectorModelTest, GetColumnDepthFromStartAlongPath)
{
    unsigned int N_rand = 1000;
    for(unsigned int i=0; i<N_rand; ++i) {
        ASSERT_NO_THROW(reset(1, 1));
        std::shared_ptr<DetectorModel> A(new DetectorModel());
        ASSERT_NO_THROW(A->LoadMaterialModel(materials_file));
        double max_depth = 5000;
        max_depth = std::min(max_depth, *std::max_element(layer_radii.begin(), layer_radii.end()));
        double depth = FakeLegacyDetectorModelFile::RandomDouble()*max_depth;
        double ice_angle = -1;
        ASSERT_NO_THROW(A->LoadConcentricShellsFromLegacyFile(model_file, depth, ice_angle));
        std::vector<DetectorSector> sectors = A->GetSectors();
        ASSERT_EQ(2, sectors.size());
        DetectorSector sector = sectors[1];
        Sphere const * sphere = dynamic_cast<Sphere const *>(sector.geo.get());
        ASSERT_TRUE(sphere);
        double max_radius = sphere->GetRadius();
        double min_radius = sphere->GetInnerRadius();
        Vector3D p0 = RandomVector(max_radius, min_radius);
        Vector3D p1 = RandomVector(max_radius, min_radius);
        Vector3D p0_det = A->ToDet(GeometryPosition(p0));
        Vector3D p1_det = A->ToDet(GeometryPosition(p1));
        Vector3D direction = p1 - p0;
        double distance = direction.magnitude();
        direction.normalize();
        Vector3D inner_p0 = p0 + direction * distance / 4.0;
        Vector3D inner_p1 = p1 - direction * distance / 4.0;
        Vector3D inner_p0_det = A->ToDet(GeometryPosition(inner_p0));
        Vector3D inner_p1_det = A->ToDet(GeometryPosition(inner_p1));
        direction = inner_p1 - inner_p0;
        distance = direction.magnitude();
        direction.normalize();
        Path P(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const * density = dynamic_cast<DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const *>(sector.density.get());
        ASSERT_TRUE(density);
        double rho = density->Evaluate(Vector3D());

        double target_distance = distance / 3.0;
        double target_column_depth = target_distance * rho * 100;
        double sum = P.GetColumnDepthFromStartAlongPath(target_distance);
        ASSERT_NEAR(target_column_depth, sum, 1e-6 * std::max(std::abs(target_column_depth), std::abs(sum)));

        target_distance = -distance / 3.0;
        target_column_depth = target_distance * rho * 100;
        sum = P.GetColumnDepthFromStartAlongPath(target_distance);
        ASSERT_NEAR(target_column_depth, sum, 1e-6 * std::max(std::abs(target_column_depth), std::abs(sum)));

        target_distance = distance * 1.5;
        target_column_depth = target_distance * rho * 100;
        sum = P.GetColumnDepthFromStartAlongPath(target_distance);
        ASSERT_NEAR(target_column_depth, sum, 1e-6 * std::max(std::abs(target_column_depth), std::abs(sum)));
    }
}

TEST_F(FakeLegacyDetectorModelTest, GetColumnDepthFromEndAlongPath)
{
    unsigned int N_rand = 1000;
    for(unsigned int i=0; i<N_rand; ++i) {
        ASSERT_NO_THROW(reset(1, 1));
        std::shared_ptr<DetectorModel> A(new DetectorModel());
        ASSERT_NO_THROW(A->LoadMaterialModel(materials_file));
        double max_depth = 5000;
        max_depth = std::min(max_depth, *std::max_element(layer_radii.begin(), layer_radii.end()));
        double depth = FakeLegacyDetectorModelFile::RandomDouble()*max_depth;
        double ice_angle = -1;
        ASSERT_NO_THROW(A->LoadConcentricShellsFromLegacyFile(model_file, depth, ice_angle));
        std::vector<DetectorSector> sectors = A->GetSectors();
        ASSERT_EQ(2, sectors.size());
        DetectorSector sector = sectors[1];
        Sphere const * sphere = dynamic_cast<Sphere const *>(sector.geo.get());
        ASSERT_TRUE(sphere);
        double max_radius = sphere->GetRadius();
        double min_radius = sphere->GetInnerRadius();
        Vector3D p0 = RandomVector(max_radius, min_radius);
        Vector3D p1 = RandomVector(max_radius, min_radius);
        Vector3D p0_det = A->ToDet(GeometryPosition(p0));
        Vector3D p1_det = A->ToDet(GeometryPosition(p1));
        Vector3D direction = p1 - p0;
        double distance = direction.magnitude();
        direction.normalize();
        Vector3D inner_p0 = p0 + direction * distance / 4.0;
        Vector3D inner_p1 = p1 - direction * distance / 4.0;
        Vector3D inner_p0_det = A->ToDet(GeometryPosition(inner_p0));
        Vector3D inner_p1_det = A->ToDet(GeometryPosition(inner_p1));
        direction = inner_p1 - inner_p0;
        distance = direction.magnitude();
        direction.normalize();
        Path P(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const * density = dynamic_cast<DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const *>(sector.density.get());
        ASSERT_TRUE(density);
        double rho = density->Evaluate(Vector3D());

        double target_distance = distance / 3.0;
        double target_column_depth = target_distance * rho * 100;
        double sum = P.GetColumnDepthFromEndAlongPath(target_distance);
        ASSERT_NEAR(target_column_depth, sum, 1e-6 * std::max(std::abs(target_column_depth), std::abs(sum)));

        target_distance = -distance / 3.0;
        target_column_depth = target_distance * rho * 100;
        sum = P.GetColumnDepthFromEndAlongPath(target_distance);
        ASSERT_NEAR(target_column_depth, sum, 1e-6 * std::max(std::abs(target_column_depth), std::abs(sum)));

        target_distance = -distance * 1.5;
        target_column_depth = target_distance * rho * 100;
        sum = P.GetColumnDepthFromEndAlongPath(target_distance);
        EXPECT_NEAR(target_column_depth, sum, 1e-6 * std::max(std::abs(target_column_depth), std::abs(sum)));
    }
}

TEST_F(FakeLegacyDetectorModelTest, GetColumnDepthFromStartInReverse)
{
    unsigned int N_rand = 1000;
    for(unsigned int i=0; i<N_rand; ++i) {
        ASSERT_NO_THROW(reset(1, 1));
        std::shared_ptr<DetectorModel> A(new DetectorModel());
        ASSERT_NO_THROW(A->LoadMaterialModel(materials_file));
        double max_depth = 5000;
        max_depth = std::min(max_depth, *std::max_element(layer_radii.begin(), layer_radii.end()));
        double depth = FakeLegacyDetectorModelFile::RandomDouble()*max_depth;
        double ice_angle = -1;
        ASSERT_NO_THROW(A->LoadConcentricShellsFromLegacyFile(model_file, depth, ice_angle));
        std::vector<DetectorSector> sectors = A->GetSectors();
        ASSERT_EQ(2, sectors.size());
        DetectorSector sector = sectors[1];
        Sphere const * sphere = dynamic_cast<Sphere const *>(sector.geo.get());
        ASSERT_TRUE(sphere);
        double max_radius = sphere->GetRadius();
        double min_radius = sphere->GetInnerRadius();
        Vector3D p0 = RandomVector(max_radius, min_radius);
        Vector3D p1 = RandomVector(max_radius, min_radius);
        Vector3D p0_det = A->ToDet(GeometryPosition(p0));
        Vector3D p1_det = A->ToDet(GeometryPosition(p1));
        Vector3D direction = p1 - p0;
        double distance = direction.magnitude();
        direction.normalize();
        Vector3D inner_p0 = p0 + direction * distance / 4.0;
        Vector3D inner_p1 = p1 - direction * distance / 4.0;
        Vector3D inner_p0_det = A->ToDet(GeometryPosition(inner_p0));
        Vector3D inner_p1_det = A->ToDet(GeometryPosition(inner_p1));
        direction = inner_p1 - inner_p0;
        distance = direction.magnitude();
        direction.normalize();
        Path P(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const * density = dynamic_cast<DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const *>(sector.density.get());
        ASSERT_TRUE(density);
        double rho = density->Evaluate(Vector3D());

        double target_distance = distance / 3.0;
        double target_column_depth = target_distance * rho * 100;
        double sum = P.GetColumnDepthFromStartInReverse(target_distance);
        ASSERT_NEAR(target_column_depth, sum, 1e-6 * std::max(std::abs(target_column_depth), std::abs(sum)));

        target_distance = -distance / 3.0;
        target_column_depth = target_distance * rho * 100;
        sum = P.GetColumnDepthFromStartInReverse(target_distance);
        ASSERT_NEAR(target_column_depth, sum, 1e-6 * std::max(std::abs(target_column_depth), std::abs(sum)));

        target_distance = -distance * 1.5;
        target_column_depth = target_distance * rho * 100;
        sum = P.GetColumnDepthFromStartInReverse(target_distance);
        ASSERT_NEAR(target_column_depth, sum, 1e-6 * std::max(std::abs(target_column_depth), std::abs(sum)));
    }
}

TEST_F(FakeLegacyDetectorModelTest, GetColumnDepthFromEndInReverse)
{
    unsigned int N_rand = 1000;
    for(unsigned int i=0; i<N_rand; ++i) {
        ASSERT_NO_THROW(reset(1, 1));
        std::shared_ptr<DetectorModel> A(new DetectorModel());
        ASSERT_NO_THROW(A->LoadMaterialModel(materials_file));
        double max_depth = 5000;
        max_depth = std::min(max_depth, *std::max_element(layer_radii.begin(), layer_radii.end()));
        double depth = FakeLegacyDetectorModelFile::RandomDouble()*max_depth;
        double ice_angle = -1;
        ASSERT_NO_THROW(A->LoadConcentricShellsFromLegacyFile(model_file, depth, ice_angle));
        std::vector<DetectorSector> sectors = A->GetSectors();
        ASSERT_EQ(2, sectors.size());
        DetectorSector sector = sectors[1];
        Sphere const * sphere = dynamic_cast<Sphere const *>(sector.geo.get());
        ASSERT_TRUE(sphere);
        double max_radius = sphere->GetRadius();
        double min_radius = sphere->GetInnerRadius();
        Vector3D p0 = RandomVector(max_radius, min_radius);
        Vector3D p1 = RandomVector(max_radius, min_radius);
        Vector3D p0_det = A->ToDet(GeometryPosition(p0));
        Vector3D p1_det = A->ToDet(GeometryPosition(p1));
        Vector3D direction = p1 - p0;
        double distance = direction.magnitude();
        direction.normalize();
        Vector3D inner_p0 = p0 + direction * distance / 4.0;
        Vector3D inner_p1 = p1 - direction * distance / 4.0;
        Vector3D inner_p0_det = A->ToDet(GeometryPosition(inner_p0));
        Vector3D inner_p1_det = A->ToDet(GeometryPosition(inner_p1));
        direction = inner_p1 - inner_p0;
        distance = direction.magnitude();
        direction.normalize();
        Path P(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const * density = dynamic_cast<DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const *>(sector.density.get());
        ASSERT_TRUE(density);
        double rho = density->Evaluate(Vector3D());

        double target_distance = distance / 3.0;
        double target_column_depth = target_distance * rho * 100;
        double sum = P.GetColumnDepthFromEndInReverse(target_distance);
        ASSERT_NEAR(target_column_depth, sum, 1e-6 * std::max(std::abs(target_column_depth), std::abs(sum)));

        target_distance = -distance / 3.0;
        target_column_depth = target_distance * rho * 100;
        sum = P.GetColumnDepthFromEndInReverse(target_distance);
        ASSERT_NEAR(target_column_depth, sum, 1e-6 * std::max(std::abs(target_column_depth), std::abs(sum)));

        target_distance = distance * 1.5;
        target_column_depth = target_distance * rho * 100;
        sum = P.GetColumnDepthFromEndInReverse(target_distance);
        EXPECT_NEAR(target_column_depth, sum, 1e-6 * std::max(std::abs(target_column_depth), std::abs(sum)));
    }
}

/////////////////////////////////////////////////////////

TEST_F(FakeLegacyDetectorModelTest, GetDistanceFromStartInBounds)
{
    unsigned int N_rand = 1000;
    for(unsigned int i=0; i<N_rand; ++i) {
        ASSERT_NO_THROW(reset(1, 1));
        std::shared_ptr<DetectorModel> A(new DetectorModel());
        ASSERT_NO_THROW(A->LoadMaterialModel(materials_file));
        double max_depth = 5000;
        max_depth = std::min(max_depth, *std::max_element(layer_radii.begin(), layer_radii.end()));
        double depth = FakeLegacyDetectorModelFile::RandomDouble()*max_depth;
        double ice_angle = -1;
        ASSERT_NO_THROW(A->LoadConcentricShellsFromLegacyFile(model_file, depth, ice_angle));
        std::vector<DetectorSector> sectors = A->GetSectors();
        ASSERT_EQ(2, sectors.size());
        DetectorSector sector = sectors[1];
        Sphere const * sphere = dynamic_cast<Sphere const *>(sector.geo.get());
        ASSERT_TRUE(sphere);
        double max_radius = sphere->GetRadius();
        double min_radius = sphere->GetInnerRadius();
        Vector3D p0 = RandomVector(max_radius, min_radius);
        Vector3D p1 = RandomVector(max_radius, min_radius);
        Vector3D p0_det = A->ToDet(GeometryPosition(p0));
        Vector3D p1_det = A->ToDet(GeometryPosition(p1));
        Vector3D direction = p1 - p0;
        double distance = direction.magnitude();
        direction.normalize();
        Vector3D inner_p0 = p0 + direction * distance / 4.0;
        Vector3D inner_p1 = p1 - direction * distance / 4.0;
        Vector3D inner_p0_det = A->ToDet(GeometryPosition(inner_p0));
        Vector3D inner_p1_det = A->ToDet(GeometryPosition(inner_p1));
        direction = inner_p1 - inner_p0;
        distance = direction.magnitude();
        direction.normalize();
        Path P(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const * density = dynamic_cast<DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const *>(sector.density.get());
        ASSERT_TRUE(density);
        double rho = density->Evaluate(Vector3D());

        double target_distance = distance / 3.0;
        double target_column_depth = target_distance * rho * 100;
        double sum = P.GetDistanceFromStartInBounds(target_column_depth);
        EXPECT_NEAR(target_distance, sum, 1e-6 * std::max(target_distance, sum));

        target_distance = -distance / 3.0;
        target_column_depth = target_distance * rho * 100;
        sum = P.GetDistanceFromStartInBounds(target_column_depth);
        EXPECT_NEAR_REL(0.0, sum, 1e-8);

        target_distance = distance * 1.5;
        target_column_depth = target_distance * rho * 100;
        sum = P.GetDistanceFromStartInBounds(target_column_depth);
        EXPECT_NEAR_REL(distance, sum, 1e-8);
    }
}

TEST_F(FakeLegacyDetectorModelTest, GetDistanceFromEndInBounds)
{
    unsigned int N_rand = 1000;
    for(unsigned int i=0; i<N_rand; ++i) {
        ASSERT_NO_THROW(reset(1, 1));
        std::shared_ptr<DetectorModel> A(new DetectorModel());
        ASSERT_NO_THROW(A->LoadMaterialModel(materials_file));
        double max_depth = 5000;
        max_depth = std::min(max_depth, *std::max_element(layer_radii.begin(), layer_radii.end()));
        double depth = FakeLegacyDetectorModelFile::RandomDouble()*max_depth;
        double ice_angle = -1;
        ASSERT_NO_THROW(A->LoadConcentricShellsFromLegacyFile(model_file, depth, ice_angle));
        std::vector<DetectorSector> sectors = A->GetSectors();
        ASSERT_EQ(2, sectors.size());
        DetectorSector sector = sectors[1];
        Sphere const * sphere = dynamic_cast<Sphere const *>(sector.geo.get());
        ASSERT_TRUE(sphere);
        double max_radius = sphere->GetRadius();
        double min_radius = sphere->GetInnerRadius();
        Vector3D p0 = RandomVector(max_radius, min_radius);
        Vector3D p1 = RandomVector(max_radius, min_radius);
        Vector3D p0_det = A->ToDet(GeometryPosition(p0));
        Vector3D p1_det = A->ToDet(GeometryPosition(p1));
        Vector3D direction = p1 - p0;
        double distance = direction.magnitude();
        direction.normalize();
        Vector3D inner_p0 = p0 + direction * distance / 4.0;
        Vector3D inner_p1 = p1 - direction * distance / 4.0;
        Vector3D inner_p0_det = A->ToDet(GeometryPosition(inner_p0));
        Vector3D inner_p1_det = A->ToDet(GeometryPosition(inner_p1));
        direction = inner_p1 - inner_p0;
        distance = direction.magnitude();
        direction.normalize();
        Path P(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const * density = dynamic_cast<DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const *>(sector.density.get());
        ASSERT_TRUE(density);
        double rho = density->Evaluate(Vector3D());

        double target_distance = distance / 3.0;
        double target_column_depth = target_distance * rho * 100;
        double sum = P.GetDistanceFromEndInBounds(target_column_depth);
        EXPECT_NEAR(target_distance, sum, 1e-6 * std::max(target_distance, sum));

        target_distance = -distance / 3.0;
        target_column_depth = target_distance * rho * 100;
        sum = P.GetDistanceFromEndInBounds(target_column_depth);
        EXPECT_NEAR_REL(0.0, sum, 1e-8);

        target_distance = distance * 1.5;
        target_column_depth = target_distance * rho * 100;
        sum = P.GetDistanceFromEndInBounds(target_column_depth);
        EXPECT_NEAR_REL(distance, sum, 1e-8);
    }
}

TEST_F(FakeLegacyDetectorModelTest, GetDistanceFromStartAlongPath)
{
    unsigned int N_rand = 1000;
    for(unsigned int i=0; i<N_rand; ++i) {
        ASSERT_NO_THROW(reset(1, 1));
        std::shared_ptr<DetectorModel> A(new DetectorModel());
        ASSERT_NO_THROW(A->LoadMaterialModel(materials_file));
        double max_depth = 5000;
        max_depth = std::min(max_depth, *std::max_element(layer_radii.begin(), layer_radii.end()));
        double depth = FakeLegacyDetectorModelFile::RandomDouble()*max_depth;
        double ice_angle = -1;
        ASSERT_NO_THROW(A->LoadConcentricShellsFromLegacyFile(model_file, depth, ice_angle));
        std::vector<DetectorSector> sectors = A->GetSectors();
        ASSERT_EQ(2, sectors.size());
        DetectorSector sector = sectors[1];
        Sphere const * sphere = dynamic_cast<Sphere const *>(sector.geo.get());
        ASSERT_TRUE(sphere);
        double max_radius = sphere->GetRadius();
        double min_radius = sphere->GetInnerRadius();
        Vector3D p0 = RandomVector(max_radius, min_radius);
        Vector3D p1 = RandomVector(max_radius, min_radius);
        Vector3D p0_det = A->ToDet(GeometryPosition(p0));
        Vector3D p1_det = A->ToDet(GeometryPosition(p1));
        Vector3D direction = p1 - p0;
        double distance = direction.magnitude();
        direction.normalize();
        Vector3D inner_p0 = p0 + direction * distance / 4.0;
        Vector3D inner_p1 = p1 - direction * distance / 4.0;
        Vector3D inner_p0_det = A->ToDet(GeometryPosition(inner_p0));
        Vector3D inner_p1_det = A->ToDet(GeometryPosition(inner_p1));
        direction = inner_p1 - inner_p0;
        distance = direction.magnitude();
        direction.normalize();
        Path P(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const * density = dynamic_cast<DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const *>(sector.density.get());
        ASSERT_TRUE(density);
        double rho = density->Evaluate(Vector3D());

        double target_distance = distance / 3.0;
        double target_column_depth = target_distance * rho * 100;
        double sum = P.GetDistanceFromStartAlongPath(target_column_depth);
        ASSERT_NEAR(target_distance, sum, 1e-6 * std::max(std::abs(target_distance), std::abs(sum)));

        target_distance = -distance / 3.0;
        target_column_depth = target_distance * rho * 100;
        sum = P.GetDistanceFromStartAlongPath(target_column_depth);
        ASSERT_NEAR(target_distance, sum, 1e-6 * std::max(std::abs(target_distance), std::abs(sum)));

        target_distance = distance * 1.5;
        target_column_depth = target_distance * rho * 100;
        sum = P.GetDistanceFromStartAlongPath(target_column_depth);
        ASSERT_NEAR(target_distance, sum, 1e-6 * std::max(std::abs(target_distance), std::abs(sum)));
    }
}

TEST_F(FakeLegacyDetectorModelTest, GetDistanceFromEndAlongPath)
{
    unsigned int N_rand = 1000;
    for(unsigned int i=0; i<N_rand; ++i) {
        ASSERT_NO_THROW(reset(1, 1));
        std::shared_ptr<DetectorModel> A(new DetectorModel());
        ASSERT_NO_THROW(A->LoadMaterialModel(materials_file));
        double max_depth = 5000;
        max_depth = std::min(max_depth, *std::max_element(layer_radii.begin(), layer_radii.end()));
        double depth = FakeLegacyDetectorModelFile::RandomDouble()*max_depth;
        double ice_angle = -1;
        ASSERT_NO_THROW(A->LoadConcentricShellsFromLegacyFile(model_file, depth, ice_angle));
        std::vector<DetectorSector> sectors = A->GetSectors();
        ASSERT_EQ(2, sectors.size());
        DetectorSector sector = sectors[1];
        Sphere const * sphere = dynamic_cast<Sphere const *>(sector.geo.get());
        ASSERT_TRUE(sphere);
        double max_radius = sphere->GetRadius();
        double min_radius = sphere->GetInnerRadius();
        Vector3D p0 = RandomVector(max_radius, min_radius);
        Vector3D p1 = RandomVector(max_radius, min_radius);
        Vector3D p0_det = A->ToDet(GeometryPosition(p0));
        Vector3D p1_det = A->ToDet(GeometryPosition(p1));
        Vector3D direction = p1 - p0;
        double distance = direction.magnitude();
        direction.normalize();
        Vector3D inner_p0 = p0 + direction * distance / 4.0;
        Vector3D inner_p1 = p1 - direction * distance / 4.0;
        Vector3D inner_p0_det = A->ToDet(GeometryPosition(inner_p0));
        Vector3D inner_p1_det = A->ToDet(GeometryPosition(inner_p1));
        direction = inner_p1 - inner_p0;
        distance = direction.magnitude();
        direction.normalize();
        Path P(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const * density = dynamic_cast<DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const *>(sector.density.get());
        ASSERT_TRUE(density);
        double rho = density->Evaluate(Vector3D());

        double target_distance = distance / 3.0;
        double target_column_depth = target_distance * rho * 100;
        double sum = P.GetDistanceFromEndAlongPath(target_column_depth);
        ASSERT_NEAR(target_distance, sum, 1e-6 * std::max(std::abs(target_distance), std::abs(sum)));

        target_distance = -distance / 3.0;
        target_column_depth = target_distance * rho * 100;
        sum = P.GetDistanceFromEndAlongPath(target_column_depth);
        ASSERT_NEAR(target_distance, sum, 1e-6 * std::max(std::abs(target_distance), std::abs(sum)));

        target_distance = -distance * 1.5;
        target_column_depth = target_distance * rho * 100;
        sum = P.GetDistanceFromEndAlongPath(target_column_depth);
        EXPECT_NEAR(target_distance, sum, 1e-6 * std::max(std::abs(target_distance), std::abs(sum)));
    }
}

TEST_F(FakeLegacyDetectorModelTest, GetDistanceFromStartInReverse)
{
    unsigned int N_rand = 1000;
    for(unsigned int i=0; i<N_rand; ++i) {
        ASSERT_NO_THROW(reset(1, 1));
        std::shared_ptr<DetectorModel> A(new DetectorModel());
        ASSERT_NO_THROW(A->LoadMaterialModel(materials_file));
        double max_depth = 5000;
        max_depth = std::min(max_depth, *std::max_element(layer_radii.begin(), layer_radii.end()));
        double depth = FakeLegacyDetectorModelFile::RandomDouble()*max_depth;
        double ice_angle = -1;
        ASSERT_NO_THROW(A->LoadConcentricShellsFromLegacyFile(model_file, depth, ice_angle));
        std::vector<DetectorSector> sectors = A->GetSectors();
        ASSERT_EQ(2, sectors.size());
        DetectorSector sector = sectors[1];
        Sphere const * sphere = dynamic_cast<Sphere const *>(sector.geo.get());
        ASSERT_TRUE(sphere);
        double max_radius = sphere->GetRadius();
        double min_radius = sphere->GetInnerRadius();
        Vector3D p0 = RandomVector(max_radius, min_radius);
        Vector3D p1 = RandomVector(max_radius, min_radius);
        Vector3D p0_det = A->ToDet(GeometryPosition(p0));
        Vector3D p1_det = A->ToDet(GeometryPosition(p1));
        Vector3D direction = p1 - p0;
        double distance = direction.magnitude();
        direction.normalize();
        Vector3D inner_p0 = p0 + direction * distance / 4.0;
        Vector3D inner_p1 = p1 - direction * distance / 4.0;
        Vector3D inner_p0_det = A->ToDet(GeometryPosition(inner_p0));
        Vector3D inner_p1_det = A->ToDet(GeometryPosition(inner_p1));
        direction = inner_p1 - inner_p0;
        distance = direction.magnitude();
        direction.normalize();
        Path P(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const * density = dynamic_cast<DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const *>(sector.density.get());
        ASSERT_TRUE(density);
        double rho = density->Evaluate(Vector3D());

        double target_distance = distance / 3.0;
        double target_column_depth = target_distance * rho * 100;
        double sum = P.GetDistanceFromStartInReverse(target_column_depth);
        ASSERT_NEAR(target_distance, sum, 1e-6 * std::max(std::abs(target_distance), std::abs(sum)));

        target_distance = -distance / 3.0;
        target_column_depth = target_distance * rho * 100;
        sum = P.GetDistanceFromStartInReverse(target_column_depth);
        ASSERT_NEAR(target_distance, sum, 1e-6 * std::max(std::abs(target_distance), std::abs(sum)));

        target_distance = -distance * 1.5;
        target_column_depth = target_distance * rho * 100;
        sum = P.GetDistanceFromStartInReverse(target_column_depth);
        ASSERT_NEAR(target_distance, sum, 1e-6 * std::max(std::abs(target_distance), std::abs(sum)));
    }
}

TEST_F(FakeLegacyDetectorModelTest, GetDistanceFromEndInReverse)
{
    unsigned int N_rand = 1000;
    for(unsigned int i=0; i<N_rand; ++i) {
        ASSERT_NO_THROW(reset(1, 1));
        std::shared_ptr<DetectorModel> A(new DetectorModel());
        ASSERT_NO_THROW(A->LoadMaterialModel(materials_file));
        double max_depth = 5000;
        max_depth = std::min(max_depth, *std::max_element(layer_radii.begin(), layer_radii.end()));
        double depth = FakeLegacyDetectorModelFile::RandomDouble()*max_depth;
        double ice_angle = -1;
        ASSERT_NO_THROW(A->LoadConcentricShellsFromLegacyFile(model_file, depth, ice_angle));
        std::vector<DetectorSector> sectors = A->GetSectors();
        ASSERT_EQ(2, sectors.size());
        DetectorSector sector = sectors[1];
        Sphere const * sphere = dynamic_cast<Sphere const *>(sector.geo.get());
        ASSERT_TRUE(sphere);
        double max_radius = sphere->GetRadius();
        double min_radius = sphere->GetInnerRadius();
        Vector3D p0 = RandomVector(max_radius, min_radius);
        Vector3D p1 = RandomVector(max_radius, min_radius);
        Vector3D p0_det = A->ToDet(GeometryPosition(p0));
        Vector3D p1_det = A->ToDet(GeometryPosition(p1));
        Vector3D direction = p1 - p0;
        double distance = direction.magnitude();
        direction.normalize();
        Vector3D inner_p0 = p0 + direction * distance / 4.0;
        Vector3D inner_p1 = p1 - direction * distance / 4.0;
        Vector3D inner_p0_det = A->ToDet(GeometryPosition(inner_p0));
        Vector3D inner_p1_det = A->ToDet(GeometryPosition(inner_p1));
        direction = inner_p1 - inner_p0;
        distance = direction.magnitude();
        direction.normalize();
        Path P(A, DetectorPosition(inner_p0_det), DetectorPosition(inner_p1_det));
        DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const * density = dynamic_cast<DensityDistribution1D<CartesianAxis1D,ConstantDistribution1D> const *>(sector.density.get());
        ASSERT_TRUE(density);
        double rho = density->Evaluate(Vector3D());

        double target_distance = distance / 3.0;
        double target_column_depth = target_distance * rho * 100;
        double sum = P.GetDistanceFromEndInReverse(target_column_depth);
        ASSERT_NEAR(target_distance, sum, 1e-6 * std::max(std::abs(target_distance), std::abs(sum)));

        target_distance = -distance / 3.0;
        target_column_depth = target_distance * rho * 100;
        sum = P.GetDistanceFromEndInReverse(target_column_depth);
        ASSERT_NEAR(target_distance, sum, 1e-6 * std::max(std::abs(target_distance), std::abs(sum)));

        target_distance = distance * 1.5;
        target_column_depth = target_distance * rho * 100;
        sum = P.GetDistanceFromEndInReverse(target_column_depth);
        EXPECT_NEAR(target_distance, sum, 1e-6 * std::max(std::abs(target_distance), std::abs(sum)));
    }
}


// ---------------------------------------------------------------------------
// IsWithinBounds tolerance for short paths
// ---------------------------------------------------------------------------

TEST(IsWithinBounds, PointAtStart) {
    // A path from (0,0,0) to (0,0,1) along z-axis.
    // A point exactly at the start should be within bounds.
    std::shared_ptr<const DetectorModel> model(new DetectorModel());
    Vector3D start(0, 0, 0);
    Vector3D end(0, 0, 1);
    Path path(model, DetectorPosition(start), DetectorPosition(end));
    EXPECT_TRUE(path.IsWithinBounds(DetectorPosition(start)));
}

TEST(IsWithinBounds, PointAtEnd) {
    std::shared_ptr<const DetectorModel> model(new DetectorModel());
    Vector3D start(0, 0, 0);
    Vector3D end(0, 0, 1);
    Path path(model, DetectorPosition(start), DetectorPosition(end));
    EXPECT_TRUE(path.IsWithinBounds(DetectorPosition(end)));
}

TEST(IsWithinBounds, ShortPathPointAtStart) {
    // Very short path (1e-6 m = 1 micron), simulating a short decay length.
    // The point at the start should be within bounds despite rounding.
    std::shared_ptr<const DetectorModel> model(new DetectorModel());
    Vector3D start(100.0, 200.0, 300.0);
    Vector3D dir(0, 0, 1);
    double distance = 1e-6;  // 1 micron
    Vector3D end = start + distance * dir;
    Path path(model, DetectorPosition(start), DetectorPosition(end));
    EXPECT_TRUE(path.IsWithinBounds(DetectorPosition(start)));
}

TEST(IsWithinBounds, ShortPathPointAtEnd) {
    std::shared_ptr<const DetectorModel> model(new DetectorModel());
    Vector3D start(100.0, 200.0, 300.0);
    Vector3D dir(0, 0, 1);
    double distance = 1e-6;
    Vector3D end = start + distance * dir;
    Path path(model, DetectorPosition(start), DetectorPosition(end));
    EXPECT_TRUE(path.IsWithinBounds(DetectorPosition(end)));
}

TEST(IsWithinBounds, PointOutside) {
    std::shared_ptr<const DetectorModel> model(new DetectorModel());
    Vector3D start(0, 0, 0);
    Vector3D end(0, 0, 1);
    Path path(model, DetectorPosition(start), DetectorPosition(end));
    // Point behind the start
    EXPECT_FALSE(path.IsWithinBounds(DetectorPosition(Vector3D(0, 0, -0.1))));
    // Point beyond the end
    EXPECT_FALSE(path.IsWithinBounds(DetectorPosition(Vector3D(0, 0, 1.1))));
}

// --- Path intersection reuse tests ---

TEST(IntersectionReuse, CollinearSameDirection) {
    // SetPointsWithRay on a collinear ray should reuse cached intersections
    std::shared_ptr<const DetectorModel> model(new DetectorModel());

    Vector3D origin(0, 0, 0);
    Vector3D dir(0, 0, 1);
    double dist = 100.0;

    Path path(model, GeometryPosition(origin), GeometryDirection(dir), dist);
    path.EnsureIntersections();
    EXPECT_TRUE(path.HasIntersections());

    // Shift origin along the same line
    Vector3D new_origin(0, 0, 50);
    path.SetPointsWithRay(GeometryPosition(new_origin), GeometryDirection(dir), dist);
    // Intersections should be reused (still set)
    EXPECT_TRUE(path.HasIntersections());
}

TEST(IntersectionReuse, CollinearReverseDirection) {
    // Same line but reversed direction should still reuse
    std::shared_ptr<const DetectorModel> model(new DetectorModel());

    Vector3D origin(0, 0, 0);
    Vector3D dir(0, 0, 1);
    double dist = 100.0;

    Path path(model, GeometryPosition(origin), GeometryDirection(dir), dist);
    path.EnsureIntersections();
    EXPECT_TRUE(path.HasIntersections());

    // Same line, reversed direction
    Vector3D rev_dir(0, 0, -1);
    path.SetPointsWithRay(GeometryPosition(origin), GeometryDirection(rev_dir), dist);
    EXPECT_TRUE(path.HasIntersections());
}

TEST(IntersectionReuse, NonCollinearInvalidates) {
    // A non-collinear ray should invalidate the cached intersections
    std::shared_ptr<const DetectorModel> model(new DetectorModel());

    Vector3D origin(0, 0, 0);
    Vector3D dir(0, 0, 1);
    double dist = 100.0;

    Path path(model, GeometryPosition(origin), GeometryDirection(dir), dist);
    path.EnsureIntersections();
    EXPECT_TRUE(path.HasIntersections());

    // Different direction (perpendicular)
    Vector3D perp_dir(1, 0, 0);
    path.SetPointsWithRay(GeometryPosition(origin), GeometryDirection(perp_dir), dist);
    EXPECT_FALSE(path.HasIntersections());
}

TEST(IntersectionReuse, ParallelButOffsetInvalidates) {
    // Parallel but offset from the line should invalidate
    std::shared_ptr<const DetectorModel> model(new DetectorModel());

    Vector3D origin(0, 0, 0);
    Vector3D dir(0, 0, 1);
    double dist = 100.0;

    Path path(model, GeometryPosition(origin), GeometryDirection(dir), dist);
    path.EnsureIntersections();
    EXPECT_TRUE(path.HasIntersections());

    // Same direction but shifted perpendicular by 1m
    Vector3D offset_origin(1.0, 0, 0);
    path.SetPointsWithRay(GeometryPosition(offset_origin), GeometryDirection(dir), dist);
    EXPECT_FALSE(path.HasIntersections());
}

// --- Path collinearity tolerance at large offsets (#20) ---

TEST(IntersectionReuse, LargeOffsetCollinear) {
    // At IceCube scale (~1e6 m offsets), a truly collinear ray should reuse
    std::shared_ptr<const DetectorModel> model(new DetectorModel());

    Vector3D origin(0, 0, 0);
    Vector3D dir(0, 0, 1);
    double dist = 100.0;

    Path path(model, GeometryPosition(origin), GeometryDirection(dir), dist);
    path.EnsureIntersections();
    EXPECT_TRUE(path.HasIntersections());

    // Move 1e6 meters along the same line -- should still reuse
    Vector3D far_origin(0, 0, 1e6);
    path.SetPointsWithRay(GeometryPosition(far_origin), GeometryDirection(dir), dist);
    EXPECT_TRUE(path.HasIntersections());
}

TEST(IntersectionReuse, LargeOffsetNearlyParallelRejects) {
    // At large offset, a ray that is nearly parallel but slightly off-line
    // should NOT reuse if the perpendicular distance exceeds the tolerance.
    std::shared_ptr<const DetectorModel> model(new DetectorModel());

    Vector3D origin(0, 0, 0);
    Vector3D dir(0, 0, 1);
    double dist = 100.0;

    Path path(model, GeometryPosition(origin), GeometryDirection(dir), dist);
    path.EnsureIntersections();
    EXPECT_TRUE(path.HasIntersections());

    // Origin at (10, 0, 1e6) -- 10m perpendicular offset at 1e6m along the line.
    // Tolerance is 1e-6 * (1 + 1e6) ~ 1.0m. 10m > 1m so should NOT reuse.
    Vector3D far_offset_origin(10.0, 0, 1e6);
    path.SetPointsWithRay(GeometryPosition(far_offset_origin), GeometryDirection(dir), dist);
    EXPECT_FALSE(path.HasIntersections());
}

TEST(IntersectionReuse, LargeOffsetSmallPerpAccepts) {
    // At large offset, a small perpendicular offset within tolerance should reuse
    std::shared_ptr<const DetectorModel> model(new DetectorModel());

    Vector3D origin(0, 0, 0);
    Vector3D dir(0, 0, 1);
    double dist = 100.0;

    Path path(model, GeometryPosition(origin), GeometryDirection(dir), dist);
    path.EnsureIntersections();
    EXPECT_TRUE(path.HasIntersections());

    // Origin at (0.5, 0, 1e6) -- 0.5m perpendicular offset at 1e6m along the line.
    // Tolerance is 1e-6 * (1 + 1e6) ~ 1.0m. 0.5m < 1m so should reuse.
    Vector3D far_small_offset(0.5, 0, 1e6);
    path.SetPointsWithRay(GeometryPosition(far_small_offset), GeometryDirection(dir), dist);
    EXPECT_TRUE(path.HasIntersections());
}

// --- Tests demonstrating tolerance scaling risks ---

TEST(IntersectionReuse, ToleranceScalesWithOffset) {
    // Verify the tolerance formula 1e-6*(1+|offset|) at several offset magnitudes.
    // At large offsets the allowed perpendicular reuse distance grows,
    // which could mask sub-meter geometry features.
    std::shared_ptr<const DetectorModel> model(new DetectorModel());
    Vector3D origin(0, 0, 0);
    Vector3D dir(0, 0, 1);
    double dist = 100.0;

    double offsets[] = {0, 1e2, 1e4, 1e6};
    for(double z_off : offsets) {
        Path path(model, GeometryPosition(origin), GeometryDirection(dir), dist);
        path.EnsureIntersections();

        double tol = 1e-6 * (1.0 + z_off);
        // Just under tolerance: should reuse
        Vector3D near_origin(tol * 0.5, 0, z_off);
        path.SetPointsWithRay(GeometryPosition(near_origin), GeometryDirection(dir), dist);
        EXPECT_TRUE(path.HasIntersections())
            << "Should reuse at z_off=" << z_off << " perp=" << tol * 0.5;

        // Re-establish cache
        path.SetPointsWithRay(GeometryPosition(origin), GeometryDirection(dir), dist);
        path.EnsureIntersections();

        // Just over tolerance: should invalidate
        Vector3D far_origin(tol * 2.0, 0, z_off);
        path.SetPointsWithRay(GeometryPosition(far_origin), GeometryDirection(dir), dist);
        EXPECT_FALSE(path.HasIntersections())
            << "Should invalidate at z_off=" << z_off << " perp=" << tol * 2.0;
    }
}

TEST(IntersectionReuse, DirectionToleranceTight) {
    // Verify that even a small direction change invalidates the cache
    std::shared_ptr<const DetectorModel> model(new DetectorModel());
    Vector3D origin(0, 0, 0);
    Vector3D dir(0, 0, 1);
    double dist = 100.0;

    Path path(model, GeometryPosition(origin), GeometryDirection(dir), dist);
    path.EnsureIntersections();

    // Direction 1e-4 radians off: should invalidate
    double angle = 1e-4;
    Vector3D tilted_dir(std::sin(angle), 0, std::cos(angle));
    path.SetPointsWithRay(GeometryPosition(origin), GeometryDirection(tilted_dir), dist);
    EXPECT_FALSE(path.HasIntersections())
        << "Small direction change (1e-4 rad) should invalidate cache";
}

TEST(IntersectionReuse, ScaleDocumentation) {
    // Document the tolerance behavior at various scales for future reference.
    // At Earth-radius scale offsets (6.4e6m), the tolerance is ~6.4m.
    // Any two parallel rays within 6.4m perpendicular offset
    // share cached intersections.
    std::shared_ptr<const DetectorModel> model(new DetectorModel());
    Vector3D dir(0, 0, 1);
    double dist = 100.0;

    double earth_offset = 6.4e6;
    double expected_tol = 1e-6 * (1.0 + earth_offset);

    Path path(model, GeometryPosition(Vector3D(0,0,0)), GeometryDirection(dir), dist);
    path.EnsureIntersections();

    // A 3m perpendicular offset at Earth-radius scale reuses (3 < 6.4)
    Vector3D offset_3m(3.0, 0, earth_offset);
    path.SetPointsWithRay(GeometryPosition(offset_3m), GeometryDirection(dir), dist);
    EXPECT_TRUE(path.HasIntersections())
        << "3m offset at Earth scale reuses cache (tolerance=" << expected_tol << "m)";

    // Re-establish
    path.SetPointsWithRay(GeometryPosition(Vector3D(0,0,0)), GeometryDirection(dir), dist);
    path.EnsureIntersections();

    // A 10m perpendicular offset at Earth-radius scale should NOT reuse
    Vector3D offset_10m(10.0, 0, earth_offset);
    path.SetPointsWithRay(GeometryPosition(offset_10m), GeometryDirection(dir), dist);
    EXPECT_FALSE(path.HasIntersections())
        << "10m offset at Earth scale should invalidate (tolerance=" << expected_tol << "m)";
}

TEST(IntersectionReuse, AntiparallelReuse) {
    // Verify that anti-parallel (reversed) direction reuses cache
    std::shared_ptr<const DetectorModel> model(new DetectorModel());
    Vector3D origin(0, 0, 0);
    Vector3D dir(0, 0, 1);
    double dist = 100.0;

    Path path(model, GeometryPosition(origin), GeometryDirection(dir), dist);
    path.EnsureIntersections();

    // Reverse direction on the same line should reuse
    Vector3D rev_dir(0, 0, -1);
    path.SetPointsWithRay(GeometryPosition(origin), GeometryDirection(rev_dir), dist);
    EXPECT_TRUE(path.HasIntersections())
        << "Anti-parallel direction on same line should reuse";
}

TEST(IntersectionReuse, DiagonalRayCollinearity) {
    // Test with non-axis-aligned rays
    std::shared_ptr<const DetectorModel> model(new DetectorModel());
    Vector3D dir(1, 1, 1);
    double mag = std::sqrt(3.0);
    dir = Vector3D(dir.GetX()/mag, dir.GetY()/mag, dir.GetZ()/mag);
    double dist = 100.0;

    Vector3D origin(0, 0, 0);
    Path path(model, GeometryPosition(origin), GeometryDirection(dir), dist);
    path.EnsureIntersections();

    // Move along the diagonal line: should reuse
    double shift = 1000.0;
    Vector3D shifted(dir.GetX()*shift, dir.GetY()*shift, dir.GetZ()*shift);
    path.SetPointsWithRay(GeometryPosition(shifted), GeometryDirection(dir), dist);
    EXPECT_TRUE(path.HasIntersections())
        << "Shift along diagonal line should reuse";

    // Re-establish
    path.SetPointsWithRay(GeometryPosition(origin), GeometryDirection(dir), dist);
    path.EnsureIntersections();

    // Move perpendicular to the diagonal: should invalidate
    // Perpendicular to (1,1,1) is e.g. (1,-1,0)/sqrt(2)
    double perp_dist = 5.0;
    Vector3D perp(perp_dist/std::sqrt(2.0), -perp_dist/std::sqrt(2.0), 0);
    path.SetPointsWithRay(GeometryPosition(perp), GeometryDirection(dir), dist);
    EXPECT_FALSE(path.HasIntersections())
        << "5m perpendicular shift from diagonal should invalidate";
}

// NOTE: SetDetectorModel does NOT currently invalidate cached intersections.
// A collinear SetPointsWithRay after a model swap will reuse stale hits.
// This is a known limitation (the supported pattern is to set the model
// before any ray calls). Uncomment the test below if/when SetDetectorModel
// is updated to clear set_intersections_.
//
// TEST(IntersectionReuse, DetectorModelChangeInvalidates) {
//     std::shared_ptr<const DetectorModel> model1(new DetectorModel());
//     std::shared_ptr<const DetectorModel> model2(new DetectorModel());
//     Path path(model1);
//     path.SetPointsWithRay(GeometryPosition(Vector3D(-1, 0, 0)),
//                           GeometryDirection(Vector3D(1, 0, 0)), 2.0);
//     path.EnsureIntersections();
//     ASSERT_TRUE(path.HasIntersections());
//     path.SetDetectorModel(model2);
//     EXPECT_FALSE(path.HasIntersections());
// }

TEST(IntersectionReuse, SameDetectorModelKeepsIntersections) {
    std::shared_ptr<const DetectorModel> model(new DetectorModel());
    Path path(model);
    path.SetPointsWithRay(GeometryPosition(Vector3D(-1, 0, 0)),
                          GeometryDirection(Vector3D(1, 0, 0)), 2.0);
    path.EnsureIntersections();
    ASSERT_TRUE(path.HasIntersections());

    path.SetDetectorModel(model);
    EXPECT_TRUE(path.HasIntersections());
}

int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}


// ---------------------------------------------------------------------------
// Depth profile: the start queries of Path against the full sector walk
// ---------------------------------------------------------------------------

namespace {

using siren::dataclasses::ParticleType;
using siren::math::Vector3D;

// Nested spheres about the origin, from outside in: constant air, exponential
// rock, polynomial ice and constant water, then a nearly empty argon sphere off-center.
// Density in g/cm^3, radii in m.
std::shared_ptr<DetectorModel> LayeredSphereDetector() {
    auto model = std::make_shared<DetectorModel>();
    MaterialModel materials;
    materials.AddMaterial("AIR", {{static_cast<int>(ParticleType::O16Nucleus), 0.2}, {static_cast<int>(ParticleType::HNucleus), 0.8}});
    materials.AddMaterial("ROCK", {{static_cast<int>(ParticleType::O16Nucleus), 1.0}});
    materials.AddMaterial("ICE", {{static_cast<int>(ParticleType::O16Nucleus), 1.0 / 3.0}, {static_cast<int>(ParticleType::HNucleus), 2.0 / 3.0}});
    materials.AddMaterial("VACUUM", {{static_cast<int>(ParticleType::Ar40Nucleus), 1.0}});
    model->SetMaterials(materials);

    auto add = [&](std::string const & name, int level, std::string const & material, Sphere const & sphere,
            std::shared_ptr<const DensityDistribution> density) {
        DetectorSector sector;
        sector.name = name;
        sector.level = level;
        sector.material_id = model->GetMaterials().GetMaterialId(material);
        sector.geo = sphere.create();
        sector.density = density;
        model->AddSector(sector);
    };
    Vector3D origin(0, 0, 0);
    add("air", -1, "AIR", Sphere(origin, 1000.0, 0.0),
        DensityDistribution1D<RadialAxis1D, ConstantDistribution1D>(RadialAxis1D(origin), ConstantDistribution1D(0.0012)).create());
    add("rock", 0, "ROCK", Sphere(origin, 600.0, 0.0),
        DensityDistribution1D<RadialAxis1D, ExponentialDistribution1D>(RadialAxis1D(origin), ExponentialDistribution1D(-1.0 / 400.0, 2.6, 0.0)).create());
    add("ice", 1, "ICE", Sphere(origin, 300.0, 0.0),
        DensityDistribution1D<RadialAxis1D, PolynomialDistribution1D>(RadialAxis1D(origin), PolynomialDistribution1D(std::vector<double>{0.95, -1e-4, 2e-7})).create());
    add("water", 2, "ICE", Sphere(origin, 100.0, 0.0),
        DensityDistribution1D<RadialAxis1D, ConstantDistribution1D>(RadialAxis1D(origin), ConstantDistribution1D(1.0)).create());
    add("vacuum", 3, "VACUUM", Sphere(Vector3D(30, -20, 10), 40.0, 0.0),
        DensityDistribution1D<RadialAxis1D, ConstantDistribution1D>(RadialAxis1D(origin), ConstantDistribution1D(1e-9)).create());
    return model;
}

double RelativeDifference(double a, double b) {
    if(a == b) return 0.0;
    return std::abs(a - b) / std::max(std::abs(a), std::abs(b));
}

}

// For random rays, the depth and distance queries from the start of a Path agree
// with DetectorModel's own walk. Distances use the same arithmetic and are equal.
// Depths differ by the walk's rounding of the length from its end points.
TEST(DepthProfile, StartQueriesMatchTheSectorWalk) {
    auto model = LayeredSphereDetector();
    std::mt19937 rng(2468);
    std::uniform_real_distribution<double> uniform(0.0, 1.0);
    std::vector<std::vector<ParticleType>> target_sets = {
        {ParticleType::O16Nucleus, ParticleType::HNucleus},
        {ParticleType::HNucleus},
        {ParticleType::Ar40Nucleus, ParticleType::O16Nucleus, ParticleType::HNucleus}};
    std::vector<std::vector<double>> cross_section_sets = {{1e-30, 3e-31}, {2e-30}, {5e-29, 1e-30, 4e-31}};
    std::vector<double> decay_lengths = {std::numeric_limits<double>::infinity(), 250.0, 1e5};

    double largest_depth_difference = 0.0;
    double largest_distance_difference = 0.0;
    for(unsigned int ray = 0; ray < 300; ++ray) {
        double cos_theta = 2 * uniform(rng) - 1;
        double phi = 2 * M_PI * uniform(rng);
        double sin_theta = std::sqrt(1 - cos_theta * cos_theta);
        Vector3D direction(sin_theta * std::cos(phi), sin_theta * std::sin(phi), cos_theta);
        Vector3D start(1200 * (uniform(rng) - 0.5), 1200 * (uniform(rng) - 0.5), 1200 * (uniform(rng) - 0.5));
        double length = 1500 * uniform(rng) + 1.0;
        DetectorPosition first(start);
        DetectorDirection ray_direction(direction);
        DetectorPosition last(start + direction * length);

        Path path(model, first, ray_direction, length);
        // the reference walk uses the path's own normalized ray and intersections
        first = path.GetFirstPoint();
        ray_direction = path.GetDirection();
        last = path.GetLastPoint();
        start = first;
        direction = ray_direction;
        path.EnsureIntersections();
        auto intersections = path.GetIntersections();
        unsigned int k = ray % 3;
        auto const & targets = target_sets[k];
        auto const & cross_sections = cross_section_sets[k];
        double decay_length = decay_lengths[(ray / 3) % 3];

        double total = path.GetInteractionDepthInBounds(targets, cross_sections, decay_length);
        double expected_total = model->GetInteractionDepthInCGS(intersections, first, last, targets, cross_sections, decay_length);
        largest_depth_difference = std::max(largest_depth_difference, RelativeDifference(total, expected_total));

        for(unsigned int i = 0; i < 20; ++i) {
            double distance = length * uniform(rng);
            double depth = path.GetInteractionDepthFromStartInBounds(distance, targets, cross_sections, decay_length);
            double expected = model->GetInteractionDepthInCGS(intersections, first,
                DetectorPosition(start + direction * distance), targets, cross_sections, decay_length);
            largest_depth_difference = std::max(largest_depth_difference, RelativeDifference(depth, expected));
            // The two differ by summation order and by the full walk's length from rounded end points (about 1e-13 m at 1 km).
            EXPECT_LE(std::abs(depth - expected), expected * (1e-13 + 1e-13 / distance)) << "ray " << ray << " at " << distance << " m";

            double query = expected_total * uniform(rng);
            double found = path.GetDistanceFromStartInBounds(query, targets, cross_sections, decay_length);
            double expected_distance = std::min(length, model->DistanceForInteractionDepthFromPoint(intersections, first,
                ray_direction, query, targets, cross_sections, decay_length));
            EXPECT_EQ(found, expected_distance) << "ray " << ray << " depth " << query;
            largest_distance_difference = std::max(largest_distance_difference, RelativeDifference(found, expected_distance));
        }
    }
    std::cout << "largest relative difference: depth " << largest_depth_difference
              << ", distance " << largest_distance_difference << std::endl;
}

// The profile follows changes of the targets, the decay length and the points.
TEST(DepthProfile, FollowsChangedInputs) {
    auto model = LayeredSphereDetector();
    DetectorPosition first(Vector3D(-900, 5, 3));
    DetectorDirection direction(Vector3D(1, 0, 0));
    Path path(model, first, direction, 1800.0);
    std::vector<ParticleType> oxygen = {ParticleType::O16Nucleus};
    std::vector<ParticleType> hydrogen = {ParticleType::HNucleus};
    auto expected = [&](std::vector<ParticleType> const & targets, std::vector<double> const & cross_sections,
            double decay_length) {
        Path fresh(model, path.GetFirstPoint(), path.GetDirection(), path.GetDistance());
        auto intersections = model->GetIntersections(path.GetFirstPoint(), path.GetDirection());
        return model->GetInteractionDepthInCGS(intersections, path.GetFirstPoint(), path.GetLastPoint(),
            targets, cross_sections, decay_length);
    };
    double inf = std::numeric_limits<double>::infinity();
    EXPECT_NEAR(path.GetInteractionDepthInBounds(oxygen, {1e-30}, inf), expected(oxygen, {1e-30}, inf), 1e-13 * expected(oxygen, {1e-30}, inf));
    EXPECT_NEAR(path.GetInteractionDepthInBounds(hydrogen, {1e-30}, inf), expected(hydrogen, {1e-30}, inf), 1e-13 * expected(hydrogen, {1e-30}, inf));
    EXPECT_NEAR(path.GetInteractionDepthInBounds(hydrogen, {2e-30}, inf), expected(hydrogen, {2e-30}, inf), 1e-13 * expected(hydrogen, {2e-30}, inf));
    EXPECT_NEAR(path.GetInteractionDepthInBounds(hydrogen, {2e-30}, 300.0), expected(hydrogen, {2e-30}, 300.0), 1e-13 * expected(hydrogen, {2e-30}, 300.0));
    path.ShrinkFromStartByDistance(700.0);
    EXPECT_NEAR(path.GetInteractionDepthInBounds(hydrogen, {2e-30}, 300.0), expected(hydrogen, {2e-30}, 300.0), 1e-13 * expected(hydrogen, {2e-30}, 300.0));
    path.ShrinkFromEndByDistance(500.0);
    EXPECT_NEAR(path.GetInteractionDepthInBounds(hydrogen, {2e-30}, 300.0), expected(hydrogen, {2e-30}, 300.0), 1e-13 * expected(hydrogen, {2e-30}, 300.0));
    path.SetPointsWithRay(DetectorPosition(Vector3D(5, -900, 50)), DetectorDirection(Vector3D(0, 1, 0)), 1700.0);
    EXPECT_NEAR(path.GetInteractionDepthInBounds(hydrogen, {2e-30}, 300.0), expected(hydrogen, {2e-30}, 300.0), 1e-13 * expected(hydrogen, {2e-30}, 300.0));
}

// In the constant-density air, 700 m from the origin, the depth over 1 mm to 10 m
// equals density * length * composition to rounding, also where the length is short.
TEST(DepthProfile, ShortDistancesInConstantDensityAreExact) {
    auto model = LayeredSphereDetector();
    std::mt19937 rng(97);
    std::uniform_real_distribution<double> uniform(0.0, 1.0);
    std::vector<ParticleType> targets = {ParticleType::O16Nucleus, ParticleType::HNucleus};
    std::vector<double> xs = {1e-30, 3e-31};
    double inf = std::numeric_limits<double>::infinity();
    int air = model->GetMaterials().GetMaterialId("AIR");
    long double composition = (long double)model->GetMaterials().GetTargetParticleFraction(air, targets[0]) * 1e-30L
        + (long double)model->GetMaterials().GetTargetParticleFraction(air, targets[1]) * 3e-31L;
    double worst_profile = 0, worst_walk = 0, sum_profile = 0, sum_walk = 0;
    int n = 0;
    for(int r = 0; r < 2000; ++r) {
        double phi = 2 * M_PI * uniform(rng);
        Vector3D start(700 * std::cos(phi) + uniform(rng), 700 * std::sin(phi) + uniform(rng), 300 + uniform(rng));
        DetectorDirection direction(Vector3D(-std::sin(phi), std::cos(phi), 0));
        Path path(model, DetectorPosition(start), direction, 50.0);
        path.EnsureIntersections();
        auto intersections = path.GetIntersections();
        for(int i = 0; i < 10; ++i) {
            double d = std::pow(10.0, -3 + 4 * uniform(rng));
            double profile = path.GetInteractionDepthFromStartInBounds(d, targets, xs, inf);
            double walk = model->GetInteractionDepthInCGS(intersections, path.GetFirstPoint(),
                DetectorPosition(Vector3D(path.GetFirstPoint()) + Vector3D(path.GetDirection()) * d), targets, xs, inf);
            long double exact = 0.0012L * (long double)d * 100.0L * composition;
            double ep = std::abs((long double)profile - exact) / exact;
            double ew = std::abs((long double)walk - exact) / exact;
            worst_profile = std::max(worst_profile, ep); worst_walk = std::max(worst_walk, ew);
            sum_profile += ep; sum_walk += ew; ++n;
        }
    }
    std::cout << "constant density, relative error to exact: profile max " << worst_profile << " mean " << sum_profile / n
              << "; full walk max " << worst_walk << " mean " << sum_walk / n << std::endl;
    EXPECT_LT(worst_profile, 1e-15);
}

// A parent and its daughter on one path: when their two sets of targets alternate,
// each gets the depths of a path that saw only its set. A third set does too.
TEST(DepthProfile, KeepsTwoSetsOfTargets) {
    auto model = LayeredSphereDetector();
    DetectorPosition first(Vector3D(-900, 5, 3));
    DetectorDirection direction(Vector3D(1, 0, 0));
    std::vector<std::vector<ParticleType>> targets = {{ParticleType::O16Nucleus}, {ParticleType::HNucleus},
        {ParticleType::Ar40Nucleus}};
    std::vector<double> cross_section = {1e-30};
    double decay_length = 400.0;
    std::vector<double> expected;
    for(auto const & set : targets) {
        Path alone(model, first, direction, 1800.0);
        expected.push_back(alone.GetInteractionDepthFromStartInBounds(1234.5, set, cross_section, decay_length));
    }
    Path shared(model, first, direction, 1800.0);
    for(unsigned round = 0; round < 3; ++round) {
        for(unsigned k : {0u, 1u, 0u, 1u, 2u}) {
            EXPECT_EQ(shared.GetInteractionDepthFromStartInBounds(1234.5, targets[k], cross_section, decay_length), expected[k])
                << "round " << round << ", set " << k;
        }
    }
}
