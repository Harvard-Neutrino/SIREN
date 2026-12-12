#include <gtest/gtest.h>

#include "PhaseSpaceTestFixtures.h"
#include "../PhaseSpaceJacobian.h"
#include "SIREN/math/TwoBodyKinematics.h"

#include <algorithm>
#include <cmath>
#include <limits>

// Tests of the Jacobian formulas of PhaseSpaceJacobian.h.

using siren::math::TwoBodyRestMomentum;
using siren::math::TwoBodyRestEnergy;

namespace {

// Daughter emitted at cos_theta_rest to the parent direction, boosted to the
// laboratory with the textbook formulas. Independent of SolveLabAngle.
struct LabFrameResult {
    double cos_theta_lab;
    double p_lab;
    double E_lab;
};

LabFrameResult BoostToLab(double beta, double gamma, double p_rest, double E_rest,
                          double cos_theta_rest) {
    double p_parallel = gamma * (p_rest * cos_theta_rest + beta * E_rest);
    double p_perp = p_rest * std::sqrt(std::max(0.0, 1.0 - cos_theta_rest * cos_theta_rest));
    double p_lab = std::hypot(p_parallel, p_perp);
    return {p_lab > 0.0 ? p_parallel / p_lab : 1.0, p_lab,
            gamma * (E_rest + beta * p_rest * cos_theta_rest)};
}

} // namespace

TEST(PhaseSpaceJacobians, RestFrameAndLabSolidAngleIntegralsAgree) {
    double M = 1.0;
    double E = 3.0;
    double beta = std::sqrt(E * E - M * M) / E;
    double gamma = E / M;
    double m_a = 0.1;
    double m_b = 0.2;
    double p_rest = siren::math::TwoBodyRestMomentum(M, m_a, m_b);
    double e_rest = siren::math::TwoBodyRestEnergy(M, m_a, m_b);
    double f_rest = 1.0 / (4.0 * M_PI);

    int N = 4000;
    double integral = 0.0;
    for (int i = 0; i < N; ++i) {
        double cos_lab = -1.0 + (i + 0.5) * 2.0 / N;
        double f_lab = 0.0;
        for (int solution = 0; solution < 2; ++solution) {
            double lab_to_rest =
                siren::injection::phase_space_jacobian::LabToRestFrameSolidAngleJacobian(
                    beta, gamma, p_rest, e_rest, m_a, cos_lab, solution);
            f_lab += f_rest * lab_to_rest;
        }
        integral += f_lab * (2.0 / N) * (2.0 * M_PI);
    }

    EXPECT_NEAR(integral, 1.0, 5e-3);
}

TEST(PhaseSpaceJacobians, RecursiveAndDalitzIntegralsAgree) {
    double M = 2.0;
    double m_s = 0.2;
    double m_1 = 0.3;
    double m_2 = 0.4;
    double s_min = (m_1 + m_2) * (m_1 + m_2);
    double s_max = (M - m_s) * (M - m_s);
    double recursive_density = 1.0 / (2.0 * (s_max - s_min));

    int N = 2000;
    double integral = 0.0;
    for (int i = 0; i < N; ++i) {
        double s_pair = s_min + (i + 0.5) * (s_max - s_min) / N;
        double jac =
            siren::injection::phase_space_jacobian::Recursive2BodyToDalitzAbsJacobian(
                M, m_s, m_1, m_2, s_pair);
        double dalitz_density =
            siren::injection::phase_space_jacobian::Recursive2BodyDensityToDalitzDensity(
                recursive_density, M, m_s, m_1, m_2, s_pair);
        double dalitz_range = 2.0 * jac;
        integral += dalitz_density * dalitz_range * (s_max - s_min) / N;
    }

    EXPECT_NEAR(integral, 1.0, 5e-4);
}

TEST(PhaseSpaceJacobians, BjorkenAndQ2YIntegralsAgree) {
    double M = 0.938;
    double E = 5.0;
    double x_min = 0.1;
    double x_max = 0.9;
    double y_min = 0.2;
    double y_max = 0.8;
    double bjorken_density = 1.0 / ((x_max - x_min) * (y_max - y_min));

    int N = 1000;
    double integral = 0.0;
    for (int i = 0; i < N; ++i) {
        double y = y_min + (i + 0.5) * (y_max - y_min) / N;
        double q2_min = siren::injection::phase_space_jacobian::Q2FromBjorkenXY(
            x_min, y, M, E);
        double q2_max = siren::injection::phase_space_jacobian::Q2FromBjorkenXY(
            x_max, y, M, E);
        double q2_density =
            siren::injection::phase_space_jacobian::BjorkenXYDensityToQ2YDensity(
                bjorken_density, y, M, E);
        integral += q2_density * (q2_max - q2_min) * (y_max - y_min) / N;
    }

    EXPECT_NEAR(integral, 1.0, 1e-10);
}

// ================================================================== //
//  Category 1: Jacobian invertibility                                 //
// ================================================================== //

TEST(JacobianInvertibility, RestLabRoundTrip) {
    // Five kinematic configurations:
    // (M, mA, mB, gamma) covering massless daughter, equal masses,
    // threshold, moderate boost, ultra-relativistic
    struct Config {
        double M, mA, mB, gamma;
    };
    Config configs[] = {
        {1.0,  0.0,   0.2,  3.0},     // massless daughter A
        {1.0,  0.3,   0.3,  5.0},     // equal masses
        {0.7 + 1e-6, 0.3, 0.4, 2.0},  // threshold: M barely > mA+mB
        {2.0,  0.5,   0.8,  1.5},     // moderate boost
        {10.0, 0.1,   0.2, 100.0},    // ultra-relativistic
    };

    for (auto const & c : configs) {
        double beta = std::sqrt(1.0 - 1.0 / (c.gamma * c.gamma));
        double p_rest = siren::math::TwoBodyRestMomentum(c.M, c.mA, c.mB);
        double e_rest = siren::math::TwoBodyRestEnergy(c.M, c.mA, c.mB);

        for (int i = 0; i < 10; ++i) {
            double cos_theta_rest = -1.0 + (i + 0.5) * 2.0 / 10.0;
            auto lab = BoostToLab(
                beta, c.gamma, p_rest, e_rest, cos_theta_rest);
            auto solutions = siren::math::SolveLabAngle(
                beta, c.gamma, p_rest, e_rest, c.mA, lab.cos_theta_lab);

            bool found = false;
            for (int s = 0; s < 2; ++s) {
                if (solutions[s].valid &&
                    std::abs(solutions[s].cos_theta_rest - cos_theta_rest) < 1e-6) {
                    EXPECT_NEAR(solutions[s].cos_theta_rest, cos_theta_rest, 1e-8);
                    found = true;
                }
            }
            EXPECT_TRUE(found)
                << "RestLabRoundTrip failed for M=" << c.M
                << " mA=" << c.mA << " mB=" << c.mB
                << " gamma=" << c.gamma
                << " cos_theta_rest=" << cos_theta_rest;
        }
    }
}

TEST(JacobianInvertibility, JacobianProductIsUnity) {
    struct Config {
        double M, mA, mB, gamma;
    };
    Config configs[] = {
        {1.0,  0.0,   0.2,  3.0},
        {1.0,  0.3,   0.3,  5.0},
        {0.7 + 1e-6, 0.3, 0.4, 2.0},
        {2.0,  0.5,   0.8,  1.5},
        {10.0, 0.1,   0.2, 100.0},
    };

    for (auto const & c : configs) {
        double beta = std::sqrt(1.0 - 1.0 / (c.gamma * c.gamma));
        double p_rest = siren::math::TwoBodyRestMomentum(c.M, c.mA, c.mB);
        double e_rest = siren::math::TwoBodyRestEnergy(c.M, c.mA, c.mB);

        for (int i = 0; i < 10; ++i) {
            double cos_theta_rest = -1.0 + (i + 0.5) * 2.0 / 10.0;
            auto lab = BoostToLab(
                beta, c.gamma, p_rest, e_rest, cos_theta_rest);

            // Find which solution matches
            auto solutions = siren::math::SolveLabAngle(
                beta, c.gamma, p_rest, e_rest, c.mA, lab.cos_theta_lab);
            for (int s = 0; s < 2; ++s) {
                if (!solutions[s].valid) continue;
                if (std::abs(solutions[s].cos_theta_rest - cos_theta_rest) > 1e-8)
                    continue;

                double rest_to_lab =
                    siren::injection::phase_space_jacobian::RestFrameToLabSolidAngleJacobian(
                        beta, c.gamma, p_rest, e_rest, c.mA, lab.cos_theta_lab, s);
                double lab_to_rest =
                    siren::injection::phase_space_jacobian::LabToRestFrameSolidAngleJacobian(
                        beta, c.gamma, p_rest, e_rest, c.mA, lab.cos_theta_lab, s);

                if (rest_to_lab > 0.0 && lab_to_rest > 0.0) {
                    EXPECT_NEAR(rest_to_lab * lab_to_rest, 1.0, 1e-10)
                        << "Product != 1 for M=" << c.M
                        << " gamma=" << c.gamma
                        << " cos_theta_rest=" << cos_theta_rest;
                }
            }
        }
    }
}

TEST(JacobianInvertibility, BjorkenQ2RoundTrip) {
    double M = 0.938;
    double E = 5.0;
    int N = 20;
    for (int i = 0; i < N; ++i) {
        double x = 0.1 + (i + 0.5) * 0.8 / N;
        for (int j = 0; j < N; ++j) {
            double y = 0.2 + (j + 0.5) * 0.6 / N;
            double q2 = siren::injection::phase_space_jacobian::Q2FromBjorkenXY(
                x, y, M, E);
            double x_back = siren::injection::phase_space_jacobian::BjorkenXFromQ2Y(
                q2, y, M, E);
            EXPECT_NEAR(x_back, x, 1e-12)
                << "BjorkenQ2RoundTrip failed at x=" << x << " y=" << y;
        }
    }
}

TEST(JacobianInvertibility, BjorkenQ2JacobianProductIsUnity) {
    double M = 0.938;
    double E = 5.0;
    int N = 20;
    for (int i = 0; i < N; ++i) {
        double y = 0.1 + (i + 0.5) * 0.8 / N;
        double j_fwd = siren::injection::phase_space_jacobian::BjorkenXYToQ2YAbsJacobian(
            y, M, E);
        double j_inv = siren::injection::phase_space_jacobian::Q2YToBjorkenXYAbsJacobian(
            y, M, E);
        EXPECT_NEAR(j_fwd * j_inv, 1.0, 1e-12)
            << "BjorkenQ2 Jacobian product != 1 at y=" << y;
    }
}

TEST(JacobianInvertibility, SolidAngleMandelstamJacobianProductIsUnity) {
    // Several (s, m_beam, m_target) configurations
    struct Config {
        double s, m_beam, m_target;
    };
    // s must exceed (m_beam + m_target)^2 for physical scattering
    Config configs[] = {
        {10.0, 0.0,   0.938},    // massless beam
        {5.0,  0.106, 0.938},    // muon on proton
        {100.0, 0.5,  1.0},      // heavy particles
        {2.0,  0.01,  0.5},      // light beam, moderate target
        {50.0, 0.0,   0.0},      // both massless
    };

    for (auto const & c : configs) {
        double j_fwd =
            siren::injection::phase_space_jacobian::SolidAngleRestToMandelstamQ2AbsJacobian(
                c.s, c.m_beam, c.m_target);
        double j_inv =
            siren::injection::phase_space_jacobian::MandelstamQ2ToSolidAngleRestAbsJacobian(
                c.s, c.m_beam, c.m_target);
        if (j_fwd > 0.0 && j_inv > 0.0) {
            EXPECT_NEAR(j_fwd * j_inv, 1.0, 1e-12)
                << "SolidAngle-Mandelstam product != 1 at s=" << c.s
                << " m_beam=" << c.m_beam << " m_target=" << c.m_target;
        }
    }
}

// ================================================================== //
//  Category 2: Normalization integrals                                //
// ================================================================== //

TEST(ScatteringJacobian, ResolvesThresholdAndMasslessLegs) {
    using siren::injection::phase_space_jacobian::SolidAngleRestToMandelstamQ2AbsJacobian;
    double s = 4e16;
    double cm = std::sqrt(s), heavy = cm * (1.0 - std::ldexp(1., -35));
    double incoming = (s - 1.0) / (2.0 * cm);
    double outgoing = (cm - heavy) * (cm + heavy) / (2.0 * cm);
    double expected = 2.0 * incoming * outgoing;
    EXPECT_NEAR(SolidAngleRestToMandelstamQ2AbsJacobian(s, 0., 1., heavy, 0.),
                expected, 1e-14 * expected);
    EXPECT_NEAR(SolidAngleRestToMandelstamQ2AbsJacobian(s, 0., heavy, 1., 0.),
                expected, 1e-14 * expected);
    double open = std::nextafter(1., 2.);
    ASSERT_EQ(std::sqrt(open), 1.);
    EXPECT_DOUBLE_EQ(SolidAngleRestToMandelstamQ2AbsJacobian(open, 0., 0., 1., 0.),
                     (open - 1.) / 2.);
    for (double scale : {1e-250, 1., 1e250})
        EXPECT_NEAR(SolidAngleRestToMandelstamQ2AbsJacobian(scale, 0., 0., 0., 0.),
                    scale / 2., 1e-14 * scale);
    for (double energy_sq : {0., -1., std::numeric_limits<double>::infinity()})
        EXPECT_EQ(SolidAngleRestToMandelstamQ2AbsJacobian(energy_sq, 0., 0., 0., 0.), 0.);
    EXPECT_EQ(SolidAngleRestToMandelstamQ2AbsJacobian(4., 1., 1., 0., 0.), 0.);
    EXPECT_EQ(SolidAngleRestToMandelstamQ2AbsJacobian(4., 0., 0., 3., 0.), 0.);
    EXPECT_EQ(SolidAngleRestToMandelstamQ2AbsJacobian(4., -1., 0., 0., 0.), 0.);
}

TEST(JacobianIntegrals, SolidAngleRestToMandelstamQ2PhiIntegralAgreement) {
    // 2->2 scattering: m_beam=0.008, m_target=37.215, E_beam=1.0
    // In the lab frame the target is at rest.
    double m_beam = 0.008;
    double m_target = 37.215;
    double E_beam = 1.0;
    double s = m_beam * m_beam + m_target * m_target + 2.0 * m_target * E_beam;
    double p_CM_sq = siren::math::Kallen(
        s, m_beam * m_beam, m_target * m_target) / (4.0 * s);
    ASSERT_GT(p_CM_sq, 0.0);
    double Q2_max = 4.0 * p_CM_sq;  // backward scattering: cos_theta = -1

    double rho_omega = 1.0 / (4.0 * M_PI);

    // The converted density is constant (does not depend on Q2), so
    // the integral is simply rho_Q2_phi * Q2_max * 2*pi.
    double rho_Q2_phi =
        siren::injection::phase_space_jacobian::SolidAngleRestDensityToMandelstamQ2PhiDensity(
            rho_omega, s, m_beam, m_target);
    double integral = rho_Q2_phi * Q2_max * 2.0 * M_PI;

    EXPECT_NEAR(integral, 1.0, 5e-3)
        << "SolidAngle->MandelstamQ2 integral = " << integral;
}

TEST(JacobianIntegrals, NonTrivialAngularDistributionIntegralAgreement) {

    double m_beam = 0.1;
    double m_target = 0.938;
    double E_beam = 3.0;
    double s = m_beam * m_beam + m_target * m_target + 2.0 * m_target * E_beam;
    double p_CM_sq = siren::math::Kallen(
        s, m_beam * m_beam, m_target * m_target) / (4.0 * s);
    ASSERT_GT(p_CM_sq, 0.0);
    double Q2_max = 4.0 * p_CM_sq;

    // Numerically integrate the converted density
    int N = 10000;
    double integral = 0.0;
    double dQ2 = Q2_max / N;
    for (int i = 0; i < N; ++i) {
        double Q2 = (i + 0.5) * dQ2;
        double cos_theta = 1.0 - Q2 / (2.0 * p_CM_sq);

        // Normalized angular density: (3/(16*pi)) * (1 + cos^2)
        double f_omega = (3.0 / (16.0 * M_PI)) * (1.0 + cos_theta * cos_theta);

        // Convert to Q2 density using the Jacobian
        double f_Q2 = siren::injection::phase_space_jacobian::
            SolidAngleRestDensityToMandelstamQ2PhiDensity(
                f_omega, s, m_beam, m_target);

        integral += f_Q2 * dQ2 * 2.0 * M_PI;
    }

    EXPECT_NEAR(integral, 1.0, 1e-3)
        << "Non-trivial angular distribution integral via Q2 = " << integral;
}

// ================================================================== //
//  Category 5: Boundary and edge cases                                //
// ================================================================== //

TEST(JacobianBoundary, ZeroBoostJacobianIsUnity) {
    double beta = 0.0;
    double gamma = 1.0;
    double M = 1.0;
    double mA = 0.3;
    double mB = 0.4;
    double p_rest = siren::math::TwoBodyRestMomentum(M, mA, mB);
    double e_rest = siren::math::TwoBodyRestEnergy(M, mA, mB);

    for (int i = 0; i < 20; ++i) {
        double cos_theta = -1.0 + (i + 0.5) * 2.0 / 20.0;
        double jac =
            siren::injection::phase_space_jacobian::RestFrameToLabSolidAngleJacobian(
                beta, gamma, p_rest, e_rest, mA, cos_theta, 0);
        EXPECT_NEAR(jac, 1.0, 1e-10)
            << "Zero-boost Jacobian != 1 at cos_theta=" << cos_theta;
    }
}

TEST(JacobianBoundary, MasslessDaughterNoCriticalAngle) {
    // Massless daughter: all lab angles accessible, critical cos = -1
    double M = 2.0;
    double mA = 0.0;
    double mB = 0.5;
    double p_rest = siren::math::TwoBodyRestMomentum(M, mA, mB);
    double e_rest = siren::math::TwoBodyRestEnergy(M, mA, mB);

    // Several boost values
    double gammas[] = {1.5, 3.0, 10.0, 100.0};
    for (double gamma : gammas) {
        double beta = std::sqrt(1.0 - 1.0 / (gamma * gamma));
        double cos_crit = siren::math::CriticalCosTheta(
            beta, gamma, p_rest, e_rest, mA);
        EXPECT_DOUBLE_EQ(cos_crit, -1.0)
            << "Massless daughter should have cos_crit=-1 at gamma=" << gamma;
    }
}

TEST(JacobianBoundary, ThresholdDecaySmallMomentum) {
    double mA = 0.3;
    double mB = 0.4;
    double M = mA + mB + 1e-6;  // barely above threshold
    double p_rest = siren::math::TwoBodyRestMomentum(M, mA, mB);
    EXPECT_GT(p_rest, 0.0);
    EXPECT_LT(p_rest, 1e-2);  // should be very small

    double e_rest = siren::math::TwoBodyRestEnergy(M, mA, mB);
    double gamma = 2.0;
    double beta = std::sqrt(1.0 - 1.0 / (gamma * gamma));

    // SolveLabAngle should not produce NaN even at threshold
    auto lab = BoostToLab(
        beta, gamma, p_rest, e_rest, 0.0);
    EXPECT_TRUE(std::isfinite(lab.cos_theta_lab));
    EXPECT_TRUE(std::isfinite(lab.p_lab));

    auto solutions = siren::math::SolveLabAngle(
        beta, gamma, p_rest, e_rest, mA, lab.cos_theta_lab);
    for (int s = 0; s < 2; ++s) {
        if (solutions[s].valid) {
            EXPECT_TRUE(std::isfinite(solutions[s].cos_theta_rest));
            EXPECT_TRUE(std::isfinite(solutions[s].p_lab));
            EXPECT_TRUE(std::isfinite(solutions[s].jacobian));
        }
    }
}

TEST(JacobianBoundary, CriticalAngleMergePoint) {
    // Setup where beta_daughter_rest < beta_parent (two solutions exist)
    // Use a heavy daughter with a fast parent
    double M = 1.0;
    double mA = 0.9;   // heavy daughter
    double mB = 0.05;
    double p_rest = siren::math::TwoBodyRestMomentum(M, mA, mB);
    double e_rest = siren::math::TwoBodyRestEnergy(M, mA, mB);
    double beta_daughter_rest = p_rest / e_rest;

    // Need beta_parent > beta_daughter_rest
    double gamma = 3.0;
    double beta = std::sqrt(1.0 - 1.0 / (gamma * gamma));
    ASSERT_GT(beta, beta_daughter_rest)
        << "Test requires beta_parent > beta_daughter_rest";

    double cos_crit = siren::math::CriticalCosTheta(
        beta, gamma, p_rest, e_rest, mA);
    ASSERT_GT(cos_crit, -1.0) << "Expected a finite critical angle";

    double offsets[] = {1e-4, 1e-6, 1e-8, 1e-10};
    double prev_gap = 1e10;
    for (double eps : offsets) {
        double cos_near = cos_crit + eps;
        if (cos_near > 1.0) cos_near = 1.0;

        auto solutions = siren::math::SolveLabAngle(
            beta, gamma, p_rest, e_rest, mA, cos_near);
        int n_valid = 0;
        for (int s = 0; s < 2; ++s) {
            if (solutions[s].valid) {
                EXPECT_TRUE(std::isfinite(solutions[s].cos_theta_rest))
                    << "NaN near critical angle, solution " << s
                    << " eps=" << eps;
                n_valid++;
            }
        }
        if (n_valid < 2) continue;

        // The gap between the two solutions should shrink as eps -> 0
        double gap = std::abs(
            solutions[0].cos_theta_rest - solutions[1].cos_theta_rest);
        EXPECT_LT(gap, prev_gap + 1e-12)
            << "Gap should decrease approaching critical angle";
        prev_gap = gap;
    }
}

TEST(JacobianBoundary, ForwardBackwardAngles) {
    double M = 2.0;
    double mA = 0.3;
    double mB = 0.5;
    double gamma = 4.0;
    double beta = std::sqrt(1.0 - 1.0 / (gamma * gamma));
    double p_rest = siren::math::TwoBodyRestMomentum(M, mA, mB);
    double e_rest = siren::math::TwoBodyRestEnergy(M, mA, mB);

    // Forward: cos_theta_rest = +1
    {
        auto lab = BoostToLab(
            beta, gamma, p_rest, e_rest, 1.0);
        EXPECT_TRUE(std::isfinite(lab.cos_theta_lab));
        EXPECT_TRUE(std::isfinite(lab.p_lab));

        auto solutions = siren::math::SolveLabAngle(
            beta, gamma, p_rest, e_rest, mA, lab.cos_theta_lab);
        bool found_forward = false;
        for (int s = 0; s < 2; ++s) {
            if (solutions[s].valid &&
                std::abs(solutions[s].cos_theta_rest - 1.0) < 1e-8) {
                found_forward = true;
                EXPECT_NEAR(solutions[s].cos_theta_rest, 1.0, 1e-10);
            }
        }
        EXPECT_TRUE(found_forward) << "Could not recover cos_theta_rest = +1";
    }

    // Backward: cos_theta_rest = -1
    {
        auto lab = BoostToLab(
            beta, gamma, p_rest, e_rest, -1.0);
        EXPECT_TRUE(std::isfinite(lab.cos_theta_lab));
        EXPECT_TRUE(std::isfinite(lab.p_lab));

        auto solutions = siren::math::SolveLabAngle(
            beta, gamma, p_rest, e_rest, mA, lab.cos_theta_lab);
        bool found_backward = false;
        for (int s = 0; s < 2; ++s) {
            if (solutions[s].valid &&
                std::abs(solutions[s].cos_theta_rest - (-1.0)) < 1e-8) {
                found_backward = true;
                EXPECT_NEAR(solutions[s].cos_theta_rest, -1.0, 1e-10);
            }
        }
        EXPECT_TRUE(found_backward) << "Could not recover cos_theta_rest = -1";
    }
}

// ================================================================== //
//  Category 7: Known analytic values                                  //
// ================================================================== //

TEST(JacobianAnalytic, KnownRestToLabValue) {
    double M = 1.0;
    double mA = 0.1;
    double mB = 0.2;
    double E_parent = 3.0;
    double gamma = E_parent / M;
    double beta = std::sqrt(1.0 - 1.0 / (gamma * gamma));

    double p_rest = siren::math::TwoBodyRestMomentum(M, mA, mB);
    double e_rest = siren::math::TwoBodyRestEnergy(M, mA, mB);

    double cos_theta_rest = 0.0;
    auto lab = BoostToLab(
        beta, gamma, p_rest, e_rest, cos_theta_rest);

    double p_lab_par_expected = gamma * beta * e_rest;
    double p_lab_expected = std::sqrt(
        p_rest * p_rest + gamma * gamma * beta * beta * e_rest * e_rest);
    double E_lab_expected = gamma * e_rest;

    EXPECT_NEAR(lab.p_lab, p_lab_expected, 1e-12);
    EXPECT_NEAR(lab.E_lab, E_lab_expected, 1e-12);
    EXPECT_NEAR(lab.cos_theta_lab, p_lab_par_expected / p_lab_expected, 1e-12);

    double dp_factor = std::abs(lab.p_lab - beta * lab.E_lab * lab.cos_theta_lab);
    double jac_analytic = gamma * p_rest * dp_factor / (lab.p_lab * lab.p_lab);

    // Get the framework Jacobian
    auto solutions = siren::math::SolveLabAngle(
        beta, gamma, p_rest, e_rest, mA, lab.cos_theta_lab);

    bool found = false;
    for (int s = 0; s < 2; ++s) {
        if (!solutions[s].valid) continue;
        if (std::abs(solutions[s].cos_theta_rest - cos_theta_rest) > 1e-8)
            continue;
        EXPECT_NEAR(solutions[s].jacobian, jac_analytic, 1e-12)
            << "Jacobian mismatch: framework=" << solutions[s].jacobian
            << " analytic=" << jac_analytic;
        found = true;
    }
    EXPECT_TRUE(found) << "Could not find matching solution for cos_theta_rest=0";
}
