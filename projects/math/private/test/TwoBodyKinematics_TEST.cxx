#include <gtest/gtest.h>
#include <cmath>
#include <iostream>

#include <algorithm>

#include "SIREN/math/TwoBodyKinematics.h"

using namespace siren::math;

namespace {
// Lab angle, momentum and energy of a daughter with a given rest-frame
// angle. The tests use it as the inverse of SolveLabAngle.
struct LabFrameResult {
    double cos_theta_lab;
    double p_lab;
    double E_lab;
};

LabFrameResult BoostToLab(
    double beta, double gamma, double p_rest, double E_rest, double cos_theta_rest)
{
    double p_parallel = gamma * (p_rest * cos_theta_rest + beta * E_rest);
    double p_perp = p_rest * std::sqrt(std::max(0.0, 1.0 - cos_theta_rest * cos_theta_rest));
    LabFrameResult result;
    result.p_lab = std::hypot(p_parallel, p_perp);
    result.E_lab = gamma * (E_rest + beta * p_rest * cos_theta_rest);
    result.cos_theta_lab = result.p_lab > 0 ? p_parallel / result.p_lab : 1.0;
    return result;
}
} // namespace

// Physical constants (GeV)
static const double M_N4 = 0.140;     // HNL mass
static const double M_MU = 0.10566;   // muon mass
static const double M_PION = 0.13957;  // charged pion mass
static const double M_ELEC = 0.000511; // electron mass
static const double M_Z  = 91.1876;   // Z boson mass
static const double G_Z  = 2.4952;    // Z boson width

// ================================================================== //
//  TwoBodyKinematics tests                                            //
// ================================================================== //

TEST(TwoBodyKinematics, KallenFunction) {
    // Kallen(a,b,c) = a^2+b^2+c^2-2(ab+ac+bc)
    // For equal b=c: Kallen(a,b,b) = a^2 + 2b^2 - 2ab - 2ab - 2b^2 = a^2 - 4ab
    double a = 1.0, b = 0.1;
    double lam = Kallen(a, b, b);
    EXPECT_NEAR(lam, a * a - 4.0 * a * b, 1e-14);

    // Known case: Kallen(1, 0, 0) = 1
    EXPECT_NEAR(Kallen(1.0, 0.0, 0.0), 1.0, 1e-14);
}

TEST(TwoBodyKinematics, RestMomentum) {
    // N4 -> mu + pi
    double p = TwoBodyRestMomentum(M_N4, M_MU, M_PION);
    // Should be > 0 if M_N4 > M_MU + M_PION... but 0.140 < 0.105 + 0.140.
    // This decay is kinematically forbidden!
    // Use a heavier N4.
    double M_heavy = 0.300;
    p = TwoBodyRestMomentum(M_heavy, M_MU, M_PION);
    EXPECT_GT(p, 0);

    double E_mu = TwoBodyRestEnergy(M_heavy, M_MU, M_PION);
    EXPECT_NEAR(E_mu * E_mu - p * p, M_MU * M_MU, 1e-10);
}

TEST(TwoBodyKinematics, BoostAndInverseRoundTrip) {
    // Generate a rest-frame angle, boost to lab, then solve back.
    // Should recover the original angle.
    double M_parent = 0.300;
    double m_A = M_MU;
    double m_B = M_PION;

    double p_rest = TwoBodyRestMomentum(M_parent, m_A, m_B);
    double E_rest = TwoBodyRestEnergy(M_parent, m_A, m_B);

    // Parent has lab energy 2 GeV (highly boosted)
    double E_parent_lab = 2.0;
    double p_parent_lab = std::sqrt(E_parent_lab * E_parent_lab - M_parent * M_parent);
    double beta = p_parent_lab / E_parent_lab;
    double gamma = E_parent_lab / M_parent;

    for (double cos_rest : {-0.9, -0.5, 0.0, 0.3, 0.7, 0.99}) {
        LabFrameResult lab = BoostToLab(beta, gamma, p_rest, E_rest, cos_rest);

        auto solutions = SolveLabAngle(beta, gamma, p_rest, E_rest, m_A, lab.cos_theta_lab);

        bool found = false;
        for (auto & sol : solutions) {
            if (sol.valid && std::abs(sol.cos_theta_rest - cos_rest) < 1e-8) {
                found = true;
                EXPECT_NEAR(sol.p_lab, lab.p_lab, 1e-8);
            }
        }
        EXPECT_TRUE(found) << "Failed to recover cos_rest=" << cos_rest;
    }
}

TEST(TwoBodyKinematics, MasslessNoCriticalAngle) {
    // For massless daughters (like photons from ALP decay),
    // all lab angles should be accessible.
    double M_parent = 0.100;
    double m_A = 0.0;
    double m_B = 0.0;

    double p_rest = TwoBodyRestMomentum(M_parent, m_A, m_B);
    double E_rest = TwoBodyRestEnergy(M_parent, m_A, m_B);

    double E_parent_lab = 1.0;
    double p_parent_lab = std::sqrt(E_parent_lab * E_parent_lab - M_parent * M_parent);
    double beta = p_parent_lab / E_parent_lab;
    double gamma = E_parent_lab / M_parent;

    double cos_crit = CriticalCosTheta(beta, gamma, p_rest, E_rest, m_A);
    EXPECT_EQ(cos_crit, -1.0);

    // Only one solution for massless daughters
    auto solutions = SolveLabAngle(beta, gamma, p_rest, E_rest, m_A, 0.5);
    int n_valid = (solutions[0].valid ? 1 : 0) + (solutions[1].valid ? 1 : 0);
    EXPECT_EQ(n_valid, 1);
}

TEST(TwoBodyKinematics, BackwardAndForwardMasslessAberration) {
    for (double gamma : {750., 999., 5000., 1e8}) {
        double bg = std::sqrt((gamma-1.)*(gamma+1.));
        for (double c : {-1., -.9999999999, 0., .9999999999, 1.}) {
            double d = 1./(gamma+bg) + bg*(1.-c);
            auto roots = SolveLabAngle(bg/gamma, gamma, .5, .5, 0., c);
            ASSERT_TRUE(roots[0].valid);
            EXPECT_FALSE(roots[1].valid);
            EXPECT_NEAR(roots[0].p_lab, .5/d, 2e-14*(.5/d));
            EXPECT_NEAR(roots[0].jacobian, d*d, 2e-14*d*d);
        }
    }
}

TEST(TwoBodyKinematics, MassiveCancellationAndFold) {
    constexpr double gamma = 999.;
    double bg = std::sqrt((gamma-1.)*(gamma+1.)), beta = bg/gamma;
    constexpr double p = .5, m = 1e-5;
    double e = std::hypot(p,m);
    auto back = SolveLabAngle(beta, gamma, p, e, m, -1.);
    ASSERT_TRUE(back[0].valid);
    EXPECT_FALSE(back[1].valid);
    double exp_eta = gamma + bg;
    double expected = ((e+p)/exp_eta - exp_eta*m*(m/(e+p)))/2.;
    EXPECT_NEAR(back[0].p_lab, expected, 1e-13*expected);
    EXPECT_NEAR(back[0].cos_theta_rest, -1., 1e-13);

    // Just inside the fold both roots must survive, with opposite rest-angle branches.
    constexpr double mass = .25;
    double energy = std::hypot(p,mass);
    auto forward = SolveLabAngle(beta, gamma, p, energy, mass, 1.);
    for (int branch : {0, 1}) {
        double sign = branch == 0 ? 1. : -1.;
        double momentum = bg*energy + sign*gamma*p;
        double jacobian = p*p*std::abs(gamma*p + sign*bg*energy)/std::pow(momentum, 3);
        ASSERT_TRUE(forward[branch].valid);
        EXPECT_NEAR(forward[branch].p_lab, momentum, 2e-14*momentum);
        EXPECT_NEAR(forward[branch].cos_theta_rest, sign, 2e-14);
        EXPECT_NEAR(forward[branch].jacobian, jacobian, 2e-14*jacobian);
    }
    double sin_critical = p/(bg*mass);
    double critical = std::sqrt((1.-sin_critical)*(1.+sin_critical));
    auto inside = SolveLabAngle(beta,gamma,p,energy,mass,critical+1e-10);
    ASSERT_TRUE(inside[0].valid);
    ASSERT_TRUE(inside[1].valid);
    EXPECT_GT(inside[0].p_lab, inside[1].p_lab);
    EXPECT_GT(inside[0].jacobian, 0.);
    EXPECT_GT(inside[1].jacobian, 0.);
    auto outside = SolveLabAngle(beta,gamma,p,energy,mass,critical-1e-10);
    EXPECT_FALSE(outside[0].valid);
    EXPECT_FALSE(outside[1].valid);
}

TEST(TwoBodyKinematics, TwoForwardBranchesWhenRestEnergyRoundsToMass) {
    constexpr double m = .999, other = .00001;
    double parent = std::nextafter(m + other, 2.);
    double p = TwoBodyRestMomentum(parent, m, other);
    double energy = TwoBodyRestEnergy(parent, m, other);
    ASSERT_GT(p, 0.);
    ASSERT_EQ(energy, m);
    for (double gamma : {2., 999.}) {
        double bg = std::sqrt((gamma - 1.)*(gamma + 1.));
        auto solutions = SolveLabAngle(bg/gamma, gamma, p, energy, m, 1.);
        for (int branch : {0, 1}) {
            double sign = branch == 0 ? 1. : -1.;
            double momentum = bg*energy + sign*gamma*p;
            double jacobian = p*p*std::abs(gamma*p + sign*bg*energy)/std::pow(momentum, 3);
            ASSERT_TRUE(solutions[branch].valid);
            EXPECT_NEAR(solutions[branch].p_lab, momentum, 2e-14*momentum);
            EXPECT_NEAR(solutions[branch].cos_theta_rest, sign, 2e-14);
            EXPECT_NEAR(solutions[branch].jacobian, jacobian, 2e-14*jacobian);
        }
    }
}

TEST(TwoBodyKinematics, MassiveTwoSolutions) {
    // For massive daughters when beta_parent > beta_daughter_rest,
    // lab angles below the critical angle should have two solutions.
    double M_parent = 0.300;
    double m_A = M_MU;  // 0.106 GeV
    double m_B = M_PION;  // 0.140 GeV

    double p_rest = TwoBodyRestMomentum(M_parent, m_A, m_B);
    double E_rest = TwoBodyRestEnergy(M_parent, m_A, m_B);

    // High boost: E_parent = 5 GeV
    double E_parent_lab = 5.0;
    double p_parent_lab = std::sqrt(E_parent_lab * E_parent_lab - M_parent * M_parent);
    double beta = p_parent_lab / E_parent_lab;
    double gamma = E_parent_lab / M_parent;

    double beta_rest = p_rest / E_rest;

    // Check if two-solution regime exists
    if (beta > beta_rest) {
        double cos_crit = CriticalCosTheta(beta, gamma, p_rest, E_rest, m_A);
        EXPECT_GT(cos_crit, -1.0);
        EXPECT_LT(cos_crit, 1.0);

        // At a forward angle (well inside critical), expect two solutions
        auto solutions = SolveLabAngle(beta, gamma, p_rest, E_rest, m_A, 0.999);
        int n_valid = (solutions[0].valid ? 1 : 0) + (solutions[1].valid ? 1 : 0);
        EXPECT_EQ(n_valid, 2);
    }
}

TEST(TwoBodyKinematics, JacobianConsistency) {
    // Verify Jacobian by numerical differentiation.
    // The Jacobian dOmega_lab/dOmega_rest should satisfy:
    //   d(cos_theta_lab)/d(cos_theta_rest) = J * (p_rest / p_lab)^2
    double M_parent = 0.300;
    double m_A = M_MU;
    double m_B = M_PION;

    double p_rest = TwoBodyRestMomentum(M_parent, m_A, m_B);
    double E_rest = TwoBodyRestEnergy(M_parent, m_A, m_B);

    double E_parent_lab = 2.0;
    double p_parent_lab = std::sqrt(E_parent_lab * E_parent_lab - M_parent * M_parent);
    double beta = p_parent_lab / E_parent_lab;
    double gamma = E_parent_lab / M_parent;

    double cos_rest = 0.3;
    double eps = 1e-6;

    LabFrameResult lab1 = BoostToLab(beta, gamma, p_rest, E_rest, cos_rest - eps);
    LabFrameResult lab2 = BoostToLab(beta, gamma, p_rest, E_rest, cos_rest + eps);

    double numerical_dcoslab_dcosrest = (lab2.cos_theta_lab - lab1.cos_theta_lab) / (2 * eps);

    // Get the analytic Jacobian at this point
    LabFrameResult lab_mid = BoostToLab(beta, gamma, p_rest, E_rest, cos_rest);
    auto solutions = SolveLabAngle(beta, gamma, p_rest, E_rest, m_A, lab_mid.cos_theta_lab);

    bool checked = false;
    for (auto & sol : solutions) {
        if (sol.valid && std::abs(sol.cos_theta_rest - cos_rest) < 1e-5) {
            // The Jacobian is dOmega_lab/dOmega_rest. Since phi is unchanged under a
            // boost along z, this equals |d(cos_theta_lab)/d(cos_theta_rest)|, which is
            // exactly what sol.jacobian reports.
            EXPECT_NEAR(sol.jacobian, std::abs(numerical_dcoslab_dcosrest), 1e-4)
                << "Jacobian mismatch at cos_rest=" << cos_rest;
            checked = true;
        }
    }
    EXPECT_TRUE(checked);
}
