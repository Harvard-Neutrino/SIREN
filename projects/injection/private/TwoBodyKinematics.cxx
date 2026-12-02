#include "TwoBodyKinematicsDetail.h"

#include <cmath>
#include <algorithm>
#include <limits>

namespace siren {
namespace injection {

namespace {
std::array<TwoBodyLabSolution, 2> SolveLabAngleWithComplement(
    double beta,
    double gamma,
    double p_rest,
    double E_rest,
    double m_daughter,
    double cos_theta_lab, double one_minus_abs_cos)
{
    std::array<TwoBodyLabSolution, 2> solutions{};

    // This routine is called after several inverse-trigonometric and boost
    // operations. Reject invalid inputs explicitly: comparisons against NaN
    // are false, so the range checks below cannot safely detect NaNs on their
    // own.
    if (!std::isfinite(beta) || !std::isfinite(gamma) ||
        !std::isfinite(p_rest) || !std::isfinite(E_rest) ||
        !std::isfinite(m_daughter) || !std::isfinite(cos_theta_lab) ||
        beta < 0.0 || beta > 1.0 || gamma < 1.0 ||
        (beta == 1.0 && std::hypot(1.0, gamma) > gamma) ||
        !(p_rest > 0.0) || E_rest < 0.0 || m_daughter < 0.0) {
        return solutions;
    }

    // Dot products of normalized directions can overshoot by a few ulps.
    // Accept that harmless roundoff, but reject genuinely invalid angles.
    constexpr double cos_tolerance = 1e-12;
    if (cos_theta_lab < -1.0 - cos_tolerance ||
        cos_theta_lab > 1.0 + cos_tolerance) {
        return solutions;
    }
    cos_theta_lab = std::clamp(cos_theta_lab, -1.0, 1.0);

    const double c = cos_theta_lab;
    const double inv_gamma = 1.0 / gamma;
    const double one_minus_beta = inv_gamma * inv_gamma / (1.0 + beta);
    if (m_daughter == 0.0) {
        // Massless aberration has exactly one branch, including at either pole.
        const double factor = c > 0.5 ? one_minus_abs_cos + c * one_minus_beta : 1.0 - beta*c;
        const double numerator = c > 0.5 ? one_minus_beta - one_minus_abs_cos : c - beta;
        const double doppler = gamma * factor;
        auto & sol = solutions[0];
        sol.p_lab = E_rest / doppler;
        sol.cos_theta_rest = std::clamp(numerator / factor, -1.0, 1.0);
        sol.jacobian = doppler * doppler;
        sol.valid = sol.p_lab > 0.0 && std::isfinite(sol.p_lab) && std::isfinite(sol.jacobian);
        return solutions;
    }

    const double a = beta * c, b = E_rest * inv_gamma;
    const double abs_c = std::abs(c);
    const double denom = (one_minus_abs_cos + abs_c * one_minus_beta) * (1.0 + std::abs(a));
    const double sin_squared = one_minus_abs_cos * (1.0 + abs_c);
    const double rest_term = p_rest * inv_gamma;
    const double mass_term = m_daughter * beta * std::sqrt(sin_squared);
    double disc = (rest_term - mass_term) * (rest_term + mass_term);
    if (!std::isfinite(disc) || !(denom > 0)) return solutions;
    if (disc < 0.0) {
        const double tol = 32.0 * std::numeric_limits<double>::epsilon()
            * std::max(rest_term*rest_term, mass_term*mass_term);
        if (disc < -tol) return solutions;
        disc = 0.0;
    }
    const double root = std::sqrt(disc);
    const double q = a*b + std::copysign(root, a);
    if (q == 0.0) return solutions;

    // Evaluate the larger root directly and use their product for the smaller.
    const double large = q / denom;
    const double mass_beta = m_daughter * beta;
    const double small = disc == 0.0 ? large : ((mass_beta-rest_term)*(mass_beta+rest_term)) / q;
    const int large_branch = std::signbit(a) ? 1 : 0;
    for (int branch = 0; branch < 2; ++branch) {
        const double p = branch == large_branch ? large : small;
        if (!(p > 0.0) || !std::isfinite(p)) continue;
        const double signed_root = branch == 0 ? root : -root;
        const double cosine = (c*inv_gamma*signed_root - beta*E_rest*sin_squared) / denom / p_rest;
        if (!std::isfinite(cosine) || std::abs(cosine) > 1.0 + 1e-10) continue;
        // On either root |p - beta*c*E_lab| equals the square root of the discriminant.
        const double jacobian = (gamma*root/p)*(p_rest/p);
        if (!std::isfinite(jacobian)) continue;
        solutions[branch] = {std::clamp(cosine, -1.0, 1.0), p, jacobian, true};
    }
    return solutions;
}

} // namespace

std::array<TwoBodyLabSolution, 2> SolveLabAngle(
    double beta, double gamma, double p_rest, double E_rest, double mass, double cosine)
{
    return SolveLabAngleWithComplement(beta, gamma, p_rest, E_rest, mass, cosine,
                                       std::max(0.0, 1.0 - std::abs(cosine)));
}

std::array<TwoBodyLabSolution, 2> detail::SolveLabAngleFromMomenta(
    double beta, double gamma, double p_rest, double E_rest, double mass,
    std::array<double, 3> parent, std::array<double, 3> daughter)
{
    // An exact power-of-two scaling keeps products finite without rounding the directions.
    for (auto * v : {&parent, &daughter}) {
        int exponent;
        std::frexp(std::max({std::abs((*v)[0]), std::abs((*v)[1]), std::abs((*v)[2])}), &exponent);
        for (auto & x : *v) x = std::ldexp(x, -exponent);
    }
    const double norm = std::hypot(parent[0], parent[1], parent[2])
                      * std::hypot(daughter[0], daughter[1], daughter[2]);
    const double cosine = (parent[0]*daughter[0] + parent[1]*daughter[1] + parent[2]*daughter[2]) / norm;
    // Compensate the cross products when the two momenta are nearly parallel or antiparallel.
    double sin_squared = 0.;
    for (int i = 0; i < 3; ++i) {
        int j = (i+1)%3;
        const double product = parent[j] * daughter[i];
        const double cross = std::fma(parent[i], daughter[j], -product)
                           + std::fma(-parent[j], daughter[i], product);
        sin_squared += cross*cross;
    }
    const double gap = sin_squared / (norm*norm*(1.0 + std::abs(cosine)));
    return SolveLabAngleWithComplement(beta, gamma, p_rest, E_rest, mass, cosine, gap);
}

double CriticalCosTheta(
    double beta,
    double gamma,
    double p_rest,
    double E_rest,
    double m_daughter)
{
    if (!std::isfinite(beta) || !std::isfinite(gamma) ||
        !std::isfinite(p_rest) || !std::isfinite(E_rest) ||
        !std::isfinite(m_daughter) || !(gamma > 0.0) ||
        p_rest < 0.0 || E_rest < 0.0 || m_daughter < 0.0) {
        return std::numeric_limits<double>::quiet_NaN();
    }

    // The critical angle exists when the daughter's rest-frame velocity
    // is less than the parent's velocity (beta_daughter_rest < beta_parent).
    // beta_daughter_rest = p_rest / E_rest
    if (p_rest >= E_rest * beta) {
        // No critical angle: all lab directions are accessible
        return -1.0;
    }

    // cos(theta_critical) = sqrt(m^2 - E_rest^2/gamma^2) / (m * beta)
    double m2 = m_daughter * m_daughter;
    double arg = m2 - E_rest * E_rest / (gamma * gamma);
    if (arg < 0) return -1.0;

    double denominator = m_daughter * beta;
    if (!(denominator > 0.0) || !std::isfinite(denominator)) return -1.0;

    // The exact result is a cosine. Near threshold, p_rest is obtained from
    // the cancellation-prone Kallen function while E_rest uses a different
    // formula, so roundoff can put this ratio a few ulps above one.
    double cos_critical = std::sqrt(arg) / denominator;
    if (!std::isfinite(cos_critical)) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    return std::clamp(cos_critical, -1.0, 1.0);
}

LabFrameResult BoostToLab(
    double beta,
    double gamma,
    double p_rest,
    double E_rest,
    double cos_theta_rest)
{
    LabFrameResult result;

    // Parallel and perpendicular components in rest frame
    double p_parallel = p_rest * cos_theta_rest;
    double sin_theta_rest = std::sqrt(std::max(0.0, 1.0 - cos_theta_rest * cos_theta_rest));
    double p_perp = p_rest * sin_theta_rest;

    // Boost: p_lab_parallel = gamma * (p_parallel + beta * E_rest)
    double p_lab_parallel = gamma * (p_parallel + beta * E_rest);
    double p_lab_perp = p_perp;

    result.p_lab = std::sqrt(p_lab_parallel * p_lab_parallel + p_lab_perp * p_lab_perp);
    result.E_lab = gamma * (E_rest + beta * p_parallel);

    if (result.p_lab > 0) {
        result.cos_theta_lab = p_lab_parallel / result.p_lab;
    } else {
        result.cos_theta_lab = 1.0;
    }

    return result;
}

} // namespace injection
} // namespace siren
