#include "SIREN/injection/Isotropic2BodyProposal.h"

#include "SIREN/interactions/OnShellParent.h"

#include "SIREN/dataclasses/InteractionRecord.h"
#include "SIREN/utilities/Errors.h"
#include "SIREN/utilities/Random.h"
#include "SIREN/math/TwoBodyKinematics.h"
#include "SIREN/math/Vector3D.h"

#include <cmath>
#include <stdexcept>

namespace siren {
namespace injection {

static const double FOUR_PI = 4.0 * M_PI;

namespace {

bool HasTwoBodyDecayPhaseSpace(double parent_mass,
                               double daughter_mass,
                               double other_mass)
{
    return std::isfinite(parent_mass) &&
           std::isfinite(daughter_mass) &&
           std::isfinite(other_mass) &&
           parent_mass > 0.0 &&
           daughter_mass >= 0.0 &&
           other_mass >= 0.0 &&
           parent_mass >= daughter_mass + other_mass;
}

} // namespace

void Isotropic2BodyProposal::Sample(
    std::shared_ptr<siren::utilities::SIREN_random> random,
    std::shared_ptr<siren::detector::DetectorModel const>,
    siren::dataclasses::InteractionRecord & record) const
{
    record.RequireSecondaries(2, "Isotropic2BodyProposal");
    siren::interactions::detail::RequireOnShellParent(record);

    double M_parent = record.primary_mass;
    double m_A = record.secondary_masses[0];
    double m_B = record.secondary_masses[1];

    if (!HasTwoBodyDecayPhaseSpace(M_parent, m_A, m_B)) {
        throw siren::utilities::InjectionFailure(
            siren::utilities::FailureReason::KinematicallyForbidden,
            "Isotropic2BodyProposal has no kinematically allowed two-body "
            "phase space");
    }

    // The cosine is drawn before the azimuth; this order fixes the events of a seed.
    double u_cos = random->Uniform(0, 1);
    double u_phi = random->Uniform(0, 1);
    auto [first, second] = siren::math::IsotropicTwoBodyDecayMomenta(
        siren::interactions::detail::OnShellParent(record), m_A, m_B, u_cos, u_phi);
    record.SetSecondaryFourMomentum(0, first);
    record.SetSecondaryFourMomentum(1, second);
}

double Isotropic2BodyProposal::Density(
    std::shared_ptr<siren::detector::DetectorModel const>,
    siren::dataclasses::InteractionRecord const & record) const
{
    if (!record.HasSecondaries(2)
        || !siren::interactions::detail::OnShellParentValid(record)) {
        return 0.0;
    }
    double M_parent = record.primary_mass;
    double m_A = record.secondary_masses[0];
    double m_B = record.secondary_masses[1];
    if (!HasTwoBodyDecayPhaseSpace(M_parent, m_A, m_B)) {
        return 0.0;
    }
    return 1.0 / FOUR_PI;
}

} // namespace injection
} // namespace siren
