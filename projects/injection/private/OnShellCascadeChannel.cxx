#include "SIREN/injection/OnShellCascadeChannel.h"
#include "SIREN/injection/RestFrameEnvelope2BodyChannel.h"
#include "SIREN/injection/DetectorDirected2BodyChannel.h"
#include "SIREN/math/TwoBodyKinematics.h"
#include "SIREN/utilities/Random.h"
#include "SIREN/dataclasses/InteractionRecord.h"
#include "SIREN/interactions/OnShellParent.h"
#include "DecayBoost.h"
#include "SIREN/injection/GeometryVolume.h"
#include "SIREN/utilities/Errors.h"
#include <limits>
#include <algorithm>
#include <cmath>

namespace siren { namespace injection {
namespace {
using Record=siren::dataclasses::InteractionRecord;
using V=siren::math::Vector3D;
using P4 = siren::math::FourMomentum;
bool Allowed(Record const & r,double mass) {
    return siren::interactions::OnShellParentValid(r) && r.HasSecondaries(3) && r.secondary_masses[0]>=0
        && r.secondary_masses[1]>=0 && r.secondary_masses[1]==r.secondary_masses[2]
        && mass>2*r.secondary_masses[1] && r.primary_mass>mass+r.secondary_masses[0];
}
void RequireResolvablePair(P4 const & parent, double mass) {
    // sqrt(p1*p2) <= E_parent/2 for every orientation of this decay.
    double resolution = std::numeric_limits<double>::epsilon()*(2*parent.Energy()+16*parent.Mass());
    if (!(mass > resolution))
        throw std::domain_error("OnShellCascade pair mass is below the momentum resolution in this frame");
}

Record Effective(Record const & r,double energy,int daughter) {
    Record e=r;
    e.primary_momentum[0]=siren::interactions::OnShellParent(r).Energy();
    double m=r.secondary_masses[daughter], M=r.primary_mass;
    double recoil2=M*M+m*m-2*M*energy;
    if (recoil2 < -64*std::numeric_limits<double>::epsilon()*(M*M+m*m+2*M*energy))
        throw siren::utilities::InjectionFailure(siren::utilities::FailureReason::KinematicallyForbidden,
            "OnShellCascade: invalid effective recoil mass");
    recoil2=std::max(0.0,recoil2);
    e.signature.secondary_types.resize(2);
    e.secondary_masses={m,std::sqrt(recoil2)};
    e.secondary_momenta.resize(2);
    e.secondary_helicities.resize(2);

    return e;
}
P4 OnShellSecondary(Record const & r, int index) {
    return P4::FromMass(r.secondary_masses[index], r.SecondaryFourMomentum(index).Momentum());
}

double OnShellDot(P4 const & a, P4 const & b) {
    double pa = a.Momentum().magnitude(), pb = b.Momentum().magnitude();
    double ma = a.Mass(), mb = b.Mass();
    double a_minus = ma > 0 ? ma*(ma/(a.Energy()+pa)) : 0;
    double b_minus = mb > 0 ? mb*(mb/(b.Energy()+pb)) : 0;
    double dot = a_minus*b.Energy() + pa*b_minus;
    if (pa > 0 && pb > 0) {
        auto opening = a.Momentum()/pa - b.Momentum()/pb;
        dot += (0.5*pa)*pb*siren::math::scalar_product(opening, opening);
    }
    return dot;
}

bool RestDaughterEnergy(Record const & r, P4 const & parent, int index, double pair_mass, double & energy) {
    double pair_energy = siren::math::TwoBodyRestEnergy(r.primary_mass, pair_mass, r.secondary_masses[0]);
    double pair_momentum = siren::math::TwoBodyRestMomentum(r.primary_mass, pair_mass, r.secondary_masses[0]);
    double internal_momentum = siren::math::TwoBodyRestMomentum(pair_mass, r.secondary_masses[1], r.secondary_masses[2]);
    double span = pair_momentum * internal_momentum / pair_mass;
    energy = OnShellDot(parent, OnShellSecondary(r, index))/r.primary_mass;
    double tolerance = 1e-10 * pair_energy;
    if (!(std::abs(energy - pair_energy/2) <= span + tolerance)) return false;
    energy = std::clamp(energy, pair_energy/2-span, pair_energy/2+span);
    return true;
}

double AngularShape(double kappa, double cosine_squared) {
    return kappa > 1 ? 1/kappa + cosine_squared : 1 + kappa*cosine_squared;
}

double OrientationDensity(Record const & e,std::array<double,3> const & weights,
    FinalStateProposal const * envelope,FinalStateProposal const * directed)
{
    double q=weights[0]/(4*M_PI);
    if (weights[1]>0) q+=weights[1]*envelope->Density(nullptr,e);
    if (weights[2]>0) q+=weights[2]*directed->Density(nullptr,e);
    return q;
}
}

OnShellCascadeChannel::OnShellCascadeChannel(
    std::shared_ptr<siren::geometry::Geometry const> target,double mass,double kappa,
    std::array<double,3> weights,double rho,double volume)
    :target_(std::move(target)),pair_mass_(mass),kappa_(kappa),rho_(rho),weights_(weights),target_volume_(volume)
{
    Validate(false);
    double sum=weights_[0]+weights_[1]+weights_[2];
    for (auto & w:weights_) w/=sum;
    RequireRepresentableSupport();
    if (weights_[2]>0) target_volume_=ResolveDetectorDirectedVolume(*target_,true,volume);
    BuildComponents();
}

void OnShellCascadeChannel::RequireRepresentableSupport() const {
    double smallest_shape = AngularShape(kappa_, kappa_ > -1 && kappa_ < 0 ? 1 : 0);
    double isotropic_density = weights_[0] * (smallest_shape/AngularShape(kappa_, 1.0/3)) / (16*M_PI*M_PI);
    if (isotropic_density == 0)
        throw std::invalid_argument("Cascade isotropic support density underflows");
}

void OnShellCascadeChannel::BuildComponents() {
    envelope_=weights_[1]>0 ? std::make_shared<RestFrameEnvelope2BodyChannel>(target_) : nullptr;
    // The volume was checked when it was resolved or loaded; do not repeat it.
    directed_=weights_[2]>0 ? std::shared_ptr<FinalStateProposal const>(new DetectorDirected2BodyChannel(
        target_,0,DetectorDirected2BodyChannel::CheckedVolume{target_volume_})) : nullptr;
}

void OnShellCascadeChannel::Validate(bool archived) const {
    if (!target_ || !(pair_mass_>0) || !std::isfinite(pair_mass_)
        || !std::isfinite(kappa_) || kappa_<-1 || !std::isfinite(rho_) || rho_<0 || rho_>1)
        throw std::invalid_argument("Invalid OnShellCascade target, mass, kappa or daughter probability");
    double sum=0;
    for (auto w:weights_) {
        if (!std::isfinite(w) || w<0) throw std::invalid_argument("Invalid cascade mixture weight");
        sum+=w;
    }
    if (!(weights_[0]>0) || !std::isfinite(sum))
        throw std::invalid_argument("Cascade orientation requires a positive isotropic support weight");
    if (archived && (std::abs(sum-1)>1e-12 || (weights_[2]>0 && !(target_volume_>0))))
        throw std::invalid_argument("Invalid archived cascade normalization or volume");
    if (archived) ValidateArchivedDetectorDirectedVolume(target_.get(),weights_[2]>0,target_volume_);
}

double OnShellCascadeChannel::InternalDensity(Record const & r) const {
    if (!Allowed(r,pair_mass_)) return 0;
    auto parent=siren::interactions::OnShellParent(r);
    auto total = parent.Components();
    for (int i = 0; i < 3; ++i) {
        for (double v : r.secondary_momenta[i]) if (!std::isfinite(v)) return 0;
        auto particle = OnShellSecondary(r, i);
        if (std::abs(r.secondary_momenta[i][0] - particle.Energy()) > 1e-10*particle.Energy()) return 0;
        for (int j = 0; j < 4; ++j) total[j] -= r.secondary_momenta[i][j];
    }
    for (double residual : total) if (std::abs(residual) > 1e-10*parent.Energy()) return 0;
    RequireResolvablePair(parent, pair_mass_);
    auto first = OnShellSecondary(r, 1), second = OnShellSecondary(r, 2);
    double p1 = first.Momentum().magnitude(), p2 = second.Momentum().magnitude();
    double m = r.secondary_masses[1];
    double mass = std::sqrt(2*(m*m + OnShellDot(first, second)));
    double tolerance = 1e-10*pair_mass_ + std::numeric_limits<double>::epsilon()*
        (4*std::sqrt(p1*p2) + 16*r.primary_mass);
    if (std::abs(mass-pair_mass_) > tolerance) return 0;
    double EA=siren::math::TwoBodyRestEnergy(r.primary_mass,pair_mass_,r.secondary_masses[0]);
    double energy;
    if (!RestDaughterEnergy(r,parent,1,pair_mass_,energy)) return 0;
    double PA=siren::math::TwoBodyRestMomentum(r.primary_mass,pair_mass_,r.secondary_masses[0]);
    double pd=siren::math::TwoBodyRestMomentum(pair_mass_,r.secondary_masses[1],r.secondary_masses[2]);
    double c=std::clamp((energy-EA/2)/(PA*pd/pair_mass_),-1.0,1.0);
    // f(c)/(4*pi*2*pi), in dOmega_pair dOmega_sub, with no ds_pair.
    return AngularShape(kappa_, c*c)/AngularShape(kappa_, 1.0/3)/(16*M_PI*M_PI);
}

double OnShellCascadeChannel::Density(
    std::shared_ptr<siren::detector::DetectorModel const>,Record const & r) const
{
    if (!siren::interactions::OnShellParentValid(r)) return 0;
    double p=InternalDensity(r);
    if (p==0) return 0;
    auto parent=siren::interactions::OnShellParent(r);
    double sum=0;
    for (int d=1;d<=2;++d) {
        double rho=d==1 ? rho_ : 1-rho_;
        if (rho==0) continue;
        double energy;
        if (!RestDaughterEnergy(r,parent,d,pair_mass_,energy)) return 0;
        auto effective = Effective(r, energy, d);
        auto daughter = r.SecondaryFourMomentum(d);
        effective.SetSecondaryFourMomentum(0, daughter);
        effective.SetSecondaryFourMomentum(1, parent - daughter);
        sum+=rho*OrientationDensity(effective,weights_,envelope_.get(),directed_.get());
    }
    return p*4*M_PI*sum;
}

void OnShellCascadeChannel::Sample(
    std::shared_ptr<siren::utilities::SIREN_random> random,
    std::shared_ptr<siren::detector::DetectorModel const> detector,Record & r) const
{
    siren::interactions::RequireOnShellParent(r);
    if (!Allowed(r,pair_mass_)) throw siren::utilities::InjectionFailure(
        siren::utilities::FailureReason::KinematicallyForbidden,
        "OnShellCascade requires open phase space and equal nonnegative pair masses");
    auto parent=siren::interactions::OnShellParent(r);
    RequireResolvablePair(parent, pair_mass_);
    int d=random->Uniform(0,1)<rho_ ? 1 : 2;
    double c;
    do { c=random->Uniform(-1,1); }
    while(random->Uniform(0,1)*AngularShape(kappa_, kappa_>0 ? 1 : 0)>AngularShape(kappa_, c*c));
    double EA=siren::math::TwoBodyRestEnergy(r.primary_mass,pair_mass_,r.secondary_masses[0]);
    double PA=siren::math::TwoBodyRestMomentum(r.primary_mass,pair_mass_,r.secondary_masses[0]);
    double md=r.secondary_masses[d], pd=siren::math::TwoBodyRestMomentum(pair_mass_,md,md);
    double speed = 2*(pd/pair_mass_);
    double mass_ratio = 2*(md/pair_mass_);
    auto longitudinal = [&](double cosine) {
        if (cosine >= 0) return (PA + EA*speed*cosine)/2;
        // Rationalize 1 - speed and EA - PA at the backward endpoint.
        return (EA*(mass_ratio*mass_ratio/(1+speed) + speed*(1+cosine))
                - pair_mass_*(pair_mass_/(EA+PA)))/2;
    };
    double parallel = longitudinal(c);
    double transverse = pd*std::sqrt((1-c)*(1+c));
    double p = std::hypot(parallel, transverse);
    double energy = std::hypot(md, p);
    double component=random->Uniform(0,1);
    V axis;
    if ((!envelope_ && !directed_) || component<weights_[0]) {
        double z = random->Uniform(-1,1), phi = random->Uniform(0,2*M_PI);
        double radius = std::sqrt((1-z)*(1+z));
        axis = V(radius*std::cos(phi),radius*std::sin(phi),z);
    } else {
        auto effective = Effective(r,energy,d);
        auto & channel = !directed_ || component<weights_[0]+weights_[1] ? envelope_ : directed_;
        channel->Sample(random,detector,effective);
        auto rest = detail::BoostDecayMomentum(OnShellSecondary(effective,0),parent,detail::DecayFrame::Rest).Momentum();
        axis = rest.magnitude() > 0 ? rest/rest.magnitude() : V(0,0,1);
    }
    double ca = p > 0 ? parallel/p : random->Uniform(-1,1);
    double sa = p > 0 ? transverse/p : std::sqrt((1-ca)*(1+ca));
    V ref=std::abs(axis.GetZ())<0.9 ? V(0,0,1) : V(1,0,0);
    V first=ref-axis*siren::math::scalar_product(ref,axis);
    first=first/first.magnitude();
    V second=siren::math::cross_product(axis,first);
    double phi=random->Uniform(-M_PI,M_PI);
    V radial = first*std::cos(phi) + second*std::sin(phi);
    V pair_direction = axis*ca + radial*sa;
    V perpendicular = axis*sa - radial*ca;
    V other_momentum = pair_direction*longitudinal(-c) - perpendicular*transverse;
    V pair_momentum = pair_direction*PA;
    V daughter_momentum = axis*p;
    auto to_lab = [&](double mass, V const & v) {
        return detail::BoostDecayMomentum(P4::FromMass(mass,v), parent, detail::DecayFrame::Lab);
    };
    r.SetSecondaryFourMomentum(0, to_lab(r.secondary_masses[0], pair_momentum*(-1)));
    r.SetSecondaryFourMomentum(d, to_lab(md, daughter_momentum));
    r.SetSecondaryFourMomentum(3-d, to_lab(md, other_momentum));
    auto lab = to_lab(pair_mass_, pair_momentum).Components();
    r.interaction_parameters["cascade_pair_energy"]=lab[0];
    r.interaction_parameters["cascade_pair_px"]=lab[1];
    r.interaction_parameters["cascade_pair_py"]=lab[2];
    r.interaction_parameters["cascade_pair_pz"]=lab[3];
    r.interaction_parameters["cascade_pair_mass"]=pair_mass_;
    r.interaction_parameters["cascade_internal_kappa"]=kappa_;
    r.interaction_parameters["cascade_target_daughter"]=d;
}
}}
