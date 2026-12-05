#include "SIREN/interactions/DarkNewsCrossSection.h"

#include <array>                                              // for array
#include <cmath>                                              // for sqrt, M_PI
#include <stdexcept>                                          // for runtime_error
#include <string>                                             // for basic_s...
#include <vector>                                             // for vector
#include <stddef.h>                                           // for size_t

#include <rk/geom3.hh>                                        // for Vector3
#include <rk/rk.hh>                                           // for P4, Boost

#include "SIREN/interactions/CrossSection.h"        // for CrossSe...
#include "SIREN/dataclasses/InteractionRecord.h"     // for Interac...
#include "SIREN/dataclasses/InteractionSignature.h"  // for Interac...
#include "SIREN/dataclasses/Particle.h"              // for Particle
#include "SIREN/utilities/Random.h"                  // for SIREN_random
#include "SIREN/utilities/Errors.h"                  // for PythonImplementationError

namespace siren {
namespace interactions {

DarkNewsCrossSection::DarkNewsCrossSection() {}


bool DarkNewsCrossSection::equal(CrossSection const & other) const {
    const DarkNewsCrossSection* x = dynamic_cast<const DarkNewsCrossSection*>(&other);

    if(!x)
        return false;
    else
        return true;
}

double DarkNewsCrossSection::TotalCrossSection(dataclasses::InteractionRecord const & interaction) const {
    siren::dataclasses::ParticleType primary_type = interaction.signature.primary_type;
    siren::dataclasses::ParticleType target_type = interaction.signature.primary_type;
    std::array<double, 4> const & primary_momentum = interaction.primary_momentum;
    double const & primary_mass = interaction.primary_mass;
    rk::P4 p1(geom3::Vector3(primary_momentum[1], primary_momentum[2], primary_momentum[3]), primary_mass);
    double primary_energy = primary_momentum[0];
    return TotalCrossSection(primary_type, primary_energy, target_type);
}

double DarkNewsCrossSection::DifferentialCrossSection(dataclasses::InteractionRecord const & interaction) const {

    std::array<double, 4> const & primary_momentum = interaction.primary_momentum;
    double const & primary_mass = interaction.primary_mass;
    std::array<double, 4> const & secondary_momentum = interaction.secondary_momenta[0];
    double const & secondary_mass = interaction.secondary_masses[0];
    rk::P4 p1(geom3::Vector3(primary_momentum[1], primary_momentum[2], primary_momentum[3]), primary_mass);
    rk::P4 p2(geom3::Vector3(0, 0, 0), interaction.target_mass);
    rk::P4 p3(geom3::Vector3(secondary_momentum[1], secondary_momentum[2], secondary_momentum[3]), secondary_mass);

    double primary_energy;
    rk::P4 p1_lab;
    rk::P4 p3_lab;
    p1_lab = p1;
    p3_lab = p2;
    primary_energy = p1_lab.e();
    double Q2 = -1*(std::pow(p1_lab.m(),2) + std::pow(p3_lab.m(),2) - 2.0*p1_lab.dot(p3_lab));

    return DifferentialCrossSection(interaction.signature.primary_type, interaction.signature.target_type, primary_energy, Q2);
}

double DarkNewsCrossSection::TotalCrossSection(siren::dataclasses::ParticleType primary, double energy, siren::dataclasses::ParticleType target
) const {
    // Should be implemented on the python side
    // Not pure virtual in order to allow TotalCrossSection to call
    throw(siren::utilities::PythonImplementationError("DarkNewsCrossSection::TotalCrossSection should be implemented in Python!"));
    return 0;
}

double DarkNewsCrossSection::DifferentialCrossSection(siren::dataclasses::ParticleType primary, siren::dataclasses::ParticleType target, double energy, double Q2
) const {
    // Should be implemented on the python side
    // Not pure virtual in order to allow SampleFinalState to call
    throw(siren::utilities::PythonImplementationError("DarkNewsCrossSection::DifferentialCrossSection should be implemented in Python!"));
    return 0;
}


double DarkNewsCrossSection::InteractionThreshold(dataclasses::InteractionRecord const & interaction) const {
    // Should be implemented on the python side
    // Not pure virtual in order to allow SampleFinalState to call
    throw(siren::utilities::PythonImplementationError("DarkNewsCrossSection::InteractionThreshold should be implemented in Python!"));
    return 0;
}

double DarkNewsCrossSection::Q2Min(dataclasses::InteractionRecord const & interaction) const {
    // Should be implemented on the python side
    // Not pure virtual in order to allow SampleFinalState to call
    throw(siren::utilities::PythonImplementationError("DarkNewsCrossSection::Q2Min should be implemented in Python!"));
    return 0;
}

double DarkNewsCrossSection::Q2Max(dataclasses::InteractionRecord const & interaction) const {
    // Should be implemented on the python side
    // Not pure virtual in order to allow SampleFinalState to call
    throw(siren::utilities::PythonImplementationError("DarkNewsCrossSection::Q2Max should be implemented in Python!"));
    return 0;
}

double DarkNewsCrossSection::TargetMass(dataclasses::ParticleType const &) const {
    // Should be implemented on the python side
    // Not pure virtual in order to allow SampleFinalState to call
    throw(siren::utilities::PythonImplementationError("DarkNewsCrossSection::TargetMass should be implemented in Python!"));
    return 0;
}

std::vector<double> DarkNewsCrossSection::SecondaryMasses(std::vector<dataclasses::ParticleType> const & secondary_types) const {
    // Should be implemented on the python side
    // Not pure virtual in order to allow SampleFinalState to call
    throw(siren::utilities::PythonImplementationError("DarkNewsCrossSection::SecondaryMasses should be implemented in Python!"));
    return std::vector<double>();
}

std::vector<double> DarkNewsCrossSection::SecondaryHelicities(dataclasses::InteractionRecord const & record) const {
    // Should be implemented on the python side
    // Not pure virtual in order to allow SampleFinalState to call
    throw(siren::utilities::PythonImplementationError("DarkNewsCrossSection::SecondaryHelicities should be implemented in Python!"));
    return std::vector<double>();
}

void DarkNewsCrossSection::SampleFinalState(dataclasses::CrossSectionDistributionRecord & record, std::shared_ptr<siren::utilities::SIREN_random> random) const {
    // Set our upscattering masses and helicities using values from DarkNews
    record.SetTargetMass(TargetMass(record.target_type));
    std::vector<double> secondary_masses = SecondaryMasses(record.signature.secondary_types);
    std::vector<double> secondary_helicities = SecondaryHelicities(record.record);

    // Uses Metropolis-Hastings Algorithm
    // Assumes we have the differential xsec v.s. Q^2

    rk::P4 p1(geom3::Vector3(record.primary_momentum[1], record.primary_momentum[2], record.primary_momentum[3]), record.primary_mass);
    rk::P4 p2(geom3::Vector3(0, 0, 0), record.target_mass);

    // we assume that:
    // the target is stationary so its energy is just its mass
    // the incoming neutrino is massless, so its kinetic energy is its total energy
    // double s = std::pow(rk::invMass(p1, p2), 2);

    // define masses that we will use
    double m1 = record.primary_mass;
    double m2 = record.target_mass;
    double m3 = secondary_masses.at(0);
    double m4 = secondary_masses.at(1);

    double primary_energy;
    rk::P4 p1_lab;
    rk::P4 p2_lab;
    p1_lab = p1;
    p2_lab = p2;
    primary_energy = p1_lab.e();
    double minQ2 = Q2Min(record.record);
    double maxQ2 = Q2Max(record.record);
    double log_minQ2 = log10(minQ2);
    double log_maxQ2 = log10(maxQ2);

    // Function for computing CosTheta in the lab frame
    auto ComputeCosThetaLab = [&](double Q2) {
        double E4Lab = (Q2 + m2*m2 + m4*m4) / (2*m2);
        double E3Lab = primary_energy + p2_lab.e() - E4Lab;
        double P1Lab = sqrt(primary_energy*primary_energy - m1*m1);
        double P3Lab = sqrt(E3Lab*E3Lab - m3*m3);
        double CosThetaLab = (primary_energy*E3Lab - 0.5*(Q2 + m1*m1 + m3*m3))/(P1Lab*P3Lab);
        return CosThetaLab;
    };

    bool accept;

    // kin_vars and its twin are 2-vectors containing [nu-energy, Q2]
    std::array<double,2> kin_vars, test_kin_vars;

    // values of cross_section from the table
    double cross_section, test_cross_section;

    // No matter what, we're evaluating at this specific energy.
    kin_vars[0] = test_kin_vars[0] = primary_energy;

    // sample an intial point
    kin_vars[1] = std::pow(10,random->Uniform(log_minQ2,log_maxQ2));
    // make sure it is physical
    while(std::abs(ComputeCosThetaLab(kin_vars[1]))>1) {
        kin_vars[1] = std::pow(10,random->Uniform(log_minQ2,log_maxQ2));
    }

    // dsigma/dQ2 as a sampling density. A negative or non-finite value from
    // the cross-section model counts as zero: otherwise it could trap the
    // chain (a negative current value rejects every positive proposal, an
    // infinite one is never left).
    auto Density = [&](double Q2) {
        double value = DifferentialCrossSection(record.GetPrimaryType(), record.GetTargetType(), primary_energy, Q2);
        return (value > 0 && std::isfinite(value)) ? value : 0.0;
    };

    // Independence Metropolis-Hastings chain targeting dsigma/dQ2.
    // Proposals are uniform in log10(Q2), so in that variable the target
    // density is Q2 * dsigma/dQ2 and the acceptance ratio carries the
    // proposal Jacobian Q2'/Q2. Without it the chain would converge to
    // (dsigma/dQ2)/Q2, and the weighter could not correct that, because it
    // uses the same FinalStateProbability for generation and physics.
    //
    // Only a Q2 with a positive density can be returned: an event at zero
    // density has zero generation probability and no finite weight. So the
    // chain starts at the first proposal with a positive density, and later
    // proposals at zero density are drawn again instead of counting as steps.
    // That is the same chain with the proposal restricted to the support of
    // dsigma/dQ2, so a small support does not shorten the burn-in.
    const size_t burnin = 40; // converges to the correct distribution over multiple samplings.
                              // big number means more accurate, but slower
    // The most proposals one draw may use, the starting point included: 100
    // times the burnin + 2 it uses when the density is positive everywhere. A
    // draw that runs out of proposals fails: before the first positive density
    // there is no event to return, and before the last step the chain has not
    // converged.
    //
    // That failure is a std::runtime_error and not an InjectionFailure.
    // Injector::GenerateEvent takes an InjectionFailure to mean that the
    // attempt contributes nothing, and returns an empty event for it. Here the
    // total cross section has selected this channel, so the attempt does
    // contribute: a density that cannot be sampled is an error in the model or
    // in this sampler, and it has to reach the caller of the generator.
    const size_t max_proposals = 100 * (burnin + 2);

    // Start at the first physical proposal with a positive density
    cross_section = Density(kin_vars[1]);
    size_t proposals = 1;
    while(cross_section == 0 && proposals < max_proposals) {
        kin_vars[1] = std::pow(10,random->Uniform(log_minQ2,log_maxQ2));
        ++proposals;
        if(std::abs(ComputeCosThetaLab(kin_vars[1])) <= 1)
            cross_section = Density(kin_vars[1]);
    }
    if(cross_section == 0) {
        // The total cross section selected this channel, but its differential
        // cross section is not positive anywhere the search looked.
        throw(std::runtime_error(
            "DarkNewsCrossSection: no Q2 with a positive differential cross section in "
            + std::to_string(max_proposals) + " proposals at a primary energy of "
            + std::to_string(primary_energy) + " GeV"));
    }

    size_t steps = 0;
    while(steps <= burnin && proposals < max_proposals) {
        // repeat the sampling from above to get a new valid point
        test_kin_vars[1] = std::pow(10,random->Uniform(log_minQ2,log_maxQ2));
        ++proposals;
        test_cross_section = Density(test_kin_vars[1]);
        if(test_cross_section == 0)
            continue; // outside the support: not a step of the chain
        ++steps;
        double odds = (test_cross_section * test_kin_vars[1]) / (cross_section * kin_vars[1]);
        accept = ((odds > 1.) || random->Uniform(0, 1) < odds);

        if(accept) {
            // Make sure we have a physical point
            double CosThetaLabTest = ComputeCosThetaLab(test_kin_vars[1]);
            bool physical = (std::abs(CosThetaLabTest) <= 1);
            if(physical) {
                kin_vars = test_kin_vars;
                cross_section = test_cross_section;
            }
        }
    }
    if(steps <= burnin) {
        throw(std::runtime_error(
            "DarkNewsCrossSection: the Q2 chain took " + std::to_string(steps) + " of "
            + std::to_string(burnin + 1) + " steps in " + std::to_string(max_proposals)
            + " proposals at a primary energy of " + std::to_string(primary_energy)
            + " GeV; the differential cross section is positive on too little of the Q2 range"));
    }
    double final_Q2 = kin_vars[1];

    // // Working in center of mass frame, assuming 2 -> 2 scattering
    // double E1CM = (s + pow(interaction.primary_mass,2) - pow(interaction.GetTargetMass(),2)) / (2*sqrt(s));
    // double E3CM = (s + pow(interaction.secondary_masses[0],2) - pow(interaction.secondary_masses[1],2)) / (2*sqrt(s));
    // double P1CM = sqrt(E1CM*E1CM - pow(interaction.primary_mass,2));
    // double P3CM = sqrt(E3CM*E3CM - pow(interaction.secondary_masses[0],2));

    // double CosThetaCM = (final_Q2
    //                      + pow(interaction.primary_mass,2)
    //                      + pow(interaction.secondary_masses[0],2)
    //                      - 2*E1CM*E3CM)
    //                     / (-2*P1CM*P3CM);

    // Leverage the fact that the target is at rest
    double E4Lab = (final_Q2 + m2*m2 + m4*m4) / (2*m2);
    double E3Lab = primary_energy + p2_lab.e() - E4Lab;
    double P1Lab = sqrt(primary_energy*primary_energy - m1*m1);
    double P3Lab = sqrt(E3Lab*E3Lab - m3*m3);
    double CosThetaLab = (primary_energy*E3Lab - 0.5*(final_Q2 + m1*m1 + m3*m3))/(P1Lab*P3Lab);
    double PhiLab = random->Uniform(0, 2.0 * M_PI);

    // Apply scattering angle in the x direction, then rotate to
    // incoming particle direction
    geom3::UnitVector3 x_dir = geom3::UnitVector3::xAxis();
    geom3::Vector3 p1_mom = p1_lab.momentum();
    geom3::UnitVector3 p1_lab_dir = p1_mom.direction();
    geom3::Rotation3 x_to_p1_lab_rot = geom3::rotationBetween(x_dir, p1_lab_dir);
    geom3::Rotation3 rand_rot(p1_lab_dir, PhiLab);

    rk::P4 p3_lab(E3Lab,P3Lab*geom3::Vector3(CosThetaLab,sqrt(1-CosThetaLab*CosThetaLab),0));
    p3_lab.rotate(x_to_p1_lab_rot);
    p3_lab.rotate(rand_rot);
    rk::P4 p4_lab = p1_lab + p2_lab - p3_lab;

    // Rotate back to whatever frame the traget was in originally.
    // I believe we have identified the lab frame as the target
    // rest ferame in this function
    rk::P4 p3;
    rk::P4 p4;
    p3 = p3_lab;
    p4 = p4_lab;

    std::vector<siren::dataclasses::SecondaryParticleRecord> & secondaries = record.GetSecondaryParticleRecords();

    siren::dataclasses::SecondaryParticleRecord & p3_record = secondaries[0];
    siren::dataclasses::SecondaryParticleRecord & p4_record = secondaries[1];

    p3_record.SetFourMomentum({p3.e(), p3.px(), p3.py(), p3.pz()});
    p3_record.SetMass(secondary_masses.at(0));
    p3_record.SetHelicity(secondary_helicities.at(0));

    p4_record.SetFourMomentum({p4.e(), p4.px(), p4.py(), p4.pz()});
    p4_record.SetMass(secondary_masses.at(1));
    p4_record.SetHelicity(secondary_helicities.at(1));
}

double DarkNewsCrossSection::FinalStateProbability(dataclasses::InteractionRecord const & record) const {
    double dxs = DifferentialCrossSection(record);
    double txs = TotalCrossSection(record);
    if(dxs == 0) {
        return 0.0;
    } else if (txs == 0) {
        return 0.0;
    } else {
        return dxs / txs;
    }
}

std::vector<std::string> DarkNewsCrossSection::DensityVariables() const {
    return std::vector<std::string>{"Q2"};
}

} // namespace interactions
} // namespace siren