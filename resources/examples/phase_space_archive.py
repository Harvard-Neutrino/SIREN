"""Decay heavy neutral leptons with a biased proposal, weight them, and reload.

The parent decays at a fixed vertex through the dipole coupling, N -> nu gamma.
The decay angle is drawn from a mixture of the physical density and an
isotropic density. The weights correct for the difference. The injector and
the weighter are then saved to archives and read back.
"""

import siren
from siren import dataclasses as dc, distributions as dist
from siren import injection as inj, interactions as xs, utilities
from siren.math import Vector3D

HNL_MASS = 1.0             # GeV
DIPOLE_COUPLING = 1e-6     # GeV^-1
HNL_ENERGY = 2.0           # GeV, total energy
PHYSICAL_FRACTION = 0.3    # share of draws from the physical decay density
N_EVENTS = 1000
SEED = 19
INJECTOR_ARCHIVE = "decay.injector"
WEIGHTER_ARCHIVE = "decay"  # SaveWeighter appends ".siren_weighter"

# 1. The decay model. A Dirac parent gives a photon angle that depends on the
#    parent helicity, so the isotropic part of the proposal is a real bias.
N4 = dc.Particle.ParticleType.N4
model = xs.HNLDipoleDecay(
    HNL_MASS, DIPOLE_COUPLING, xs.HNLDipoleDecay.ChiralNature.Dirac)
interactions = xs.InteractionCollection(N4, [model])
detector = siren.detector.DetectorModel()

# 2. Injection: a parent along +z that decays inside a sphere of radius 1 m.
injection = inj.PrimaryInjectionProcess()
injection.primary_type = N4
injection.interactions = interactions
injection.distributions = [
    dist.PrimaryMass(HNL_MASS),
    dist.Monoenergetic(HNL_ENERGY),
    dist.PrimaryNeutrinoHelicityDistribution(),
    dist.FixedDirection(Vector3D(0, 0, 1)),
    dist.SphereVolumePositionDistribution(siren.geometry.Sphere(1.0, 0.0)),
]

# 3. The proposal for the final state of each decay signature.
for signature in model.GetPossibleSignaturesFromParent(N4):
    injection.SetFinalStateProposal(signature, inj.MixtureProposal(
        [inj.PhysicalDecayProposal(model, signature), inj.Isotropic2BodyProposal()],
        [PHYSICAL_FRACTION, 1.0 - PHYSICAL_FRACTION]))

# 4. Fixed() means the decay vertex is given, so the weight contains
#    neither the decay probability nor the position density. The mode is set
#    on the injection process. The physical process uses the same primary
#    distributions, so only the final-state density differs between
#    injection and physics.
injection.weighting_mode = inj.VertexWeightingMode.Fixed()
physical = inj.PhysicalProcess()
physical.primary_type = N4
physical.interactions = interactions
physical.distributions = injection.distributions

# 5. Generate and weight. The weights sum to 1, the decay probability of a
#    parent at a fixed vertex, within the statistical spread.
injector = inj._Injector(N_EVENTS, detector, injection, utilities.SIREN_random(SEED))
weighter = inj._Weighter([injector], detector, physical)
events = [injector.GenerateEvent() for _ in range(N_EVENTS)]
weights = [weighter.EventWeight(event) for event in events]
print(f"{len(events)} events, sum of weights = {sum(weights):.4f}")
print(f"weights range from {min(weights):.3e} to {max(weights):.3e}")

# 6. Save both objects, read them back, and weight the first event again.
#    The injector archive stores the state of the random number generator.
#    The engine passed on loading is used only if an archive has no such state.
injector.SaveInjector(INJECTOR_ARCHIVE)
weighter.SaveWeighter(WEIGHTER_ARCHIVE)
restored_injector = inj._Injector(N_EVENTS, INJECTOR_ARCHIVE, utilities.SIREN_random(0))
restored_weighter = inj._Weighter([], WEIGHTER_ARCHIVE)
restored_weight = restored_weighter.EventWeight(events[0])
print(f"restored injector has made {restored_injector.InjectionAttempts()} attempts")
print(f"first event: weight {weights[0]:.6e}, from the restored weighter {restored_weight:.6e}")
