"""Decay heavy neutral leptons with a biased proposal, weight them, and reload.

An N4 of 1 GeV mass and 2 GeV energy decays, N4 -> nu gamma, in a 1 m sphere;
the photon angle is 30% physical and 70% isotropic, and the weights correct
for it. The injector and weighter are then saved and read back.
"""

import siren
from siren import proposals
from siren.math import Vector3D

HNL_MASS = 1.0             # GeV
DIPOLE_COUPLING = 1e-6     # GeV^-1
HNL_ENERGY = 2.0           # GeV, total energy
PHYSICAL_FRACTION = 0.3    # share of draws from the physical decay density
ATTEMPTS = 1000
SEED = 19
ARCHIVE = "decay.siren"


def main():
    """Generate, weight, save and load; return trees, weights and loaded objects."""
    # 1. The decay model. A Dirac N4 gives a photon angle that depends on its
    #    helicity, so the isotropic part of the proposal is a real bias.
    decay = siren.interactions.HNLDipoleDecay(
        HNL_MASS, DIPOLE_COUPLING, siren.interactions.HNLDipoleDecay.ChiralNature.Dirac)

    # 2. The N4. Fixed(): the decay point is given, so the weight has no decay
    #    probability or position factor; only the final-state density differs.
    distributions = [
        siren.distributions.PrimaryMass(HNL_MASS),
        siren.distributions.Monoenergetic(HNL_ENERGY),
        siren.distributions.PrimaryNeutrinoHelicityDistribution(),
        siren.distributions.FixedDirection(Vector3D(0, 0, 1)),
        siren.distributions.SphereVolumePositionDistribution(siren.geometry.Sphere(1.0, 0.0)),
    ]
    heavy = siren.Vertex(
        "N4",
        decay,
        distributions=distributions,
        final_state=PHYSICAL_FRACTION * proposals.physical()
        + (1 - PHYSICAL_FRACTION) * proposals.isotropic(),
        weighting=siren.Fixed(),
        expand=[],
    )

    # 3. Generate and weight. The weights sum to 1: every N4 decays at its point.
    injector = siren.Injector(
        detector=siren.detector.DetectorModel(), primary=heavy,
        attempts=ATTEMPTS, seed=SEED)
    trees = list(injector.generate())
    weighter = siren.Weighter(injector, physical_distributions=distributions)
    weights = weighter.weight_all(trees)
    print("%d events, sum of weights = %.4f" % (len(trees), weights.sum()))
    print("weights range from %.3e to %.3e" % (weights.min(), weights.max()))

    # 4. Save, load, and weight the first event again. The saved random state
    #    lets a loaded injector continue where it stopped.
    siren.save(ARCHIVE, {"injector": injector, "weighter": weighter}, overwrite=True)
    saved = siren.load(ARCHIVE)
    print("loaded injector has made %d attempts" % saved["injector"].progress.attempts)
    print("first event: weight %.6e, from the loaded weighter %.6e"
          % (weights[0], saved["weighter"](trees[0])))
    return trees, weights, saved


if __name__ == "__main__":
    main()
