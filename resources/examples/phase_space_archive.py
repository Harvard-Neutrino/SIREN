"""Decay heavy neutral leptons with a biased proposal, weight them, and reload.

A heavy neutral lepton N4 of 1 GeV and 2 GeV total energy moves along +z and
decays through a dipole coupling, N4 -> nu gamma, at a point uniform in a
sphere of radius 1 m. The photon angle is drawn from a mixture: 30% from the
physical density of the decay and 70% isotropic in the rest frame. The weights
correct for the difference. The injector and the weighter are then saved to
one file, read back, and the first event is weighted again. Energies are in
GeV and lengths in meters.

Run: python phase_space_archive.py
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
    """Generate, weight, save and load; return the trees, the weights and
    the loaded objects."""
    # 1. The decay model. A Dirac N4 gives a photon angle that depends on its
    #    helicity, so the isotropic part of the proposal is a real bias.
    decay = siren.interactions.HNLDipoleDecay(
        HNL_MASS, DIPOLE_COUPLING, siren.interactions.HNLDipoleDecay.ChiralNature.Dirac)

    # 2. The N4 and how its decays are generated. Fixed() states that the
    #    decay point is given: the weight contains neither the decay
    #    probability nor a position factor. The sphere still gives the
    #    generation density of the point, so the physical side lists the same
    #    distributions and only the final-state density differs.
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

    # 3. Generate and weight. The weights sum to 1 within the statistical
    #    spread: every N4 decays at its given point.
    injector = siren.Injector(
        detector=siren.detector.DetectorModel(), primary=heavy,
        attempts=ATTEMPTS, seed=SEED)
    trees = list(injector.generate())
    weighter = siren.Weighter(injector, physical_distributions=distributions)
    weights = weighter.weight_all(trees)
    print("%d events, sum of weights = %.4f" % (len(trees), weights.sum()))
    print("weights range from %.3e to %.3e" % (weights.min(), weights.max()))

    # 4. Save both objects in one file, read them back, and weight the first
    #    event again. The injector keeps the state of its random numbers, so
    #    a loaded injector continues where the saved one stopped.
    siren.save(ARCHIVE, {"injector": injector, "weighter": weighter}, overwrite=True)
    saved = siren.load(ARCHIVE)
    print("loaded injector has made %d attempts" % saved["injector"].progress.attempts)
    print("first event: weight %.6e, from the loaded weighter %.6e"
          % (weights[0], saved["weighter"](trees[0])))
    return trees, weights, saved


if __name__ == "__main__":
    main()
