"""Charged-current scattering of electron neutrinos on argon in the CCM detector.

Electron neutrinos from muon decay at rest (Michel spectrum) leave a tungsten
target of the Lujan source and scatter on argon-40 through MARLEY, which SIREN
must be built with.
"""

import math
import os

import siren
from siren._util import SaveEvents

ATTEMPTS = 10_000
SEED = 1
TARGET = "upper"                       # "upper" or "lower" tungsten target
TARGET_CENTER = {"upper": (0, 0, 0.1375), "lower": (0, 0, -0.241)}   # m, site frame
TARGET_LENGTH = {"upper": 0.091, "lower": 0.298}                     # m, along z
TARGET_RADIUS = 0.05                   # m
DETECTOR_CENTER = (23, 0, -0.65)       # m, site frame
CONE_HALF_ANGLE = math.asin(1.21 / 23.0)   # rad, covers the detector
MAX_DISTANCE = 25                      # m, longest path from the target
OUTPUT = "output/CCM_MARLEY"


def main():
    # 1. The detector and the MARLEY cross section.
    detector = siren.load_detector("CCM")
    nue = siren.particles.resolve("NuE")
    processes, _ = siren.load_processes(
        "MarleyCrossSection", primary_types=[nue], process_types=["CC"])

    # 2. The neutrino: created uniformly in the target, interacting on the way to
    #    the fiducial volume. Positions are from the detector center.
    target = siren.math.Vector3D(*TARGET_CENTER[TARGET])
    center = siren.math.Vector3D(*DETECTOR_CENTER)
    axis = center - target
    axis.normalize()
    target_volume = siren.geometry.Cylinder(
        siren.geometry.Placement(target - center), TARGET_RADIUS, 0.0, TARGET_LENGTH[TARGET])
    energy = siren.distributions.PiDARNuEDistribution()
    primary = siren.Vertex(
        "NuE",
        processes[nue],
        distributions=[
            siren.distributions.PrimaryMass(0),
            energy,
            siren.distributions.Cone(axis, CONE_HALF_ANGLE),
            siren.distributions.FixedTargetPositionDistribution(
                target_volume, siren.utilities.get_fiducial_volume("CCM"), MAX_DISTANCE),
        ],
    )

    # 3. Generate. A failed attempt gives no event but counts in the weight.
    injector = siren.Injector(
        detector=detector, primary=primary, attempts=ATTEMPTS, seed=SEED)
    trees = list(injector.generate())
    print("%d events from %d attempts" % (len(trees), ATTEMPTS))

    # 4. Weight for the physical flux: the same spectrum, in all directions.
    weighter = siren.Weighter(
        injector,
        physical_distributions=[energy, siren.distributions.IsotropicDirection()],
    )

    # 5. Write the events and their weights.
    os.makedirs(os.path.dirname(OUTPUT), exist_ok=True)
    SaveEvents(trees, weighter, output_filename=OUTPUT)


if __name__ == "__main__":
    main()
