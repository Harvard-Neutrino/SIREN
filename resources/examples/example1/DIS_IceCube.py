"""Charged-current deep-inelastic scattering of muon neutrinos in IceCube.

Isotropic neutrinos from 1 TeV to 1 PeV interact in the ice; each event is
weighted for an E^-2 flux.
"""

import os

import siren
from siren._util import SaveEvents

ATTEMPTS = 100_000
SEED = 1
SPECTRAL_INDEX = 2             # E^-2, for generation and for the flux
ENERGY_RANGE = (1e3, 1e6)      # GeV
COLUMN_DEPTH_RADIUS = 600.0    # m, radius of the disk the neutrinos aim at
COLUMN_DEPTH_ENDCAP = 600.0    # m, length added in front of and behind the disk
OUTPUT = "output/IceCube"


def main():
    # 1. The detector and the CC cross section on an isoscalar nucleon, from splines.
    detector = siren.load_detector("IceCube")
    processes, _ = siren.load_processes(
        "CSMSDISSplines",
        primary_types=["NuMu"],
        target_types=["Nucleon"],
        isoscalar=True,
        process_types=["CC"],
    )
    numu = siren.particles.resolve("NuMu")

    # 2. Generation: the point is drawn in column depth; the muon range sets the path.
    primary = siren.Vertex(
        "NuMu",
        processes[numu],
        distributions=[
            siren.distributions.PrimaryMass(0),
            siren.distributions.PowerLaw(SPECTRAL_INDEX, *ENERGY_RANGE),
            siren.distributions.IsotropicDirection(),
            siren.distributions.ColumnDepth(
                COLUMN_DEPTH_RADIUS, COLUMN_DEPTH_ENDCAP,
                siren.distributions.LeptonDepthFunction()),
        ],
    )

    # 3. Generate. A failed attempt gives no event but counts in the weight.
    injector = siren.Injector(
        detector=detector, primary=primary, attempts=ATTEMPTS, seed=SEED)
    trees = list(injector.generate())
    print("%d events from %d attempts" % (len(trees), ATTEMPTS))

    # 4. Weight for the physical flux: E^-2 from all directions.
    weighter = siren.Weighter(
        injector,
        physical_distributions=[
            siren.distributions.PowerLaw(SPECTRAL_INDEX, *ENERGY_RANGE),
            siren.distributions.IsotropicDirection(),
        ],
    )

    # 5. Write the events and their weights.
    os.makedirs(os.path.dirname(OUTPUT), exist_ok=True)
    SaveEvents(trees, weighter, output_filename=OUTPUT)


if __name__ == "__main__":
    main()
