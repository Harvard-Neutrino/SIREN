"""Charged-current deep-inelastic scattering of muon neutrinos in the DUNE far detector.

The detector is the first far-detector module, with horizontal drift (HD). The
neutrinos arrive from all directions with energies from 1 TeV to 1 PeV. The
script generates their interactions, weights each event for an E^-1 flux, and
writes the events with their weights to output/DUNE.*. Energies are in GeV and
lengths in meters.

Run: python DIS_DUNE.py
"""

import os

import siren
from siren._util import SaveEvents

ATTEMPTS = 100_000
SEED = 1
SPECTRAL_INDEX = 1             # E^-1, for generation and for the flux
ENERGY_RANGE = (1e3, 1e6)      # GeV
COLUMN_DEPTH_RADIUS = 60.0     # m, radius of the disk the neutrinos aim at
COLUMN_DEPTH_ENDCAP = 60.0     # m, length added in front of and behind the disk
MODULE = "HD"                  # "HD", "VD" or "both"
OUTPUT = "output/DUNE"


def main():
    # 1. The detector and the cross sections, read from spline tables of the
    #    charged-current cross section on an isoscalar nucleon.
    detector = siren.load_detector("DUNEFD", detector=MODULE)
    processes, _ = siren.load_processes(
        "CSMSDISSplines",
        primary_types=["NuMu"],
        target_types=["Nucleon"],
        isoscalar=True,
        process_types=["CC"],
    )
    numu = siren.particles.resolve("NuMu")

    # 2. How the interactions are generated. The interaction point is drawn
    #    along the path in units of column depth. The muon range sets the
    #    length of the path in front of the detector.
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

    # 4. Weight for the physical flux: E^-1 from all directions.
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
