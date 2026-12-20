"""Charged-current deep-inelastic scattering of muon neutrinos in ATLAS.

The neutrinos come from below, along +z, with the spectrum of the high-energy
supernova flux of the ATLAS study (resource "HE_SN"), from 100 GeV to 1 PeV.
The interaction point is drawn uniformly inside the tile calorimeter. The
script weights each event for the same spectrum and writes the events with their
weights to output/ATLAS.*. Energies are in GeV and lengths in meters.

Run: python DIS_ATLAS.py
"""

import os

import siren
from siren._util import SaveEvents

ATTEMPTS = 100_000
SEED = 99
ENERGY_RANGE = (100, 1e6)        # GeV
DIRECTION = (0, 0, 1)            # upward
FIDUCIAL_SECTOR = "tilecal"      # the tile calorimeter
OUTPUT = "output/ATLAS"


def main():
    # 1. The detector and the cross sections, read from spline tables of the
    #    charged-current cross section on an isoscalar nucleon.
    detector = siren.load_detector("ATLAS")
    processes, _ = siren.load_processes(
        "CSMSDISSplines",
        primary_types=["NuMu"],
        target_types=["Nucleon"],
        isoscalar=True,
        process_types=["CC"],
    )
    numu = siren.particles.resolve("NuMu")

    # 2. The tile calorimeter as a cylinder in detector coordinates. Its
    #    sector stores the shape in the coordinates of the geometry file.
    geo = next(s.geo for s in detector.Sectors if s.name == FIDUCIAL_SECTOR)
    position = detector.GeoPositionToDetPosition(
        siren.detector.GeometryPosition(geo.placement.Position))
    placement = siren.geometry.Placement(position.get(), geo.placement.Quaternion)
    calorimeter = siren.geometry.Cylinder(placement, geo.Radius, geo.InnerRadius, geo.Z)

    # 3. How the interactions are generated: the flux spectrum, one direction,
    #    and a point uniform in the volume of the calorimeter.
    direction = siren.math.Vector3D(*DIRECTION)
    direction.normalize()
    primary = siren.Vertex(
        "NuMu",
        processes[numu],
        distributions=[
            siren.distributions.PrimaryMass(0),
            siren.load_flux("HE_SN", tag="numu", min_energy=ENERGY_RANGE[0],
                            max_energy=ENERGY_RANGE[1]),
            siren.distributions.FixedDirection(direction),
            siren.distributions.CylinderVolumePositionDistribution(calorimeter),
        ],
    )

    # 4. Generate. A failed attempt gives no event but counts in the weight.
    injector = siren.Injector(
        detector=detector, primary=primary, attempts=ATTEMPTS, seed=SEED)
    trees = list(injector.generate())
    print("%d events from %d attempts" % (len(trees), ATTEMPTS))

    # 5. Weight for the flux spectrum, in the same direction. The spectrum is
    #    normalized to one, so a summed weight is a number of interactions per
    #    neutrino of the flux, not a number of events.
    weighter = siren.Weighter(
        injector,
        physical_distributions=[
            siren.load_flux("HE_SN", tag="numu", min_energy=ENERGY_RANGE[0],
                            max_energy=ENERGY_RANGE[1], physically_normalized=False),
            siren.distributions.FixedDirection(direction),
        ],
    )

    # 6. Write the events and their weights.
    os.makedirs(os.path.dirname(OUTPUT), exist_ok=True)
    SaveEvents(trees, weighter, output_filename=OUTPUT)


if __name__ == "__main__":
    main()
