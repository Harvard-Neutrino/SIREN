"""Charm production by electron neutrinos in IceCube, with the decay of the D mesons.

An electron neutrino scatters on an oxygen or hydrogen nucleus in the ice
through charged- or neutral-current deep-inelastic scattering. The final
state holds the lepton, the hadronic shower and a charmed meson (D0, D+ or
Ds+ for a neutrino). Each D meson then loses energy in the ice and decays
into leptons and kaons or pions. The script generates 10000 attempts inside
the instrumented volume, weights them for an astrophysical E^-2.58 flux, and
writes the events with their weights to output/charm_example.*. Energies are
in GeV and lengths in meters.

The cross sections come from spline tables of charm production that are not
part of SIREN. Set SIREN_CHARM_SPLINE_DIR to the folder that holds the files
dsdxidy_nu-N-{cc,nc}-charm-<PDF>.fits and sigma_nu-N-{cc,nc}-charm-<PDF>.fits.

Run: SIREN_CHARM_SPLINE_DIR=/path/to/splines python DIS_IceCube_charm.py
"""

import math
import os

import siren
from siren._util import SaveEvents

ATTEMPTS = 10_000
SEED = 1
GENERATION_ENERGY = (1e2, 1e6)   # GeV, E^-1 for generation
FLUX_INDEX = 2.58                # astrophysical flux E^-2.58
FLUX_AT_100_TEV = 1.68e-18       # per GeV cm^2 s sr, at 1e5 GeV
OXYGEN_PDF = "EPPS21nlo_CT18Anlo_O16_central"     # nuclear parton densities
HYDROGEN_PDF = "HERAPDF20_NLO_EIG_central"        # proton parton densities
MINIMUM_Q2 = 1.0                 # GeV^2
NUCLEON_MASS = (0.938272 + 0.939565) / 2          # GeV, isoscalar
FIDUCIAL_SECTOR = "icecube"      # the instrumented volume
D_MESONS = ["D0", "DPlus", "DsPlus"]              # made by a neutrino
OUTPUT = "output/charm_example"


def charm_cross_section(splines, pdf, target, current):
    """Charm production on one target, for current "cc" or "nc"."""
    return siren.interactions.QuarkDISFromSpline(
        os.path.join(splines, "dsdxidy_nu-N-%s-charm-%s.fits" % (current, pdf)),
        os.path.join(splines, "sigma_nu-N-%s-charm-%s.fits" % (current, pdf)),
        1 if current == "cc" else 2,          # interaction type
        NUCLEON_MASS,
        MINIMUM_Q2,
        [siren.particles.resolve("NuE")],
        [siren.particles.resolve(target)],
        "m",                                  # the tables use meters
    )


def main():
    splines = os.environ.get("SIREN_CHARM_SPLINE_DIR")
    if not splines:
        raise SystemExit("Set SIREN_CHARM_SPLINE_DIR to the folder of the charm spline tables.")

    # 1. The detector and the charm cross sections on oxygen and on hydrogen.
    detector = siren.load_detector("IceCube")
    cross_sections = [
        charm_cross_section(splines, OXYGEN_PDF, "O16Nucleus", "cc"),
        charm_cross_section(splines, HYDROGEN_PDF, "HNucleus", "cc"),
        charm_cross_section(splines, OXYGEN_PDF, "O16Nucleus", "nc"),
        charm_cross_section(splines, HYDROGEN_PDF, "HNucleus", "nc"),
    ]

    # 2. The instrumented volume as a cylinder in detector coordinates. Its
    #    sector stores the shape in the coordinates of the geometry file.
    geo = next(s.geo for s in detector.Sectors if s.name == FIDUCIAL_SECTOR)
    position = detector.GeoPositionToDetPosition(
        siren.detector.GeometryPosition(geo.placement.Position))
    placement = siren.geometry.Placement(position.get(), geo.placement.Quaternion)
    volume = siren.geometry.Cylinder(placement, geo.Radius, geo.InnerRadius, geo.Z)

    # 3. The neutrino: E^-1 from all directions, interacting uniformly in the
    #    volume. Each D meson loses energy and decays where the physics puts
    #    it. A Vertex for each D meson makes it continue; the other daughters
    #    end.
    primary = siren.Vertex(
        "NuE",
        cross_sections,
        distributions=[
            siren.distributions.PrimaryMass(0),
            siren.distributions.PrimaryNeutrinoHelicityDistribution(),
            siren.distributions.PowerLaw(1, *GENERATION_ENERGY),
            siren.distributions.IsotropicDirection(),
            siren.distributions.CylinderVolumePositionDistribution(volume),
        ],
    )
    mesons = [
        siren.Vertex(
            meson,
            [siren.interactions.DMesonELoss(),
             siren.interactions.CharmMesonDecay(primary_type=siren.particles.resolve(meson))],
            distributions=[siren.distributions.SecondaryPhysicalVertex()],
        )
        for meson in D_MESONS
    ]

    # 4. Generate. A failed attempt gives no event but counts in the weight.
    injector = siren.Injector(
        detector=detector, primary=primary, secondaries=mesons,
        attempts=ATTEMPTS, seed=SEED)
    trees = list(injector.generate())
    print("%d events from %d attempts" % (len(trees), ATTEMPTS))

    # 5. Weight for the astrophysical flux, normalized at 100 TeV. The factor
    #    1e4 converts cm^-2 to m^-2, and 4 pi integrates over the directions.
    spectrum = siren.distributions.PowerLaw(FLUX_INDEX, *GENERATION_ENERGY)
    spectrum.SetNormalizationAtEnergy(FLUX_AT_100_TEV * 1e4 * 4 * math.pi, 1e5)
    weighter = siren.Weighter(
        injector,
        physical_distributions=[
            siren.distributions.PrimaryMass(0),
            siren.distributions.PrimaryNeutrinoHelicityDistribution(),
            spectrum,
            siren.distributions.IsotropicDirection(),
        ],
    )

    # 6. Write the events and their weights.
    os.makedirs(os.path.dirname(OUTPUT), exist_ok=True)
    SaveEvents(trees, weighter, fid_vol=siren.utilities.get_fiducial_volume("IceCube"),
               output_filename=OUTPUT)


if __name__ == "__main__":
    main()
