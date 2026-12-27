"""Heavy neutral leptons of the dipole portal in the CCM detector.

Muon neutrinos of 29.65 MeV from pion decay at rest scatter into N4 through a
transition magnetic moment (DarkNews); N4 decays into a neutrino and a photon.
"""

import math
import os

import siren
from siren._util import SaveEvents

ATTEMPTS = 20_000
SEED = 1
DARKNEWS_MODEL = {
    "m4": 0.0235,             # GeV, mass of N4
    "mu_tr_mu4": 6e-7,        # GeV^-1, transition magnetic moment
    "UD4": 0,
    "Umu4": 0,
    "epsilon": 0.0,
    "gD": 0.0,
    "decay_product": "photon",
    "noHC": True,
    "HNLtype": "dirac",
}
NEUTRINO_ENERGY = 0.02965             # GeV, muon neutrino from pion decay at rest
TARGET = (0, 0, -0.241)               # m, lower tungsten target, site frame
DETECTOR_CENTER = (23, 0, -0.65)      # m, site frame
CONE_HALF_ANGLE = math.atan(5 / 23.0)  # rad, covers the detector
MAX_DISTANCE = 25                     # m, longest path from the target
OUTPUT = "output/CCM_Dipole"


def main():
    # 1. The detector and the DarkNews model; its tables are kept for later runs.
    detector = siren.load_detector("CCM")
    table_name = "DarkNewsTables-v%s/Dipole_M%2.2e_mu%2.2e" % (
        siren.darknews_version(), DARKNEWS_MODEL["m4"], DARKNEWS_MODEL["mu_tr_mu4"])
    table_dir = os.path.join(
        siren.utilities.get_processes_model_path("DarkNewsTables"), table_name)
    os.makedirs(table_dir, exist_ok=True)
    numu = siren.particles.resolve("NuMu")
    upscattering, decays, upscattering_keys, decay_keys = siren.load_processes(
        "DarkNewsTables",
        primary_type=numu,
        detector_model=detector,
        table_name=table_name,
        **DARKNEWS_MODEL,
    )

    # 2. The neutrino: an isotropic flux, generated in a cone toward the detector,
    #    scattering along the ray from the target. Positions are from the detector center.
    target = siren.math.Vector3D(*TARGET)
    center = siren.math.Vector3D(*DETECTOR_CENTER)
    axis = center - target
    axis.normalize()
    energy = siren.distributions.Monoenergetic(NEUTRINO_ENERGY)
    primary = siren.Vertex(
        "NuMu",
        upscattering[numu],
        distributions=[
            siren.distributions.PrimaryMass(0),
            energy,
            siren.distributions.Cone(axis, CONE_HALF_ANGLE),
            siren.distributions.PointSourcePositionDistribution(target - center, MAX_DISTANCE),
        ],
    )

    # 3. N4, and its antiparticle if the model makes one, decays in the fiducial volume.
    fiducial_volume = siren.utilities.get_fiducial_volume("CCM")
    heavy = [
        siren.Vertex(
            particle,
            decays[particle],
            distributions=[
                siren.distributions.SecondaryBoundedVertex(fiducial_volume, MAX_DISTANCE)],
        )
        for particle in decays
    ]

    # 4. Generate. A failed attempt counts in the weight; most miss the fiducial volume.
    injector = siren.Injector(
        detector=detector, primary=primary, secondaries=heavy,
        attempts=ATTEMPTS, seed=SEED)
    trees = list(injector.generate())
    print("%d events from %d attempts" % (len(trees), ATTEMPTS))

    # 5. Weight for the physical flux: the same energy, in all directions.
    weighter = siren.Weighter(
        injector,
        physical_distributions=[energy, siren.distributions.IsotropicDirection()],
    )

    # 6. Write the events, also as HepMC3 (NuHepMC), and store the tables.
    os.makedirs(os.path.dirname(OUTPUT), exist_ok=True)
    SaveEvents(trees, weighter, fid_vol=fiducial_volume, output_filename=OUTPUT,
               save_hepmc3=True)
    siren.resources.processes.DarkNewsTables.SaveDarkNewsProcesses(
        table_dir, upscattering, upscattering_keys, decays, decay_keys)


if __name__ == "__main__":
    main()
