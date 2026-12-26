"""Heavy neutral leptons of the dipole portal in the MiniBooNE detector.

Booster Neutrino Beam muon neutrinos scatter into N4 through a transition
magnetic moment (DarkNews), and N4 decays into a neutrino and a photon. The
detector is the simple MiniBooNE tank of the SBN site model. The first run
calculates tables for about 50 nuclei, which takes several minutes.
"""

import os

import siren
from siren._util import SaveEvents

ATTEMPTS = 100_000
SEED = 1
FIDUCIAL_RADIUS = 5.0               # m, sphere around the center of the tank
DARKNEWS_MODEL = {
    "m4": 0.47,               # GeV, mass of N4
    "mu_tr_mu4": 2.5e-6,      # GeV^-1, transition magnetic moment
    "UD4": 0,
    "Umu4": 0,
    "epsilon": 0.0,
    "gD": 0.0,
    "decay_product": "photon",
    "noHC": True,
    "HNLtype": "dirac",
}
MAX_ENERGY = 10                     # GeV, highest generated energy
RADIUS = 6.2                        # m, radius of the disk the beam aims at
ENDCAP = 6.2                        # m, length added in front of and behind the disk
DECAY_LENGTHS = 3                   # the path covers this many decay lengths of N4
MAX_DISTANCE = 541                  # m, longest path in front of the detector
OUTPUT = "output/MiniBooNE_Dipole"


def main():
    # 1. The detector and the DarkNews model; its tables are kept for later runs.
    detector = siren.load_detector("SBN", detector="MiniBooNE")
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

    # 2. The scattering point: along the beam, over DECAY_LENGTHS of the longest
    #    N4 decay length, at most MAX_DISTANCE before the detector.
    width = min(decay.HelicityStateWidth() for particle in decays for decay in decays[particle])
    decay_range = siren.distributions.DecayRangeFunction(
        DARKNEWS_MODEL["m4"], width, DECAY_LENGTHS, MAX_DISTANCE)
    targets = {target for xs in upscattering[numu] for target in xs.GetPossibleTargets()}
    position = siren.distributions.RangePositionDistribution(RADIUS, ENDCAP, decay_range, targets)

    # 3. The neutrino: the flux spectrum above the mass of N4, along +z.
    direction = siren.distributions.FixedDirection(siren.math.Vector3D(0, 0, 1))
    generated_spectrum = siren.load_flux(
        "BNB", tag="FHC_numu", min_energy=DARKNEWS_MODEL["m4"], max_energy=MAX_ENERGY,
        physically_normalized=False)
    primary = siren.Vertex(
        "NuMu",
        upscattering[numu],
        distributions=[siren.distributions.PrimaryMass(0), generated_spectrum, direction, position],
    )

    # 4. N4, and its antiparticle if the model makes one, decays in the fiducial volume.
    fiducial_volume = siren.geometry.Sphere(siren.geometry.Placement(), FIDUCIAL_RADIUS, 0.0)
    heavy = [
        siren.Vertex(
            particle,
            decays[particle],
            distributions=[siren.distributions.SecondaryBoundedVertex(fiducial_volume)],
        )
        for particle in decays
    ]

    # 5. Generate. A failed attempt gives no event but counts in the weight.
    injector = siren.Injector(
        detector=detector, primary=primary, secondaries=heavy,
        attempts=ATTEMPTS, seed=SEED)
    trees = list(injector.generate())
    print("%d events from %d attempts" % (len(trees), ATTEMPTS))

    # 6. Weight for the flux of the beam, with its physical normalization.
    flux = siren.load_flux("BNB", tag="FHC_numu", physically_normalized=True)
    weighter = siren.Weighter(injector, physical_distributions=[flux, direction])

    # 7. Write the events and store the tables.
    os.makedirs(os.path.dirname(OUTPUT), exist_ok=True)
    SaveEvents(trees, weighter, fid_vol=fiducial_volume, output_filename=OUTPUT)
    siren.resources.processes.DarkNewsTables.SaveDarkNewsProcesses(
        table_dir, upscattering, upscattering_keys, decays, decay_keys)


if __name__ == "__main__":
    main()
