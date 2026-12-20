"""Heavy neutral leptons of the dipole portal in the upgraded ND280 detector.

Muon neutrinos of the T2K (near detector, neutrino mode) beam travel along +z.
A neutrino can scatter in the detector into a heavy neutral lepton N4 through
a transition magnetic moment, and the N4 decays into a light neutrino and a
photon. The cross sections and the decay come from DarkNews. The scattering
point is drawn along the beam, within a few decay lengths of the detector. The
script generates the events, weights them for the flux of the beam, writes
them to output/ND280UPGRD_Dipole.*, and stores the tables of the cross
sections for later runs. Energies are in GeV and lengths in meters.

Run: python DipolePortal_ND280UPGRD.py
"""

import os

import siren
from siren._util import SaveEvents

ATTEMPTS = 100_000
SEED = 1
EXPERIMENT = "ND280UPGRD"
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
MAX_ENERGY = 20                     # GeV, highest generated energy
RADIUS = 5.0                        # m, radius of the disk the beam aims at
ENDCAP = 9.0                        # m, length added in front of and behind the disk
DECAY_LENGTHS = 3                   # the path covers this many decay lengths of N4
MAX_DISTANCE = 240                  # m, longest path in front of the detector
OUTPUT = "output/ND280UPGRD_Dipole"


def main():
    # 1. The detector and the DarkNews model. The tables of the cross sections
    #    are kept below the DarkNewsTables resource folder, one folder per mass
    #    and moment, so that a later run reads them instead of computing them.
    detector = siren.load_detector(EXPERIMENT)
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

    # 2. The scattering point is drawn along the beam, over DECAY_LENGTHS decay
    #    lengths of the N4 in front of the detector, at most MAX_DISTANCE. The
    #    smallest total width of the heavy leptons gives the longest decay
    #    length. Only the targets of the cross sections count in the path.
    width = min(decay.HelicityStateWidth() for particle in decays for decay in decays[particle])
    decay_range = siren.distributions.DecayRangeFunction(
        DARKNEWS_MODEL["m4"], width, DECAY_LENGTHS, MAX_DISTANCE)
    targets = {target for xs in upscattering[numu] for target in xs.GetPossibleTargets()}
    position = siren.distributions.RangePositionDistribution(RADIUS, ENDCAP, decay_range, targets)

    # 3. The neutrino: the flux spectrum above the mass of N4, along +z.
    direction = siren.distributions.FixedDirection(siren.math.Vector3D(0, 0, 1))
    # The T2K loader writes the spectrum as a table of energy and flux, and
    # returns the path of that table.
    flux_file = siren.load_flux("T2K_NEAR", tag="PLUS_numu")
    generated_spectrum = siren.distributions.TabulatedFluxDistribution(
        DARKNEWS_MODEL["m4"], MAX_ENERGY, flux_file, False)
    primary = siren.Vertex(
        "NuMu",
        upscattering[numu],
        distributions=[siren.distributions.PrimaryMass(0), generated_spectrum, direction, position],
    )

    # 4. The heavy neutral lepton, and its antiparticle if the model makes
    #    one. Each decays inside the fiducial volume. A Vertex for N4 makes it
    #    continue; the photon and the light neutrino end.
    fiducial_volume = siren.utilities.get_fiducial_volume(EXPERIMENT)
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
    flux = siren.distributions.TabulatedFluxDistribution(flux_file, True)
    weighter = siren.Weighter(injector, physical_distributions=[flux, direction])

    # 7. Write the events and store the tables.
    os.makedirs(os.path.dirname(OUTPUT), exist_ok=True)
    SaveEvents(trees, weighter, output_filename=OUTPUT)
    siren.resources.processes.DarkNewsTables.SaveDarkNewsProcesses(
        table_dir, upscattering, upscattering_keys, decays, decay_keys)


if __name__ == "__main__":
    main()
