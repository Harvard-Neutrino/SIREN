"""Elastic scattering with a forward-backward asymmetry, written in Python.

A muon neutrino of 1 GeV scatters elastically on a proton at rest. In the
centre-of-mass frame the direction of the outgoing neutrino follows
(1 + a cos(theta)) / (4 pi), where theta is the angle to the direction of the
incoming neutrino. The total cross section is an assumed number. SIREN has no
built-in model with this distribution, so the model is a Python class.

The neutrino crosses liquid hydrogen. The summed weight of interactions 10 to
12 m from the creation point is exp(-10/L) (1 - exp(-2/L)), for any asymmetry.
L is the interaction length, 1 / (proton number density * cross section).

Run: python authoring_cross_section.py
"""

import math
import tempfile
from pathlib import Path

import siren
from siren.math import FourMomentum, Vector3D

ASYMMETRY = 0.6           # a in (1 + a cos(theta)); |a| <= 1
CROSS_SECTION = 1e-38     # cm^2, assumed
ENERGY = 1.0              # GeV, neutrino along z
HYDROGEN_DENSITY = 0.071  # g/cm^3, liquid hydrogen
NEAR, FAR = 10.0, 12.0    # m, the sphere along the flight path
EVENTS = 100
SEED = 31


class AsymmetricScattering(siren.CrossSectionModel):
    primary = "NuMu"
    target = "PPlus"
    secondaries = ("NuMu", "PPlus")
    measure = siren.Measure.SolidAngleRest()
    cross_section_unit = "cm^2"
    differential_cross_section_unit = "cm^2 sr^-1"

    def total_cross_section(self, record):
        return CROSS_SECTION

    def differential_cross_section(self, record):
        # Cross section per solid angle of the outgoing neutrino in the
        # centre-of-mass frame.
        center_of_mass = self.center_of_mass(record)
        neutrino = FourMomentum.from_mass(
            record.secondary_masses[0], record.get_secondary_four_momentum(0).three_momentum())
        axis = center_of_mass.three_momentum().normalized()
        direction = neutrino.boost_to_rest(center_of_mass).three_momentum().normalized()
        cos_theta = Vector3D.scalar_product(axis, direction)
        return CROSS_SECTION * (1 + ASYMMETRY * cos_theta) / (4 * math.pi)

    def sample(self, record, random):
        # 1. Draw cos(theta) from (1 + a cos(theta)) / 2 by inverting its integral.
        u = random.Uniform(0, 1)
        a = ASYMMETRY
        cos_theta = (math.sqrt((1 - a) ** 2 + 4 * a * u) - 1) / a
        phi = random.Uniform(0, 2 * math.pi)

        # 2. The direction of the outgoing neutrino in the centre-of-mass
        #    frame, measured from the direction of the incoming neutrino.
        center_of_mass = self.center_of_mass(record)
        direction = center_of_mass.three_momentum().normalized()
        direction.deflect(cos_theta, phi)

        # 3. Elastic scattering keeps the size of the momentum in that frame:
        #    p = (s - M^2) / (2 sqrt(s)) for a massless neutrino on a proton.
        proton_mass = record.target_mass
        sqrt_s = center_of_mass.mass()
        rest_momentum = direction * ((sqrt_s**2 - proton_mass**2) / (2 * sqrt_s))
        neutrino = FourMomentum.from_mass(0.0, rest_momentum).boost_to_lab(center_of_mass)
        proton = FourMomentum.from_mass(
            proton_mass, rest_momentum * -1.0).boost_to_lab(center_of_mass)

        # 4. Write the two outgoing particles to the record.
        for secondary, momentum, mass in zip(
                record.get_secondary_particle_records(), (neutrino, proton), (0.0, proton_mass)):
            secondary.four_momentum = momentum.components()
            secondary.mass = mass

    @staticmethod
    def center_of_mass(record):
        """The neutrino and the proton at rest together, with mass sqrt(s)."""
        energy, px, py, pz = record.primary_momentum
        proton_mass = record.target_mass
        sqrt_s = math.sqrt(proton_mass**2 + 2 * energy * proton_mass)
        return FourMomentum.from_mass(sqrt_s, Vector3D(px, py, pz))


def hydrogen_detector():
    """A sphere of liquid hydrogen of radius 100 m around the origin."""
    detector = siren.detector.DetectorModel()
    materials = detector.Materials
    materials.AddMaterial("HYDROGEN", {1000010010: 1.0})   # H-1, mass fraction 1
    detector.Materials = materials
    sector = siren.detector.DetectorSector()
    sector.name = "hydrogen"
    sector.level = 0
    sector.material_id = materials.GetMaterialId("HYDROGEN")
    sector.geo = siren.geometry.Sphere(siren.geometry.Placement(Vector3D(0, 0, 0)), 100.0, 0.0)
    sector.density = siren.detector.ConstantDensityDistribution(HYDROGEN_DENSITY)
    detector.AddSector(sector)
    return detector


def main(events=EVENTS):
    """Generate and weight the interactions; return the summed weight."""
    # 1. The region of the interactions: a sphere of radius 1 m centered 11 m
    #    downstream.
    center = (NEAR + FAR) / 2
    volume = siren.geometry.Sphere(
        siren.geometry.Placement(Vector3D(0, 0, center)), (FAR - NEAR) / 2, 0.0)

    with tempfile.TemporaryDirectory() as directory:
        # 2. The source: one neutrino created at the origin with momentum along z.
        source = Path(directory) / "source.csv"
        source.write_text(f"E,px,py,pz,x0,y0,z0,m\n{ENERGY},0,0,{ENERGY},0,0,0,0\n")

        # 3. The neutrino vertex: the model, the source, and the region.
        primary = siren.Vertex(
            "NuMu",
            AsymmetricScattering(),
            distributions=[
                siren.distributions.PrimaryExternal(str(source)),
                siren.distributions.PrimaryBoundedVertex(volume, 100),
            ],
            expand=[],
        )

        # 4. Generate and weight.
        injector = siren.Injector(
            detector=hydrogen_detector(),
            primary=primary,
            events=events,
            seed=SEED,
        )
        trees = list(injector.generate(on_failure="raise", on_shortfall="raise"))
        weights = siren.Weighter(injector).weight_all(trees)

    # 5. The summed weight is the probability to interact between NEAR and FAR.
    probability = float(weights.sum())
    print("Interaction probability between %g and %g m: %.12g" % (NEAR, FAR, probability))
    return probability


if __name__ == "__main__":
    main()
