"""A two-body decay with a forward-backward asymmetry, written in Python.

A heavy neutral lepton N4 of mass 1 GeV decays to a neutrino and a photon. In
the rest frame of N4 the photon direction follows (1 + a cos(theta)) / (4 pi),
where theta is the angle to the flight direction of N4. SIREN has no built-in
model with this distribution, so the model is a Python class.

The script generates decays in a sphere 10 to 12 m from the creation point and
compares the summed weight with the analytic decay probability.

Run: python authoring_vertex.py
"""

import math
import tempfile
from pathlib import Path

import siren
from siren.math import FourMomentum, Vector3D

ASYMMETRY = 0.6           # a in (1 + a cos(theta)); |a| <= 1
MASS = 1.0                # GeV
MOMENTUM = 3.0            # GeV, along z
DECAY_LENGTH = 10.0       # m, in the laboratory frame
HBAR_C = 1.973e-16        # GeV m
NEAR, FAR = 10.0, 12.0    # m, the sphere along the flight path
EVENTS = 100
SEED = 31


class AsymmetricDecay(siren.DecayModel):
    primary = "N4"
    secondaries = ("Gamma", "NuLight")
    measure = siren.Measure.SolidAngleRest()

    def partial_width(self):
        # Width in GeV for the decay length above: Gamma = hbar c beta gamma / L.
        return HBAR_C * (MOMENTUM / MASS) / DECAY_LENGTH

    def differential_width(self, record):
        # Width per solid angle of the photon in the rest frame of N4.
        parent = FourMomentum.from_mass(
            record.primary_mass, record.get_primary_momentum().momentum())
        photon = FourMomentum.from_mass(
            record.secondary_masses[0], record.get_secondary_momentum(0).momentum())
        axis = parent.momentum().normalized()
        direction = photon.boost_to_rest(parent).momentum().normalized()
        cos_theta = Vector3D.scalar_product(axis, direction)
        return self.partial_width() * (1 + ASYMMETRY * cos_theta) / (4 * math.pi)

    def sample(self, record, random):
        # 1. Draw cos(theta) from (1 + a cos(theta)) / 2 by inverting its integral.
        u = random.Uniform(0, 1)
        a = ASYMMETRY
        cos_theta = (math.sqrt((1 - a) ** 2 + 4 * a * u) - 1) / a
        phi = random.Uniform(0, 2 * math.pi)

        # 2. The photon direction in the rest frame, measured from the flight axis.
        parent = FourMomentum.from_mass(
            record.primary_mass, Vector3D(*record.primary_momentum[1:]))
        direction = parent.momentum().normalized()
        direction.deflect(cos_theta, phi)

        # 3. Both daughters are massless, so each carries half of the parent mass.
        rest_momentum = direction * (record.primary_mass / 2)
        photon = FourMomentum.from_mass(0.0, rest_momentum).boost_to_lab(parent)
        neutrino = FourMomentum.from_mass(0.0, rest_momentum * -1.0).boost_to_lab(parent)

        # 4. Write the two daughters to the record.
        for secondary, momentum in zip(
                record.get_secondary_particle_records(), (photon, neutrino)):
            secondary.four_momentum = momentum.components()
            secondary.mass = 0.0


def run(events=EVENTS):
    # 1. The decay region: a sphere of radius 1 m centered 11 m downstream.
    center = (NEAR + FAR) / 2
    volume = siren.geometry.Sphere(
        siren.geometry.Placement(Vector3D(0, 0, center)), (FAR - NEAR) / 2, 0.0)

    with tempfile.TemporaryDirectory() as directory:
        # 2. The source: one N4 created at the origin with momentum along z.
        energy = math.hypot(MASS, MOMENTUM)
        source = Path(directory) / "source.csv"
        source.write_text(
            f"E,px,py,pz,x0,y0,z0,m\n{energy},0,0,{MOMENTUM},0,0,0,{MASS}\n")

        # 3. The N4 vertex: the decay model, the source, and the decay region.
        primary = siren.Vertex(
            "N4",
            AsymmetricDecay(),
            distributions=[
                siren.distributions.PrimaryExternal(str(source)),
                siren.distributions.PrimaryBoundedVertex(volume, 100),
            ],
            expand=[],
        )

        # 4. Generate and weight.
        generator = siren.injection.Injector(
            detector=siren.detector.DetectorModel(),
            primary=primary,
            events=events,
            seed=SEED,
        )
        trees = list(generator.generate(on_failure="raise", on_shortfall="raise"))
        weights = siren.injection.Weighter(generator).weight_all(trees)

    # 5. The summed weight is the probability to survive to the sphere and to
    # decay inside it. It does not depend on the asymmetry.
    probability = float(weights.sum())
    expected = math.exp(-NEAR / DECAY_LENGTH) * -math.expm1(-(FAR - NEAR) / DECAY_LENGTH)
    assert math.isclose(probability, expected, rel_tol=2e-12)
    return probability


if __name__ == "__main__":
    print(f"Decay probability between {NEAR:g} and {FAR:g} m: {run():.12g}")
