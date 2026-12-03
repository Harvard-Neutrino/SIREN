"""An elastic scatter must use the same nuclear mass before and after the collision."""
import numpy as np
import pytest
import siren

from simulation_fixtures import offline_detector


class ElasticArgon(siren.CrossSectionModel):
    primary = 'NuMu'
    target = 'Ar40Nucleus'
    finals = ('N5', 'Ar40Nucleus')
    measure = siren.Measure.MandelstamQ2()
    nuclear_mass = 37.21554066538719

    def KinematicTargetMass(self, record):
        return self.nuclear_mass

    def SecondaryMasses(self, secondary_types):
        return [.13, self.nuclear_mass]

    def sample(self, record, random):
        raise AssertionError("The explicit phase-space channel samples the final state")

    def total_xs(self, record):
        return 1.e-36

    def differential_xs(self, record):
        return 1.e-36 if record.secondary_momenta[0][0] <= record.primary_momentum[0] else 0.


def test_directed_generation_uses_the_physical_recoil_mass():
    model = ElasticArgon()
    detector = offline_detector('CCM')
    target = model.GetPossibleSignatures()[0].target_type
    assert detector.GetTargetMass(target) > model.nuclear_mass + .009
    box = siren.geometry.Box(widths=[4., 4., 5.], center=[0., 0., 30.])
    proposal = siren.channels.scatter_toward(
        box, daughter=0, q2_mode=siren.injection.ScatteringQ2Mode.Propagator,
        mediator_mass=.02)
    dist = siren.dist
    origin = siren.math.Vector3D(0, 0, 0)
    vertex = siren.Vertex('NuMu', model, kinematics=proposal, distributions=[
        dist.PrimaryMass(0.), dist.Monoenergetic(2.),
        dist.PrimaryNeutrinoHelicityDistribution(),
        dist.FixedDirection(siren.math.Vector3D(0, 0, 1)), dist.PointSource(origin, .25)])
    run = siren.Simulation(events=20, seed=53, detector=detector, primary=vertex)
    result = run.run(on_failure='raise', on_shortfall='raise')
    assert np.all(np.asarray(result.weights) > 0.)
    for tree in result.events:
        r = tree.tree[0].record
        assert r.target_mass == r.secondary_masses[1] == model.nuclear_mass
        transfer = np.array(r.primary_momentum) - np.array(r.secondary_momenta[0])
        invariant = transfer[1:] @ transfer[1:] - transfer[0]**2
        assert 2 * model.nuclear_mass * transfer[0] == pytest.approx(invariant, abs=2.e-12)
