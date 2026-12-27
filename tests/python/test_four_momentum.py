"""siren.math.FourMomentum: boosts against a decimal reference, records, and pickles."""
from decimal import Decimal, localcontext
import math
import pickle
import struct
import sys

import pytest

import siren
from siren import dataclasses as dc
from siren.math import FourMomentum as P4, Vector3D


def decimal_boost(mass, momentum, frame_mass, frame_momentum, negative=False):
    with localcontext() as ctx:
        ctx.prec = 100
        m, fm = Decimal(mass), Decimal(frame_mass)
        p, fp = [Decimal(x) for x in momentum], [Decimal(x) for x in frame_momentum]
        energy = (m*m + sum(x*x for x in p)).sqrt()
        if negative:
            energy = -energy
        norm = sum(x*x for x in fp).sqrt()
        if norm == 0:
            return [float(energy), *momentum]
        gamma = (fm*fm + norm*norm).sqrt() / fm
        bg = norm / fm
        axis = [x / norm for x in fp]
        parallel = sum(x*y for x, y in zip(p, axis))
        return [float(gamma*energy + bg*parallel),
                *(float(x + n*((gamma-1)*parallel + bg*energy)) for x, n in zip(p, axis))]


@pytest.mark.parametrize('frame_scale', [0., 1., 1e3, 1e9])
@pytest.mark.parametrize('mass,momentum', [(0., [3., 4., 0.]), (0.001, [0., 0., 0.]), (0.4, [-0.3, 0.2, -0.7])])
@pytest.mark.parametrize('negative', [False, True])
def test_known_mass_boost_against_decimal(frame_scale, mass, momentum, negative):
    fp = [3*frame_scale, -4*frame_scale, 12*frame_scale]
    particle = P4.from_mass(mass, Vector3D(*momentum), negative)
    frame = P4.from_mass(2., Vector3D(*fp))
    result = particle.boost_to_lab(frame)
    reference = decimal_boost(mass, momentum, 2., fp, negative)
    gamma = math.hypot(2., *fp) / 2.
    # Absolute component conditioning, independent of a possibly tiny result.
    bound = 32*sys.float_info.epsilon*gamma*(abs(particle.energy()) + math.hypot(*momentum))
    assert result.components() == pytest.approx(reference, rel=0, abs=bound)
    assert result.mass() == mass
    assert result.has_known_mass()
    # A pickle keeps the mass and the three-momentum. The energy is computed
    # again from them, so it can differ from the boosted one in the last bits.
    restored = pickle.loads(pickle.dumps(result))
    assert restored.components()[1:] == result.components()[1:]
    assert restored.energy() == P4.from_mass(mass, result.three_momentum(), negative).energy()
    assert restored.energy() == pytest.approx(result.energy(), rel=4*sys.float_info.epsilon, abs=0)
    assert restored.mass() == mass
    assert restored.has_known_mass()
    if frame_scale <= 1e3:
        back = result.boost_to_rest(frame)
        assert back.components() == pytest.approx(particle.components(), rel=0, abs=8*gamma*bound)
        assert back.mass() == mass


@pytest.mark.parametrize('negative', [False, True])
def test_pickle_keeps_small_known_mass_and_raw_components(negative):
    physical = P4.from_mass(1e-3, Vector3D(0, 0, 1e9), negative)
    loaded = pickle.loads(pickle.dumps(physical))
    assert loaded.components() == physical.components()
    assert loaded.mass() == 1e-3
    assert loaded.has_known_mass()
    assert physical.mass_squared() == 0.
    raw = P4.from_components(physical.components())
    raw_loaded = pickle.loads(pickle.dumps(raw))
    assert raw_loaded.components() == raw.components()
    assert raw_loaded.mass() == 0.
    assert not raw_loaded.has_known_mass()
    for components in ([1., 2., 3., 4.], [-0., 0., -0., 0.], [math.nan, math.inf, -math.inf, 0.]):
        raw = P4.from_components(components)
        loaded = pickle.loads(pickle.dumps(raw))
        assert struct.pack('4d', *loaded.components()) == struct.pack('4d', *components)


@pytest.mark.parametrize(("momentum", "mass"), [
    ([0., 0., 0.], -1.),
    ([0., 0., 0.], math.nan),
    ([0., 0., 0.], math.inf),
    ([math.inf, 0., 0.], 1.),
    ([1e308, 1e308, 0.], 1.),
])
def test_known_mass_pickle_state_is_checked_like_from_mass(momentum, mass):
    value = P4.__new__(P4)
    with pytest.raises(ValueError):
        value.__setstate__(([1., *momentum], mass))


def test_record_setters_copy_and_record_pickle_keeps_the_arrays():
    r = siren.dataclasses.InteractionRecord()
    r.primary_mass = 9.
    r.primary_momentum = [1., 2., 3., 4.]
    r.secondary_momenta = [[-2., 0., 0., 0.]]
    raw = r.get_primary_four_momentum()
    assert raw.mass_squared() == -28.
    doubled = raw + raw
    assert r.primary_momentum == [1., 2., 3., 4.]
    r.set_primary_four_momentum(doubled)
    assert r.primary_momentum == [2., 4., 6., 8.]
    assert r.primary_mass == 9.
    r.set_secondary_four_momentum(0, r.get_secondary_four_momentum(0) + r.get_secondary_four_momentum(0))
    assert r.secondary_momenta == [[-4., 0., 0., 0.]]
    for index in (-1, 1, 2**100):
        with pytest.raises(IndexError):
            r.get_secondary_four_momentum(index)
        with pytest.raises(IndexError):
            r.set_secondary_four_momentum(index, raw)
    for index in (0.5, "0"):
        with pytest.raises(TypeError):
            r.get_secondary_four_momentum(index)
        with pytest.raises(TypeError):
            r.set_secondary_four_momentum(index, raw)
    assert r.secondary_momenta == [[-4., 0., 0., 0.]]
    loaded = pickle.loads(pickle.dumps(r))
    assert loaded.primary_momentum == r.primary_momentum
    assert loaded.primary_mass == 9.
    assert loaded.get_primary_four_momentum().mass_squared() == -112.
    assert not loaded.get_primary_four_momentum().has_known_mass()


@pytest.mark.parametrize('components', [[1., 2., 0., 0.], [math.nan, 0., 0., 0.], [math.inf, 0., 0., 0.]])
def test_raw_nonparticle_operations_fail_deliberately(components):
    raw = P4.from_components(components)
    rest = P4.from_mass(2., Vector3D(0., 0., 0.))
    with pytest.raises(ValueError):
        raw.mass()
    with pytest.raises(ValueError):
        raw.boost_to_lab(rest)
    with pytest.raises(ValueError):
        raw.boost_to_rest(rest)
    with pytest.raises(ValueError):
        rest.boost_to_lab(raw)
    with pytest.raises(ValueError):
        P4.invariant_mass(raw, rest)


def test_rk_exports_remain_available():
    rk = siren.utilities.rk
    v = rk.geom3.Vector3(0., 0., 3.)
    p = rk.P4(v, 2.)
    assert p.m() == 2.
    assert p.e() == pytest.approx(math.sqrt(13.))
    assert rk.invMass(p, p) == pytest.approx(4.)


def test_raw_mass_residue_cannot_be_promoted_by_a_boost():
    raw = P4.from_components([1.0000001192092896, 0., 0., 1.])
    frame = P4.from_mass(0.135, Vector3D(0., 0., 100.))
    assert raw.mass() > 0.
    assert not raw.has_known_mass()
    for operation in (raw.boost_to_lab, raw.boost_to_rest):
        with pytest.raises(ValueError, match="explicitly known"):
            operation(frame)
    particle = P4.from_mass(0., raw.three_momentum())
    with pytest.raises(ValueError, match="explicitly known"):
        particle.boost_to_lab(P4.from_components(frame.components()))
    assert particle.boost_to_lab(frame).mass() == 0.


def test_the_sampling_record_has_the_names_of_the_interaction_record():
    def names(cls):
        return {name for name in dir(cls) if not name.startswith("_")}

    interaction, sampling = dc.InteractionRecord, dc.CrossSectionDistributionRecord
    # The primary is read only while a final state is sampled.
    assert names(interaction) - names(sampling) == {"set_primary_four_momentum"}
    assert names(sampling) - names(interaction) == {
        "record", "finalize", "secondary_particle_records",
        "get_secondary_particle_record", "get_secondary_particle_records"}


def test_the_sampling_record_reads_and_writes_like_the_interaction_record():
    r = dc.InteractionRecord()
    r.signature.primary_type = dc.ParticleType.N4
    r.signature.target_type = dc.ParticleType.Decay
    r.signature.secondary_types = [dc.ParticleType.Gamma, dc.ParticleType.NuLight]
    r.primary_mass = 1.0
    r.primary_momentum = [5.0, 0.0, 3.0, 4.0]
    r.primary_initial_time = 7.0
    r.interaction_time = 9.0
    sampling = dc.CrossSectionDistributionRecord(r)
    for name in ("signature", "primary_type", "target_type", "primary_mass", "primary_momentum",
                 "primary_initial_time", "interaction_time"):
        assert getattr(sampling, name) == getattr(r, name)
    assert (sampling.get_primary_four_momentum().components()
            == r.get_primary_four_momentum().components())
    with pytest.raises(AttributeError):
        sampling.primary_mass = 2.0

    # A known mass is stored with the four-momentum, unless a mass was set before.
    photon = P4.from_mass(0.0, Vector3D(0.1, 0.2, 0.3))
    heavy = P4.from_mass(0.5, Vector3D(0.0, 0.0, 1.0))
    sampling.set_secondary_four_momentum(0, photon)
    sampling.get_secondary_particle_record(1).mass = 0.25
    sampling.set_secondary_four_momentum(1, heavy)
    assert sampling.secondary_masses == [0.0, 0.25]
    assert sampling.get_secondary_four_momentum(0).components() == photon.components()
    assert sampling.secondary_times == [9.0, 9.0]
    for index in (-1, 2):
        with pytest.raises(IndexError):
            sampling.get_secondary_four_momentum(index)
        with pytest.raises(IndexError):
            sampling.set_secondary_four_momentum(index, photon)

    # The lists are written to the record of the interaction.
    sampling.secondary_masses = [0.0, 0.5]
    sampling.secondary_helicities = [1.0, -1.0]
    with pytest.raises(ValueError, match="each of the 2 secondaries"):
        sampling.secondary_momenta = [[1.0, 0.0, 0.0, 1.0]]
    final = dc.InteractionRecord(r)
    sampling.finalize(final)
    for name in ("secondary_ids", "secondary_masses", "secondary_momenta",
                 "secondary_helicities", "secondary_times"):
        assert getattr(final, name) == getattr(sampling, name)
