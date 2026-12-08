"""Tests for siren.hepevt: HEPEVT text for LArSoft's TextFileGen."""
import numpy as np
import pytest

siren = pytest.importorskip("siren")
from siren import hepevt  # noqa: E402

dc = siren.dataclasses
PT = dc.ParticleType


def _record(primary, secondaries, vertex, time, p4=None, mass=0.0, x0=None, t0=0.0, pid=None):
    rec = dc.InteractionRecord()
    sig = rec.signature
    sig.primary_type = primary
    sig.target_type = PT.Decay
    sig.secondary_types = [s[0] for s in secondaries]
    rec.signature = sig
    if pid is not None:
        rec.primary_id = pid
    if p4 is not None:
        rec.primary_momentum = p4
    rec.primary_mass = mass
    if x0 is not None:
        rec.primary_initial_position = x0
    rec.primary_initial_time = t0
    rec.interaction_vertex = vertex
    rec.interaction_time = time
    ids = [dc.ParticleID.generate_id() for _ in secondaries]
    rec.secondary_ids = ids
    rec.secondary_momenta = [s[1] for s in secondaries]
    rec.secondary_masses = [s[2] for s in secondaries]
    rec.secondary_helicities = [0.0 for _ in secondaries]
    rec.secondary_times = [time for _ in secondaries]
    return rec, ids


def _chain():
    """pi0 -> (long-lived, gamma); long-lived -> (e-, e+). N4 stands in for the long-lived state."""
    pi0, ids = _record(PT.Pi0, [(PT.N4, [1.5, 0.0, 0.01, 1.49], 0.1),
                               (PT.Gamma, [0.4, 0.04, 0.0, 0.398], 0.0)],
                       vertex=[0.0, 0.0, 0.201], time=0.7038, p4=[2.0, 0.0, 0.0, 1.9954], mass=0.1349768,
                       x0=[0.0, 0.0, 0.2], t0=0.700)
    ll, _ = _record(PT.N4, [(PT.EMinus, [0.8, 0.01, 0.0, 0.79], 0.000511),
                           (PT.EPlus, [0.7, -0.01, 0.01, 0.69], 0.000511)],
                    vertex=[-0.27, 0.59, 112.0], time=376.146, p4=[1.5, 0.0, 0.01, 1.49], mass=0.1,
                    x0=[0.0, 0.0, 0.201], t0=0.7038, pid=ids[0])
    tree = dc.InteractionTree()
    root = tree.add_entry(pi0, None)
    tree.add_entry(ll, root)
    tree.header.event_number = 17
    return tree


def test_chain_rows_status_and_links():
    rows = hepevt.tree_to_hepevt(_chain())
    assert [r.pdg for r in rows] == [111, 5914, 22, 11, -11]
    assert [r.status for r in rows] == [2, 2, 1, 1, 1]
    assert [r.mothers[0] for r in rows] == [0, 1, 1, 2, 2]
    assert rows[0].daughters == (2, 3)
    assert rows[1].daughters == (4, 5)
    assert rows[2].daughters == (0, 0)


def test_positions_times_and_momentum_order():
    rows = hepevt.tree_to_hepevt(_chain())
    # root at its creation point and time; secondaries at their parent's vertex
    assert rows[0].x4 == pytest.approx((0.0, 0.0, 20.0, 0.700))
    assert rows[1].x4 == pytest.approx((0.0, 0.0, 20.1, 0.7038))
    assert rows[3].x4 == pytest.approx((-27.0, 59.0, 11200.0, 376.146))
    # SIREN (E, px, py, pz) -> HEPEVT (px, py, pz, E)
    assert rows[3].p4 == pytest.approx((0.01, 0.0, 0.79, 0.8))
    assert rows[3].mass == pytest.approx(0.000511)


def test_position_hook_and_time_offset():
    shift = np.array([73.78, 0.0, 11000.0])
    rows = hepevt.tree_to_hepevt(_chain(), position=lambda x: x * 100.0 - shift, time_offset=-333.564)
    assert rows[3].x4 == pytest.approx((-27.0 - 73.78, 59.0, 200.0, 376.146 - 333.564))


def test_untracked_final_state():
    rows = hepevt.tree_to_hepevt(_chain(), tracked=lambda pdg: pdg != 22)
    assert rows[2].status == 3


def test_particles_created_outside_the_modelled_region_are_untracked():
    # only particles created beyond z = 1000 cm may be tracked: the photon from the
    # pi0 decay near the target becomes status 3, the e+ e- at the decay vertex stay 1
    rows = hepevt.tree_to_hepevt(_chain(), trackable_at=lambda x: x[2] > 1000.0)
    assert [r.status for r in rows] == [2, 2, 3, 1, 1]


def test_default_tracked():
    for pdg in (11, -11, 13, 22, 111, 211, -211, 2212, 2112, 12, 1000180400):
        assert hepevt.default_tracked(pdg)
    for pdg in (5914, 9900012, 0):
        assert not hepevt.default_tracked(pdg)


def test_write_read_round_trip(tmp_path):
    path = tmp_path / "events.hepevt"
    trees = [_chain(), _chain()]
    counts = hepevt.write_hepevt(path, trees, event_numbers=[5, 6], time_offsets=[10.0, 20.0])
    assert counts == [5, 5]
    lines = path.read_text().splitlines()
    assert lines[0] == "5 5" and lines[6] == "6 5"
    for line in lines[1:6]:
        cols = line.split()
        assert len(cols) == 15
        [int(c) for c in cols[:6]]
    back = hepevt.read_hepevt(path)
    direct = [hepevt.tree_to_hepevt(t, time_offset=o) for t, o in zip(trees, [10.0, 20.0])]
    for a_event, b_event in zip(back, direct):
        for a, b in zip(a_event, b_event):
            assert (a.status, a.pdg, a.mothers, a.daughters) == (b.status, b.pdg, b.mothers, b.daughters)
            assert a.p4 == b.p4 and a.mass == b.mass and a.x4 == b.x4  # exact: repr() floats


def test_unmatched_child_raises():
    tree = _chain()
    orphan, _ = _record(PT.N4, [], vertex=[0, 0, 1], time=1.0, pid=dc.ParticleID.generate_id())
    tree.add_entry(orphan, tree.tree[0])
    with pytest.raises(ValueError):
        hepevt.tree_to_hepevt(tree)
