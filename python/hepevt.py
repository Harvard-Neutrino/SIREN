"""Write SIREN events as HEPEVT text, the format LArSoft's TextFileGen reads.

Each event is a header line ``<event number> <number of particles>`` followed
by one line per particle with 15 columns:

    status pdg mother1 mother2 daughter1 daughter2 px py pz E m x y z t

Indices are 1-based within the event, 0 meaning none. Momenta, energies and
masses are in GeV, positions in cm and times in ns. TextFileGen tracks only
status-1 particles in Geant4, so the status codes follow the HEPEVT
convention:

* 1: final-state particle that Geant4 can track;
* 2: particle that decays or interacts within the SIREN tree;
* 3: final-state particle that must not be tracked: a new state whose code
  Geant4 does not know, or a particle created outside the region the
  destination simulation models (``trackable_at``), such as a photon made at
  the beam target.

The rows of one SIREN record (its incoming particle and its secondaries) are
contiguous. A root record's incoming particle is written at its creation point
and time; each secondary at its parent's vertex and creation time. Targets are
not written.

SIREN positions are in metres in SIREN's detector frame and times in ns. The
caller maps them into the destination frame and clock with ``position`` (a
function of a length-3 array in metres returning cm) and ``time_offset`` (ns
added to every time in the event); nothing about a particular detector or beam
is assumed here.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Iterable, List, Optional, Sequence

import numpy as np

__all__ = ["HepevtParticle", "default_tracked", "tree_to_hepevt", "write_hepevt", "read_hepevt"]

STATUS_FINAL = 1
STATUS_DECAYED = 2
STATUS_UNTRACKED = 3

# Particles Geant4 tracks in LArSoft; nuclei (codes 10LZZZAAAI) are added below.
_GEANT4_PDG = {
    11, 12, 13, 14, 15, 16, 22, 111, 211, 221, 130, 310, 321, 311, 2112, 2212,
    3122, 3112, 3212, 3222, 3312, 3322, 3334, 411, 421, 431, 4122,
}


def default_tracked(pdg: int) -> bool:
    """True for codes Geant4 can track: common leptons, hadrons and nuclei."""
    a = abs(int(pdg))
    return a in _GEANT4_PDG or 1000000000 <= a < 1100000000


@dataclass
class HepevtParticle:
    status: int
    pdg: int
    mothers: tuple
    daughters: tuple
    p4: tuple            # (px, py, pz, E) in GeV
    mass: float          # GeV
    x4: tuple            # (x, y, z, t) in cm and ns

    def line(self) -> str:
        cols = [self.status, self.pdg, *self.mothers, *self.daughters, *self.p4, self.mass, *self.x4]
        head = " ".join(str(int(c)) for c in cols[:6])
        tail = " ".join(repr(float(c)) for c in cols[6:])
        return head + " " + tail


def _cm(x) -> np.ndarray:
    return np.asarray(x, dtype=float) * 100.0


def tree_to_hepevt(tree, position: Optional[Callable] = None, time_offset: float = 0.0,
                   tracked: Callable[[int], bool] = default_tracked,
                   trackable_at: Optional[Callable] = None) -> List[HepevtParticle]:
    """HEPEVT rows for one SIREN ``InteractionTree``.

    ``position`` maps a SIREN position (metres, detector frame) to the output
    frame in cm; the default multiplies by 100. ``time_offset`` (ns) is added to
    every time. ``trackable_at``, if given, takes an output position (cm) and
    says whether a final-state particle created there may be tracked; others
    get status 3.
    """
    pos = position or _cm
    data = list(tree.tree)
    rows: List[HepevtParticle] = []
    # row index (0-based) of each record's incoming particle, by datum index
    incoming_row = {}

    def p4(four):  # SIREN four-momenta are (E, px, py, pz)
        return (float(four[1]), float(four[2]), float(four[3]), float(four[0]))

    def x4(x, t):
        c = pos(np.asarray(x, dtype=float))
        return (float(c[0]), float(c[1]), float(c[2]), float(t) + float(time_offset))

    def children_of(i):
        return [int(j) for j in data[i].daughter_indices]

    def walk(i, mother_row):
        rec = data[i].record
        if mother_row is None:
            # root: the incoming particle, at its creation point and time
            rows.append(HepevtParticle(STATUS_DECAYED, int(rec.signature.primary_type), (0, 0), (0, 0),
                                       p4(rec.primary_momentum), float(rec.primary_mass),
                                       x4(rec.primary_initial_position, rec.primary_initial_time)))
            incoming_row[i] = len(rows) - 1
        me = incoming_row[i]
        # which secondaries continue as a record of their own; ParticleID is not
        # hashable, so match each child by equality of its incoming particle's ID
        ids = list(rec.secondary_ids)
        child_of_secondary = {}
        for j in children_of(i):
            pid = data[j].record.primary_id
            for s, sid in enumerate(ids):
                if s not in child_of_secondary and sid == pid:
                    child_of_secondary[s] = j
                    break
            else:
                raise ValueError(f"record {j} does not match any secondary of its parent record {i}")
        types = list(rec.signature.secondary_types)
        times = list(rec.secondary_times)
        first = len(rows)
        followed = []
        for s, ptype in enumerate(types):
            child = child_of_secondary.get(s)
            pdg = int(ptype)
            t = times[s] if s < len(times) else rec.interaction_time
            where = x4(rec.interaction_vertex, t)
            if child is not None:
                status = STATUS_DECAYED
            elif tracked(pdg) and (trackable_at is None or trackable_at(np.asarray(where[:3]))):
                status = STATUS_FINAL
            else:
                status = STATUS_UNTRACKED
            rows.append(HepevtParticle(status, pdg, (me + 1, 0), (0, 0), p4(rec.secondary_momenta[s]),
                                       float(rec.secondary_masses[s]), where))
            if child is not None:
                incoming_row[child] = len(rows) - 1
                followed.append(child)
        if len(rows) > first:
            rows[me].daughters = (first + 1, len(rows))
        for child in followed:
            walk(child, incoming_row[child])

    # is_root is a method in the bindings; parent_index of a root is a sentinel, not None
    def is_root(d):
        r = d.is_root
        return bool(r() if callable(r) else r)

    roots = [i for i, d in enumerate(data) if is_root(d)]
    for r in roots:
        walk(r, None)
    return rows


def write_hepevt(path, trees: Iterable, event_numbers: Optional[Sequence[int]] = None,
                 position: Optional[Callable] = None, time_offsets: Optional[Sequence[float]] = None,
                 tracked: Callable[[int], bool] = default_tracked,
                 trackable_at: Optional[Callable] = None) -> List[int]:
    """Write trees to ``path`` as HEPEVT text; returns the row count per event.

    ``event_numbers`` defaults to 0, 1, 2, ... (TextFileGen ignores them).
    ``time_offsets`` gives one offset in ns per event, for example a beam bunch
    draw minus a reference time. ``tracked`` and ``trackable_at`` are passed to
    :func:`tree_to_hepevt`.
    """
    counts = []
    with open(path, "w") as fh:
        for n, tree in enumerate(trees):
            offset = float(time_offsets[n]) if time_offsets is not None else 0.0
            rows = tree_to_hepevt(tree, position=position, time_offset=offset, tracked=tracked,
                                  trackable_at=trackable_at)
            number = int(event_numbers[n]) if event_numbers is not None else n
            fh.write(f"{number} {len(rows)}\n")
            for row in rows:
                fh.write(row.line() + "\n")
            counts.append(len(rows))
    return counts


def read_hepevt(path) -> List[List[HepevtParticle]]:
    """Read a HEPEVT file written by :func:`write_hepevt` (or any 15-column HEPEVT text)."""
    events = []
    with open(path) as fh:
        lines = iter(fh)
        for header in lines:
            if not header.strip():
                continue
            _, n = header.split()[:2]
            rows = []
            for _ in range(int(n)):
                c = next(lines).split()
                if len(c) != 15:
                    raise ValueError(f"expected 15 columns, got {len(c)}: {c}")
                i = [int(v) for v in c[:6]]
                f = [float(v) for v in c[6:]]
                rows.append(HepevtParticle(i[0], i[1], (i[2], i[3]), (i[4], i[5]),
                                           tuple(f[0:4]), f[4], tuple(f[5:9])))
            events.append(rows)
    return events
