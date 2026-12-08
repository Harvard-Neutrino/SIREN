"""Select weighted events for detector simulation, keeping bounded weights.

A SIREN sample is weighted, and detector simulation is too expensive to spend
on events of negligible weight. Unweighting to a single parameter point would
commit the simulated events to that point's distribution, and the events that
other couplings or lifetimes need would be lost. This module keeps events with
probability proportional to an envelope of their normalised weights over a set
of reference points:

    u_ik = w_ik / R_k,        R_k = sum_i w_ik
    e_i  = max_k a_k u_ik,    P_i = e_i / max_j e_j

where ``w_ik`` is the rate weight of event ``i`` at reference point ``k`` per
unit exposure (for example events per POT) and ``a_k`` is the share of the
kept sample reserved for point ``k``. A kept event's stored weight at any point
is ``w / P`` times the exposure the kept set represents,

    exposure = a_0 / (R_0 max_j e_j),

so that its stored weight at the first reference point is at most one, and
the expected number of events at a point for an exposure ``E`` is
``E / exposure`` times the sum of stored weights there. With one reference
point every stored weight is exactly one: ordinary unweighting.

With a heavy weight tail the largest envelope grows with the sample, and few
events are kept. ``target_kept`` then caps the envelope (partial
unweighting): ``P_i = min(1, e_i / c)`` with ``c`` chosen so that about
``target_kept`` events are kept. Events above the cap are always kept and
carry stored weights above one; ``exposure = a_0 / (R_0 c)``. The selection
stays unbiased, and the summary reports how many events exceed the cap.

Kept events keep their input index, so weights at any other point can be
computed later by SIREN on the archived events and converted with
:meth:`Selection.stored_weights`. Mass changes the event kinematics and is not
a reweighting: select each mass separately.

Independent selections combine by adding their exposures and concatenating
their events. A subset of a selection (for example one output file) represents
the exposure ``Selection.event_exposure`` times its number of events, because
kept events are exchangeable.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional, Sequence

import numpy as np

__all__ = ["Selection", "envelope_cap", "select_bounded"]


@dataclass(frozen=True)
class Selection:
    """Events kept by :func:`select_bounded` and the bookkeeping to use them."""

    indices: np.ndarray
    """Input index of each kept event, in increasing order."""
    probabilities: np.ndarray
    """Probability with which each kept event was kept."""
    weights: np.ndarray
    """Stored weights, shape (n_kept, K), at the reference points."""
    exposure: float
    """Exposure the kept set represents, in the unit of the input weights."""
    shares: np.ndarray
    """Share a_k of the kept sample reserved for each reference point."""
    rates: np.ndarray
    """Total input rate per unit exposure at each reference point."""
    n_input: int
    """Number of input events."""
    labels: tuple = field(default=())
    """Optional names of the reference points."""
    n_over_cap: int = 0
    """Kept events whose envelope exceeds the cap (stored weight at point 0 above one)."""

    @property
    def n_kept(self) -> int:
        return int(len(self.indices))

    @property
    def event_exposure(self) -> float:
        """Exposure represented by each kept event, for splitting into files."""
        return self.exposure / self.n_kept if self.n_kept else 0.0

    def stored_weights(self, kept_rate_weights) -> np.ndarray:
        """Stored weights at a new point from the kept events' rate weights there.

        ``kept_rate_weights`` holds, for the kept events in ``indices`` order,
        the rate weight per unit exposure at the new point, for example as
        recomputed by SIREN's Weighter on the archived events.
        """
        w = _as_weights(kept_rate_weights, columns=False)
        if w.shape[0] != self.n_kept:
            raise ValueError(f"expected {self.n_kept} weights, got {w.shape[0]}")
        return w / self.probabilities * self.exposure

    def rate_estimate(self) -> np.ndarray:
        """Rate per unit exposure at each reference point, from the kept events."""
        return self.weights.sum(axis=0) / self.exposure

    def effective_sample_size(self) -> np.ndarray:
        """(sum of stored weights)^2 / (sum of squares), per reference point."""
        s = self.weights
        sq = (s * s).sum(axis=0)
        return np.where(sq > 0, s.sum(axis=0) ** 2 / np.where(sq > 0, sq, 1.0), 0.0)

    def summary(self) -> dict:
        ess = self.effective_sample_size()
        return {
            "n_input": self.n_input,
            "n_kept": self.n_kept,
            "kept_fraction": self.n_kept / self.n_input if self.n_input else 0.0,
            "exposure": self.exposure,
            "event_exposure": self.event_exposure,
            "labels": list(self.labels),
            "shares": self.shares.tolist(),
            "input_rates": self.rates.tolist(),
            "kept_rate_estimates": self.rate_estimate().tolist(),
            "effective_sample_size": ess.tolist(),
            "effective_sample_share": (ess / self.n_kept).tolist() if self.n_kept else [],
            "max_stored_weight": self.weights.max(axis=0).tolist() if self.n_kept else [],
            "n_over_cap": self.n_over_cap,
        }


def _as_weights(weights, columns=True) -> np.ndarray:
    w = np.asarray(weights, dtype=float)
    if columns:
        if w.ndim == 1:
            w = w[:, None]
        if w.ndim != 2:
            raise ValueError("weights must have shape (n_events,) or (n_events, n_points)")
    elif w.ndim != 1:
        raise ValueError("weights must have shape (n_events,)")
    if not np.all(np.isfinite(w)):
        raise ValueError("weights contain non-finite values")
    if np.any(w < 0):
        raise ValueError("weights contain negative values")
    return w


def envelope_cap(envelope, target_kept: float) -> float:
    """Cap c with sum_i min(1, e_i / c) = target_kept (c = max e_i if fewer are kept anyway)."""
    e = np.sort(np.asarray(envelope, dtype=float)[np.asarray(envelope) > 0])[::-1]
    if len(e) == 0:
        raise ValueError("no event with positive weight")
    if target_kept <= e.sum() / e[0]:
        return float(e[0])
    if target_kept >= len(e):
        return float(e[-1])
    # for c in [e_{k+1}, e_k] (0-based, descending): k + 1 events are capped at P = 1
    tail = np.concatenate([np.cumsum(e[::-1])[::-1][1:], [0.0]])  # sum of e_j for j > k
    k = np.arange(len(e))
    c = tail / np.maximum(target_kept - (k + 1), 1e-300)
    lower = np.concatenate([e[1:], [0.0]])
    ok = (target_kept > k + 1) & (c <= e) & (c >= lower)
    if not np.any(ok):
        raise RuntimeError("no cap found")  # cannot happen for a valid target
    return float(c[np.flatnonzero(ok)[0]])


def select_bounded(weights, shares: Optional[Sequence[float]] = None, rng=None,
                   labels: Sequence[str] = (), target_kept: Optional[float] = None) -> Selection:
    """Keep events with probability proportional to the envelope of their weights.

    Parameters
    ----------
    weights:
        Rate weight per unit exposure of each event, shape (n_events,) for one
        reference point or (n_events, n_points). Weights are taken as they are:
        non-finite or negative values raise, and nothing is clipped.
    shares:
        Share of the kept sample reserved for each reference point; positive,
        summing to one. Default: equal shares.
    rng:
        ``numpy.random.Generator``, or a seed for one.
    labels:
        Optional names of the reference points, carried into the summary.
    target_kept:
        If given, cap the envelope so that about this many events are kept
        (partial unweighting). Without it the bound is exact: every stored
        weight at the first point is at most one.
    """
    w = _as_weights(weights)
    n, k = w.shape
    if n == 0:
        raise ValueError("no events to select")
    rates = w.sum(axis=0)
    if np.any(rates <= 0):
        raise ValueError(f"reference points with zero total weight: {np.flatnonzero(rates <= 0).tolist()}")
    if shares is None:
        alpha = np.full(k, 1.0 / k)
    else:
        alpha = np.asarray(shares, dtype=float)
        if alpha.shape != (k,) or np.any(alpha <= 0) or not np.isclose(alpha.sum(), 1.0, rtol=0, atol=1e-12):
            raise ValueError("shares must be positive, one per reference point, and sum to one")
    if labels and len(labels) != k:
        raise ValueError("one label per reference point")
    if not isinstance(rng, np.random.Generator):
        rng = np.random.default_rng(rng)

    u = w / rates[None, :]
    au = u * alpha[None, :]
    envelope = au.max(axis=1)
    cap = envelope.max() if target_kept is None else envelope_cap(envelope, target_kept)
    prob = np.minimum(envelope / cap, 1.0)
    keep = np.flatnonzero(rng.random(n) < prob)

    exposure = float(alpha[0] / (rates[0] * cap))
    # stored = w / P * exposure = (w / R_0) * a_0 / min(e, c). Column 0 is then
    # (u_0 a_0) / min(e, c): exactly 1 for a single point below the cap.
    denom = np.minimum(envelope[keep], cap)[:, None]
    stored = (w[keep] / rates[0]) * alpha[0] / denom
    if k == 1:
        stored = au[keep] / denom
    return Selection(indices=keep, probabilities=prob[keep], weights=stored, exposure=exposure,
                     shares=alpha, rates=rates, n_input=n, labels=tuple(labels),
                     n_over_cap=int(np.sum(envelope[keep] > cap)))
