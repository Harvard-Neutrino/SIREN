"""Tests for siren.event_selection: bounded-weight selection for detector simulation."""
import numpy as np
import pytest

pytest.importorskip("siren")
from siren.event_selection import select_bounded  # noqa: E402


def lifetime_like_weights(n, rng):
    """Rate weights at three lifetimes: a long-lived point, and two where the decay
    probability exp(-L/l) suppresses low-energy events strongly, as for a long-lived
    particle whose decay length approaches the baseline."""
    energy = rng.lognormal(0.0, 0.7, n)
    base = rng.lognormal(-1.0, 1.0, n) * 1e-20  # events per POT, heavy-tailed
    lengths = np.array([1e6, 50.0, 10.0])        # decay length per unit energy
    w = base[:, None] * np.exp(-110.0 / (lengths[None, :] * energy[:, None]))
    return w, energy, base


def test_single_point_is_unweighting():
    rng = np.random.default_rng(1)
    w = rng.lognormal(0, 1.5, 20000)
    sel = select_bounded(w, rng=2)
    assert sel.weights.shape == (sel.n_kept, 1)
    assert np.all(sel.weights == 1.0)
    assert sel.exposure == pytest.approx(1.0 / w.max(), rel=1e-15)
    assert sel.event_exposure * sel.n_kept == pytest.approx(sel.exposure, rel=1e-15)
    # expected kept count: sum of keep probabilities
    expected = w.sum() / w.max()
    assert abs(sel.n_kept - expected) < 5 * np.sqrt(expected)


def test_rates_unbiased_and_weights_bounded():
    rng = np.random.default_rng(3)
    w, _, _ = lifetime_like_weights(30000, rng)
    rates = w.sum(axis=0)
    est = []
    for seed in range(200):
        sel = select_bounded(w, rng=seed)
        assert np.all(sel.weights[:, 0] <= 1.0 + 1e-12)
        est.append(sel.rate_estimate())
    est = np.array(est)
    mean, err = est.mean(axis=0), est.std(axis=0, ddof=1) / np.sqrt(len(est))
    assert np.all(np.abs(mean - rates) < 4 * err + 1e-12 * rates)


def test_effective_sample_share_at_least_the_reserved_share():
    rng = np.random.default_rng(4)
    w, _, _ = lifetime_like_weights(50000, rng)
    shares = [0.5, 0.25, 0.25]
    sel = select_bounded(w, shares=shares, rng=5)
    share = sel.effective_sample_size() / sel.n_kept
    # each point gets at least its share; allow statistical fluctuation
    assert np.all(share >= 0.9 * np.asarray(shares))


def test_reweighting_to_a_point_outside_the_reference_set():
    rng = np.random.default_rng(6)
    w, energy, base = lifetime_like_weights(30000, rng)
    w_new = base * np.exp(-110.0 / (25.0 * energy))  # between two reference points
    est = []
    for seed in range(200):
        sel = select_bounded(w, rng=seed)
        est.append(sel.stored_weights(w_new[sel.indices]).sum() / sel.exposure)
    est = np.array(est)
    assert abs(est.mean() - w_new.sum()) < 4 * est.std(ddof=1) / np.sqrt(len(est))


def test_splitting_and_combining_keep_the_rate():
    rng = np.random.default_rng(7)
    w, _, _ = lifetime_like_weights(30000, rng)
    sel = select_bounded(w, rng=8)
    halves = np.array_split(np.arange(sel.n_kept), 2)
    exposures = [sel.event_exposure * len(h) for h in halves]
    assert sum(exposures) == pytest.approx(sel.exposure, rel=1e-12)
    # two independent selections: add exposures, concatenate events
    a, b = select_bounded(w, rng=9), select_bounded(w, rng=10)
    combined = (a.weights.sum(axis=0) + b.weights.sum(axis=0)) / (a.exposure + b.exposure)
    single = sel.rate_estimate()
    spread = np.abs(a.rate_estimate() - b.rate_estimate())
    assert np.all(np.abs(combined - w.sum(axis=0)) < 3 * spread + 0.1 * w.sum(axis=0))
    assert np.all(np.abs(single - w.sum(axis=0)) < 0.2 * w.sum(axis=0))


def test_capped_selection_keeps_the_target_and_stays_unbiased():
    rng = np.random.default_rng(15)
    w = rng.pareto(1.2, 50000) + 1e-3  # heavy tail: exact unweighting keeps very few
    exact = select_bounded(w, rng=16)
    target = 2000
    est, kept, over = [], [], []
    for seed in range(200):
        sel = select_bounded(w, rng=seed, target_kept=target)
        assert np.all(sel.weights[:, 0] >= 1.0 - 1e-12)
        below = sel.weights[:, 0] < 1.0 + 1e-12
        assert np.all(sel.weights[below, 0] == pytest.approx(1.0, abs=1e-12))
        est.append(sel.rate_estimate()[0])
        kept.append(sel.n_kept)
        over.append(sel.n_over_cap)
    est = np.array(est)
    assert exact.n_kept < 0.25 * target
    assert abs(np.mean(kept) - target) < 5 * np.sqrt(target / len(kept))
    assert abs(est.mean() - w.sum()) < 4 * est.std(ddof=1) / np.sqrt(len(est))
    assert np.mean(over) > 0  # the tail is kept with weights above one


def test_capped_selection_with_a_target_above_the_sample_keeps_everything():
    w = np.random.default_rng(17).lognormal(0, 1, 500)
    sel = select_bounded(w, rng=18, target_kept=10000)
    assert sel.n_kept == 500
    assert sel.rate_estimate()[0] == pytest.approx(w.sum(), rel=1e-12)


def test_reproducible_with_seed():
    rng = np.random.default_rng(11)
    w, _, _ = lifetime_like_weights(5000, rng)
    a, b = select_bounded(w, rng=12), select_bounded(w, rng=12)
    assert np.array_equal(a.indices, b.indices)
    assert np.array_equal(a.weights, b.weights)


@pytest.mark.parametrize("bad", [
    np.array([1.0, -1.0, 2.0]),
    np.array([1.0, np.nan, 2.0]),
    np.array([1.0, np.inf, 2.0]),
    np.zeros(3),
])
def test_bad_weights_raise(bad):
    with pytest.raises(ValueError):
        select_bounded(bad, rng=0)


def test_bad_shares_raise():
    w = np.ones((10, 2))
    for shares in ([1.0], [0.7, 0.7], [1.0, 0.0], [-0.5, 1.5]):
        with pytest.raises(ValueError):
            select_bounded(w, shares=shares, rng=0)


def test_summary_fields():
    w = np.random.default_rng(13).lognormal(0, 1, (1000, 2))
    s = select_bounded(w, rng=14, labels=("a", "b")).summary()
    for key in ("n_input", "n_kept", "exposure", "effective_sample_share", "max_stored_weight"):
        assert key in s
    assert s["labels"] == ["a", "b"]
