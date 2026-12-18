"""check_closure: test that the sampler of a model follows its differential rate.

    report = siren.closure.check_closure(model, record, samples=20000, seed=7)
    report.raise_if_failed()

The test draws final states from the model. It also draws final states from a
reference sampler whose density g is known: for two bodies in the final state,
the direction of the first daughter is uniform in solid angle in the rest
frame of the parent (decay) or in the centre-of-mass frame (scattering), so
g = 1 / (4 pi) per steradian. The density f of the model is converted to that
measure with ConvertPhaseSpaceDensity. Then

- the mean of f / g over the reference sample is the integral of f, which
  must be 1 (normalization);
- the reference sample weighted by f / g is the distribution that the model
  sample must follow, compared in the direction of the first daughter in the
  same frame (shape).

This works for every measure that converts to the solid angle in the rest
frame: SolidAngleRest, CosThetaRest and SolidAngleLab for a two-body decay,
and SolidAngleRest, Q2, Q2Phi, FixedMassY and FixedMassYPhi for scattering
into two bodies of fixed mass. For any other model the report says
"incomplete" and gives the reason; this is not a pass.
"""

import math

import numpy as np
from scipy.special import gammaincc

from . import dataclasses as _dataclasses
from . import injection as _injection
from . import interactions as _interactions
from . import utilities as _utilities
from . import _validation
from .errors import ClosureError, MeasureCompatibilityError

_Topology = _dataclasses.PhaseSpaceTopology
# The measure of the reference sampler: the direction of the first daughter in
# the rest frame of the parent, or in the centre-of-mass frame for scattering.
_REFERENCE_MEASURE = _dataclasses.PhaseSpaceMeasure.SolidAngleRest()
_REFERENCE_DENSITY = 1.0 / (4.0 * math.pi)


class ClosureReport:
    """The result of check_closure, for the kinematics and sample size tested.

    checks: the name of each check with "passed", "failed" or "incomplete".
    ok: True if every check passed.
    complete: True if every check was made.
    status: "failed" if a check failed, else "passed" or "incomplete".
    normalization: the integral of the density and its standard error;
        1 is expected. (nan, nan) if not measured.
    flatness: the ratio of sampled to expected bin content, averaged over the
        bins, and its spread; 1 is expected. It does not depend on the
        overall scale of the density. (nan, nan) if not measured.
    moment_z: for each measured coordinate, the deviation of its mean in
        standard errors.
    joint_shape: chi-square, degrees of freedom and p-value of the histogram
        in (cos(theta), phi); None if not tested.
    worst_region, notes: text for the printed report.
    """

    def __init__(self, *, checks, normalization=(float('nan'), float('nan')),
                 flatness=(float('nan'), float('nan')), moment_z=None,
                 worst_region='', notes=(), joint_shape=None):
        self.checks = dict(checks)
        self.normalization = tuple(normalization)
        self.flatness = tuple(flatness)
        self.moment_z = dict(moment_z or {})
        self.worst_region = worst_region
        self.notes = list(notes)
        self.joint_shape = joint_shape

    @property
    def complete(self):
        return bool(self.checks) and 'incomplete' not in self.checks.values()

    @property
    def ok(self):
        return bool(self.checks) and all(v == 'passed' for v in self.checks.values())

    @property
    def status(self):
        if 'failed' in self.checks.values():
            return 'failed'
        return 'passed' if self.ok else 'incomplete'

    def raise_if_failed(self):
        """Raise ClosureError unless every check passed."""
        if not self.ok:
            raise ClosureError(str(self))

    def __str__(self):
        lines = ['Closure report: ' + self.status.upper()]
        lines.extend('  %s: %s' % item for item in self.checks.items())
        if math.isfinite(self.normalization[0]):
            lines.append('  normalization E[f/g_ref] = %.4f +/- %.4f (expect 1.0)'
                         % self.normalization)
        if math.isfinite(self.flatness[0]):
            lines.append('  flatness (shape only) = %.4f +/- %.4f' % self.flatness)
        lines.extend('  %s: z=%.2f' % item for item in self.moment_z.items())
        if self.joint_shape is not None:
            lines.append('  joint angular test: chi2=%.2f, df=%d, p=%.3g'
                         % self.joint_shape)
        if self.worst_region:
            lines.append('  worst region: ' + self.worst_region)
        lines.extend('  note: ' + note for note in self.notes)
        return '\n'.join(lines)

    def __repr__(self):
        return '<ClosureReport status=%r checks=%r>' % (self.status, self.checks)


def check_closure(model, record, *, samples=2000, seed=0, tol_sigma=4.0):
    """Compare the sampler of a model with its differential rate.

    model: a Decay or a CrossSection, for example a siren.DecayModel.
    record: an InteractionRecord with the signature, the masses and the
        momentum of the primary, and for scattering the mass of the target
        (at rest). It is not changed.
    samples: the number of final states drawn from the model, and again from
        the reference sampler.
    seed: seed of the random numbers.
    tol_sigma: a deviation above this number of standard errors fails. The
        errors include the statistical error of the reference sample.

    Returns a ClosureReport. The test resolves the angular distribution at the
    bin size it reports, not finer structure.
    """
    if not isinstance(model, (_interactions.Decay, _interactions.CrossSection)):
        raise TypeError('check_closure tests a Decay or a CrossSection, got %s'
                        % type(model).__name__)
    if not isinstance(record, _dataclasses.InteractionRecord):
        raise TypeError('record must be an InteractionRecord, got %s' % type(record).__name__)
    _validation.audit_overrides([model])
    if int(samples) != samples or samples < 2:
        raise ValueError('samples must be an integer >= 2')
    if not math.isfinite(tol_sigma) or tol_sigma <= 0:
        raise ValueError('tol_sigma must be finite and positive')
    n = int(samples)
    report = ClosureReport(checks={'sampling': 'incomplete',
                                  'normalization': 'incomplete', 'shape': 'incomplete'})

    # 1. The convention of the model. Without a reference for it, the
    # sampler alone is run.
    signature = record.signature
    topology = model.TopologyForSignature(signature)
    measure = model.MeasureForSignature(signature)
    scattering = topology == _Topology.Scatter2to2
    has_reference = (topology in (_Topology.Decay2Body, _Topology.Scatter2to2)
                     and len(signature.secondary_types) == 2
                     and _injection.PhaseSpaceDensityConvertible(
                         topology, measure, _REFERENCE_MEASURE))

    # 2. Draw final states from the model, and evaluate its density on each.
    random = _utilities.SIREN_random(int(seed) & 0x7fffffff)
    drawn = []
    densities = []
    try:
        for i in range(n):
            # The distribution record refers to `source`, so `source` must outlive it.
            source = _dataclasses.InteractionRecord(record)
            csdr = _dataclasses.CrossSectionDistributionRecord(source)
            model.SampleFinalState(csdr, random)
            out = _dataclasses.InteractionRecord(record)
            csdr.finalize(out)
            density = _density(model, out, 'model sample %d' % i)
            if density == 0:
                raise ClosureError('model sample %d has zero physical density' % i)
            drawn.append(out)
            densities.append(density)
    except ClosureError as exc:
        report.checks['sampling'] = 'failed'
        report.worst_region = str(exc)
        return report
    report.checks['sampling'] = 'passed'

    if not has_reference:
        reason = ('the model states no measure, so its density has no known coordinates'
                  if measure.type == _dataclasses.PhaseSpaceMeasureType.Unspecified
                  else 'a reference exists for two-body final states whose measure '
                       'converts to SolidAngleRest')
        report.notes.append(
            'No reference sampler for the topology %s with the measure %s: %s. '
            'Normalization and shape were not checked.'
            % (topology.name, measure.type.name, reason))
        return report
    context_issue = _reference_context_issue(model, record, drawn, densities)
    if context_issue:
        report.notes.append(context_issue)
        report.notes.append('Normalization and shape need a density computed from '
                            'kinematics and configured template parameters.')
        return report

    # 3. Draw final states from the reference sampler, and weight each by
    # f / g, with f converted to the measure of the reference.
    reference_record = _dataclasses.InteractionRecord(record)
    reference_record.secondary_masses = (
        list(record.secondary_masses) if len(record.secondary_masses) == 2
        else _validation.model_secondary_masses(model, signature.secondary_types))
    rest_frame_momentum = list(record.primary_momentum)
    if scattering:
        rest_frame_momentum[0] += record.target_mass
    random = _utilities.SIREN_random((int(seed) & 0x7fffffff) ^ 0x5a5a5a5a)
    reference = []
    weights = []
    try:
        for i in range(n):
            out = _dataclasses.InteractionRecord(reference_record)
            out.secondary_momenta = _isotropic_two_body(
                rest_frame_momentum, reference_record.secondary_masses, random)
            density = _density(model, out, 'reference sample %d' % i)
            converted = _injection.ConvertPhaseSpaceDensity(
                density, measure, _REFERENCE_MEASURE, topology, out)
            weights.append(converted / _REFERENCE_DENSITY)
            reference.append(out)
    except (ClosureError, MeasureCompatibilityError) as exc:
        report.checks['normalization'] = 'failed'
        report.worst_region = str(exc)
        return report

    # 4. Normalization: the mean weight is the integral of the density.
    weights = np.asarray(weights)
    mean = float(weights.mean())
    stderr = float(weights.std(ddof=1) / math.sqrt(n))
    report.normalization = (mean, stderr)
    if not math.isfinite(mean) or not math.isfinite(stderr) or mean <= 0:
        report.checks['normalization'] = 'failed'
        report.notes.append('The reference density integral is invalid or zero.')
        return report
    report.checks['normalization'] = (
        'passed' if abs(mean - 1.0) <= max(tol_sigma * stderr, 1e-9) else 'failed')

    # 5. Shape: the direction of the first daughter in the rest frame (decay)
    # or the centre-of-mass frame (scattering), for both samples.
    frame = 'cm' if scattering else 'rest'
    boost = _boost_to_rest(rest_frame_momentum)
    try:
        actual = [_angles(r, boost) for r in drawn]
        expected = [_angles(r, boost) for r in reference]
    except ClosureError as exc:
        report.checks['shape'] = 'failed'
        report.worst_region = str(exc)
        return report
    if any(c is None for c in actual + expected):
        report.notes.append('An angular coordinate is unresolved; shape was not checked.')
        return report
    _compare_shape(report, np.asarray(actual), np.asarray(expected), weights,
                   frame, 0, tol_sigma)
    return report


def _density(model, record, label):
    value = float(model.FinalStateProbability(record))
    if not math.isfinite(value) or value < 0:
        raise ClosureError('%s: FinalStateProbability must be finite and '
                           'nonnegative, got %r' % (label, value))
    return value


def _reference_context_issue(model, template, drawn, densities):
    """Do sampler-written parameters change the density at fixed kinematics?

    The reference sampler writes only momenta. Compare the density on each
    sampled point with the same point carrying only the parameters of the
    given record. Unused sampler bookkeeping is harmless; required cached
    values make this reference incomplete, even if the density supplies a
    plausible fallback.
    """
    parameters = template.interaction_parameters
    for i, (record, density) in enumerate(zip(drawn, densities)):
        if record.interaction_parameters == parameters:
            continue
        probe = _dataclasses.InteractionRecord(record)
        probe.interaction_parameters = parameters
        try:
            reference_value = _density(model, probe, 'density context probe')
        except Exception as exc:
            return ('Model sample %d requires sampler-written interaction parameters '
                    'unavailable to the reference (%s: %s).'
                    % (i, type(exc).__name__, exc))
        if not math.isclose(density, reference_value, rel_tol=1e-12, abs_tol=0.0):
            return ('Model sample %d changes density when sampler-written interaction '
                    'parameters are replaced by template parameters; the reference '
                    'cannot reconstruct these values.' % i)
    return None


def _isotropic_two_body(total, masses, random):
    """Two daughters, the first uniform in solid angle in the rest frame of
    the four-momentum `total`. Returns their laboratory four-momenta."""
    m_total_squared = total[0]**2 - sum(p * p for p in total[1:])
    m1, m2 = masses
    if not (m_total_squared > 0 and math.sqrt(m_total_squared) > m1 + m2):
        raise ClosureError('The final state is closed: invariant mass %.6g GeV, '
                           'daughter masses %.6g and %.6g GeV'
                           % (math.sqrt(max(m_total_squared, 0.0)), m1, m2))
    m_total = math.sqrt(m_total_squared)
    p = math.sqrt((m_total_squared - (m1 + m2)**2) * (m_total_squared - (m1 - m2)**2)) / (2 * m_total)
    cos_theta = random.Uniform(-1.0, 1.0)
    phi = random.Uniform(-math.pi, math.pi)
    sin_theta = math.sqrt(max(0.0, 1.0 - cos_theta * cos_theta))
    direction = [sin_theta * math.cos(phi), sin_theta * math.sin(phi), cos_theta]
    first = [math.hypot(p, m1)] + [p * d for d in direction]
    second = [math.hypot(p, m2)] + [-p * d for d in direction]
    # Boosting to the rest frame of a system that moves with -v carries a
    # four-momentum from the rest frame of `total` to the laboratory.
    to_lab = _boost_to_rest([total[0], -total[1], -total[2], -total[3]])
    return [to_lab(first), to_lab(second)]


def _boost_to_rest(total):
    """The Lorentz boost into the rest frame of the four-momentum `total`
    (E, px, py, pz), as a function of a four-momentum."""
    e, px, py, pz = total
    mass_squared = e * e - px * px - py * py - pz * pz
    if not (mass_squared > 0 and math.isfinite(mass_squared)):
        raise ClosureError('The parent or the collision has no timelike rest frame')
    beta = [px / e, py / e, pz / e]
    beta2 = sum(b * b for b in beta)
    if beta2 <= 0.0:
        return lambda p4: list(p4)
    gamma = e / math.sqrt(mass_squared)

    def boost(p4):
        energy, x, y, z = p4
        p_dot_beta = x * beta[0] + y * beta[1] + z * beta[2]
        coeff = (gamma - 1.0) / beta2
        return [gamma * (energy - p_dot_beta),
                x + coeff * p_dot_beta * beta[0] - gamma * beta[0] * energy,
                y + coeff * p_dot_beta * beta[1] - gamma * beta[1] * energy,
                z + coeff * p_dot_beta * beta[2] - gamma * beta[2] * energy]

    return boost


def _angles(record, boost):
    """(cos(theta), phi) of the first daughter after the boost; None at rest."""
    momentum = list(record.secondary_momenta[0])
    if not all(math.isfinite(x) for x in momentum):
        raise ClosureError('Sampled momentum is not finite')
    _, x, y, z = boost(momentum)
    magnitude = math.hypot(x, y, z)
    if not math.isfinite(magnitude):
        raise ClosureError('Boosted momentum is not finite')
    if magnitude == 0:
        return None
    return (z / magnitude, math.atan2(y, x))


def _compare_shape(report, actual, reference, weights, frame, index, tol_sigma):
    """Compare joint angular bins and moments using independent reference weights."""
    n = len(actual)
    side = max(2, min(8, int(math.sqrt(n / 20))))
    bounds = [[-1, 1], [-math.pi, math.pi]]
    observed, edges = np.histogramdd(actual, bins=(side, side), range=bounds)
    target, _ = np.histogramdd(reference, bins=(side, side), range=bounds, weights=weights)
    squared, _ = np.histogramdd(reference, bins=(side, side), range=bounds, weights=weights**2)
    ref_count, _ = np.histogramdd(reference, bins=(side, side), range=bounds)
    probability = target / weights.sum()
    w2 = float(np.sum(weights**2))
    ref_var = (squared * (1-probability)**2 + (w2-squared) * probability**2)
    ref_var /= n * (n-1) * float(weights.mean())**2
    observed_probability = observed / n
    # Each independent sample estimates its own variance. Using the reference
    # probability twice understates the error when a reference bin fluctuates
    # low. With constant weights this is symmetric under exchanging samples.
    variance = observed_probability * (1-observed_probability) / (n-1) + ref_var
    deviation = observed_probability - probability
    z = np.divide(deviation, np.sqrt(variance), out=np.zeros_like(deviation), where=variance > 0)
    z[(variance == 0) & (deviation != 0)] = float('inf')
    adequate = (ref_count >= 5) & ((n * probability >= 5) | ((target == 0) & (observed == 0)))
    # A bin absent from the finite reference sample is unmeasured, not evidence
    # that its physical probability is zero.
    failed = bool(np.any((np.abs(z) > tol_sigma) & adequate))
    report.checks['shape'] = 'failed' if failed else ('passed' if adequate.all() else 'incomplete')
    if not adequate.all():
        report.notes.append('Some angular bins have insufficient reference coverage; '
                            'increase samples to resolve them.')
    report.notes.append('Joint angular shape tested in %d x %d (cos(theta), phi) bins.'
                        % (side, side))
    ratios = np.divide(observed/n, probability, out=np.zeros_like(probability), where=probability > 0)
    mean_ratio = float(np.sum(ratios * probability))
    error = math.sqrt(float(np.sum(probability * (ratios-mean_ratio)**2)) / (side*side))
    report.flatness = (mean_ratio, error)
    if adequate.any():
        i, j = np.unravel_index(np.argmax(np.where(adequate, np.abs(z), -1)), z.shape)
        report.worst_region = ('secondary%d_%s: cos(theta) in [%.3g, %.3g], '
                               'phi in [%.3g, %.3g], z=%.2f'
                               % (index, frame, edges[0][i], edges[0][i+1],
                                  edges[1][j], edges[1][j+1], z[i, j]))
    if adequate.all():
        try:
            report.joint_shape = _joint_shape_test(
                observed_probability.ravel(), probability.ravel(), squared.ravel(),
                n, float(weights.mean()))
        except np.linalg.LinAlgError:
            if report.checks['shape'] != 'failed':
                report.checks['shape'] = 'incomplete'
            report.notes.append('Joint angular covariance could not be resolved.')
        else:
            if report.joint_shape[2] < math.erfc(tol_sigma / math.sqrt(2)):
                report.checks['shape'] = 'failed'
    observed_moments = [actual[:, 0], np.cos(actual[:, 1]), np.sin(actual[:, 1])]
    reference_moments = [reference[:, 0], np.cos(reference[:, 1]), np.sin(reference[:, 1])]
    for name, obs, ref in zip(('costheta', 'cosphi', 'sinphi'), observed_moments, reference_moments):
        ref_mean = float(np.average(ref, weights=weights))
        ref_variance = float(np.sum((weights * (ref-ref_mean))**2)
                             / (n*(n-1)*weights.mean()**2))
        variance = float(obs.var(ddof=1)/n) + ref_variance
        difference = float(obs.mean()) - ref_mean
        z_value = difference/math.sqrt(variance) if variance > 0 else (0.0 if difference == 0 else float('inf'))
        report.moment_z['%s_secondary%d_%s' % (name, index, frame)] = z_value
        if n >= 200 and (not math.isfinite(z_value) or abs(z_value) > tol_sigma):
            report.checks['shape'] = 'failed'


def _joint_shape_test(observed, reference, squared_weights, n, mean_weight):
    """Wald test for two independent, normalized histogram estimates.

    The model contributes the multinomial sample-mean covariance. For the
    reference, the influence of draw j is w_j * (one_hot(bin_j) - reference)
    divided by the mean weight; summing its outer products gives the second
    term below. This retains bin correlations and importance-weight variance.
    Constant reference weights recover an exchange-symmetric two-sample test.
    """
    active = (observed + reference) > 0
    observed, reference = observed[active], reference[active]
    squared_weights = squared_weights[active]
    # Empty-probability bins add no degrees of freedom. The remaining vector
    # sums to one, so omit its last component to remove the redundant equation.
    degrees = len(observed) - 1
    if degrees <= 0:
        return (0.0, 0, 1.0)
    covariance = (np.diag(observed) - np.outer(observed, observed)) / (n-1)
    covariance += (
        np.diag(squared_weights)
        - np.outer(squared_weights, reference)
        - np.outer(reference, squared_weights)
        + squared_weights.sum() * np.outer(reference, reference)
    ) / (n * (n-1) * mean_weight**2)
    deviation = (observed - reference)[:-1]
    statistic = float(deviation @ np.linalg.solve(covariance[:-1, :-1], deviation))
    if not math.isfinite(statistic) or statistic < 0:
        raise np.linalg.LinAlgError('Invalid joint angular statistic')
    return (statistic, degrees, float(gammaincc(degrees / 2, statistic / 2)))
