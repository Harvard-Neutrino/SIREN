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
into two bodies of fixed mass.

For three bodies (a decay, or scattering into three bodies) in Recursive2Body
or DalitzPair, the reference draws the invariant mass squared s_pair of a
pair uniformly, and the direction of the pair and the direction of one pair
member in the pair rest frame isotropically, so
g = 1 / (Delta s (4 pi)^2) per GeV^2 sr^2 in Recursive2Body. The shape is
compared in three projections of the five coordinates, and in mixed moments.

For any other model the report says "incomplete" and gives the reason; this
is not a pass.
"""

import math
from collections import namedtuple

import numpy as np
from scipy.special import erfc, erfcinv, gammaincc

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
    moment_z: for each measured coordinate, the deviation of its mean in
        standard errors.
    joint_shape: chi-square, degrees of freedom and p-value of the joint
        histogram test; for three bodies, of the projection with the smallest
        p-value. None if not tested.
    worst_region, notes: text for the printed report.
    """

    def __init__(self, *, checks, normalization=(float('nan'), float('nan')),
                 moment_z=None,
                 worst_region='', notes=(), joint_shape=None):
        self.checks = dict(checks)
        self.normalization = tuple(normalization)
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


def check_closure(model, record, *, samples=20000, seed=0, tol_sigma=4.0):
    """Compare the sampler of a model with its differential rate.

    model: a Decay or a CrossSection, for example a siren.DecayModel.
    record: an InteractionRecord with the signature, the masses and the
        momentum of the primary, and for scattering the mass of the target
        (at rest). It is not changed.
    samples: the number of final states drawn from the model, and again from
        the reference sampler.
    seed: seed of the random numbers.
    tol_sigma: sets the probability that a correct model fails, the
        two-sided Gaussian tail beyond tol_sigma (6e-5 at 4). The check makes
        m tests, one per bin, joint histogram, moment and the normalization;
        each fails beyond the threshold whose tail is that probability over
        m, so the whole check fails a correct model with at most about that
        probability. The errors include those of the reference sample.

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
    scattering = topology in (_Topology.Scatter2to2, _Topology.Scatter2to3)
    three_body = topology in (_Topology.Decay3Body, _Topology.Scatter2to3)
    _Type = _dataclasses.PhaseSpaceMeasureType
    in_three_body_family = measure.type in (_Type.Recursive2Body, _Type.DalitzPair)
    if three_body and in_three_body_family:
        # The reference factorizes with the pair of the model. A DalitzPair
        # density is converted to this Recursive2Body measure by the C++
        # Jacobian.
        reference_measure = _dataclasses.PhaseSpaceMeasure.Recursive2Body(
            measure.pair_first, measure.pair_second, measure.spectator)
    else:
        reference_measure = _REFERENCE_MEASURE
    has_reference = (topology in (_Topology.Decay2Body, _Topology.Scatter2to2,
                                  _Topology.Decay3Body, _Topology.Scatter2to3)
                     and len(signature.secondary_types) == (3 if three_body else 2)
                     and in_three_body_family == three_body
                     and _injection.PhaseSpaceDensityConvertible(
                         topology, measure, reference_measure))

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
            density = _density(model, out, 'model sample', i)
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
                       'converts to SolidAngleRest, and for three-body final states '
                       'in Recursive2Body or DalitzPair')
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
        list(record.secondary_masses)
        if len(record.secondary_masses) == len(signature.secondary_types)
        else _validation.model_secondary_masses(model, signature.secondary_types))
    masses = list(reference_record.secondary_masses)  # GeV
    # The four-momentum of the parent, or of beam plus target at rest (GeV).
    rest_frame_momentum = list(record.primary_momentum)
    if scattering:
        rest_frame_momentum[0] += record.target_mass
    random = _utilities.SIREN_random((int(seed) & 0x7fffffff) ^ 0x5a5a5a5a)
    reference = []
    weights = []
    try:
        if three_body:
            spectator = reference_measure.spectator
            first, second = reference_measure.pair_first, reference_measure.pair_second
            total_mass_squared = (rest_frame_momentum[0]**2
                                  - sum(p * p for p in rest_frame_momentum[1:]))
            total_mass = math.sqrt(max(total_mass_squared, 0.0))
            # The range of s_pair in GeV^2, and the reference density in
            # Recursive2Body (per GeV^2 sr^2).
            s_low = (masses[first] + masses[second])**2
            s_high = (total_mass - masses[spectator])**2
            if not (total_mass > sum(masses) and s_high > s_low):
                raise ClosureError('The final state is closed: invariant mass %.6g GeV, '
                                   'daughter masses %s GeV' % (total_mass, masses))
            reference_density = 1.0 / ((s_high - s_low) * (4.0 * math.pi)**2)
        else:
            reference_density = _REFERENCE_DENSITY
        for i in range(n):
            out = _dataclasses.InteractionRecord(reference_record)
            if three_body:
                # P -> spectator + pair, then pair -> first + second, each
                # isotropic in its own rest frame.
                s_pair = random.Uniform(s_low, s_high)
                momenta = [None] * 3
                momenta[spectator], pair = _isotropic_two_body(
                    rest_frame_momentum, [masses[spectator], math.sqrt(s_pair)], random)
                momenta[first], momenta[second] = _isotropic_two_body(
                    pair, [masses[first], masses[second]], random)
                out.secondary_momenta = momenta
            else:
                out.secondary_momenta = _isotropic_two_body(rest_frame_momentum, masses, random)
            density = _density(model, out, 'reference sample', i)
            converted = _injection.ConvertPhaseSpaceDensity(
                density, measure, reference_measure, topology, out)
            weights.append(converted / reference_density)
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
    # A density peaked where the reference rarely draws leaves few draws that
    # carry the weight. The standard error is then not reliable.
    effective = float(weights.sum()**2 / np.sum(weights**2))
    if effective < max(50.0, n / 100.0):
        report.notes.append(
            'Only %.0f of %d reference draws carry the weight; the density is too '
            'peaked for the reference. Normalization and shape were not concluded.'
            % (effective, n))
        return report
    normalization_z = (mean - 1.0) / stderr if stderr > 0 else (0.0 if mean == 1.0 else math.inf)
    # Provisional, for the early returns below. Step 6 decides it again with
    # the threshold of all tests of the check.
    report.checks['normalization'] = (
        'passed' if abs(mean - 1.0) <= max(tol_sigma * stderr, 1e-9) else 'failed')

    # 5. Shape. Two bodies: the direction of the first daughter in the rest
    # frame (decay) or the centre-of-mass frame (scattering), which fixes the
    # final state. Three bodies: three projections of the five coordinates of
    # the reference factorization, and mixed moments that couple them.
    frame = 'cm' if scattering else 'rest'
    boost = _boost_to_rest(rest_frame_momentum)
    try:
        if three_body:
            coordinates = [_three_body_coordinates(r, boost, reference_measure, s_low, s_high)
                           for r in drawn + reference]
        else:
            coordinates = [_angles(r, boost) for r in drawn + reference]
    except ClosureError as exc:
        report.checks['shape'] = 'failed'
        report.worst_region = str(exc)
        return report
    if any(c is None for c in coordinates):
        report.notes.append('An angular coordinate is unresolved; shape was not checked.')
        return report
    actual, expected = np.asarray(coordinates[:n]), np.asarray(coordinates[n:])
    cos_theta = Axis('costheta', 'cos(theta)', -1.0, 1.0, False)
    phi = Axis('phi', 'phi', -math.pi, math.pi, True)
    if three_body:
        # Columns: u = (s_pair - s_low) / (s_high - s_low); cos(theta_sub) of
        # pair_first in the pair rest frame, which at fixed s_pair is linear in
        # s_spectator_first, so (u, cos(theta_sub)) is the Dalitz plane; the
        # direction (cos(theta), phi) of the pair in the rest frame; phi_sub.
        u = Axis('u', 'u', 0.0, 1.0, False)
        projections = [((0, 1), (u, Axis('costheta', 'cos(theta_sub)', -1.0, 1.0, False)), 'dalitz'),
                       ((2, 3), (cos_theta, phi), 'pair_' + frame),
                       ((0, 4), (u, Axis('phi', 'phi_sub', -math.pi, math.pi, True)), 'sub')]
        mixed = {'u_costheta_pair': (0, 2), 'costheta_sub_costheta_pair': (1, 2),
                 'u_costheta_sub': (0, 1)}
    else:
        projections = [((0, 1), (cos_theta, phi), 'secondary0_' + frame)]
        mixed = {}
    results = [_compare_shape(actual[:, list(columns)], expected[:, list(columns)],
                              weights, axes, label)
               for columns, axes, label in projections]
    for result in results:
        report.moment_z.update(result['moments'])
    for name, (i, j) in mixed.items():
        report.moment_z[name] = _moment_z(actual[:, i] * actual[:, j],
                                          expected[:, i] * expected[:, j], weights)

    # 6. The verdicts. Each of the m tests uses the threshold whose two-sided
    # tail is the probability of tol_sigma divided by m.
    tests = (1 + sum(len(result['z']) for result in results)
             + sum(result['joint'] is not None for result in results) + len(report.moment_z))
    tail = float(erfc(tol_sigma / math.sqrt(2))) / tests
    threshold = math.sqrt(2) * float(erfcinv(tail))
    report.notes.append('%d tests, each at %.2f standard errors (tail %.2g).'
                        % (tests, threshold, tail))
    report.checks['normalization'] = (
        'passed' if abs(normalization_z) <= threshold or abs(mean - 1.0) <= 1e-9 else 'failed')
    statuses = []
    for result in results:
        if np.any(np.abs(result['z']) > threshold):
            statuses.append('failed')
        elif result['joint'] is not None and result['joint'][2] < tail:
            statuses.append('failed')
        else:
            statuses.append('incomplete' if result['unresolved'] else 'passed')
    if n >= 200 and any(not math.isfinite(z) or abs(z) > threshold
                        for z in report.moment_z.values()):
        statuses.append('failed')
    report.checks['shape'] = ('failed' if 'failed' in statuses else
                              'incomplete' if 'incomplete' in statuses else 'passed')
    tested = [result['joint'] for result in results if result['joint'] is not None]
    report.joint_shape = min(tested, key=lambda joint: joint[2]) if tested else None
    worst = max(results, key=lambda result: result['worst'][0])
    report.worst_region = worst['worst'][1]
    for result in results:
        report.notes.extend(result['notes'])
    return report


def _density(model, record, label, index=None):
    """The density of the model at the record. The label, with the index of
    the draw if given, names the record in an error."""
    value = float(model.FinalStateProbability(record))
    if not math.isfinite(value) or value < 0:
        where = label if index is None else '%s %d' % (label, index)
        raise ClosureError('%s: FinalStateProbability must be finite and '
                           'nonnegative, got %r' % (where, value))
    return value


# One coordinate of a shape comparison: its name in the report, its printed
# name, its range, and whether it is an angle (its moments are then its
# cosine and sine).
Axis = namedtuple('Axis', 'name label low high periodic')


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


def _three_body_coordinates(record, boost, measure, s_low, s_high):
    """The coordinates of a three-body final state in the factorization of
    `measure`: u = (s_pair - s_low) / (s_high - s_low), cos(theta_sub),
    cos(theta) and phi of the pair direction in the rest frame, and phi_sub,
    the azimuth of pair_first about the pair direction, measured from the
    plane of the pair direction and the z axis. None if a direction is
    undefined."""
    momenta = [list(record.secondary_momenta[i])
               for i in (measure.spectator, measure.pair_first, measure.pair_second)]
    if not all(math.isfinite(x) for p4 in momenta for x in p4):
        raise ClosureError('Sampled momentum is not finite')
    spectator, first, second = [boost(p4) for p4 in momenta]
    pair = [a + b for a, b in zip(first, second)]
    s_pair = pair[0]**2 - sum(x * x for x in pair[1:])
    size = math.hypot(*pair[1:])
    if size == 0 or not s_pair > 0:
        return None
    axis = [x / size for x in pair[1:]]
    _, x, y, z = _boost_to_rest(pair)(first)
    magnitude = math.hypot(x, y, z)
    if magnitude == 0:
        return None
    sub = [x / magnitude, y / magnitude, z / magnitude]
    cos_sub = sum(a * b for a, b in zip(sub, axis))
    # Transverse axes about the pair direction; x' lies in the plane of the
    # pair direction and z (or x, if the pair moves along z).
    reference = [0.0, 0.0, 1.0] if abs(axis[2]) < 0.9 else [1.0, 0.0, 0.0]
    along = sum(a * b for a, b in zip(reference, axis))
    x_axis = [r - along * a for r, a in zip(reference, axis)]
    norm = math.hypot(*x_axis)
    x_axis = [v / norm for v in x_axis]
    y_axis = [axis[1] * x_axis[2] - axis[2] * x_axis[1],
              axis[2] * x_axis[0] - axis[0] * x_axis[2],
              axis[0] * x_axis[1] - axis[1] * x_axis[0]]
    phi_sub = math.atan2(sum(a * b for a, b in zip(sub, y_axis)),
                         sum(a * b for a, b in zip(sub, x_axis)))
    u = min(max((s_pair - s_low) / (s_high - s_low), 0.0), 1.0)
    return (u, cos_sub, axis[2], math.atan2(axis[1], axis[0]), phi_sub)


def _moment_z(observed, reference, weights):
    """Deviation in standard errors of the mean of a coordinate in the model
    sample from its weighted mean in the reference sample."""
    n = len(observed)
    ref_mean = float(np.average(reference, weights=weights))
    ref_variance = float(np.sum((weights * (reference - ref_mean))**2)
                         / (n * (n - 1) * weights.mean()**2))
    variance = float(observed.var(ddof=1) / n) + ref_variance
    difference = float(observed.mean()) - ref_mean
    if variance > 0:
        return difference / math.sqrt(variance)
    return 0.0 if difference == 0 else float('inf')


def _compare_shape(actual, reference, weights, axes, label):
    """Compare the model sample with the weighted reference sample in joint
    bins of two coordinates, and in their means.

    axes: the two Axis of the coordinates.

    A bin is resolved when it expects at least 5 model draws and holds at
    least 5 effective reference draws, (sum w)^2 / sum w^2. The other bins
    are pooled into one, so a peaked density is tested where it is small
    instead of leaving those bins out.

    Returns a dictionary: z, the deviation of each tested bin in standard
    errors; joint, the Wald test (chi-square, degrees of freedom, p-value)
    or None; unresolved, True if the pooled bin holds 5 or more model draws
    but cannot itself be resolved; worst, the largest |z| and its bin as
    text; moments, the z of the mean of each coordinate; notes.
    """
    n = len(actual)
    side = max(2, min(8, int(math.sqrt(n / 20))))
    bounds = [[axis.low, axis.high] for axis in axes]
    observed, edges = np.histogramdd(actual, bins=(side, side), range=bounds)
    target, _ = np.histogramdd(reference, bins=(side, side), range=bounds, weights=weights)
    squared, _ = np.histogramdd(reference, bins=(side, side), range=bounds, weights=weights**2)
    expected = n * target / weights.sum()
    effective = np.divide(target**2, squared, out=np.zeros_like(target), where=squared > 0)
    resolved = ((expected >= 5) & (effective >= 5)).ravel()

    # The tested bins: each resolved bin, then the pool of the others.
    def tested(histogram):
        flat = histogram.ravel()
        return np.append(flat[resolved], flat[~resolved].sum())
    observed_t, target_t, squared_t = tested(observed), tested(target), tested(squared)
    has_pool = observed_t[-1] + target_t[-1] > 0
    if not has_pool:
        observed_t, target_t, squared_t = observed_t[:-1], target_t[:-1], squared_t[:-1]

    probability = target_t / weights.sum()
    w2 = float(np.sum(weights**2))
    ref_var = (squared_t * (1-probability)**2 + (w2-squared_t) * probability**2)
    ref_var /= n * (n-1) * float(weights.mean())**2
    observed_probability = observed_t / n
    # Both samples are given the binomial variance of the larger of the two
    # estimates of the bin probability. The observed estimate alone vanishes
    # in a bin that drew no model event, and the reference estimate alone
    # understates the error when its bin fluctuates low. The reference term
    # keeps its weights through the design factor: its variance divided by
    # the binomial variance of its own estimate, or the Kish factor of all
    # weights for an empty bin. The variance is then symmetric under the
    # exchange of the two samples when the weights are equal.
    larger = np.maximum(observed_probability, probability)
    binomial = larger * (1-larger) / (n-1)
    own = probability * (1-probability) / (n-1)
    kish = n * w2 / float(weights.sum())**2
    design = np.divide(ref_var, own, out=np.full_like(own, kish), where=own > 0)
    variance = binomial * (1 + design)
    deviation = observed_probability - probability
    z = np.divide(deviation, np.sqrt(variance), out=np.zeros_like(deviation), where=variance > 0)
    z[(variance == 0) & (deviation != 0)] = float('inf')

    pool_expected = n * probability[-1] if has_pool else 0.0
    pool_effective = (target_t[-1]**2 / squared_t[-1]) if has_pool and squared_t[-1] > 0 else 0.0
    unresolved = not resolved.any() or (
        has_pool and observed_t[-1] >= 5 and (pool_expected < 5 or pool_effective < 5))
    result = {'z': z, 'joint': None, 'unresolved': unresolved, 'worst': (-1.0, ''), 'notes': []}
    names = ', '.join(axis.label for axis in axes)
    pooled = int((~resolved).sum())
    result['notes'].append('Joint shape tested in %d x %d bins of (%s), %s%s.'
                           % (side, side, names, label,
                              '; %d bins with fewer than 5 expected or effective draws pooled' % pooled
                              if pooled else ''))
    if unresolved:
        result['notes'].append('The pooled bins of (%s) hold %d model draws but too few '
                               'reference draws; increase samples to resolve them.'
                               % (names, observed_t[-1]))
    worst = int(np.argmax(np.abs(z)))
    if has_pool and worst == len(z) - 1:
        where = 'the %d pooled bins' % pooled
    else:
        i, j = np.unravel_index(np.flatnonzero(resolved)[worst], (side, side))
        where = '%s in [%.3g, %.3g], %s in [%.3g, %.3g]' % (
            axes[0].label, edges[0][i], edges[0][i+1], axes[1].label, edges[1][j], edges[1][j+1])
    result['worst'] = (float(abs(z[worst])), '%s: %s, z=%.2f' % (label, where, z[worst]))
    try:
        result['joint'] = _joint_shape_test(
            observed_probability, probability, squared_t, n, float(weights.mean()))
    except np.linalg.LinAlgError:
        result['unresolved'] = True
        result['notes'].append('Joint covariance of (%s) could not be resolved.' % names)
    moments = {}
    for column, axis in enumerate(axes):
        if axis.periodic:
            moments['cos' + axis.name] = (np.cos(actual[:, column]), np.cos(reference[:, column]))
            moments['sin' + axis.name] = (np.sin(actual[:, column]), np.sin(reference[:, column]))
        else:
            moments[axis.name] = (actual[:, column], reference[:, column])
    result['moments'] = {'%s_%s' % (name, label): _moment_z(obs, ref, weights)
                         for name, (obs, ref) in moments.items()}
    return result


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
