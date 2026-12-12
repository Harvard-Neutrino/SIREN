# Final-state proposals

A final-state proposal is a distribution from which the injector draws the
final state of one interaction signature. Register it on the injection process
with `SetFinalStateProposal`. The weighter compares its density with the
physical density in a common measure. Only injection processes hold proposals.
The physical density always comes from the interaction models.

For a two-body decay, register a mixture on an existing injection process:

```python
from siren import injection as inj

process.SetFinalStateProposal(signature, inj.MixtureProposal(
    [inj.PhysicalDecayProposal(model, signature), inj.Isotropic2BodyProposal()],
    [0.3, 0.7],
))
```

The [runnable archive example](../resources/examples/phase_space_archive.py)
sets up a Dirac HNL dipole decay, generates and weights a batch, and reloads
the injector and weighter. Run it with
`python resources/examples/phase_space_archive.py`. It uses the C++ bindings
`siren.injection._Injector` and `siren.injection._Weighter` directly, with a
fixed vertex and no detector or beam exposure.

## Weighting modes

The weighting mode states how the position of a vertex enters the event weight.
Each process has its own mode, so the primary vertex and each type of secondary
vertex are set separately. The mode acts only on the physical side of the
weight, so set it on the physical process given to the weighter. It does not
change how the injector samples, and it does not change the generation density.
The default is `Propagated()`.

Use `Propagated()` when the particle travels through the detector and SIREN
samples where it interacts or decays. The weight then includes two position
factors. The first is the probability that the particle interacts or decays
between the injection bounds of the vertex distribution. The second is the
probability density of the vertex position along that path. A particle that
scatters needs material in the detector model.

Use `Fixed()` when the vertex position is given and does not result from
transport in SIREN. Examples are a decay position read from an external table,
and a study of the final state alone. The weight omits both position factors.
It keeps the probability of the signature. This is the interaction density of
the candidates with that signature, divided by that of all candidates.

In both modes the weight is zero if no candidate has an interaction density at
the vertex. The event cannot occur there.

Three points follow from this:

- A primary vertex read from an external table (`PrimaryExternalDistribution`)
  requires `Fixed()`. The weighter raises a `ConfigurationError` for any other
  mode.
- A weight computed with `Fixed()` does not contain the probability that the
  particle reaches the vertex and interacts there. It is an event rate only if
  the supplied positions already account for that probability.
- The generation density always contains the density of the vertex distribution
  that drew the position. A table of external points has density one. A
  geometric sampler, such as `SphereVolumePositionDistribution`, has a density
  per unit volume. With `Fixed()` no physical position factor balances it, so
  list the same distribution object in the physical process, as the example
  does. It is then left out of both sides.

## Densities and measures

A proposal provides `Sample`, `Density`, `Topology` and `Measure`. A mixture
draws proposal *i* with probability `weights[i]`, normalized to sum to one. Its
density at a point is the weighted sum over all its proposals. Each proposal
must therefore define its density at points drawn by the others. Omitting
the weights gives uniform probabilities, and `SetWeights(weights)` replaces
them. A mixture is itself a proposal. It can be registered for a signature, or
used as one entry of another mixture. A single proposal can also be registered
without a mixture around it.

Every density is differential in a declared measure. For example,
`CosThetaRest` is a density per rest-frame `cos(theta)`, with a uniform azimuth
integrated out. Converting it to `SolidAngleRest` divides by `2*pi`. The
reverse conversion would need an integral over azimuth, so it is rejected.

Densities declared in different measures are compared in one of those
measures. `CommonMeasure` chooses it. It takes the first of the declared
measures, in a fixed order of preference, to which all the others convert.
Measures with an explicit azimuth come first in that order. A mixture and the
weighter both use this rule, and they raise `MeasureCompatibilityError` when
no declared measure receives all the others.

Interaction models declare their measure through `Measure()`, or through
`MeasureForSignature()` when signatures differ. The default is `Unspecified`.
Such a density mixes only with proposals of the same undeclared measure.
`HNLDipoleDecay`, `ElectroweakDecay` and the two-body decays of `HNLDecay`
declare `CosThetaRest`. The other built-in interactions do not declare a
measure yet.

## Failed attempts and normalization

Each `GenerateEvent()` call is one attempt. A retryable `InjectionFailure`
returns an empty tree, and `GetFailureLedger()` records the reason. The failed
draw is not replaced. Weights are normalized by the number of attempts,
including failed ones. Generate the whole batch before weighting it, because
the weights change while the attempt count grows. An empty tree cannot be
weighted. `SaveEvents` skips empty trees.

Several injectors can be pooled in one weighter. An injector whose generation
density is zero at an event contributes nothing to that event's weight. An
injector that has made no attempt adds nothing to the weight. If no injector
with attempts could have produced the event, an error is raised.

A distribution object listed in both processes, with equal interactions, is
evaluated once and left out of both sides of the weight. Two separate objects
are each evaluated on their own side, even if they are equal.

For a parent at rest, the built-in fixed, cone and isotropic direction
distributions assign probability one to its single momentum.

## Archives

Proposals, mixtures, injectors and weighters can be saved to archives and
pickled, together with the random-number state and the attempt counters. If
loading fails, the receiving object keeps its previous configuration. An
injector with a stopping-condition callback cannot be saved, because the
callback cannot be restored. See [random-engine archives](random_archives.md)
for the conditions under which a random stream resumes. Do not load pickles or
SIREN archives from untrusted sources.

## C++ header

`SignatureAndFinalStateProbability` is declared in
`SIREN/injection/FinalStateProbability.h`. It replaces `CrossSectionProbability`
from `SIREN/injection/WeightingUtils.h` and takes the same arguments. In Python,
`siren.injection.CrossSectionProbability` remains for one release and gives a
deprecation warning.

Momentum values and record conversions are described in
[four-momentum and records](four_momentum.md).

Selected decay channels, inclusive parent widths and the optional upstream
survival are described in [decay accounting](native_decay_accounting.md).

Directed decay and scattering proposals, fixed mappings and tiling are described in
[directed sampling](directed_sampling.md).
