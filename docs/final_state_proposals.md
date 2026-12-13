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

## Topologies and measures

The topology names the kind of process: a decay into two, three or more
daughters, or a scattering into two or three final particles. The measure
names the coordinates in which a density is differential. Table 1 lists the
measures. Here *s* is an invariant mass squared, Q² is the four-momentum
transfer squared, *x* is Bjorken *x*, and *y* is the inelasticity.

Table 1. Measures, their coordinates and the unit of a density in them.

| Measure | Coordinates | Unit | Index fields |
|---|---|---|---|
| `SolidAngleRest` | daughter direction in the rest frame (centre-of-mass frame for scattering) | sr⁻¹ | none |
| `CosThetaRest` | cos θ in the rest frame; uniform azimuth integrated | 1 | none |
| `SolidAngleLab` | direction of one daughter in the laboratory frame | sr⁻¹ | `daughter` |
| `Recursive2Body` | *s* of a pair, pair direction, daughter direction in the pair rest frame | GeV⁻² sr⁻² | `spectator`, `pair_first`, `pair_second` |
| `DalitzPair` | *s* of the pair, *s* of spectator and first pair daughter, pair direction, azimuth in the pair | GeV⁻⁴ sr⁻¹ rad⁻¹ | `spectator`, `pair_first`, `pair_second` |
| `Q2` | Q²; uniform azimuth integrated | GeV⁻² | none |
| `Q2Phi` | Q², azimuth | GeV⁻² rad⁻¹ | none |
| `FixedMassY` | *y* at a fixed final-state mass; uniform azimuth integrated | 1 | none |
| `FixedMassYPhi` | *y* at a fixed final-state mass, azimuth | rad⁻¹ | none |
| `BjorkenXY` | *x*, *y*; uniform azimuth integrated | 1 | none |
| `BjorkenXYPhi` | *x*, *y*, azimuth | rad⁻¹ | none |
| `Q2Y` | Q², *y*; uniform azimuth integrated | GeV⁻² | none |
| `Q2YPhi` | Q², *y*, azimuth | GeV⁻² rad⁻¹ | none |
| `Unspecified` | the model's own variables, not declared | not declared | none |

The index fields give the daughters that a measure refers to. For a
three-body state, `spectator` is the daughter outside the pair. A
`Recursive2Body` or `DalitzPair` measure with one choice of pair converts to
the same measure with another choice.

Table 2 lists the conversions for each topology. Densities convert within one
group of a row. A density that keeps the azimuth does not convert to a measure
that integrates it, because that would need an integral.

Table 2. Groups of measures that convert into each other.

| Topology | Groups |
|---|---|
| `Decay2Body` | {`SolidAngleRest`, `CosThetaRest`, `SolidAngleLab`} |
| `Decay3Body` | {`Recursive2Body`, `DalitzPair`}; {`SolidAngleRest`} |
| `DecayNBody` | {`SolidAngleRest`} |
| `Scatter2to2` | {`SolidAngleRest`, `Q2`, `Q2Phi`, `FixedMassY`, `FixedMassYPhi`}; {`BjorkenXY`, `BjorkenXYPhi`, `Q2Y`, `Q2YPhi`} |
| `Scatter2to3` | {`Recursive2Body`, `DalitzPair`}; {`SolidAngleRest`} |
| `Unspecified` | none |

A density in `Unspecified`, or in a measure outside every group of its
topology, does not convert. It combines only with densities in the same
measure.

Interaction models declare their measure for each signature through
`MeasureForSignature()`. The default is `Unspecified`.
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

## Four-momentum values and records

`SIREN/math/FourMomentum.h` provides `siren::math::FourMomentum`, a value type
backed by rk. Components are `(E, px, py, pz)` in GeV, with metric `(+,-,-,-)`.

```cpp
#include "SIREN/dataclasses/InteractionRecord.h"
#include "SIREN/math/FourMomentum.h"
using siren::math::FourMomentum;

auto recorded = record.PrimaryFourMomentum();
auto parent = FourMomentum::FromMass(record.primary_mass, recorded.Momentum());
auto daughter = FourMomentum::FromMass(daughter_mass, rest_momentum);
record.SetSecondaryFourMomentum(0, daughter.BoostToLab(parent));
```

Use `FromMass(mass, three_momentum)` for a particle whose mass is known. Use
`FromComponents(array)` for raw components, such as a spacelike transfer.
Boosts need a known mass for both the particle and the frame, so build both
with `FromMass`.

`InteractionRecord` returns its momenta as four-vectors with
`PrimaryFourMomentum()` and `SecondaryFourMomentum(i)`, and stores one with
`SetSecondaryFourMomentum(i, momentum)`. The fields `primary_momentum` and
`secondary_momenta` hold the same components as plain arrays.
