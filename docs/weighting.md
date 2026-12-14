# Event weights

An injector draws events from distributions chosen for efficiency, not from
the physical ones. The weighter assigns each event a weight that corrects for
this. A weighted sum over the sample then estimates a physical expectation.
The sum is a number of events when the physical process carries the
normalization of the flux, for example through a `NormalizationConstant`.

## The weight of one event

An event is a tree of vertices: the primary interaction or decay, and any
secondary ones. The weight of an event from a single injector is

```
weight = P_phys / (N × P_gen)
```

- `P_phys` is the physical probability density of the event. It is evaluated
  with the physical processes given to the weighter.
- `P_gen` is the probability density with which the injector generates the
  event. It is evaluated with the injection processes of the injector.
- `N` is the number of attempts the injector has made.

Both densities are products over the vertices of the tree. Each vertex
contributes these factors:

| Factor | Physical side | Generation side |
|---|---|---|
| Primary properties: energy, direction, mass, helicity | the physical distributions | the injection distributions |
| Position of the vertex | set by the weighting mode, see [below](#the-position-of-a-vertex) | the vertex distribution |
| Signature | the interaction density of this signature, divided by that of all signatures possible at the vertex | the same ratio, for the injection process |
| Final state | the density of the interaction model | the density of the [final-state proposal](final_state_proposals.md), or of the model if there is none |

The interaction density is the interaction probability per unit path length
at the vertex. For scattering it is the number density of the target times the
total cross section. For a decay it is the inverse of the decay length.

The weight is zero where the physical density is zero. In particular it is
zero if no interaction of the physical process can occur at the vertex.

For a primary at rest the direction is undefined. The fixed, cone and
isotropic direction distributions then assign probability one.

## The position of a vertex

The weighting mode states how the position of a vertex enters the physical
side of the weight. It also states what the source of the particles describes.
SIREN cannot read this from the events: two sources can give identical records
and still differ in normalization. Choose the mode that matches the source.

Two positions on the path of the particle enter the modes. The *creation
point* is where the particle is produced; a record stores it as
`primary_initial_position`. The *injection bounds* are the two ends of the
segment in which the injector places vertices. `tau_upstream` is the
interaction depth from the creation point to the first injection bound.

The weighting mode has three presets.

| Mode | What the source describes | Position factors on the physical side |
|---|---|---|
| `PropagatedFromCreation()` | particles at their creation point | survival to the first injection bound, `exp(-tau_upstream)`; probability to interact or decay between the bounds; density of the position along that path |
| `Propagated()` | particles that arrive at the first injection bound, for example a flux at the detector or a table that already contains the losses on the way | probability to interact or decay between the bounds; density of the position along that path |
| `Fixed()` | a given position that does not result from transport in SIREN | none |

`PropagatedFromCreation()` is the default. A particle that scatters then needs
target material in the detector model along its path.

When the creation point is the first injection bound, the two propagated
modes give the same weight. The column depth, range, decay range, sphere
volume and cylinder volume position distributions record the first bound as
the initial position. For them the two propagated modes agree.

The bounded and physical vertex distributions, of primaries and of
secondaries, keep the creation point as the initial position. The fixed
target distribution records a creation point inside the target. With a
fiducial volume downstream of the creation point, the two propagated modes
then differ by the factor `exp(-tau_upstream)`.

A point source records its origin as the initial position. With the origin
inside the detector model, the origin is the first bound and the two propagated
modes agree. With the origin outside the model, they differ by the factor
`exp(-tau_upstream)` of the path outside the model.

For a decay length `L`, a distance `d` from the creation point to the first
bound, and a path length `l` inside the bounds, the probability to decay
inside through a signature with branching fraction `B` is

```
B * exp(-d / L) * (1 - exp(-l / L))
```

`PropagatedFromCreation()` gives all three factors. `Propagated()` gives the
last two. If the particle can scatter, the material upstream also reduces the
survival.

`Fixed()` suits a decay position read from an external table, or a study of
the final state alone. The weight keeps the signature factor and the
final-state factor in every mode.

Set the mode on the physical process:

```python
from siren import injection as inj

physical_process.weighting_mode = inj.VertexWeightingMode.Fixed()
```

Each process has its own mode, so the primary vertex and each type of
secondary vertex are set separately. The mode does not change how the injector
samples, and it does not change the generation side of the weight.

A mode has three fields, one for each position factor:
`compute_interaction_probability`, `compute_position_probability` and
`survival_from_creation`. `PropagatedFromCreation()` sets all three.
`Propagated()` sets the first two. `Fixed()` sets none. In Python the fields
can be read but not assigned; choose a mode through one of the presets.

With survival from the creation point, note the following:

- If the path of a record misses the region of the vertex distribution, the
  record has no injection bounds, and its survival is one. The injector cannot
  generate such a record, so this value does not change the weight.
- The weight breakdown reports the factor as `survival_from_creation`.
- Do not multiply the weight by a survival factor a second time in later
  analysis code, for example by the values of `survival_probabilities`.

With `Fixed()`, note the following:

- The weight does not contain the probability that the particle reaches the
  vertex and interacts there. The weighted sum is an event rate only if the
  supplied positions already account for that probability.
- A primary vertex read from an external table (`PrimaryExternalDistribution`)
  requires `Fixed()`. The weighter raises a `ConfigurationError` for any other
  mode.
- The generation side still contains the density of the vertex distribution
  that drew the position. For a table of points this density is one. For a
  geometric sampler such as `SphereVolumePositionDistribution` it is a density
  per unit volume, and no physical position factor balances it. In that case
  list the same distribution object in the physical process, as described
  [below](#the-same-distribution-in-both-processes).

## Attempts and failures

Each call of `GenerateEvent()` is one attempt. An attempt can fail, for
example when a sampled ray misses the detector or a final state is
kinematically closed. A failed attempt returns an empty tree. It is not
replaced by another draw.

Weights are normalized by the number of attempts, including the failed ones.
The failed attempts are part of the distribution that was sampled, so leaving
them out would overestimate every weight.

In practice:

- Generate the whole sample before weighting it. The weight of an event
  changes while the number of attempts grows.
- An empty tree cannot be weighted, and `SaveEvents` skips empty trees.
- A loop that needs a fixed number of attempts counts attempts with
  `InjectionAttempts()`, not events.

The injector keeps a record of its failures:

```python
injector.InjectionAttempts()   # attempts made so far
injector.FailedEvents()        # failed attempts among them
for (depth, pdg, reason), (count, first_message) in \
        injector.GetFailureLedger().entries().items():
    print(depth, pdg, reason, count, first_message)
```

`depth` is zero for the primary vertex and counts up for secondaries. `pdg` is
the particle code of the primary at depth zero, and of the parent particle
deeper in the tree. `reason` is one of `NoPathThroughVolume`,
`NoTargetsOnPath`, `NoColumnDepthSolution`, `KinematicallyForbidden` or
`Unspecified`. `GetLastFailedTree()` returns the partial tree of the most
recent failure.

## Several injectors in one weighter

A weighter can be given several injectors that generate the same kind of
event in different ways, for example in different energy ranges or volumes.
The weight of an event then pools them:

```
weight = 1 / Σ_i ( N_i × P_gen,i / P_phys,i )
```

The sum runs over the injectors. The physical density carries an index
because its position factors depend on the injection bounds of each injector.

Three special cases follow from this formula:

- An injector that cannot generate the event, because its generation density
  is zero there, adds nothing to the sum.
- An injector that has made no attempt adds nothing to the sum.
- If no injector with attempts can generate the event, the weight is undefined
  and the weighter raises a `WeightCalculationError`.

The processes of a weighter must not change after it is built. If a process is
given another collection of interactions afterwards, the weighter raises a
`ConfigurationError`. Build a new weighter instead.

## The same distribution in both processes

If the same distribution object appears in the injection process and in the
physical process, its density cancels in the ratio. SIREN then evaluates it
only to check that the event lies where the distribution is nonzero. This
requires both processes to have the same interaction collection.

The rule applies to one shared object. Two separate objects are each evaluated
on their own side, even if they are equal.

## Inspecting a weight

`EventWeightWithBreakdown(event)` returns the weight together with the factors
of every vertex. Printing the result gives a table of those factors with their
units and measures:

```python
print(weighter.EventWeightWithBreakdown(event))
```

Where `EventWeight` would raise an error, the breakdown reports a total of
NaN and marks the vertex and the cause.

The errors named on this page are listed in
[generation and weighting errors](errors.md).
