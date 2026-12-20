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
weight = P_phys / (N * P_gen)
```

- `P_phys` is the physical probability density of the event. It is evaluated
  with the physical processes given to the weighter.
- `P_gen` is the probability density with which the injector generates the
  event. It is evaluated with the injection processes of the injector.
- `N` is the total number of attempts of the run that made the event. The
  [plan of the run](#the-plan-of-a-run) fixes it.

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

The weighting mode states what the source of the particles describes. SIREN
cannot read this from the events, so choose the mode that matches the source.

| Mode | The source gives | Position factors on the physical side |
|---|---|---|
| `siren.PropagatedFromCreation()` | particles at the point where they are created | survival up to the first injection bound; probability to interact or decay between the bounds; density of the position along that path |
| `siren.Propagated()` | particles that arrive at the first injection bound, for example a flux at the detector | probability to interact or decay between the bounds; density of the position along that path |
| `siren.Fixed()` | the position itself, for example a decay point read from a table | none |

`PropagatedFromCreation()` is the default. The weight keeps the signature
factor and the final-state factor in every mode.

Take a decay length `L`, a distance `d` from the creation point to the first
bound, and a path length `l` between the bounds. The probability to decay
between the bounds is

```
PropagatedFromCreation():  exp(-d / L) * (1 - exp(-l / L))
Propagated():              1 - exp(-l / L)
```

If the particle can scatter, the interaction depth along each path takes the
place of `d / L` and `l / L`. The detector model then needs target material
between the bounds.

Beyond about 708 lengths, `exp(-d / L)` is below the smallest double. A little
before that, the weight itself can fall below the smallest double. In both
cases the weight of the event is zero. Each weighter warns the first time this
happens; in Python the warning is a `WeightUnderflowWarning`.

The two modes differ only if the creation point lies before the first
bound. This is the case for a fiducial volume downstream of the creation
point, for a fixed target, and for a point source outside the detector model.
The column depth, range, decay range and volume position distributions start
the path at the first bound, so `d = 0` for them.

Set the mode on the Vertex of the particle:

```python
primary = siren.Vertex(siren.particles.NuMu, cross_sections,
                       distributions=distributions, weighting=siren.Propagated())
```

The injector stores the mode on the injection process of that particle, and
the weighter reads it there. In C++, or on `injector.engine`, set
`weighting_mode` of the injection process. A physical process has no mode. Set the
mode separately for the primary process and for each secondary process.
Injectors that are pooled in one weighter must state the same mode for the
primary and for each secondary type. Otherwise the weighter raises a
`ConfigurationError`. The mode does not change how the injector samples, and
it does not change the generation density in the weight.

`Propagated()` applies to a primary process only. A secondary particle is
created at the previous vertex, so its weight must include the survival
probability from that point. A secondary process therefore uses
`PropagatedFromCreation()` (the default) or `Fixed()`. The weighter raises a
`ConfigurationError` for `Propagated()` on a secondary.

With `PropagatedFromCreation()`, do not multiply the weight by the values of
`survival_probabilities` in later analysis code. The weight already contains
that factor.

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

Each draw of the injector is one attempt: one step of `injector.generate()`,
one call of `injector.generate_event()`, or one call of `GenerateEvent()` in
C++. An attempt can fail, for example when a sampled ray misses the detector
or a final state is kinematically closed. `generate()` gives no event for a
failed attempt; the other two return an empty tree. A failed attempt is not
replaced by another draw.

Weights are normalized by the number of attempts, including the failed ones.
The failed attempts are part of the distribution that was sampled, so leaving
them out would overestimate every weight. An empty tree cannot be weighted,
and `SaveEvents` skips empty trees.

## The plan of a run

The plan of a run fixes the number `N` that divides every weight of the run.
Give it when the injector is made, as `attempts=n` or as `events=n`.

| Plan | The run makes | `N` |
|---|---|---|
| `attempts=n` | exactly `n` attempts | `n`, known from the start |
| `events=n, max_attempts=m` | attempts until `n` events exist, at most `m` (default `1000 n`) | the attempts made, known when the run is complete |

`injector.total_attempts` is `N`. With a plan of attempts an event can be
weighted while the run continues, and its weight does not change. With a plan
of events `injector.total_attempts` raises an error until the run is
complete, and so does the weighter. `injector.progress.finished` states
whether the run is complete. The C++ injector, `injector.engine`, gives the
same numbers as `Plan()`, `Progress()`, `TotalAttempts()` and `Finished()`.

With a plan of attempts, an event can be weighted while the run continues, and
its weight does not change. A run that stops early is still divided by `n`, so
its weights are too small. The weighter and the save functions then warn once
per run, in Python with an `UnfinishedRunWarning`.

With a plan of events, an event can be weighted only when the run is complete.
The summed weight is slightly too large, because the run stops on an event. For
an event probability `p = 0.5` the excess is about 16% at `n = 3`; for large
`n` it is about `(1-p)/n`. Use a plan of attempts when `n` is small and the
rate matters.

`injector.reset(attempts=n)` or `injector.reset(events=n)` starts a new run
of the same injector with a new plan. The progress returns to zero and the
random stream continues. A reset warns when the run that ends made attempts
and was neither saved nor used by a weighter. The number of attempts of its
events is then lost.

Each tree records the run number of its injector in its header. `run_id` is a
random 64-bit number drawn once for each injector from the entropy source of
the operating system. `run_index` counts the resets. A weighter refuses a
tree whose `run_id` is that of one of its injectors and whose `run_index` is
another. That injector no longer holds the number of attempts of the earlier
run. `injector.engine.RunID()` and `RunIndex()` give the two numbers.

A copy of an injector is a new injector, with a new `run_id` and `run_index`
zero. This holds for `copy.copy` and `copy.deepcopy` in Python and for a copy
in C++. A saved injector keeps its run number when it is loaded, also through
`pickle`, so that it still matches its trees.

Worker processes need care. A pickled injector keeps its run number, so `k`
workers that each receive one share it. Each worker makes its own `N`
attempts, but a weighter built from one injector divides by `N`, not `k N`.
The summed weight is then `k` times too large. Build one weighter from the
injectors of all workers, as each worker returns or saves it after its run.
That weighter divides by the total of their attempts. Give each worker its own
random seed, or the workers repeat the same events.

`injector.report()` lists the failed attempts of the present run:

```python
report = injector.report()
print(report)                      # attempts, events and failures by cause
for row in report.by_vertex:
    print(row.depth, row.particle, row.reason_name, row.count, row.exemplar)
```

`depth` is zero for the primary vertex and counts up for secondaries. At depth
zero `particle` is the primary. Deeper it reads "daughter of" the parent,
because the failure record keeps the parent of the secondary that failed.
`reason_name` is one of `NoPathThroughVolume`, `NoTargetsOnPath`,
`NoColumnDepthSolution`, `KinematicallyForbidden` or `Unspecified`.
`report.last_failed_tree` is the tree of the most recent failed attempt, as
far as it got. In C++ the same record is `GetFailureLedger()` and
`GetLastFailedTree()`.

## Several injectors in one weighter

A weighter can be given several injectors that generate the same kind of
event in different ways, for example in different energy ranges or volumes.
The weight of an event then pools them:

```
weight = 1 / sum_i ( N_i * P_gen,i / P_phys,i )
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
