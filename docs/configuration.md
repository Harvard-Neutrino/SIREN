# Describing a simulation with Vertex objects

A `siren.Vertex` describes what happens to one particle type: which
interactions it can have, where they are generated, and what its physical flux
is. `siren.injection.Injector` generates events from one primary Vertex and any
number of secondary Vertices. `siren.injection.Weighter` reads the same objects
to compute the weights.

```python
primary = siren.Vertex(
    "N4",
    AsymmetricDecay(),
    distributions=[siren.dist.External("source.csv"),
                   siren.dist.BoundedPrimaryVertex(volume, 100)],
)
generator = siren.injection.Injector(
    detector=detector, primary=primary, events=100, seed=31)
trees = generator.generate()
weights = siren.injection.Weighter(generator).weight_all(trees)
```

The complete script is `resources/examples/authoring_vertex.py`. It defines a
decay model in Python, generates decays in a sphere, and compares the summed
weight with the analytic decay probability.
[Python interaction models](authoring.md) explains how to write the model.

The keyword form of `Injector` and `Weighter` (`primary_type`,
`primary_interactions`, `primary_injection_distributions`, and so on) remains.
One injector uses either Vertex objects or these keywords, not both. In the
keyword form, `stopping_condition` says which daughters continue. Without one
no daughter continues, and SIREN warns that the secondary processes are not
used.

## The arguments of a Vertex

- `particle`: the particle type, as a name or a `ParticleType`.
- `interactions`: the model or models used to generate the interaction.
- `distributions`: the injection distributions, in the order they are sampled.
  `position` adds a position distribution at the end of that list.
- `physical_distributions`: the physical flux factors, used only for the
  weight. SIREN never changes a physical range to match an injection range.
- `physical_interactions`: models for the weight, if they differ from
  `interactions`.
- `final_state`: how the final state is sampled. See the next section.
- `generated_decays`: generate only these decays. Keep all decay models of the
  particle in `interactions`, so that the lifetime uses the total width. See
  [decay accounting](decay_accounting.md).
- `weighting`: `PropagatedFromCreation()`, `Propagated()` or `Fixed()`. See
  [weighting](weighting.md).
- `expand` and `continue_if`: which daughters continue. See below.

## Final-state proposals

Without `final_state`, the final state is sampled by the model itself. A
proposal from `siren.proposals` samples it differently. The physical result is
the same, because the weight holds the ratio of the physical density to the
proposal density. A good proposal lowers the spread of the weights.

```python
from siren import proposals

siren.Vertex(..., final_state=proposals.isotropic())
siren.Vertex(..., final_state=0.3 * proposals.isotropic() + 0.7 * proposals.physical())
```

`proposals.isotropic()` is a two-body final state, uniform in solid angle in
the rest frame. `proposals.physical()` is the sampler of the model. A weighted
sum is a mixture: each final state is drawn from one term, chosen with a
probability proportional to its coefficient. The C++ classes are described in
[final-state proposals](final_state_proposals.md). That page also describes
`ProbeMixtureDensities`, which compares the terms of a mixture at a vertex
that you give.

## Secondary interactions

Give the Vertices of the daughters in `secondaries`. A daughter continues to
its own interaction if a secondary Vertex exists for its particle type. All
other daughters end there.

`expand` on the parent Vertex changes this rule:

- `expand=[siren.expand.child("N4")]` continues only the named daughter.
- `expand=[siren.expand.depth_below(n)]` continues every daughter that has a
  Vertex, while the depth of the parent is below `n`. The primary has depth 0.
- `expand=[]` continues no daughter.

`continue_if(tree, parent, index)` is an optional function. It returns False
to stop one daughter in one event.

SIREN refuses a configuration in which a secondary Vertex can never be
reached. It also refuses secondary Vertices without `expand` that would
continue each other without end. When the primary and a secondary Vertex have
the same particle type, each keeps its own rules.

## Generating events

An attempt is one draw from the injector. An event is an attempt that returned
a tree. A failure is an attempt that returned nothing. The injector reports the
three as `attempts`, `events` and `failures`, with attempts = events + failures.

`generate(attempts=N)` makes exactly N attempts and returns the events among
them. `generate(events=N)` repeats failed attempts until N events exist, up to
`max_attempts`. A count without a keyword is refused, because the two give
different statistics. With `attempts=N` the summed weight is an unbiased rate.
With `events=N` the summed weight overestimates the rate by a relative amount
of order (1 - acceptance) / N.

A count given to the constructor as `attempts=N` or `events=N` is the default
of `generate()`. With Vertex objects the constructor needs no count; give it to
`generate`. The older `number_of_events` sets no default, and neither does a
loaded file.

The counters grow over several calls until `reset()`. Compute the weights after
the last call, so that they divide by all attempts. `on_failure="raise"` stops
at the first failure that is not geometric. `on_shortfall="raise"` requires the
requested number of events. `report()` lists the attempts and the failures by
cause.

## Weighting several injectors

`Weighter(first, second, ...)` weights events from several injectors together.
The detector model, the physical interactions and the physical distributions
come from the first injector. An argument of `Weighter` replaces the value
taken from the injector. The injectors must use the same weighting mode for
each particle type. `event_factor` multiplies the physical density of the whole
event.

## Saving and loading

`Injector.save(path)` and `pickle` keep the processes, the proposals, the
`expand` rules and the state of the random number generator.
`Injector.load(path)` returns a new injector. `Weighter.save(path)` is needed
in addition when a Vertex has `physical_distributions` or
`physical_interactions`.

A model or distribution written in Python cannot be saved. Neither can
`event_factor`. A `stopping_condition` or `continue_if` function is kept by
`pickle` if the function itself can be pickled, and is refused by `save`. In
each of these cases SIREN raises `NotSerializableError` and names what could
not be stored.
