# The keyword form

Earlier versions of SIREN describe the same simulation with arguments of the
`Injector` and of the `Weighter`. This form still works. The first example of
[configuration.md](configuration.md#a-first-simulation) reads as follows.

```python
injector = siren.Injector(
    attempts=1000,
    detector_model=detector,
    seed=1,
    primary_type=numu,
    primary_interactions=processes[numu],
    primary_injection_distributions=[
        siren.distributions.PrimaryMass(0),
        siren.distributions.PowerLaw(2, 1e3, 1e6),
        siren.distributions.IsotropicDirection(),
        siren.distributions.ColumnDepth(600, 600.0, siren.distributions.LeptonDepthFunction()),
    ],
)
trees = list(injector.generate())

weighter = siren.Weighter(
    injector,
    primary_physical_distributions=[
        siren.distributions.PowerLaw(2, 1e3, 1e6),
        siren.distributions.IsotropicDirection(),
    ],
)
weights = weighter.weight_all(trees)
```

The same arguments can be set as attributes after `Injector(attempts=N)` and
`Weighter()` are made, as the older example scripts do. The plan is always
given to the constructor. `number_of_events` is the older name of `attempts`
and gives a warning, as do the older counters `injector.attempts` and
`injector.injected_events`.

Each keyword corresponds to one part of the Vertex form:

| Keyword form | Vertex form |
|---|---|
| `Injector(primary_type=, primary_interactions=)` | `Vertex(particle, interactions)` |
| `Injector(primary_injection_distributions=)` | `Vertex(distributions=)` |
| `Injector(secondary_interactions=, secondary_injection_distributions=)`, two dictionaries by particle type | one Vertex per particle type in `secondaries=` |
| `Injector(stopping_condition=)` | `Vertex(expand=)` |
| `Injector(detector_model=)` | `Injector(detector=)`; both names are accepted |
| `Weighter(primary_physical_distributions=)` | `Weighter(physical_distributions=)` |
| `Weighter(primary_interactions=, secondary_interactions=)`, a list and a dictionary by particle type | `Weighter(physical_interactions=)`, one dictionary by particle, needed only if the models differ from the generating ones |
| `Weighter(secondary_physical_distributions=)`, a dictionary by particle type | no shorter name |
| not available | `Vertex(final_state=, generated_decays=, weighting=)` |

The keyword form differs from the Vertex form in two ways:

- **Daughters continue only with a stopping condition.**
  `stopping_condition(tree, parent, index)` returns `True` to end a daughter.
  Without one no daughter continues, and SIREN warns that the secondary
  processes are not used. In the Vertex form the daughters that have a Vertex
  continue.
- **Three features are missing.** A proposal for the final state, a selection
  of decays and a choice of the weighting mode are arguments of a Vertex only.

The `Weighter` is the same object in both forms. It accepts injectors of
either form, and the names of either column above.

The two forms cannot be mixed in one injector. One exception exists: an
injector with Vertex objects accepts `stopping_condition`. Without `expand` on
any Vertex it decides alone, as in the keyword form. With `expand` it can end
daughters that the rules continue.

# All arguments

Required arguments are marked. All others are optional.

## `siren.Vertex`

| Argument | Meaning |
|---|---|
| `particle` (required) | the particle type, as a name or a `ParticleType` |
| `interactions` (required) | one model or a list of models that generate the interaction |
| `distributions` (required for the primary) | the injection distributions, in the order they are sampled |
| `final_state` | a proposal or mixture from `siren.proposals`, or a dictionary from a model or signature to one |
| `generated_decays` | the decays that are generated |
| `weighting` | the weighting mode |
| `expand` | which daughters continue |

## `siren.Injector`, Vertex form

| Argument | Meaning |
|---|---|
| `detector` (required) | the detector model |
| `primary` (required) | the primary Vertex |
| `secondaries` | a list of secondary Vertices |
| `attempts` or `events` (one is required) | the plan of the run |
| `max_attempts` | the limit of attempts of a plan of events; default 1000 N |
| `seed` | the seed of the random number generator; a random seed if not given |
| `stopping_condition` | a function that ends daughters; with `expand`, of those that the rules continue |

## `siren.Injector`, keyword form

| Argument | Meaning |
|---|---|
| `attempts` or `events` (one is required) | as in the Vertex form; `number_of_events` is the older name of `attempts` |
| `detector_model` (required) | the detector model |
| `primary_type` (required) | the particle type of the primary |
| `primary_interactions` (required) | a list of models |
| `primary_injection_distributions` (required) | the injection distributions, in the order they are sampled |
| `secondary_interactions` | a dictionary from particle type to a list of models |
| `secondary_injection_distributions` | a dictionary with the same keys, from particle type to a list of distributions |
| `stopping_condition` | a function that ends daughters |
| `seed` | as in the Vertex form |

## `Injector.generate`, both forms

| Argument | Meaning |
|---|---|
| `on_failure` | `"count"` or `"raise"` |
| `on_shortfall` | `"warn"`, `"raise"` or `"ignore"` |

## `siren.Weighter`

| Argument | Meaning | If not given |
|---|---|---|
| `injectors` (required) | one injector or a list of injectors | |
| `physical_distributions` | the distributions of the primary in nature: the flux | the weight contains no flux |
| `physical_interactions` | a dictionary from particle to the models for the weight | the models of the injectors, which must agree |
| `event_factor` | a function of the tree, or a list of them, each of which multiplies its weight | no factor |

The older keywords state the same quantities separately for the primary and
by secondary type. A quantity given under both names is refused.

| Older keyword | Meaning | If not given |
|---|---|---|
| `detector_model` | the detector model | the detector of the first injector |
| `primary_type` | the particle type of the primary | the type of the injectors, which must agree |
| `primary_physical_distributions` | the same as `physical_distributions` | the weight contains no flux |
| `primary_interactions` | the physical models of the primary | the models of the injectors, which must agree |
| `secondary_interactions` | the physical models per secondary type, as a dictionary | the models of the injectors, which must agree |
| `secondary_physical_distributions` | physical distributions per secondary type, as a dictionary; normally empty, and SIREN warns otherwise, because the position and final state of a secondary are already weighted | none |
