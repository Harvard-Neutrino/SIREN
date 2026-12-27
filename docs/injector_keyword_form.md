# The older keywords

Earlier versions of SIREN describe the same simulation with arguments of the
`Injector` and of the `Weighter`. These keywords still work and give a
`DeprecationWarning`. The first example of
[configuration.md](configuration.md#a-first-simulation) reads as follows with
them. The detector, the model and the flux are the objects of steps 1 and 2
there.

```python
injector = siren.Injector(
    attempts=1000,
    detector_model=detector,
    seed=1,
    primary_type=numu,
    primary_interactions=processes[numu],
    primary_injection_distributions=[
        siren.distributions.PrimaryMass(0),
        spectrum,
        direction,
        siren.distributions.ColumnDepth(800, 600.0, siren.distributions.LeptonDepthFunction()),
    ],
)
trees = list(injector.generate())

weighter = siren.Weighter(
    injector,
    primary_physical_distributions=[spectrum, direction, normalization],
)
weights = weighter.weight_all(trees)
```

SIREN reads the older keywords as the arguments that replace them:

| Older keyword | Read as |
|---|---|
| `Injector(primary_type=, primary_interactions=)` | `Vertex(particle, interactions)` |
| `Injector(primary_injection_distributions=)` | `Vertex(distributions=)` |
| `Injector(secondary_interactions=, secondary_injection_distributions=)`, two dictionaries by particle type | one Vertex per particle type in `secondaries=` |
| `Injector(detector_model=)` | `Injector(detector=)` |
| `Injector(number_of_events=)` | `Injector(attempts=)` |
| `Weighter(detector_model=)` | `Weighter(detector=)` |
| `Weighter(primary_physical_distributions=)` | `Weighter(physical_distributions=)` |
| `Weighter(primary_interactions=, secondary_interactions=)`, a list and a dictionary by particle type | `Weighter(physical_interactions=)`, one dictionary by particle type |
| `Weighter(primary_type=)` | nothing; it must be the primary type of the injectors |
| `Weighter(secondary_physical_distributions=)`, a dictionary by particle type | no newer name |

`Injector(stopping_condition=)` is not an older keyword. It is the
alternative to `Vertex(expand=)`.

An injector or weighter that is made with the older keywords differs in these
points from earlier versions:

- **All arguments are given when the object is made.** Earlier scripts made
  `Injector()` or `Weighter()` and then set attributes such as
  `injector.primary_type`. These attributes can still be read, and they cannot
  be set. Give the values to the constructor.
- **`injector.attempts` is removed.** Read `injector.progress.attempts` for the
  attempts made so far, and `injector.plan` for the plan of the run.
- **Daughters continue only with a stopping condition.**
  `stopping_condition(tree, parent, index)` returns `True` to end a daughter.
  Without one no daughter continues, and SIREN warns that the secondary
  processes are not used. With Vertex objects the daughters that have a Vertex
  continue.
- **One list of models describes a particle type in the `Weighter`.** The
  models of `primary_interactions` also describe a secondary of the primary
  type. If `secondary_interactions` gives other models for that type, the
  weighter raises a `ConfigurationError`. A secondary type that
  `secondary_interactions` does not name keeps the models of the injectors.
- **Three features need a Vertex.** A proposal for the final state, a
  selection of decays and a choice of the weighting mode are arguments of a
  Vertex only.

Older keywords for the processes and Vertex objects cannot be given to the
same injector.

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

## `siren.Injector`

| Argument | Meaning |
|---|---|
| `detector` (required) | the detector model |
| `primary` (required) | the primary Vertex |
| `secondaries` | a list of secondary Vertices |
| `attempts` or `events` (one is required) | the plan of the run |
| `max_attempts` | the limit of attempts of a plan of events; default 1000 N |
| `seed` | the seed of the random number generator; a random seed if not given |
| `stopping_condition` | a function that ends daughters; not together with `expand` |

## `siren.Injector`, older keywords

| Argument | Meaning |
|---|---|
| `number_of_events` | the older name of `attempts` |
| `detector_model` | the older name of `detector` |
| `primary_type` (required) | the particle type of the primary |
| `primary_interactions` (required) | a list of models |
| `primary_injection_distributions` (required) | the injection distributions, in the order they are sampled |
| `secondary_interactions` | a dictionary from particle type to a list of models |
| `secondary_injection_distributions` | a dictionary with the same keys, from particle type to a list of distributions |

## `Injector.generate`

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
| `detector` | the detector model for the weight | the detector of the injectors, which must agree |

## `siren.Weighter`, older keywords

A quantity given under both names is refused.

| Older keyword | Meaning |
|---|---|
| `detector_model` | the older name of `detector` |
| `primary_type` | the particle type of the primary; it must be the type of the injectors |
| `primary_physical_distributions` | the older name of `physical_distributions` |
| `primary_interactions` | the entry of `physical_interactions` for the primary type |
| `secondary_interactions` | the entries of `physical_interactions` for the secondary types, as a dictionary |
| `secondary_physical_distributions` | physical distributions per secondary type, as a dictionary; normally empty, and SIREN warns otherwise, because the position and final state of a secondary are already weighted |
