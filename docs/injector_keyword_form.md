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
