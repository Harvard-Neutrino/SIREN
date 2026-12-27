# All arguments

This page lists every argument of the objects in
[configuration.md](configuration.md), which explains them with examples. The
keywords of earlier versions are in
[injector_keyword_form.md](injector_keyword_form.md).

Required arguments are marked. All others are optional.

## `siren.Vertex`

| Argument | Meaning |
|---|---|
| `particle` (required) | the particle type, as a name, a `ParticleType` or a PDG code |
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
