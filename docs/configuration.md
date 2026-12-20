# Configuring a simulation

A SIREN simulation has three steps. You describe what each particle does, an
`Injector` generates events from that description, and a `Weighter` gives each
event its weight.

There are two ways to write the description.

| | Vertex form | Keyword form |
|---|---|---|
| A particle is described by | one `siren.Vertex` object | several arguments of the `Injector` and of the `Weighter` |
| Described in | most of this page | [The keyword form](#the-keyword-form) |
| Use it for | new scripts | scripts written for earlier versions of SIREN |

One injector uses one of the two forms. This page describes the Vertex form
first. Each section adds one feature to the first example. The last two
sections describe the keyword form and list every argument by object.

## What a simulation computes

SIREN estimates how many events of one kind a flux of particles produces in a
detector. An event is one interaction or decay, together with the later
interactions and decays of the particles it produces. Four physical inputs
determine the answer:

1. **The flux.** How many particles arrive, with which energy and direction.
2. **The detector.** Its geometry and materials. They give the number density
   of each target along the path of a particle.
3. **The interaction models.** The total cross section or the decay width
   gives the probability to interact per unit path length. The differential
   cross section or decay distribution gives the final state.
4. **The chain.** What the produced particles do next.

Drawing events from the physical densities would be inefficient, because most
particles cross a detector without interacting. SIREN therefore draws each
event from generation densities that you choose, and corrects with a weight:

```
weight = P_phys / (N * P_gen)
```

`P_phys` is the physical probability density of the event. `P_gen` is the
density with which it was generated. `N` is the number of attempts. The sum of
the weights of a sample estimates the physical expectation. It is a number of
events when the flux carries its normalization.
[Event weights](weighting.md) defines every factor.

Each part of a script states one of these quantities:

| In the script | In the physics |
|---|---|
| `detector` | the geometry and the materials, and so the number density of each target along a path |
| `siren.Vertex` | one particle species, and how its interaction is generated |
| `particle` | the species |
| `interactions` | its cross sections and decay widths. The totals give the probability to interact per unit path length. The differential ones give the final state. |
| `distributions` | the generation density of the primary: its mass, energy and direction, and the position of its interaction. This is your choice. It decides the statistical precision, and the region that the result refers to. |
| `weighting` | how the source of the particles relates to the generated region: the source gives particles at the point where they are created, particles that arrive at the detector, or interaction positions. This decides which survival and interaction probabilities the weight contains. |
| `final_state` | the generation density of the final state, in place of the differential cross section or decay distribution |
| `generated_decays` | the decay modes that are generated. The lifetime still follows from the total width. |
| `secondaries` | the later interactions and decays of the produced particles |
| `expand` | which of the produced particles are followed |
| one `InteractionTree` | one event: the primary interaction and the later ones, each with its position and its four-momenta |
| `attempts` | `N` in the weight |
| `siren.Weighter` | evaluates the weight of an event |
| `physical_distributions` | the flux: the physical spectrum and angular distribution of the primary, with the normalization |
| `physical_interactions` | the cross sections and decay widths of nature, where they differ from the ones used to generate |

## A first simulation

The example generates charged-current interactions of muon neutrinos in
IceCube. Energies are in GeV and lengths in meters.

```python
import siren

# 1. The detector and the interaction model.
detector = siren.load_detector("IceCube")
processes, _ = siren.load_processes(
    "CSMSDISSplines",
    primary_types=["NuMu"],     # muon neutrino, ParticleType.NuMu
    target_types=["Nucleon"],   # isoscalar nucleon, ParticleType.Nucleon
    isoscalar=True,
    process_types=["CC"],
)
numu = siren.particles.resolve("NuMu")   # the key of processes

# 2. What a muon neutrino does, and how its interactions are generated.
primary = siren.Vertex(
    "NuMu",                     # muon neutrino
    processes[numu],
    distributions=[
        siren.distributions.PrimaryMass(0),
        siren.distributions.PowerLaw(2, 1e3, 1e6),
        siren.distributions.IsotropicDirection(),
        siren.distributions.ColumnDepth(600, 600.0, siren.distributions.LeptonDepthFunction()),
    ],
)

# 3. Generate and weight.
injector = siren.Injector(
    detector=detector, primary=primary, attempts=1000, seed=1)
trees = list(injector.generate())
weights = siren.Weighter(injector).weight_all(trees)
```

In physical terms, the script states the following:

- `processes[numu]` holds the charged-current deep-inelastic cross sections of
  a muon neutrino on an isoscalar nucleon, read from spline tables.
- `PrimaryMass(0)` gives the neutrino zero mass.
- `PowerLaw(2, 1e3, 1e6)` draws the energy from a spectrum proportional to
  E^-2 between 1 TeV and 1 PeV.
- `IsotropicDirection()` draws the direction uniformly in solid angle.
- `ColumnDepth(600, 600.0, LeptonDepthFunction())` draws the interaction
  point. The path of the neutrino crosses a disk of radius 600 m around the
  origin at a uniformly drawn point. The interaction lies on this path, within
  600 m on either side of the disk. On the incoming side the path is extended
  by the range of the muon, so that muons that enter the detector from outside
  are included. Along the path the point follows the interaction probability.

This is everything that a simulation requires:

- **A Vertex** with a particle type, at least one interaction model, and
  `distributions` that give the energy, the direction and the position.
- **An Injector** with a detector, the primary Vertex and the plan of the run,
  here exactly 1000 attempts.
- **A Weighter** made from the injector.

`trees` is a list with one `InteractionTree` per event. `weights` is a NumPy
array with one weight per event.

A particle is given by a name such as `"NuMu"`, a `ParticleType`, or a PDG
(Particle Data Group) code such as 14. The same holds for
`siren.particles.resolve`, `siren.particles.mass` and the `primary_types` and
`target_types` of the process loaders. The dictionaries that the loaders return use `ParticleType`
as the key.

The `distributions` are sampled in the order given. A distribution may need a
quantity that an earlier one sets: `ColumnDepth` needs the mass, the energy and
the direction, so it comes last. SIREN names the missing quantity if the order
is wrong.

Each class of `siren.distributions` has a short name: the long name without
`PositionDistribution` or `Distribution`. For example,
`siren.distributions.ColumnDepth` is
`siren.distributions.ColumnDepthPositionDistribution`. Both names work in both
forms. One class has no short name:
`VertexPositionDistribution`, whose short name would be `Vertex`, the name of
`siren.Vertex`.

## Adding the physical flux

The `distributions` of a Vertex say how events are generated. They are chosen
for efficiency. The flux is the spectrum and the angular distribution of the
particles in nature. It is given to the `Weighter` as
`physical_distributions`. The weight of an event contains the physical density
of its energy and direction, divided by the generation density. Without
`physical_distributions` the weight contains no flux and is not a physical
rate.

```python
generated = siren.distributions.PowerLaw(1, 1e3, 1e6)   # more events at high energy
physical = siren.distributions.PowerLaw(2, 1e3, 1e6)    # the spectrum of the flux
direction = siren.distributions.IsotropicDirection()

primary = siren.Vertex(
    "NuMu",
    processes[numu],
    distributions=[
        siren.distributions.PrimaryMass(0),
        generated,
        direction,
        siren.distributions.ColumnDepth(600, 600.0, siren.distributions.LeptonDepthFunction()),
    ],
)
injector = siren.Injector(
    detector=detector, primary=primary, attempts=1000, seed=1)
trees = list(injector.generate())

weighter = siren.Weighter(
    injector, physical_distributions=[physical, direction])
weights = weighter.weight_all(trees)
```

Here the events are generated from a spectrum proportional to E^-1, and each
weight contains the ratio of the E^-2 spectrum to it. The direction is the
same object on both sides, so its density cancels. SIREN never changes a
physical range to match an injection range.

The spectra above are probability densities. To give the flux its
normalization, add `siren.distributions.NormalizationConstant(value)` to
`physical_distributions`. Every weight is multiplied by this value, and the
summed weight is then a number of events. [Event weights](weighting.md)
defines each factor of the weight.

The flux is not a property of the generated events, so a Vertex does not hold
it. The same events can be weighted to another flux with another `Weighter`:

```python
steeper = siren.distributions.PowerLaw(3, 1e3, 1e6)
other_weights = siren.Weighter(
    injector, physical_distributions=[steeper, direction]).weight_all(trees)
```

## Adding secondary interactions

A particle produced in the primary interaction can interact or decay as well.
An example is a heavy neutral lepton, the particle type `N4` in SIREN, that
is produced in a neutrino scattering and decays some meters downstream.
Describe each such particle type with its own Vertex, and give these to the
injector as `secondaries`.

```python
primary = siren.Vertex("NuMu", upscattering, distributions=[...])
heavy = siren.Vertex(
    "N4",
    decays,
    distributions=[siren.distributions.SecondaryBoundedVertex(fiducial_volume, 25)],
    expand=[],
)
injector = siren.Injector(
    detector=detector, primary=primary, secondaries=[heavy], attempts=1000, seed=1)
```

The fragment does not show the two models, the fiducial volume and the
distributions of the primary.

A secondary Vertex needs a position distribution only, because its energy and
direction come from the parent interaction. `expand=[]` states that the
daughters of the N4 decay end. The position distributions for secondaries are
`siren.distributions.SecondaryBoundedVertex` and `siren.distributions.SecondaryPhysicalVertex`. In the fragment,
the decay point of the N4 is drawn inside the fiducial volume, at most 25 m
from where the N4 was produced.

Each secondary vertex adds its own physical factors to the weight of the
event. With the default weighting mode there are four:

- the probability that the particle survives from its production point to
  the region where the vertex is generated;
- the probability that it interacts or decays there;
- the probability of the decay mode or scattering process;
- the density of the final state.

A daughter continues to its own interaction if a secondary Vertex exists for
its particle type. All other daughters end. This rule needs no argument.

### Changing which daughters continue

`expand` on the parent Vertex replaces the rule above.

| Argument of the parent Vertex | Daughters that continue |
|---|---|
| not given | every daughter that has a Vertex |
| `expand=[siren.expand.child("N4")]` | only the named daughter |
| `expand=[siren.expand.depth_below(n)]` | every daughter that has a Vertex, while the depth of the parent is below `n`; the primary has depth 0 |
| `expand=[]` | none |

`stopping_condition(tree, parent, index)` of the injector, given together
with `expand`, can end a daughter that the rules continue in one event. It
returns `True` to end the daughter. It cannot continue a daughter that the
rules end.

SIREN refuses two kinds of configuration. The first has a secondary Vertex
that can never be reached. The second has secondary Vertices that would
continue each other without end, through `child()` rules or through Vertices
without `expand`. End such a chain on one of its Vertices with `expand=[]` or
with `expand=[siren.expand.depth_below(3)]`. When the primary and a
secondary Vertex have the same particle type, each keeps its own rules.

## Sampling the final state differently

By default the final state is drawn from the interaction model itself, which
means from its differential cross section or decay distribution.
`final_state` draws it from a proposal of `siren.proposals` instead. The
physical result is the same, because the weight contains the ratio of the
density of the model to the density of the proposal. A good proposal lowers
the spread of the weights. A typical use is a decay whose daughters rarely
reach the detector under the physical distribution.

```python
from siren import proposals

siren.Vertex(..., final_state=proposals.isotropic())
siren.Vertex(..., final_state=0.3 * proposals.isotropic() + 0.7 * proposals.physical())
siren.Vertex(..., interactions=[dipole_decay, three_body_decay],
             final_state={dipole_decay: proposals.isotropic()})
```

A single proposal applies to every generated channel of the Vertex. A
dictionary names channels: a key is a model, which stands for all its
signatures, or one signature. A channel that the dictionary does not name
uses the sampler of its model. A key that is no channel of the Vertex, or a
channel named twice, is an error.

- `proposals.isotropic()` is a two-body final state, uniform in solid angle in
  the rest frame.
- `proposals.physical()` is the sampler of the model.
- A weighted sum is a mixture. Each final state is drawn from one term, chosen
  with a probability equal to its coefficient. The coefficients must sum to 1,
  for example `0.3 * proposals.isotropic() + 0.7 * proposals.physical()`.

[Final-state proposals](final_state_proposals.md) describes the C++ classes.
It also describes `ProbeMixtureDensities`, which compares the terms of a
mixture at a vertex that you give.

## Other options of a Vertex

Each of these changes one default. None is required.

| Argument | Default | Use it to |
|---|---|---|
| `distributions` of the primary | `PrimaryMass` of the particle | give another mass. If no distribution gives the mass, SIREN adds `PrimaryMass` with the mass that it knows for the particle. It warns when that mass comes from `siren.particles.define`. |
| `generated_decays` | every decay mode is generated | generate only some decay modes. Keep all decay models of the particle in `interactions`: the lifetime follows from the total width, and each event keeps the physical probability of its decay mode. See [decay accounting](decay_accounting.md). |
| `weighting` | `siren.PropagatedFromCreation()` | state how the source relates to the generated region. See the table below. |

The weighting mode decides which position factors the weight contains:

| Mode | The flux describes | The weight contains |
|---|---|---|
| `siren.PropagatedFromCreation()` | particles at the point where they are created | the survival up to the region where the vertex is generated, and the probability to interact or decay inside it |
| `siren.Propagated()` | particles that arrive at that region, for example a flux at the detector | the probability to interact or decay inside it |
| `siren.Fixed()` | the positions themselves, for example decay points read from a table | no position factor |

The first two modes differ only if the creation point lies before the region.
[The position of a vertex](weighting.md#the-position-of-a-vertex) gives the
formulas and the restrictions.

A Vertex accepts no other fields, so a misspelled argument is an error.
[Python interaction models](authoring.md) explains how to write a model in
Python. The script `resources/examples/authoring_vertex.py` defines a decay
model, generates decays in a sphere, and compares the summed weight with the
analytic decay probability.

## Generating events

An attempt is one draw from the injector. An event is an attempt that returned
a tree. A failed attempt returns nothing, for example because the path of the
particle misses the detector.

The weight divides by the number of attempts, not by the number of events.
The failed attempts are part of the distribution that was sampled, so leaving
them out would overestimate every weight.

The constructor of the injector takes the plan of the run:

| Plan | The run is complete |
|---|---|
| `attempts=N` | after exactly N attempts |
| `events=N` | when N events exist, or after `max_attempts` attempts (default 1000 N) |

The weight of an event divides by the total attempts of its run. With
`attempts=N` this is N, so an event can be weighted while the run continues.
With `events=N` it is the number of attempts made, so the weighter refuses
the events until the run is complete.

`injector.generate()` gives the events of the run, one at a time, until the
run is complete:

```python
for tree in injector.generate():
    ...
trees = list(injector.generate())   # all events at once
```

`generate` is a Python generator. It makes no attempt until a loop asks for
the first event, so `injector.generate()` alone does nothing. A loop that
stops early can continue the same run with a second call. Two arguments say
how the loop reacts. Neither changes a weight.

- `on_failure="raise"` stops at the first failed attempt that is not an
  ordinary miss of the geometry, with `GenerationFailure`. The default
  `"count"` counts the failed attempt and continues.
- `on_shortfall` applies when an `events=N` run reaches `max_attempts` with
  fewer than N events: `"warn"` (the default) gives an
  `InjectionShortfallWarning` when the loop ends, `"raise"` raises
  `InjectionShortfall`, and `"ignore"` does nothing. The run is complete in
  each case, and its weights divide by the attempts made. A plan of events
  has a small bias when N is small, described in
  [weighting.md](weighting.md#the-plan-of-a-run). Only the call that
  completes the run reports the shortfall. With `"raise"`, `list(injector.generate(...))` loses
  the trees made before the exception; a `for` loop keeps them.
  `generate_event()` reports no shortfall; `injector.progress` shows it.

`injector.plan` is the request (`attempts`, `events`, `max_attempts`).
`injector.progress` is what the run has made (`attempts`, `events`,
`finished`). `injector.total_attempts` is the number that divides the weights.
`report()` lists the failed attempts by cause.
`injector.reset(attempts=N)` or `injector.reset(events=N)` starts a new run of
the same injector, and the random number stream continues. The weights of the
earlier run are lost unless it was weighted or saved first; SIREN warns in
that case. [Weighting](weighting.md#the-plan-of-a-run) explains the run number
that each tree carries. [Errors](errors.md) lists the exceptions.

## Weighting

`Weighter(injector, physical_distributions=[...])` reads the detector and the
interaction models from the injector, and takes the flux as
`physical_distributions`.
`weighter.weight_all(trees)` returns all weights, and `weighter(tree)` returns
one. The sum of the weights of the events in a selection estimates the
expected number of events in that selection. The normalization of the flux
sets the scale of that number.

The injectors state how the events were generated. The `Weighter` states the
physical side. Four additions are possible:

- **Several injectors.**
  `Weighter([first, second], physical_distributions=flux)` weights events from
  several injectors together. The flux is stated once, for all of them. The
  injectors must state the same primary type, the same interaction models for
  each particle type, and the same weighting mode. Otherwise the weighter
  raises `ConfigurationError`. See
  [several injectors in one weighter](weighting.md#several-injectors-in-one-weighter).
- **Other physical models.** `physical_interactions={"N4": [other_decay]}`
  weights with models that differ from the generating ones. Name only the
  particle types that differ. Use it also when two injectors were generated
  with different models.
- **Another flux or parameter value.** Make another `Weighter` with the same
  injectors and another `physical_distributions` or `physical_interactions`.
  The events and the injectors do not change.
- **A factor for the whole event.** `event_factor` is a function of the tree,
  or a list of such functions. Each returns a number that multiplies the
  weight of the tree.

## Saving and loading

```python
siren.save("run.siren", {"injector": injector, "weighter": weighter})
saved = siren.load("run.siren")
```

`siren.save(path, obj, overwrite=False)` writes one object, or a list, tuple
or dictionary of objects. The file has three parts: the line
`SIREN-SAVE 1`, a header of one line of JSON text, and the pickle of the
object. The header records the class of the object, the run of each
injector, and the versions of SIREN, Python and NumPy. It also describes each
interaction model and each `event_factor` written in Python: the module, the
source file and its git commit, the source text with its SHA-256, and the
parameter values. The
source text is a record only. It is never executed.

- An existing file is replaced only with `overwrite=True`.
- The file is written under a temporary name and then renamed. A failed save
  leaves no partial file.
- An `event_factor` must be a function or a callable object of an importable
  module. A lambda function is refused. A function defined in the run script
  gives a warning. Only a script that defines the same name can read such a
  file.
- `siren.load(path)` warns when the file was written by another version of
  SIREN, or when the source of a model or a factor has changed since.
- `siren.load(path, header_only=True)` returns the header as a dictionary
  and does not read the object. `head -2 run.siren` shows it as well.
- The entry `runs` of the header lists each injector of the saved object,
  also those inside a Weighter. For each it gives `where`, for example
  `weighter.injectors[0]`, and the run identifier `run_id` as a hexadecimal
  string. A JSON reader keeps only 53 bits of an integer exactly. It also
  gives the `run_index`, the `plan`, the `progress`, and `total_attempts`,
  the number that divides the weights of the run. `total_attempts` is null
  for a plan of events that is not complete.
- `built_from` in each entry of `runs` describes the Vertex objects the
  injector was built from: particle, models, distributions, final_state,
  weighting and expand. An object without a readable form is named by its
  class, without its parameters: two `PowerLaw` distributions with different
  indices give the same text. The description is for reading only; nothing is
  rebuilt from it.
- A file that does not start with the line `SIREN-SAVE 1` is refused before
  anything is unpickled. So is a file whose object does not match the length
  and the SHA-256 recorded in the header, for example a truncated copy.

Loading the object unpickles it, which can run code that the file names.
Load only files that you or a trusted colleague wrote.

The injector keeps the processes, the proposals, the `expand` rules, the plan
and the progress of the run, and the state of the random number generator. A
loaded injector continues where the saved one stopped, and has no Vertex
objects. A model or distribution written in Python cannot yet be saved inside
an injector or a weighter. SIREN then raises `NotSerializableError` and names
what could not be stored.

The methods `injector.save(path)`, `Injector.load(path)`, `weighter.save(path)`
and `weighter.load(path)` are deprecated. They still read and write their own
files, which hold no `event_factor` and no `stopping_condition` function.

## The keyword form

Earlier versions of SIREN describe the same simulation with arguments of the
`Injector` and of the `Weighter`. This form still works. The first example
reads as follows.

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

## All arguments

Required arguments are marked. All others are optional.

### `siren.Vertex`

| Argument | Meaning |
|---|---|
| `particle` (required) | the particle type, as a name or a `ParticleType` |
| `interactions` (required) | one model or a list of models that generate the interaction |
| `distributions` (required for the primary) | the injection distributions, in the order they are sampled |
| `final_state` | a proposal or mixture from `siren.proposals`, or a dictionary from a model or signature to one |
| `generated_decays` | the decays that are generated |
| `weighting` | the weighting mode |
| `expand` | which daughters continue |

### `siren.Injector`, Vertex form

| Argument | Meaning |
|---|---|
| `detector` (required) | the detector model |
| `primary` (required) | the primary Vertex |
| `secondaries` | a list of secondary Vertices |
| `attempts` or `events` (one is required) | the plan of the run |
| `max_attempts` | the limit of attempts of a plan of events; default 1000 N |
| `seed` | the seed of the random number generator; a random seed if not given |
| `stopping_condition` | a function that ends daughters; with `expand`, of those that the rules continue |

### `siren.Injector`, keyword form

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

### `Injector.generate`, both forms

| Argument | Meaning |
|---|---|
| `on_failure` | `"count"` or `"raise"` |
| `on_shortfall` | `"warn"`, `"raise"` or `"ignore"` |

### `siren.Weighter`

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
