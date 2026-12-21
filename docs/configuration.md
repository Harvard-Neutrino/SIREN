# Configuring a simulation

A SIREN simulation has three steps. You describe what each particle does, an
`Injector` generates events from that description, and a `Weighter` gives each
event its weight.

There are two ways to write the description.

| | Vertex form | Keyword form |
|---|---|---|
| A particle is described by | one `siren.Vertex` object | several arguments of the `Injector` and of the `Weighter` |
| Described in | this page | [keyword_form.md](keyword_form.md) |
| Use it for | new scripts | scripts written for earlier versions of SIREN |

One injector uses one of the two forms. This page describes the Vertex form.
Each section adds one feature to the first example.
[saving.md](saving.md) describes how to save and load a run.
[keyword_form.md](keyword_form.md) describes the keyword form and lists every
argument by object.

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
`siren.distributions.SecondaryBoundedVertex`,
`siren.distributions.SecondaryPhysicalVertex` and
`siren.distributions.SecondaryDecayRange`. The third prefers positions from
which a daughter of given mass can reach a fiducial volume and decay or
interact in it. In the fragment, the decay point of the N4 is drawn inside the
fiducial volume, at most 25 m from where the N4 was produced.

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
  ordinary miss of the geometry, with `GenerationFailure`. A miss is ordinary
  at any depth. A secondary whose path holds no target is such a miss: the
  report lists it as `NoTargetsOnPath` at depth 1 for the "daughter of" its
  parent. The default `"count"` counts the failed attempt and continues.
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
