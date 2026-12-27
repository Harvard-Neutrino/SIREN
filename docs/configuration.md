# Configuring a simulation

A SIREN simulation has three steps. You describe what each particle does, an
`Injector` generates events from that description, and a `Weighter` gives each
event its weight.

This page builds one example and adds one feature in each section. Other
pages continue from it:

- [weighting.md](weighting.md) defines every factor of the weight.
- [saving.md](saving.md) describes how to save and load a run.
- [authoring.md](authoring.md) explains how to write an interaction model in
  Python. The script
  [`resources/examples/authoring_vertex.py`](../resources/examples/authoring_vertex.py)
  defines a decay model, generates decays in a sphere, and compares the summed
  weight with the analytic decay probability. The script
  [`resources/examples/authoring_cross_section.py`](../resources/examples/authoring_cross_section.py)
  does the same for a cross section model.
- [errors.md](errors.md) lists the exceptions.
- [All arguments](#all-arguments), at the end of this page, lists every
  argument by object.
- [injector_keyword_form.md](injector_keyword_form.md) describes the keywords
  of scripts written for earlier versions.

## What a simulation computes

SIREN estimates how many events of one kind a flux of particles produces in a
detector. An event is one interaction or decay, together with the later
interactions and decays of the particles it produces. Four physical inputs
determine the answer:

1. **The flux.** How many particles arrive, with which energy and direction.
2. **The detector.** Its geometry and materials. They give the number density
   of each target along the path of a particle.
3. **The interaction models.** A model gives the total cross section of a
   scattering process, or the width of a decay mode. It also gives the
   differential cross section or the decay distribution, which determines the
   final state.
4. **The chain.** What the produced particles do next.

SIREN combines the detector and the models. For scattering, the probability
to interact per unit path length is the number density of the target times
the total cross section. For a decay it is the inverse of the decay length,
which follows from the total width and the momentum of the particle.

Drawing events from the physical densities would be inefficient, because most
particles cross a detector without interacting. SIREN therefore draws each
event from generation densities that you choose, and corrects with a weight:

```
weight = P_phys / (N * P_gen)
```

`P_phys` is the physical probability density of the event. `P_gen` is the
density with which it was generated. `N` is the number of attempts. The sum of
the weights of a sample estimates the physical expectation. It is a number of
events when the flux carries its normalization. For the units, see
[units of the resulting weights](#units-of-the-resulting-weights) below.
For every factor of the weight, see [event weights](weighting.md).

Each part of a script has a physical meaning:

| Part of the script | Physical meaning |
|---|---|
| `detector` | the geometry and the materials, and so the number density of each target along a path |
| `siren.Vertex` | one particle type, and how its interaction is generated |
| `particle` | the particle type |
| `interactions` | the interaction models of the particle type: total cross sections or decay widths, and the distributions of the final state |
| `distributions` | the generation density of the primary: mass, energy, direction and interaction position |
| `weighting` | what the source describes, and so which survival and interaction probabilities the weight contains |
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
IceCube, and weights them to an assumed flux. Energies are in GeV and lengths
in meters.

```python
import math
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

# 2. The flux: isotropic, proportional to E^-2 between 1 TeV and 1 PeV.
#    Assumed size: 1e-8 (E / GeV)^-2 per (GeV cm^2 s sr), for one year.
spectrum = siren.distributions.PowerLaw(2, 1e3, 1e6)
direction = siren.distributions.IsotropicDirection()
energy_integral = 1e-8 * (1 / 1e3 - 1 / 1e6)    # per (cm^2 s sr), from 1 TeV to 1 PeV
solid_angle = 4 * math.pi                       # sr
one_year = 365.25 * 24 * 3600                   # s
cm2_per_m2 = 1e4
neutrinos_per_m2 = energy_integral * solid_angle * one_year * cm2_per_m2
normalization = siren.distributions.NormalizationConstant(neutrinos_per_m2, unit="m^-2")

# 3. What a muon neutrino does, and how its interactions are generated.
primary = siren.Vertex(
    "NuMu",                     # muon neutrino
    processes[numu],
    distributions=[
        siren.distributions.PrimaryMass(0),
        spectrum,
        direction,
        siren.distributions.ColumnDepth(800, 600.0, siren.distributions.LeptonDepthFunction()),
    ],
)

# 4. Generate.
injector = siren.Injector(
    detector=detector, primary=primary, attempts=1000, seed=1)
trees = list(injector.generate())

# 5. Weight.
weighter = siren.Weighter(
    injector, physical_distributions=[spectrum, direction, normalization])
weights = weighter.weight_all(trees)
print(weights.sum())            # expected number of events in one year
```

In physical terms, the script states the following:

- `processes[numu]` holds the charged-current deep-inelastic cross sections of
  a muon neutrino on an isoscalar nucleon, read from spline tables.
- `PowerLaw(2, 1e3, 1e6)` is a spectrum proportional to E^-2 between 1 TeV and
  1 PeV, normalized to one.
- `IsotropicDirection()` is uniform in solid angle, normalized to one.
- `NormalizationConstant(neutrinos_per_m2, unit="m^-2")` is the flux
  integrated over the energy range, all directions and one year: about 40
  neutrinos per m^2.
- `PrimaryMass(0)` gives the neutrino zero mass.
- `ColumnDepth(800, 600.0, LeptonDepthFunction())` samples the interaction
  vertex along the path of the neutrino in a manner proportional to the
  interaction probability (for high-energy DIS this is roughly the column depth
  of the material). The path of the neutrino crosses a disk of radius 800 m
  around the origin at a uniformly drawn point. The interaction lies on this
  path, within 600 m on either side of the disk. On the incoming side the path
  is extended by the range of the muon, so that muons that enter the detector
  from outside are included.

The script has the three parts of every simulation:

- **A Vertex** with a particle type, at least one interaction model, and
  `distributions` that give the energy, the direction and the position. These
  are the generation densities. Here the energy and the direction are drawn
  from the flux itself.
- **An Injector** with a detector, the primary Vertex and the plan of the run,
  here exactly 1000 attempts.
- **A Weighter** made from the injector, with the flux as
  `physical_distributions`.

`trees` is a list with one `InteractionTree` per event. `weights` is a NumPy
array with one weight per event. Their sum is the expected number of
interactions in the generated region in one year, about 1250 for this assumed
flux. With 1000 attempts the statistical uncertainty of the sum is about 10%.

### Units of the resulting weights

In the weighting the usual desired unit is a dimensionless "number of events"
per incoming particle or per exposure period. Obtaining a dimensionless number
requires cancellation of all generation probability density factors with
corresponding physical probability density factors. The example above exactly cancels the energy and
direction density units, but the position density from `ColumnDepth` is not fully
canceled since the generation density is per unit volume and SIREN implicitly
compensates for this only with a physical density per unit length along the
path. The remaining per unit area factor is removed by the
`NormalizationConstant`, which carries the normalization of the flux integrated
over the energy range, over all directions and over the exposure. The resulting
summed weight is therefore dimensionless.

| `physical_distributions` | The summed weight estimates | Unit |
|---|---|---|
| not given | the effective area, integrated over the generated energies and directions | m^2 GeV sr |
| a spectrum and an angular distribution, each normalized to one | the effective area, averaged over the flux | m^2 |
| the same, with a `NormalizationConstant` | the number of events | none |

The effective area is the area of the disk times the probability that a
particle aimed at the disk interacts in the generated region. Averaged over
the flux of the script above, it is about 31 m^2.

The argument of `NormalizationConstant` is a number of particles per square
meter, `neutrinos_per_m2` in the script above. The area is perpendicular to
the direction of the particle.

SIREN works in fixed units: meters, GeV and steradians. It does not convert
values. `unit="m^-2"` states the unit of the number you give. Each
distribution of SIREN states the unit of its density in the same way. From
these the weighter works out the unit of the weights:

```python
print(weighter.weight_unit)     # 1; cross sections in cm^2, decay widths in GeV
```

The text starts with the unit of the weights. `1` is a number of events.
Without the `NormalizationConstant` the unit is `m^2`. Without any
`physical_distributions` it is `m^2 GeV sr`. The second part states the units
in which SIREN takes every cross section and every decay width.

Write a unit as names with whole-number powers, separated by spaces: `"m^-2"`
or `"GeV^-1 m^-2 s^-1"`. A name that SIREN does not use itself, such as `s`
or `POT` (protons on target), stays in the unit of the weights. A flux per
second then gives `s^-1`, events per second.

A value in another unit must be converted before you give it to SIREN.
`NormalizationConstant(4e-3, unit="cm^-2")` raises a `ConfigurationError`.
The message asks for the value in m^-2 and gives the factor, 1 cm^-2 = 10000
m^-2.

Stating a unit is optional. A value without a stated unit is taken as given.
The injector and the weighter then give an `UnstatedUnitWarning` that names
the value, and `weight_unit` names it as well.

A class that you write in Python states its unit as a class attribute. For a
distribution it is the unit of the density:

```python
class FlatSpectrum(siren.distributions.PrimaryEnergyDistribution):
    density_unit = "GeV^-1"
```

A cross section model states `cross_section_unit = "cm^2"` and a decay model
states `width_unit = "GeV"`. SIREN takes cross sections in cm^2 and decay
widths in GeV, and refuses another unit. Each model also states the unit of
its differential cross section or width, for example
`differential_cross_section_unit = "cm^2 sr^-1"`.
[Python interaction models](authoring.md) describes these attributes. The
distributions and models of SIREN have `density_unit`, `cross_section_unit`
and `width_unit` as well, for example
`siren.distributions.IsotropicDirection().density_unit` is `"sr^-1"`.

A tabulated flux read with `siren.load_flux(..., physically_normalized=True)`
carries its normalization already, so no `NormalizationConstant` is needed.
The summed weight then has the unit of the table without its area and energy.
A table in neutrinos per m^2 per GeV per proton on target, for example, gives
events per proton on target, and the unit in `weight_unit` is `POT^-1`. Such a
table holds for one detector position and one beam configuration.

To see where the area enters, print the factors of one weight:

```python
print(weighter.engine.EventWeightWithBreakdown(trees[0]))
```

For the first event of the script above, this prints:

```text
Event weight = 0.119003
Unit of the weight: 1
Units of the models: cross sections in cm^2, decay widths in GeV
Vertex at depth 0: particle 14, injector 0
  weighting convention: Scatter2to2, BjorkenXY
  generation = 4.67673e-10, product of:
      final state, P(signature) p(final state | signature)   3.53879       per dx dy [1]
      PrimaryMass                                            1             [1]
      ColumnDepthPositionDistribution                        1.32156e-10   [m^-3]
  physical = 5.56547e-08, product of:
      interaction probability, 1 - exp(-tau)                 1.494e-06     [1]
      vertex position along the path                         0.000265716   per dl [m^-1]
      survival from the creation point, exp(-tau)            1             [1]
      final state, P(signature) p(final state | signature)   3.53879       per dx dy [1]
      NormalizationConstant                                  1             [1]
      normalization of the physical distributions            39.6168       [m^-2]
  equal on both sides, left out of both: IsotropicDirection PowerLaw
```

The weight is the physical product, divided by the 1000 attempts times the
generation product. The energy and the direction have the same density on both
sides, so they are left out.

The factor of `ColumnDepth` is 1 / (pi (800 m)^2) times the position density
along the path, 2.66e-4 per m. The same density along the path is a physical
factor, so it cancels. The area of the disk remains. The normalization, 39.6
neutrinos per m^2, removes it.

The last column is the unit of each factor. A line marked
`[unit not stated]` belongs to a distribution or a normalization without a
stated unit. The same printout shows the factors of any other position
distribution.

### Naming a particle type

You can name a particle type in three ways:

- a string, such as `"NuMu"`
- a `siren.dataclasses.ParticleType`, such as `ParticleType.NuMu`
- a PDG (Particle Data Group) code, such as `14`

`siren.Vertex` accepts all three. So do `siren.particles.resolve`,
`siren.particles.mass`, and the `primary_types` and `target_types` arguments
of the process loaders.

The loaders return dictionaries whose keys are `ParticleType` values. The
example therefore converts the name once, with
`siren.particles.resolve("NuMu")`, and uses the result as the key.

### Listing the distributions

List the distributions in the order in which they should be sampled. A
distribution must come after the quantities that it depends on. `ColumnDepth`
depends on the mass, the energy and the direction, so it is last in the
example. If the order is wrong, `generate()` raises a `ConfigurationError`
that names the missing quantity.

You may leave out `PrimaryMass`. SIREN then uses the mass that it knows for
the particle type. For a particle that you added with
`siren.particles.define`, it also warns that it uses the mass given there.

Most distributions have a long name and a short name. The short name omits
the ending `PositionDistribution` or `Distribution`. For example,
`siren.distributions.ColumnDepth` and
`siren.distributions.ColumnDepthPositionDistribution` are the same class.
This page uses the short names. `VertexPositionDistribution` has only its
long name, because `Vertex` already means `siren.Vertex`.

If you misspell an argument of `siren.Vertex`, it raises a `TypeError` that
names the argument.

## Generating with another density than the flux

You do not have to generate events from the flux. Choose the `distributions`
of a Vertex for efficiency. The weights correct for the difference.

```python
# Proportional to E^-1: more events at high energy than the flux has.
generated_spectrum = siren.distributions.PowerLaw(1, 1e3, 1e6)

primary = siren.Vertex(
    "NuMu",
    processes[numu],
    distributions=[
        siren.distributions.PrimaryMass(0),
        generated_spectrum,
        direction,
        siren.distributions.ColumnDepth(800, 600.0, siren.distributions.LeptonDepthFunction()),
    ],
)
injector = siren.Injector(
    detector=detector, primary=primary, attempts=1000, seed=1)
trees = list(injector.generate())

weighter = siren.Weighter(
    injector, physical_distributions=[spectrum, direction, normalization])
weights = weighter.weight_all(trees)
```

Here the events are generated from an E^-1 spectrum and weighted to the E^-2
flux. The sum estimates the same number of events as before, now with a
statistical uncertainty of about 4%. The interaction probability grows with
energy, so the E^-1 spectrum follows the product of flux and interaction
probability more closely.

If you generate a narrower energy range than the flux has, the result covers
only the generated range. SIREN does not rescale the flux to it.

### Another flux for the same events

The flux belongs to the weighter, not to the events. To weight the same
events to another flux, create another `Weighter`:

```python
steeper = siren.distributions.PowerLaw(3, 1e3, 1e6)
other_weights = siren.Weighter(
    injector, physical_distributions=[steeper, direction]).weight_all(trees)
```

This weighter has no normalization constant. Its summed weight is the
effective area averaged over the steeper flux, in m^2.

## What the primary source flux describes

A flux can describe particles where they are created, or particles that
arrive at the detector. The weight needs to know which, because it decides
whether the survival up to the detector is part of the weight. You state this
with the `weighting` argument of a Vertex.

- `siren.PropagatedFromCreation()` is the default. The flux describes
  particles at the point where they are created, so the weight contains the
  survival up to the generated region.
- `siren.Propagated()` is for a flux of particles that arrive at that region.
- `siren.Fixed()` is for positions that are given, for example decay points
  read from a table. The weight then contains no position factor.

For the factors of each mode and the restrictions, see
[the position of a vertex](weighting.md#the-position-of-a-vertex).

In the first example, `ColumnDepth` records the start of the generated path
as the creation point. The survival factor is then 1. Absorption in the Earth
before the generated region is therefore not part of that weight.

## Adding secondary interactions

A particle produced in the primary interaction can interact or decay as well.
An example is a heavy neutral lepton, the particle type `N4` in SIREN. It is
produced in a neutrino scattering and decays some meters downstream. To
simulate this, write one Vertex for each such particle type, and pass them to
the injector as `secondaries`.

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

This fragment is not a complete script. It leaves out the two models, the
fiducial volume and the distributions of the primary. For a complete script,
see
[`resources/examples/example2/DipolePortal_MINERvA.py`](../resources/examples/example2/DipolePortal_MINERvA.py).
Its steps 1 to 4 define these objects, and its steps 5 and 6 generate and
weight.

A secondary Vertex needs only a position distribution, because its energy and
direction come from the parent interaction. In the fragment, the decay point
of the N4 is drawn inside the fiducial volume, at most 25 m from the point
where the N4 was produced. `expand=[]` tells SIREN not to follow the daughters
of the N4 decay.

You can choose among three position distributions for a secondary:

- `siren.distributions.SecondaryBoundedVertex` draws the point inside a
  fiducial volume, up to a maximum distance from the production point.
- `siren.distributions.SecondaryPhysicalVertex` draws the point along the
  whole path in the detector.
- `siren.distributions.SecondaryDecayRange` prefers points from which a
  daughter of a given mass can reach a fiducial volume and decay or interact
  in it.

Each secondary vertex adds its own physical factors to the weight of the
event. With the default weighting mode there are four:

- the probability that the particle survives from its production point to
  the region where the vertex is generated;
- the probability that it interacts or decays there;
- the probability of the decay mode or scattering process;
- the density of the final state.

By default, SIREN follows a daughter to its own interaction if you gave a
secondary Vertex for its particle type. It does not follow any other
daughter.

### Choosing which daughters are followed

To change the default, set `expand` on the parent Vertex.

| Argument of the parent Vertex | Daughters that SIREN follows |
|---|---|
| not given | every daughter that has a Vertex |
| `expand=[siren.expand.child("N4")]` | only the named daughter |
| `expand=[siren.expand.depth_below(n)]` | every daughter that has a Vertex, while the depth of the parent is below `n`; the primary has depth 0 |
| `expand=[]` | none |

If the choice is more complex, you can pass a function
`stopping_condition(tree, parent, index)` to the injector. It returns `True`
for a daughter that should not be followed in that event. Use it in place of
the `expand` rules: an injector does not accept both.

SIREN raises a `ConfigurationError` in two cases:

- A secondary Vertex can never be reached from the primary.
- A secondary Vertex without `expand` leads to its own particle type again. An
  example is a D meson that loses energy: the result is again a D meson. Such a
  chain may never end, so SIREN asks you to set `expand` on that Vertex.

If the physics ends the chain, name the daughter. This Vertex follows a D0
through every energy loss until it decays:

```python
siren.Vertex(
    "D0",
    [siren.interactions.DMesonELoss(),
     siren.interactions.CharmMesonDecay(primary_type=siren.particles.resolve("D0"))],
    distributions=[siren.distributions.SecondaryPhysicalVertex()],
    expand=[siren.expand.child("D0")],
)
```

SIREN does not check that a chain you name comes to an end. To stop it at a
fixed depth, use `expand=[siren.expand.depth_below(3)]`.

If the primary and a secondary Vertex have the same particle type, each keeps
its own rules.

## Generating events

We define an "attempt" as one draw from the injector (whether or not it is
successful), and we define an "event" as an attempt that returned a valid tree.
Some attempts will fail and return nothing, for example because the path of the
particle misses the detector.

Weights always contain a factor of `1 / attempts`.

### The plan of a run

You choose the size of a run when you create the injector:

- `attempts=N` makes exactly N attempts. You can weight events while the run
  is still going.
- `events=N` makes attempts until N events exist, or until `max_attempts`
  attempts (default 1000 N). Weight the events after the run is complete. The
  weighter raises an error before that, because the final number of attempts
  is not yet known.

For the number that divides the weights, and for the small bias of `events=N`
when N is small, see [the plan of a run](weighting.md#the-plan-of-a-run).

### The loop over the events

Call `injector.generate()` in a loop. It returns the events of the run one
at a time, until the run is complete:

```python
for tree in injector.generate():
    ...
trees = list(injector.generate())   # all events at once
```

`generate` is a Python generator. It makes no attempt until a loop asks for
the first event, so the call `injector.generate()` alone does nothing. If
your loop stops early, call `generate()` again to continue the same run. After
a complete run, `generate()` gives no events and SIREN warns you. Call
`reset` to start a new run, as described below.

Two arguments of `generate` control what happens when an attempt fails, and
when a run ends with too few events. Neither changes a weight.

| Argument | Value | What `generate` does |
|---|---|---|
| `on_failure` | `"count"` (default) | counts the failed attempt and continues |
| `on_failure` | `"raise"` | stops with `GenerationFailure` at the first failed attempt that is not a miss of the geometry |
| `on_shortfall` | `"warn"` (default) | gives an `InjectionShortfallWarning` when an `events=N` run ends with fewer than N events |
| `on_shortfall` | `"raise"` | raises `InjectionShortfall` in that case |
| `on_shortfall` | `"ignore"` | does nothing in that case |

For the details of both, see
[errors of `Injector.generate`](errors.md#generate).

### The state of a run

You can inspect a run at any time:

| Attribute or method | What it tells you |
|---|---|
| `injector.plan` | what you asked for: `attempts`, `events`, `max_attempts` |
| `injector.progress` | what has been done so far: `attempts`, `events`, `failures`, `finished` |
| `injector.total_attempts` | the number that the weights are divided by |
| `injector.report()` | the failed attempts, counted by cause |

To generate a second run with the same injector, call
`injector.reset(attempts=N)` or `injector.reset(events=N)`. The random number
stream continues, so the new run is independent of the first. To start the new
run from a seed of your choice, add it: `injector.reset(events=N, seed=2)`.
The seed of an earlier run would repeat the events of that run. Weight or save
the first run before you reset. Otherwise its weights can no longer be
computed, and SIREN warns you. Each tree carries the number of its run; see
[the plan of a run](weighting.md#the-plan-of-a-run).

## Weighting

Create a weighter from the injector and the flux:
`siren.Weighter(injector, physical_distributions=[...])`. The weighter takes
the detector and the interaction models from the injector.
`weighter.weight_all(trees)` returns the weights of all events, and
`weighter(tree)` returns the weight of one.

To get the expected number of events that pass a selection, sum the weights
of the selected events. The normalization of the flux sets the scale of that
number.

The injector describes how the events were generated. The weighter describes
the physics that you weight to. Beyond the basic call, a weighter can do four
more things:

- **Several injectors.**
  `Weighter([first, second], physical_distributions=flux)` weights events from
  several injectors together. The flux is stated once, for all of them. The
  injectors must state the same primary type, the same interaction models for
  each particle type, and the same weighting mode. Otherwise the weighter
  raises `ConfigurationError`. See
  [several injectors in one weighter](weighting.md#several-injectors-in-one-weighter).
- **Other physical models.** `physical_interactions={"N4": [other_decay]}`
  weights the events with models that differ from the ones used to generate
  them. Name only the particle types that differ. Use this also when two
  injectors were generated with different models.
- **Another flux or parameter value.** Make another `Weighter` with the same
  injectors and another `physical_distributions` or `physical_interactions`.
  The events and the injectors do not change.
- **A factor for the whole event.** `event_factor` is a function of the tree,
  or a list of such functions. Each returns a number that multiplies the
  weight of the tree.

## Generating more efficiently

Two arguments of a Vertex let you generate more of the events that matter to
you. They change how events are generated. The weights compensate, so the
physical result stays the same.

### Sampling the final state differently

By default, SIREN draws the final state from the interaction model itself:
from its differential cross section or its decay distribution. With
`final_state` you draw it from a proposal of `siren.proposals` instead. The
weight then contains the ratio of the density of the model to the density of
the proposal. A typical use is a decay whose daughters rarely reach the
detector under the physical distribution. A proposal that sends more of them
toward the detector gives a smaller statistical uncertainty for the same
number of events.

The example decays a heavy neutral lepton of mass 1 GeV and energy 2 GeV into
a neutrino and a photon, at points inside a sphere of radius 1 m. The photon
angle is drawn from the model in 30% of the decays and isotropically in 70%.

```python
import siren
from siren import proposals

decay = siren.interactions.HNLDipoleDecay(
    1.0, 1e-6,                  # mass in GeV, dipole coupling in GeV^-1
    siren.interactions.HNLDipoleDecay.ChiralNature.Dirac)
distributions = [
    siren.distributions.PrimaryMass(1.0),
    siren.distributions.Monoenergetic(2.0),
    siren.distributions.PrimaryNeutrinoHelicityDistribution(),
    siren.distributions.FixedDirection(siren.math.Vector3D(0, 0, 1)),
    siren.distributions.SphereVolume(siren.geometry.Sphere(1.0, 0.0)),
]
heavy = siren.Vertex(
    "N4",
    decay,
    distributions=distributions,
    final_state=0.3 * proposals.physical() + 0.7 * proposals.isotropic(),
    weighting=siren.Fixed(),    # the decay point is given
    expand=[],
)
injector = siren.Injector(
    detector=siren.detector.DetectorModel(), primary=heavy, attempts=1000, seed=19)
trees = list(injector.generate())
weights = siren.Weighter(
    injector, physical_distributions=distributions).weight_all(trees)
```

The weights sum to 1 within the statistical uncertainty: every particle
decays at its point, and the proposal changes only the photon angle.
The script
[`resources/examples/phase_space_archive.py`](../resources/examples/phase_space_archive.py)
is this example with a save and a load added.

`final_state` takes one proposal or a dictionary:

```python
final_state=proposals.isotropic()
final_state={dipole_decay: proposals.isotropic()}
```

A single proposal applies to every decay mode or scattering process of the
Vertex. Use a dictionary to give different proposals to different ones.

SIREN calls one decay mode or one scattering process a signature. A signature
is the parent, the target if there is one, and the list of daughters. A key
of the dictionary is either one signature, or a model, which stands for all
signatures of that model. A signature that the dictionary does not name is
drawn from its model. SIREN raises an error if a key is not a signature of
the Vertex, or if a signature is named twice.

Three kinds of proposal are available:

- `proposals.isotropic()` is a two-body final state, uniform in solid angle in
  the rest frame.
- `proposals.physical()` is the sampler of the model.
- A weighted sum is a mixture. Each final state is drawn from one term, chosen
  with a probability equal to its coefficient. The coefficients must sum to 1,
  for example `0.3 * proposals.isotropic() + 0.7 * proposals.physical()`.

For the C++ classes behind the proposals, see
[final-state proposals](final_state_proposals.md). That page also describes
`ProbeMixtureDensities`, which compares the terms of a mixture at a vertex
that you give.

### Generating only some decay modes

If you study one decay mode, you can generate only that mode. List it in
`generated_decays`. By default, every decay mode is generated.

Keep all decay models of the particle in `interactions`, also the ones that
you do not generate. The lifetime follows from the total width, and each
event keeps the physical probability of its decay mode. For the details, see
[decay accounting](decay_accounting.md).

## Scripts written for earlier versions

Earlier versions of SIREN describe a particle by several arguments of the
`Injector` and of the `Weighter`, for example `primary_type` and
`primary_interactions`. These older keywords still work and give a
`DeprecationWarning`. SIREN reads them as the Vertex objects of this page.
[injector_keyword_form.md](injector_keyword_form.md) lists them with the
argument that replaces each.

The configuration is given when the `Injector` or the `Weighter` is made.
Attributes such as `injector.primary_type` can be read and cannot be set.

## All arguments

Required arguments are marked. All others are optional.

### `siren.Vertex`

| Argument | Meaning |
|---|---|
| `particle` (required) | the particle type, as a name, a `ParticleType` or a PDG code |
| `interactions` (required) | one model or a list of models that generate the interaction |
| `distributions` (required for the primary) | the injection distributions, in the order they are sampled |
| `final_state` | a proposal or mixture from `siren.proposals`, or a dictionary from a model or signature to one |
| `generated_decays` | the decays that are generated |
| `weighting` | the weighting mode |
| `expand` | which daughters continue |

### `siren.Injector`

| Argument | Meaning |
|---|---|
| `detector` (required) | the detector model |
| `primary` (required) | the primary Vertex |
| `secondaries` | a list of secondary Vertices |
| `attempts` or `events` (one is required) | the plan of the run |
| `max_attempts` | the limit of attempts of a plan of events; default 1000 N |
| `seed` | the seed of the random number generator; a random seed if not given |
| `stopping_condition` | a function that ends daughters; not together with `expand` |

### `Injector.generate`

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
| `detector` | the detector model for the weight | the detector of the injectors, which must agree |
