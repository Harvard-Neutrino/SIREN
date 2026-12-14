# Decay accounting

A long-lived particle often has many decay modes, and a study usually needs
only one or two of them. SIREN can generate only those decays and still give
each event its physical weight. For this it keeps three quantities apart:

- the **lifetime** of the parent, which follows from its inclusive width;
- the **branching fraction** of each decay;
- the **choice of decays** that the injector generates.

This page explains how each of them is given to SIREN and how each enters the
event weight. It also describes the probability that the parent survives from
the point where it is created to the detector. The page builds on
[Event weights](weighting.md) and
[Final-state proposals](final_state_proposals.md).

## Terms

- A **signature** is one decay mode or one scattering process: a parent, a
  target, and a list of daughters. The target of a decay is the type `Decay`.
- The **partial width** `Gamma_b` of a decay signature `b` is its width in GeV.
- The **parent width** `Gamma_parent` is the inclusive width of the parent in
  GeV. It includes decays that no model in the simulation describes.
- The **branching fraction** of a decay signature `b` is
  `Gamma_b / Gamma_parent`.
- The **creation point** is the position where the parent is produced. A
  record stores it as `primary_initial_position`.
- The **injection bounds** are the two ends of the segment of the path of the
  parent in which the injector places vertices.

The widths and the particle masses always come from the interaction models.
SIREN does not add a decay mode or a width of its own.

| To do this | Use |
|---|---|
| [Give the lifetime of a parent with decays that are not modeled](#how-siren-obtains-the-lifetime-of-the-parent) | `ParentDecayWidth` of a decay model |
| [Describe a two-body decay by its widths](#a-two-body-decay-with-known-widths) | `IsotropicTwoBodyDecay` |
| [Generate only some signatures](#generating-only-some-signatures) | `SetGeneratedSignatures`, `SetSkippedSignatures` |
| [Include the survival from the creation point](#survival-from-the-creation-point) | `VertexWeightingMode.PropagatedFromCreation()`, the default |

## How SIREN obtains the lifetime of the parent

Every decay model gives the partial width of each of its signatures. A model
can also declare the parent width. It returns this width from
`ParentDecayWidth(parent)`, where `parent` is a particle type. The default
return value is zero, which means that the model declares no parent width.

An `InteractionCollection` holds all models of one parent. It obtains the
parent width by one of two rules:

- **No model declares a parent width.** The parent width is the sum of the
  widths of all models. This is correct only if the models together describe
  every decay of the parent.
- **One or more models declare a parent width.** The declared value is the
  parent width. The decays that no model describes account for the
  difference between this value and the sum of the partial widths.

The parent width sets the decay length in the laboratory frame:

```
L = (p / m) * hbar c / Gamma_parent
```

Here `p` is the momentum of the parent and `m` its mass, both in GeV.
`hbar c` is in GeV m, so `L` is in m.

### The branching fraction in the weight

If the parent can only decay, the physical weight of an event with signature
`b` contains the factor

```
P(b) = Gamma_b / Gamma_parent
```

The same factor applies to a parent at rest. Such a parent has no decay
length, so SIREN compares the widths directly. A parent at rest cannot
scatter.

If the parent can also scatter, the decays compete with scattering. The
probability of a signature is then its interaction density divided by the sum
of the interaction densities of all signatures. With a declared parent width,
the sum also contains the density of the decays that no model describes:

```
P(b) = n_b / (sum of n_a over all signatures a + n_missing)

n_missing = (m / p) * (Gamma_parent - sum of Gamma_a over modeled decays) / (hbar c)
```

The interaction density `n` is in 1/m. For a decay it is the inverse of the
decay length of that signature. For scattering it is the number density of
the target times the cross section.

### Checks of the widths

SIREN raises a `ConfigurationError` if the widths are not consistent:

- A declared parent width is negative or not finite.
- Two models declare different parent widths.
- The partial widths together exceed the declared parent width.
- A width is negative or not finite.
- A parent at rest has a collection with a cross section.

The collection checks the declared parent widths when it is built. SIREN
checks the other widths at each vertex, for a parent at rest and for a parent
with a declared parent width. This check includes the signatures that are not
generated.

## A two-body decay with known widths

`IsotropicTwoBodyDecay` is a decay model for one two-body signature whose
widths are known numbers. The widths can come, for example, from a measured
lifetime and branching fraction. The two daughters are uniform in solid angle
in the rest frame of the parent. This is the angular distribution for a parent
with spin zero or without polarization. A decay with another angular
distribution needs its own model class.

```python
model = siren.interactions.IsotropicTwoBodyDecay(
    signature, partial_width, parent_width=None, masses=None, helicities=None)
```

| Argument | Meaning | If not given |
|---|---|---|
| `signature` | the parent and its two daughters | required |
| `partial_width` | width of this signature, in GeV | required |
| `parent_width` | parent width, in GeV | the model declares no parent width |
| `masses` | masses of the two daughters, in GeV | the masses of the particle table |
| `helicities` | helicities of the two daughters | zero |

The partial width must be positive. The parent width, if given, must be at
least the partial width. Otherwise the model raises a `ConfigurationError`.

The widths do not depend on the mass or the energy of the parent. If the
parent is lighter than the sum of the masses of the daughters, the injection
attempt fails with the reason `KinematicallyForbidden`.

## Generating only some signatures

By default the injector generates every signature of a parent. It chooses
among them in proportion to their interaction densities. Two methods of the
injection process restrict this choice:

```python
process.SetGeneratedSignatures([signature, ...])   # generate only these; None generates all
process.SetSkippedSignatures([signature, ...])     # generate all except these
```

A process uses one of the two lists at a time. Setting one list clears the
other. In Python, a call that clears a list that was set gives a
`UserWarning`. Both lists apply to decays and to scattering.

The lists change only the generation of events:

- The injector chooses among the generated signatures, in proportion to their
  interaction densities.
- The decay length, the interaction length and the physical weight use all
  signatures of all models.

Each event therefore keeps the physical probability of its signature. For
example, if only a decay with a branching fraction of 0.2 is generated, every
event has this decay, and every weight contains the factor 0.2. The weighted
sum then estimates the rate of this decay alone.

The lists belong to the injection process and not to the interaction
collection. The collection describes the physics, and the physical process
can use the same collection.

SIREN raises a `ConfigurationError` in these cases:

- The list of generated signatures is empty. Use `None` to generate all
  signatures.
- The list names a signature twice.
- The list names a signature that no model of the process has.
- The skipped signatures leave nothing to generate.

SIREN checks the list when it is set. A method that raises the error keeps the
previous choice. The models of a process can be replaced after the list is
set, so SIREN checks the list again at each vertex.

`GetGeneratedSignatures()`, `GetSkippedSignatures()` and
`GeneratesSignature(signature)` return the current choice. The functions
`SignatureProbability` and `SignatureAndFinalStateProbability` return physical
probabilities, so they do not use the two lists.

## Example

A parent `N4` has a parent width of 1e-16 GeV. One decay has 20% of this
width and is generated. A second decay has 30% of the width. It is modeled
but not generated. No model describes the remaining 50%.

The vertex position is fixed (`VertexWeightingMode.Fixed()`), so the weight
contains no position factors. The vertex distribution is the same object in
both processes, so its density cancels. Each of the `N` attempts then gets
the weight `0.2 / N`, and the weights sum to 0.2.

The example uses the classes `_Injector` and `_Weighter`, which take process
objects directly.

```python
import math
import siren
from siren import dataclasses as dc, distributions as dist
from siren import injection as inj, interactions as xs, utilities
from siren.math import Vector3D

P = dc.Particle.ParticleType
parent_width = 1e-16  # GeV

def signature_to(daughters):
    signature = dc.InteractionSignature()
    signature.primary_type = P.N4
    signature.target_type = P.Decay
    signature.secondary_types = daughters
    return signature

generated = signature_to([P.NuMu, P.Gamma])
other = signature_to([P.NuE, P.Gamma])
collection = xs.InteractionCollection(P.N4, [
    xs.IsotropicTwoBodyDecay(generated, 0.2 * parent_width, parent_width),
    xs.IsotropicTwoBodyDecay(other, 0.3 * parent_width, parent_width),
])

detector = siren.detector.DetectorModel()
process = inj.PrimaryInjectionProcess(P.N4, collection)
process.SetGeneratedSignatures([generated])
process.distributions = [
    dist.PrimaryMass(1.0), dist.Monoenergetic(2.0),
    dist.PrimaryNeutrinoHelicityDistribution(),
    dist.FixedDirection(Vector3D(0, 0, 1)),
    dist.SphereVolumePositionDistribution(siren.geometry.Sphere(1.0, 0.0)),
]
physical = inj.PhysicalProcess(P.N4, collection)
physical.weighting_mode = inj.VertexWeightingMode.Fixed()
physical.distributions = process.distributions

injector = inj._Injector(100, detector, process, utilities.SIREN_random(19))
weighter = inj._Weighter([injector], detector, physical)
events = [injector.GenerateEvent() for _ in range(100)]
assert all(event.tree[0].record.signature == generated for event in events)
assert math.isclose(sum(weighter.EventWeight(event) for event in events), 0.2,
                    rel_tol=1e-12)
```

## Survival from the creation point

A long-lived parent can be created far upstream of the injection bounds. The
weighting mode `VertexWeightingMode.PropagatedFromCreation()`, which is the
default, includes the probability that the parent survives from its creation
point to the first injection bound. Use `Propagated()` instead if the source
describes particles that arrive at the detector. The section
[The position of a vertex](weighting.md#the-position-of-a-vertex) describes
the modes and the vertex distributions that keep the creation point.

For a decay over a distance `d` from the creation point to the first injection
bound, the survival is

```
exp(-d / L)
```

with the decay length `L` from the parent width. The survival is therefore the
same for every signature of the parent. If the parent can scatter, the
material upstream also reduces the survival.

### Limits of the survival factor

SIREN raises a `WeightCalculationError` in these cases:

- The interaction depth from the creation point is negative or not a number.
- The survival is below the smallest normal double-precision number, about
  2.2e-308.
- The inverse of the weight overflows.

The product of several small factors can still become exactly zero. The event
then gets a weight of zero, and SIREN raises no error.

## Saving and loading

Injectors and weighters keep the settings of this page in binary archives and
under `pickle`. A restored injector continues the same random sequence; the
conditions are described in [Random-engine archives](random_archives.md).

| Class | Archive version | Older versions |
|---|---|---|
| `InjectionProcess` | 1: stores the generated and skipped signatures | 0 loads with all signatures generated |
| `VertexWeightingMode` | 1: stores the survival setting | 0 loads without survival, so a saved weighter keeps its weights |
| `PhysicalProcess` | 1: stores the weighting mode | 0 loads with `Propagated()` |
| `IsotropicTwoBodyDecay` | 0 | |
