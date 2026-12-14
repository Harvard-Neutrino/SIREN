# Decay accounting

A particle often has many decay modes, and a simulation usually needs only
one or two of them. Three quantities must then be kept apart:

- the **lifetime** of the parent, which follows from its inclusive width;
- the **branching fraction** of the decay that is generated;
- the **choice of which decays to generate**.

This page describes how SIREN takes each of them, and how a parent that was
created far upstream is weighted for its survival. In this page a *signature*
is one decay mode or one scattering process: a parent, a target (or "decay"),
and a list of daughters. The widths and the particle masses always come from
the interaction models. SIREN does not supply a missing decay mode or its
width.

The page builds on [Event weights](weighting.md) and
[Final-state proposals](final_state_proposals.md).

## The widths of a decay model

A decay model gives two kinds of width, both in GeV.

- The **partial width** of each of its signatures.
- Optionally the **parent width**: the inclusive width of the parent,
  including decays that no model in the simulation describes. A model returns
  it from `ParentDecayWidth(parent)`, where `parent` is the particle type.
  The default is zero, which means that the model does not declare it.

An `InteractionCollection` holds all models of one parent. It combines their
widths by one of two rules.

**No model declares a parent width.** The width of the parent is the sum of the
partial widths of all models:

```
Gamma_parent = sum of Gamma_b over all modeled signatures b
```

This is the rule of earlier versions of SIREN. It is correct only if the
models together describe every decay of the parent.

**At least one model declares a parent width.** That value is the width of the
parent. It sets the decay length:

```
L = (p / m) * hbar c / Gamma_parent
```

with `p` and `m` the momentum and mass of the parent. Two conditions apply,
and SIREN raises an error if either fails:

- all models that declare a parent width declare the same value;
- the sum of the partial widths does not exceed the parent width.

The collection compares the declared parent widths once, when it is built.

The physical weight of an event then contains the branching fraction of its
signature with respect to the parent width:

```
P(signature b) = Gamma_b / Gamma_parent
```

If the parent can also scatter, the decays that no model describes compete
with scattering and with the modeled decays. The probability of signature `b`
is then its interaction density divided by the total, where the total includes
the density of the missing width `Gamma_parent - sum of Gamma_b`.

A parent at rest has no decay length. SIREN then compares the widths directly,
so the branching fraction is the same as above. A parent at rest cannot
scatter, and SIREN raises an error if the collection has a cross section.

For a parent at rest, and for a parent with a declared parent width, SIREN
checks every width at each vertex. A width that is negative or not finite then
raises an error. This holds also for a signature that is not generated.

## A two-body decay with given widths

`IsotropicTwoBodyDecay` is a decay model for one two-body signature whose
widths are known numbers, for example from a measured lifetime and branching
fraction. The two daughters are uniform in solid angle in the rest frame of
the parent. This is the distribution of a spin-zero or unpolarized parent.

```python
model = siren.interactions.IsotropicTwoBodyDecay(
    signature, partial_width, parent_width=None, masses=None, helicities=None)
```

| Argument | Meaning | If not given |
|---|---|---|
| `signature` | the parent and its two daughters | required |
| `partial_width` | width of this signature, in GeV | required |
| `parent_width` | inclusive width of the parent, in GeV | the model declares no parent width |
| `masses` | masses of the two daughters, in GeV | the masses of the particle table |
| `helicities` | helicities of the two daughters | zero |

A decay with another angular distribution needs its own model class.

## Choosing which signatures are generated

By default the injector generates every signature of a parent, each in
proportion to its interaction density. Two methods of the injection process
change this:

```python
process.SetGeneratedSignatures([signature, ...])   # generate only these; None: all
process.SetSkippedSignatures([signature, ...])     # generate all but these
```

Only one of the two lists is in force at a time. A call to
`SetGeneratedSignatures` empties the list of skipped signatures. A call to
`SetSkippedSignatures` unsets the list of generated signatures, so that all
others are generated. In Python, a call that discards a list that was set
gives a `UserWarning`.

Both lists apply to decays and to scattering. They change generation only:

- The injector chooses among the generated signatures, in proportion to their
  interaction densities.
- The decay length, the interaction length and the physical weight still use
  all signatures of all models.

An event therefore keeps the physical probability of its signature. If only a
decay with a branching fraction of 20% is generated, every event has that
decay, and the weights of `N` attempts sum to 0.2.

The lists are set on the injection process, not on the interaction
collection, because the collection describes the physics and can be shared
with the physical process.

SIREN checks the list when it is set and again at each generated vertex.
It raises a configuration error in these cases, and a setter then keeps the
previous lists:

- the list of generated signatures is empty (use `None` to generate all);
- the list names a signature twice;
- the list names a signature that no model of the process has;
- the skipped signatures leave nothing to generate.

`GetGeneratedSignatures()`, `GetSkippedSignatures()` and
`GeneratesSignature(signature)` read the choice.

The functions `SignatureProbability` and `SignatureAndFinalStateProbability`
give physical probabilities. They do not use the two lists.

## Example

In this unit the settings are made on the process objects. Only the classes
`_Injector` and `_Weighter` accept these objects. The keywords of
`siren.Injector` follow in the next unit.

A parent has a width of 1e-16 GeV. One decay with 20% of the width is
generated. A second decay with 30% is modeled but not generated. The
remaining 50% is described by no model. The weights of the generated events
sum to 0.2.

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
process.weighting_mode = inj.VertexWeightingMode.Fixed()
process.distributions = [
    dist.PrimaryMass(1.0), dist.Monoenergetic(2.0),
    dist.PrimaryNeutrinoHelicityDistribution(),
    dist.FixedDirection(Vector3D(0, 0, 1)),
    dist.SphereVolumePositionDistribution(siren.geometry.Sphere(1.0, 0.0)),
]
physical = inj.PhysicalProcess(P.N4, collection)
physical.weighting_mode = process.weighting_mode
physical.distributions = process.distributions

injector = inj._Injector(100, detector, process, utilities.SIREN_random(19))
weighter = inj._Weighter([injector], detector, physical)
events = [injector.GenerateEvent() for _ in range(100)]
assert all(event.tree[0].record.signature == generated for event in events)
assert math.isclose(sum(weighter.EventWeight(event) for event in events), 0.2,
                    rel_tol=1e-12)
```

## Survival from the creation point

A long-lived parent can be created far upstream of the region in which
vertices are generated. The code and its error messages call the ends of this
region the injection bounds. Two weighting modes treat the path before the
region differently.

- `VertexWeightingMode.Propagated()` gives the probability that the parent
  interacts at the vertex, given that it has reached the entry of the region.
- `VertexWeightingMode.PropagatedFromCreation()` also includes the
  probability that the parent survives from its creation point to that entry.

For a decay length `L`, a distance `d` from the creation point to the entry,
and a path length `l` inside the region, the probability to decay inside the
region through a signature with branching fraction `B` is

```
B * exp(-d / L) * (1 - exp(-l / L))
```

The factor `exp(-d / L)` is the one that `PropagatedFromCreation()` adds. If
the parent can scatter, the material upstream also reduces the survival. A
parent created inside the region has a survival of one. The weight breakdown
of the weighter reports the factor as `survival_from_creation`.

Three rules of use:

- Set the mode on the **physical process**. Only that mode changes the
  weight. The mode of an injection process changes neither the generation nor
  the weight.
- Do not multiply the weight by a survival factor a second time in later
  analysis code, for example by the values of `survival_probabilities`.
- The mode needs both the interaction and the position factor of the vertex.
  SIREN rejects a mode that asks for the survival without both. A record
  without injection bounds gets a survival of one, without an error.

### The creation point must be recorded

The survival is computed from `record.primary_initial_position`. The vertex
distributions treat this position differently.

| Vertex distribution | Initial position after sampling |
|---|---|
| `PrimaryBoundedVertexDistribution`, `PrimaryPhysicalVertexDistribution` | the creation point that was supplied, also from an external source |
| the bounded and physical distributions of secondaries | the vertex of the parent |
| `FixedTargetPositionDistribution` | the point in the target that it draws |
| `PointSourcePositionDistribution` | its origin, unless the origin was moved to the edge of the detector world |
| sphere and cylinder volume, column depth, range and decay range distributions | the entry of the injection region |

With a distribution of the last row, the survival is one, because the
creation point is replaced. Such a distribution cannot account for the path
from an earlier creation point. SIREN does not reject this combination, so
the user must choose a distribution that keeps the creation point.

### Numerical limits

SIREN raises an error if the interaction depth from the creation point is
negative or not a number, if `exp(-d / L)` is below the smallest normal
double-precision number, or if the inverse of a weight overflows. The product
of all factors of a weight must stay above about 2e-308. A product of several
small factors can still become exactly zero without an error. Such an event
is reported with a physical probability of zero.

## Saving and loading

Injectors and weighters keep these settings in binary archives and under
`pickle`, and a restored injector continues the same random sequence.

| Class | Archive version | Older versions |
|---|---|---|
| `InjectionProcess` | 1: stores the generated and skipped signatures | 0 loads with all signatures generated |
| `VertexWeightingMode` | 1: stores the survival setting | 0 loads without survival |
| `IsotropicTwoBodyDecay` | 0 | |
