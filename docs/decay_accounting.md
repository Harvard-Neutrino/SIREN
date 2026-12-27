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
  The default is zero, which means that the model does not declare it. A
  `siren.DecayModel` gives it as `parent_width`, an attribute or a method.

An `InteractionCollection` holds all models of one parent. It combines their
widths by one of two rules.

**No model declares a parent width.** The width of the parent is the sum of the
partial widths of all models:

```
Gamma_parent = sum of Gamma_b over all modeled signatures b
```

This is correct only if the models together describe every decay of the
parent.

**At least one model declares a parent width.** That value is the width of the
parent. The decays that no model describes account for the difference to the
sum of the partial widths.

The parent width sets the decay length in the laboratory frame:

```
L = (p / m) * hbar c / Gamma_parent
```

Here `p` and `m` are the momentum and the mass of the parent in GeV, and
`hbar c` is in GeV m, so `L` is in m.

If the parent can only decay, the physical weight of an event with signature
`b` contains its branching fraction:

```
P(b) = Gamma_b / Gamma_parent
```

The same holds for a parent at rest, which has no decay length. If the parent
can also scatter, the decays compete with scattering. With the interaction
density `n` in 1/m of each signature:

```
P(b) = n_b / (sum of n_a over all signatures a + n_missing)
n_missing = (m / p) * (Gamma_parent - sum of Gamma_a over modeled decays) / (hbar c)
```

SIREN raises a `ConfigurationError` if a width is negative or not finite, if
two models declare different parent widths, or if the partial widths together
exceed the parent width.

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

The partial width must be positive, and the parent width must be at least the
partial width. A decay with another angular distribution needs its own model
class.

## Choosing which signatures are generated

By default the injector generates every signature of a parent, each in
proportion to its interaction density. Two methods of the injection process
change this:

```python
process.SetGeneratedSignatures([signature, ...])   # generate only these; None: all
process.SetSkippedSignatures([signature, ...])     # generate all but these
```

Only one of the two lists is in force. Setting one discards the other, with a
`UserWarning` in Python. Both lists apply to decays and to scattering.

The lists change generation only. The decay length, the interaction length
and the physical weight still use all signatures of all models. An event
therefore keeps the physical probability of its signature.

SIREN raises a `ConfigurationError` for a generated list that is empty, and
for a list that names a signature twice, names a signature that no model has,
or leaves nothing to generate.

## Example

A parent has a width of 1e-16 GeV. One decay with 20% of the width is
generated. A second decay with 30% is modeled but not generated. No model
describes the remaining 50%.

```python
import siren

# `parent` is a particle type. `generated` and `other` are the
# InteractionSignature objects of the two decays.
parent_width = 1e-16  # GeV
collection = siren.interactions.InteractionCollection(parent, [
    siren.interactions.IsotropicTwoBodyDecay(generated, 0.2 * parent_width, parent_width),
    siren.interactions.IsotropicTwoBodyDecay(other, 0.3 * parent_width, parent_width),
])
process = siren.injection.PrimaryInjectionProcess(parent, collection)
process.SetGeneratedSignatures([generated])
```

Every event then has the signature `generated`. The decay length follows from
the full width of 1e-16 GeV. With `Fixed()` weighting on the injection process,
and the same vertex distribution in both processes, the weights of `N`
attempts sum to 0.2.

## Survival from the creation point

For a decay, the probability to survive a distance `d` is `exp(-d / L)`. The
decay length `L` follows from the width of the parent, so the survival is the
same for every signature. The weighting mode decides whether the weight
contains this factor for the path before the injection bounds. See
[The position of a vertex](weighting.md#the-position-of-a-vertex).

If this survival, or the weight that contains it, is below the smallest
double-precision number, the weight of the event is zero.
`EventWeightWithBreakdown` marks such an event in the `flags` of the vertex.

## Saving and loading

Injectors and weighters keep these settings in binary archives and under
`pickle`. A file saved by an earlier version loads with all signatures
generated. Its primary process loads with `Propagated()`, so its weights do not
change. A secondary process loads with `PropagatedFromCreation()`, because a
secondary is created at the previous vertex.
