# Phase-space measures

A probability density of a final state is a probability per unit of some
coordinates. Every interaction model and every
[final-state proposal](final_state_proposals.md) therefore declares two
things:

- its *topology*, which is the kind of process, such as a two-body decay;
- its *measure*, which names the coordinates of its density.

Together they are called a convention. This page lists the topologies and
measures, and the conversions SIREN makes between them.

## Topologies

| Topology | Process |
|---|---|
| `Decay2Body` | decay into two particles |
| `Decay3Body` | decay into three particles |
| `DecayNBody` | decay into four or more particles |
| `Scatter2to2` | scattering into two final particles, including deep inelastic scattering with the hadronic system as one of them |
| `Scatter2to3` | scattering into three final particles |
| `Unspecified` | not declared |

Densities with different topologies are never combined.

## Measures

In the table, *s* is an invariant mass squared, Q^2 is minus the squared
four-momentum transfer, *x* is the Bjorken variable and *y* is the
inelasticity. Energies are in GeV. The rest frame is that of the parent for a
decay, and the centre-of-mass frame for scattering.

| Measure | Coordinates | Unit of the density | Particles chosen by |
|---|---|---|---|
| `SolidAngleRest` | direction of a daughter in the rest frame | `sr^-1` | none |
| `CosThetaRest` | cos(theta) of that direction to the polar axis of the model, azimuth omitted | `1` | none |
| `SolidAngleLab` | direction of one daughter in the laboratory frame | `sr^-1` | `daughter` |
| `Recursive2Body` | *s* of a pair, direction of the pair, direction of one pair member in the pair rest frame | `GeV^-2 sr^-2` | `spectator`, `pair_first`, `pair_second` |
| `DalitzPair` | *s* of the pair, *s* of the spectator with the first pair member, direction of the pair, azimuth within the pair | `GeV^-4 sr^-1 rad^-1` | `spectator`, `pair_first`, `pair_second` |
| `Q2` | Q^2, azimuth omitted | `GeV^-2` | none |
| `Q2Phi` | Q^2 and azimuth | `GeV^-2 rad^-1` | none |
| `FixedMassY` | *y* for fixed final-state masses, azimuth omitted | `1` | none |
| `FixedMassYPhi` | *y* for fixed final-state masses, and azimuth | `rad^-1` | none |
| `BjorkenXY` | *x* and *y*, azimuth omitted | `1` | none |
| `BjorkenXYPhi` | *x*, *y* and azimuth | `rad^-1` | none |
| `Q2Y` | Q^2 and *y*, azimuth omitted | `GeV^-2` | none |
| `Q2YPhi` | Q^2, *y* and azimuth | `GeV^-2 rad^-1` | none |
| `Unspecified` | the model's own variables | not declared | none |

The last column names the arguments that select particles by their position
in the list of secondaries. `SolidAngleLab(daughter=1)` refers to the second
secondary. In a three-body final state, `pair_first` and `pair_second` form
the pair and `spectator` is the third particle, as in
`Recursive2Body(spectator=0, pair_first=1, pair_second=2)`.

For the decay models in SIREN that declare `CosThetaRest`, the polar axis is
the direction of flight of the parent.

A fast parent can send a slow daughter into the same laboratory direction from
two different rest-frame directions. A density in `SolidAngleLab` refers to
the one solution that the record holds. It is not summed over the two.

## Measures that omit the azimuth

Five measures omit the azimuth phi: `CosThetaRest`, `Q2`, `FixedMassY`,
`BjorkenXY` and `Q2Y`. A density in one of them assumes that phi is uniform.
SIREN converts it to the matching measure with phi by

```
p(x, phi) = p(x) / (2 pi)
```

The opposite direction is not allowed. A density that depends on phi would need
an integral to remove it, and a conversion at one point cannot do that.

Declaring one of the five measures states that the azimuth is uniform. A model
whose azimuthal distribution is not uniform, or not known, declares the
measure that keeps the azimuth, or `Unspecified`.

## Allowed conversions

Densities convert between the measures inside one pair of braces, subject to
the rule for the azimuth above.

| Topology | Groups of measures that convert into each other |
|---|---|
| `Decay2Body` | {`SolidAngleRest`, `CosThetaRest`, `SolidAngleLab`} |
| `Decay3Body` | {`Recursive2Body`, `DalitzPair`} |
| `DecayNBody` | none |
| `Scatter2to2` | {`SolidAngleRest`, `Q2`, `Q2Phi`, `FixedMassY`, `FixedMassYPhi`}; {`BjorkenXY`, `BjorkenXYPhi`, `Q2Y`, `Q2YPhi`} |
| `Scatter2to3` | {`Recursive2Body`, `DalitzPair`} |
| `Unspecified` | none |

A three-body measure with one choice of pair converts to the same measure with
another choice of pair. A density in any other measure, or in `Unspecified`,
combines only with densities in exactly the same measure.

The conversions use the kinematic point stored in the record and make these
assumptions:

- Scattering conversions take the target to be at rest in the laboratory
  frame.
- A conversion from or to `BjorkenXY` or `BjorkenXYPhi` reads *y* from the
  entry `bjorken_y` of the record's `interaction_parameters`.
- A conversion between `SolidAngleRest` and `SolidAngleLab` fails with a
  `MeasureCompatibilityError` at the largest laboratory angle that the
  daughter can reach. The Jacobian is singular there.

Two functions give direct access:

- `PhaseSpaceDensityConvertible(topology, from_measure, to_measure)` returns
  whether a conversion is allowed.
- `ConvertPhaseSpaceDensity(density, from_measure, to_measure, topology, record)`
  performs it at the kinematic point of a record.

## The measure used when densities differ

When densities in different measures meet, in a mixture or in the weight,
SIREN converts all of them to one of the declared measures. It chooses a
measure to which every other one can be converted. Because the azimuth can be
added but not removed, this is a measure that keeps the azimuth whenever one
is declared.

The weight does not depend on this choice. The numerator and the denominator
of the ratio *p*/*g* are multiplied by the same Jacobian.

If no declared measure can serve, SIREN raises a `MeasureCompatibilityError`.

## The measure of an interaction model

A model declares the convention of its density separately for each signature,
through `TopologyForSignature(signature)` and `MeasureForSignature(signature)`.
A model that defines neither declares `Unspecified`. For a `siren.DecayModel` or
a `siren.CrossSectionModel`, you state the class attribute `measure`, and SIREN
derives both methods from it and from the number of secondaries.

These models of SIREN declare a measure:

| Model | Measure |
|---|---|
| `IsotropicTwoBodyDecay` | `SolidAngleRest` |
| `HNLDipoleDecay`, `ElectroweakDecay`, two-body decays of `HNLDecay` | `CosThetaRest` |
| `ElasticScattering` | `FixedMassY` |
| `DarkNewsCrossSection` | `Q2` |
| `DISFromSpline`, `HNLDISFromSpline` | `BjorkenXY` |

All other models in SIREN declare `Unspecified`. Their densities can still
enter a mixture through a physical proposal that is given the convention, as
shown in
[final-state proposals](final_state_proposals.md#the-proposals-siren-provides).
