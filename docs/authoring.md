# Python interaction models

A decay or a cross section that SIREN does not provide can be written as a
Python class. `siren.DecayModel` and `siren.CrossSectionModel` are the base
classes. The class states the particles and the variables of its differential
width or cross section. It implements the total and the differential width or
cross section, and a sampler.

## A decay

```python
import math
import siren


class AsymmetricDecay(siren.DecayModel):
    primary = "N4"
    secondaries = ("Gamma", "NuLight")
    measure = siren.Measure.SolidAngleRest()
    width_unit = "GeV"
    differential_width_unit = "GeV sr^-1"

    def partial_width(self):
        return 1e-16  # GeV

    def differential_width(self, record):
        # Width per solid angle of the first daughter in the parent rest frame.
        return self.partial_width() * (1 + 0.6 * cos_theta(record)) / (4 * math.pi)

    def sample(self, record, random):
        # Write the four-momenta of the daughters to the record.
        ...
```

[`resources/examples/authoring_vertex.py`](../resources/examples/authoring_vertex.py)
contains the complete class, with the calculation of the angle and the
sampler. The script generates the decays and weights them.

- `primary` and `secondaries` are particle names, `ParticleType` values or PDG
  codes. Both are required; a model without them raises TypeError when it is
  first used.
- `measure` states the variables in which `differential_width` is a density.
  [Phase-space measures](phase_space_measures.md) lists the choices.
- `width_unit` states the unit of `partial_width()`. SIREN works in GeV and
  does not convert values, so another unit raises `ConfigurationError`.
- `differential_width_unit` states the unit of `differential_width`. It is GeV
  per unit of the measure: `"GeV sr^-1"` for `SolidAngleRest`.
  [Phase-space measures](phase_space_measures.md#measures) gives the unit of
  each measure. A unit that does not fit the measure raises
  `ConfigurationError`.
- A model that states no unit is accepted. The injector and the weighter then
  give an `UnstatedUnitWarning` that names the model.
- `partial_width()` is the width of this final state in GeV. A particle with
  several decays needs one model for each, all given to the same Vertex. Their
  sum gives the lifetime.
- `differential_width(record)` receives an `InteractionRecord` with the momenta
  of the parent and the daughters. Its integral over the measure must equal
  `partial_width()`.
- `sample(record, random)` receives a `CrossSectionDistributionRecord` and
  writes the mass and four-momentum of each daughter, for example with
  `record.set_secondary_four_momentum(i, momentum)`. You read the parent with
  the same names as in `differential_width`. The samples must follow
  `differential_width`. The measure does not sample anything by itself.

A two-body decay that is isotropic in the rest frame can use the built-in
sampler:

```python
    def sample(self, record, random):
        self.sample_isotropic(record, random)
```

[Four-momentum values](four_momentum.md) describes the class used for boosts.

## A cross section

```python
class AsymmetricScattering(siren.CrossSectionModel):
    primary = "NuMu"
    target = "PPlus"
    secondaries = ("NuMu", "PPlus")
    measure = siren.Measure.SolidAngleRest()
    cross_section_unit = "cm^2"
    differential_cross_section_unit = "cm^2 sr^-1"

    def total_cross_section(self, record):
        return 1e-38  # cm^2

    def differential_cross_section(self, record):
        # Cross section per solid angle of the outgoing neutrino in the
        # centre-of-mass frame.
        return 1e-38 * (1 + 0.6 * cos_theta(record)) / (4 * math.pi)

    def sample(self, record, random):
        # Write the four-momenta of the outgoing particles to the record.
        ...
```

[`resources/examples/authoring_cross_section.py`](../resources/examples/authoring_cross_section.py)
contains the complete class, with the calculation of the angle and the
sampler. The script builds a detector of liquid hydrogen, generates the
interactions and weights them.

- `primary`, `target` and `secondaries` are given as for a decay. The target
  is at rest.
- `measure` states the variables in which `differential_cross_section` is a
  density. For scattering, the rest frame of `SolidAngleRest` is the
  centre-of-mass frame.
- `cross_section_unit` states the unit of `total_cross_section`. SIREN works
  in cm^2.
- `differential_cross_section_unit` states the unit of
  `differential_cross_section`. It is cm^2 per unit of the measure:
  `"cm^2 sr^-1"` here, and `"cm^2 GeV^-2"` for the measure `Q2`. SIREN checks
  and reports these two units as it does for a decay.
- `threshold` is the interaction threshold in GeV. It is zero if not set.
- `total_cross_section(record)` is the cross section of this final state in
  cm^2, for the primary and the target in the record.
- `differential_cross_section(record)` receives an `InteractionRecord` with
  the momenta of the primary and the outgoing particles. Its integral over the
  measure must equal `total_cross_section(record)`.
- `sample(record, random)` receives a `CrossSectionDistributionRecord` and
  writes the mass and four-momentum of each outgoing particle. The samples
  must follow `differential_cross_section`.

## Attributes or methods

Three values of a model can each be a plain attribute or a method without
arguments.

| Name | Model | Meaning |
|---|---|---|
| `partial_width` | decay | width of this final state, in GeV |
| `parent_width` | decay | inclusive width of the parent, in GeV |
| `threshold` | cross section | interaction threshold, in GeV |

Use an attribute for a fixed number. Use a method for a value that depends on
a parameter of the model:

```python
class FixedWidth(siren.DecayModel):
    partial_width = 1e-16  # GeV
    ...


class WidthFromCoupling(siren.DecayModel):
    def __init__(self, coupling):
        super().__init__()
        self.coupling = coupling

    def partial_width(self):
        return 1e-16 * self.coupling**2  # GeV
    ...
```

`parent_width` is zero if the model does not declare it.
[Decay accounting](decay_accounting.md) explains its use. The units are class
attributes only.

## Masses

The mass of a daughter is taken from `siren.particles.mass(type)`.
`siren.particles.define(name, pdg, mass)` adds a new particle with its mass in
GeV. A second call with another mass replaces the mass and gives a warning.
The mass of a particle that is built into SIREN cannot be changed, because the
C++ models use it. An unknown mass is an error. A model whose masses are
parameters overrides `SecondaryMasses(types)`.

## Comparing two models

Two model objects are equal if they have the same class and the same instance
attributes, compared with `==`. Equal models count as one model, for example
when events from two injectors are weighted together. Override `equal(other)`
if the parameters of a model are not its instance attributes.

## Checking a model

`siren.closure.check_closure` tests that the sampler of a model follows its
differential width or cross section.

```python
report = siren.closure.check_closure(model, record, samples=20000, seed=7)
print(report)
report.raise_if_failed()
```

`record` is an `InteractionRecord` with the signature, the masses and the
momentum of the primary. For scattering it also holds the mass of the target,
which is at rest. The function draws final states from the model. It also
draws final states from a reference sampler, in which the first daughter is
uniform in solid angle in the rest frame of the parent (decay) or in the
centre-of-mass frame (scattering). The density of the model is converted to
that measure. Then the function compares the integral of the density with 1,
and the direction of the first daughter in the two samples.

A reference exists for these measures:

| Process | Measures |
|---|---|
| decay into two particles | `SolidAngleRest`, `CosThetaRest`, `SolidAngleLab` |
| scattering into two particles of fixed mass | `SolidAngleRest`, `Q2`, `Q2Phi`, `FixedMassY`, `FixedMassYPhi` |
| decay into three particles, scattering into three particles | `Recursive2Body`, `DalitzPair` |

For three particles the reference draws the invariant mass squared of a pair
uniformly, and the direction of the pair and the direction of one pair member
in the pair rest frame isotropically. It uses the pair of the model. A density
in `DalitzPair` is converted to `Recursive2Body` for the comparison, so that
conversion is tested as well. The shape is compared in three projections of
the five coordinates: the Dalitz plane, the direction of the pair, and the
azimuth within the pair. Mixed moments, such as the mean of cos(theta) of the
pair times the pair mass, test correlations between them.

The default is 20000 draws. The shape is compared in bins. A bin is tested
on its own when it expects at least 5 model draws and holds at least 5
effective reference draws. The other bins are pooled into one bin, so a
peaked density is also tested where it is small. A check makes some tens of
tests: one per bin, one joint test per projection, one per moment, and the
normalization. Each test uses a threshold that is stricter than `tol_sigma`,
so that a correct model fails the whole check with a probability of at most
about 6e-5 at the default `tol_sigma=4`. The report states the number of tests and
the threshold.

For other models, including models without a measure, the report states that
the check is incomplete and why, and `raise_if_failed()` raises. So does a
density so peaked that few reference draws carry its weight. A check that
passes holds for the momentum, the model parameters and the bin size that
were tested. It shows that the sampler and the density agree, not that
either is the correct physics.

The differential width or cross section must be computed from the momenta in
the record. One that reads a value stored by the sampler in
`interaction_parameters` cannot be compared with the reference, and the report
says so.
