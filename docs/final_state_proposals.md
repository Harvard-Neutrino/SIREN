# Final-state proposals

SIREN generates an interaction or a decay in two steps. It first chooses the
signature, which is the list of outgoing particle types. It then draws the
final state, which is the set of their momenta.

By default the final state is drawn from the interaction model itself. A
final-state proposal replaces that draw with a distribution of your choice.
The event weight corrects for the difference, so the weighted sample still
follows the physical distribution. This is importance sampling of the final
state.

A proposal is useful when the physical distribution rarely gives the final
states you want to study. A decay daughter that must point at a small
detector is one example. A narrow region of a three-body phase space is
another.

The other factors of the weight, such as the position of the vertex and the
number of attempts, are described in [event weights](weighting.md).

## How a proposal enters the weight

Let *x* be the final state of a vertex with signature *s*. Let *p*(*x* | *s*)
be the physical density given by the interaction model, and *g*(*x* | *s*) the
density of the proposal that drew *x*. The vertex contributes the ratio

```
p(x | s) / g(x | s)
```

to the event weight. Without a proposal the injector draws from the model, so
*g* = *p* and the ratio is one.

Two conditions make the weighted sample correct:

- The proposal must be able to produce every final state that the model can
  produce. If *g* is zero where *p* is not, those final states are missing
  from the sample and no weight restores them.
- Both densities must be expressed in the same coordinates before the ratio is
  taken. SIREN does this conversion itself, as described under
  [coordinates of a density](#coordinates-of-a-density).

The proposal changes only the generation side of the weight. The physical
density always comes from the interaction models of the physical process.

## Example

The example below draws the photon direction of a heavy neutral lepton decay,
N → ν γ. Thirty percent of the draws follow the physical angular distribution
and seventy percent are isotropic in the rest frame of the parent.

```python
from siren import injection as inj

proposal = inj.MixtureProposal(
    [inj.PhysicalDecayProposal(model, signature), inj.Isotropic2BodyProposal()],
    [0.3, 0.7],
)
injection_process.SetFinalStateProposal(signature, proposal)
```

Here `model` is the decay model, `signature` is one of its signatures, and
`injection_process` is the injection process that holds the model.

Register the proposal on the injection process. The physical process and the
weighter need no change. A proposal applies to one signature, and signatures
without a proposal keep the default draw from the model.

A complete script is in
[`resources/examples/phase_space_archive.py`](../resources/examples/phase_space_archive.py).
It builds the processes, generates and weights a sample, and saves and reloads
the injector and the weighter. Run it with
`python resources/examples/phase_space_archive.py`.

## The proposals SIREN provides

| Proposal | Draws | Density |
|---|---|---|
| `PhysicalDecayProposal(model, signature)` | from the decay model | the model's own density, in the measure the model declares |
| `PhysicalCrossSectionProposal(model, signature)` | from the cross-section model | the model's own density, in the measure the model declares |
| `Isotropic2BodyProposal()` | a two-body decay, uniform in the solid angle of the parent rest frame | 1/(4π) per steradian, measure `SolidAngleRest` |
| `MixtureProposal(proposals, weights)` | from one of several proposals, chosen at random | the weighted sum of their densities |

Any other sampling distribution is a new proposal class, written in C++ as
described [below](#writing-a-new-proposal).

Every proposal has the same methods:

- `Sample(random, detector_model, record)` fills the secondary momenta of the
  record.
- `Density(detector_model, record)` returns the probability density of the
  final state stored in the record.
- `Topology()` and `Measure()` state the coordinates of that density.
  `Convention()` returns both together.
- `DensityIn(detector_model, record, convention)` returns the density
  converted to another convention.

Used alone, a physical proposal gives the same events as no proposal. Its use
is as one component of a mixture. There it guarantees that every physical
final state can be drawn.

A physical proposal takes its measure from the model. `HNLDipoleDecay`,
`ElectroweakDecay` and the two-body decays of `HNLDecay` declare
`CosThetaRest`. All other models declare `Unspecified`. To use one of them in
a mixture, give the convention of its density when you build the physical
proposal:

```python
from siren import dataclasses as dc

convention = dc.PhaseSpaceConvention(
    dc.PhaseSpaceTopology.Decay2Body, dc.PhaseSpaceMeasure.CosThetaRest())
proposal = inj.PhysicalDecayProposal(model, signature, convention)
```

SIREN does not check the convention you give. If the model's density is not
differential in that measure, every weight is wrong by the corresponding
Jacobian.

## Mixtures

A mixture draws from component *i* with probability *w*ᵢ. Its density is the
weighted sum

```
g(x) = w_1 g_1(x) + w_2 g_2(x) + ...
```

with every term converted to one common measure. The weights are normalized to
sum to one. If they are omitted, all components get the same weight.
`SetWeights(weights)` replaces them later.

A mixture that contains the physical proposal with a weight *w* > 0 is the
safe way to bias a final state. It can produce every physical final state, and
the ratio *p*/*g* never exceeds 1/*w*. The other components add draws where
you want them, and no event receives a very large weight.

The density of a mixture at a point is a sum over all its components. Every
component is therefore evaluated at points drawn by the others. A component
must return its true density there. That value is zero where the component
cannot produce the point. A component must not raise an error at such a
point.

`ProbeMixtureDensities` tests this numerically:

```python
findings = inj.ProbeMixtureDensities(
    proposal, random, detector_model, template_record, samples_per_proposal=100)
```

The template record holds the primary momentum, the masses and the signature
of a typical vertex. The function draws from each component and evaluates the
others at the drawn points. It returns one message for each of these
findings:

- a density that is not finite or is negative, which is always an error in
  the component;
- another component that is zero at more than half of the drawn points;
- a drawing component whose density exceeds another's by more than a factor
  10⁶.

The last two are prompts to look, not errors. A narrow component is zero at
most points drawn by a broad one, and that is correct. They indicate a mistake
when the components should overlap, for example when a measure was declared
wrongly.

A mixture is itself a proposal, so it can be a component of another mixture.
`DensityBreakdown(detector_model, record)` returns the terms *w*ᵢ *g*ᵢ(*x*)
separately. It shows which component dominates at a given final state.

## Coordinates of a density

A probability density is a probability per unit of some coordinates, and its
value depends on which coordinates those are. The angular distribution of a
two-body decay can be written per unit cos θ or per unit solid angle. The two
numbers differ by a factor 2π.

For this reason every proposal and every interaction model declares a
*measure*, which names the coordinates of its density. Before SIREN adds two
densities in a mixture, or divides them in the weight, it converts them to one
measure. The conversion multiplies by the Jacobian between the two sets of
coordinates at the kinematic point of the event. In the example above, the
physical density per unit cos θ is divided by 2π to match the isotropic
density per unit solid angle.

If two densities have no measure in common, SIREN raises a
`MeasureCompatibilityError`. A mixture raises it when it is built, and the
weighter raises it when it computes a weight.

The measures, their coordinates and the conversions between them are listed
in [phase-space measures](phase_space_measures.md).

## Writing a new proposal

A proposal is a C++ class derived from `siren::injection::FinalStateProposal`.
It cannot be written in Python. The class below is the complete declaration of
`Isotropic2BodyProposal`, without its include lines, and can serve as a
template.

```cpp
class Isotropic2BodyProposal : public FinalStateProposal {
public:
    Isotropic2BodyProposal() = default;

    void Sample(
        std::shared_ptr<siren::utilities::SIREN_random> random,
        std::shared_ptr<siren::detector::DetectorModel const> detector_model,
        siren::dataclasses::InteractionRecord & record) const override;

    double Density(
        std::shared_ptr<siren::detector::DetectorModel const> detector_model,
        siren::dataclasses::InteractionRecord const & record) const override;

    std::string Name() const override { return "Isotropic2Body"; }
    PhaseSpaceTopology Topology() const override {
        return PhaseSpaceTopology::Decay2Body;
    }
    PhaseSpaceMeasure Measure() const override {
        return PhaseSpaceMeasure::SolidAngleRest();
    }

private:
    friend class cereal::access;
    template<class Archive>
    void save(Archive & archive, std::uint32_t const version) const {
        archive(::cereal::virtual_base_class<FinalStateProposal>(this));
    }
    template<class Archive>
    void load(Archive & archive, std::uint32_t const version) {
        archive(::cereal::virtual_base_class<FinalStateProposal>(this));
    }
};

CEREAL_CLASS_VERSION(siren::injection::Isotropic2BodyProposal, 0);
CEREAL_REGISTER_TYPE(siren::injection::Isotropic2BodyProposal);
CEREAL_REGISTER_POLYMORPHIC_RELATION(
    siren::injection::FinalStateProposal,
    siren::injection::Isotropic2BodyProposal);
```

The five methods have these roles:

- `Sample` reads the primary momentum, the signature and the masses from the
  record, and writes the secondary momenta.
- `Density` returns the probability density of the secondary momenta in a
  record, per unit of the declared measure. It returns zero for a final state
  that `Sample` cannot produce.
- `Topology` and `Measure` declare the coordinates of `Density`. Their values
  must not change after the proposal is built.
- `Name` returns the label that identifies the proposal in error messages and
  in the weight breakdown.

`Density` must integrate to one over the declared measure, and `Sample` and
`Density` must describe the same distribution. To test this, draw many final
states and compare their histogram with `Density`.

A sampling attempt that cannot succeed, for example below a kinematic
threshold, throws `InjectionFailure`. The attempt is then counted as failed,
as described in [event weights](weighting.md#attempts-and-failures).

A proposal that aims a decay daughter at a region of the laboratory is most
naturally written in the laboratory direction of that daughter. It then
declares `SolidAngleLab`, and SIREN converts the physical density to that
measure. Mix such a proposal with the physical one, as described under
[mixtures](#mixtures).

Two further steps make the class usable:

- Saving. The `save` and `load` methods and the three `CEREAL_` lines let an
  injector that holds the proposal be saved and reloaded. A class with data
  members saves them in these two methods. Write `save` and `load` as two
  methods, as above. A single `serialize` method does not register the class.
- Python. Add the class to the Python bindings in
  `projects/injection/private/pybindings/injection.cxx`, next to the entry for
  `Isotropic2BodyProposal`.

Momenta are most easily computed as four-vectors. See
[four-momentum values](four_momentum.md).

## Saving and loading

A proposal is saved with the injector that holds it. The proposals listed
above can also be pickled on their own. Whether a reloaded injector repeats
the same draws depends on the state of the random-number engine, which is
described in [random-engine archives](random_archives.md).

Do not load pickles or SIREN archives from a source you do not trust.

## Related pages

- [Phase-space measures](phase_space_measures.md): the coordinates of each
  measure and the allowed conversions.
- [Event weights](weighting.md): the position factors, attempts and failures,
  and several injectors in one weighter.
- [Generation and weighting errors](errors.md): the errors named on this page.
- [Decay accounting](decay_accounting.md): the parent width, the choice of
  generated signatures, and the survival from the creation point.
- [Directed proposals](directed_sampling.md): directed decay and scattering
  proposals, fixed mappings and tiling.
- [Four-momentum values](four_momentum.md).
