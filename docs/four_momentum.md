# Four-momentum values

C++ code that samples or evaluates a final state, such as a
[final-state proposal](final_state_proposals.md#writing-a-new-proposal), can
work with four-momenta through the class `siren::math::FourMomentum`, declared
in `SIREN/math/FourMomentum.h`. The components are (E, p_x, p_y, p_z) in GeV,
with the metric (+, −, −, −). This page describes the C++ class; the last
section gives its Python form.

## Two kinds of four-momentum

A four-momentum is built in one of two ways, and the choice decides what can
be done with it.

- `FourMomentum::FromMass(mass, three_momentum)` describes a particle of known
  mass. The energy follows from the mass and the momentum, so the particle is
  exactly on its mass shell. Such a four-momentum can be boosted, and it can
  define the frame of a boost.
- `FourMomentum::FromComponents({E, px, py, pz})` keeps four numbers as they
  are. Use it for a momentum transfer, which need not be timelike. A sum or a
  difference of two four-momenta is of this kind as well. It has no known mass
  and cannot be boosted.

The mass of the first kind is the one supplied. The mass of the second kind is
computed from E² − p², which loses precision for a fast, light particle. This
is the reason a boost requires the first kind.

## Reading and writing a record

`InteractionRecord` returns its momenta with `PrimaryFourMomentum()` and
`SecondaryFourMomentum(i)`, and stores one with
`SetSecondaryFourMomentum(i, momentum)`. The values it returns are of the
second kind, because the record stores only the four components. Rebuild a
particle from its mass before using it in a boost.

The example places the first daughter of a two-body decay. `rest_momentum` is
the three-momentum of the daughter in the rest frame of the parent, a
`siren::math::Vector3D`.

```cpp
#include "SIREN/dataclasses/InteractionRecord.h"
#include "SIREN/math/FourMomentum.h"
using siren::math::FourMomentum;

// The parent, rebuilt on its mass shell from the recorded three-momentum.
FourMomentum parent = FourMomentum::FromMass(
    record.primary_mass, record.PrimaryFourMomentum().Momentum());

// The daughter in the parent rest frame, then in the laboratory frame.
FourMomentum daughter = FourMomentum::FromMass(daughter_mass, rest_momentum);
record.SetSecondaryFourMomentum(0, daughter.BoostToLab(parent));
```

## Other operations

- `BoostToLab(frame)` takes a four-momentum given in the rest frame of `frame`
  to the frame in which `frame` is given. `BoostToRest(frame)` is the inverse.
- `Energy()`, `Momentum()` and `Components()` return the components.
- `Mass()` and `MassSquared()` return the invariant mass and its square.
  `Mass()` throws `std::domain_error` for a spacelike four-momentum.
- `FourMomentum::InvariantMass(a, b)` returns the invariant mass of a pair.

A boost throws `std::domain_error` if either four-momentum has no known mass,
or if the frame does not have a positive mass and energy.

## Python authoring

The same value is `siren.math.FourMomentum`. Existing `siren.utilities.rk`
exports and array fields remain available. Python checks raise `ValueError`
for invalid particle/frame domains and `IndexError` for secondary bounds.
Secondary indices must be nonnegative integers; negative and oversized integer
indices raise `IndexError`, while non-integer inputs raise `TypeError`.

```python
import pickle
from siren import dataclasses, math

record = dataclasses.InteractionRecord()
record.primary_momentum = [1.0, 2.0, 3.0, 4.0]
raw = record.get_primary_momentum()
assert raw.mass_squared() == -28.0
record.set_primary_momentum(raw + raw)
assert raw.components() == [1.0, 2.0, 3.0, 4.0]

parent = math.FourMomentum.from_mass(2.0, math.Vector3D(0, 0, 2e9))
daughter = math.FourMomentum.from_mass(0.001, math.Vector3D(0, 0, 0))
lab = daughter.boost_to_lab(parent)
assert lab.mass() == 0.001
assert pickle.loads(pickle.dumps(lab)).mass() == 0.001
```

Methods are `from_components`, `from_mass`, `components`, `energy`, `momentum`,
`mass`, `mass_squared`, `has_known_mass`, `boost_to_lab`, `boost_to_rest` and
`invariant_mass(a, b)`, with `+`/`-` for component arithmetic. Record methods are
`get_primary_momentum`, `set_primary_momentum`, `get_secondary_momentum(index)`
and `set_secondary_momentum(index, momentum)`. Reads return values; setting a
momentum does not update the record's mass metadata. Pickling the value preserves
both raw components and retained known mass, while record pickles keep the
existing array representation and do not acquire an implicit mass-shell claim.
