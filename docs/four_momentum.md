# Four-momentum values

C++ code that samples or evaluates a final state, such as a
[final-state proposal](final_state_proposals.md#writing-a-new-proposal), can
work with four-momenta through the class `siren::math::FourMomentum`, declared
in `SIREN/math/FourMomentum.h`. The components are (E, p_x, p_y, p_z) in GeV,
with the metric (+, −, −, −). This page describes the C++ class.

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
