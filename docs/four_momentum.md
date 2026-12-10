# Four-momentum values and records

`SIREN/math/FourMomentum.h` provides `siren::math::FourMomentum`, a value type
backed by rk. Components are `(E, px, py, pz)` in GeV, with metric `(+,-,-,-)`.

```cpp
#include "SIREN/dataclasses/RecordKinematics.h"
using siren::math::FourMomentum;
using namespace siren::dataclasses;

auto recorded = PrimaryMomentum(record);
auto parent = FourMomentum::FromMass(record.primary_mass, recorded.Momentum());
auto daughter = FourMomentum::FromMass(daughter_mass, rest_momentum);
SetSecondaryMomentum(record, 0, daughter.BoostToLab(parent));
```

Use `FromMass(mass, three_momentum)` for a particle whose mass is known. Use
`FromComponents(array)` for raw components, such as a spacelike transfer.
Boosts need a known mass for both the particle and the frame, so build both
with `FromMass`.

`RecordKinematics.h` provides `PrimaryMomentum`, `SecondaryMomentum`,
`SetPrimaryMomentum`, `SetSecondaryMomentum` and `InteractionVertex`.
