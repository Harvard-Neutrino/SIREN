# Four-momentum values and records

`SIREN/math/FourMomentum.h` provides `siren::math::FourMomentum`, a value type
backed by rk. Components are `(E, px, py, pz)` in GeV, with metric `(+,-,-,-)`.

```cpp
#include "SIREN/dataclasses/InteractionRecord.h"
#include "SIREN/math/FourMomentum.h"
using siren::math::FourMomentum;

auto recorded = record.PrimaryFourMomentum();
auto parent = FourMomentum::FromMass(record.primary_mass, recorded.Momentum());
auto daughter = FourMomentum::FromMass(daughter_mass, rest_momentum);
record.SetSecondaryFourMomentum(0, daughter.BoostToLab(parent));
```

Use `FromMass(mass, three_momentum)` for a particle whose mass is known. Use
`FromComponents(array)` for raw components, such as a spacelike transfer.
Boosts need a known mass for both the particle and the frame, so build both
with `FromMass`.

`InteractionRecord` returns its momenta as four-vectors with
`PrimaryFourMomentum()` and `SecondaryFourMomentum(i)`, and stores one with
`SetPrimaryFourMomentum(momentum)` and `SetSecondaryFourMomentum(i, momentum)`.
The fields `primary_momentum` and `secondary_momenta` hold the same components
as plain arrays.
