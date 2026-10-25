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
`SetSecondaryFourMomentum(i, momentum)`. The fields `primary_momentum` and
`secondary_momenta` hold the same components as plain arrays.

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
