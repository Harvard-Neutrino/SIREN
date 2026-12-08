# Selecting and exporting events for detector simulation

Two pure-Python modules prepare weighted SIREN samples for an experiment's
detector simulation:

* `siren.event_selection` chooses which events to simulate and keeps the
  bookkeeping: weights, input indices and exposure.
* `siren.hepevt` writes events as HEPEVT text, the format LArSoft's
  `TextFileGen` reads.

Neither module assumes a detector, a beam or a clock. Frames, time offsets
and which particles to track are passed in by the caller.

## Selection with bounded weights

Detector simulation is expensive, so events of negligible weight should not
be simulated. Unweighting to a single parameter point would commit the
simulated events to that point's distribution, and the events other couplings
or lifetimes need would be lost.

`select_bounded` keeps events with probability proportional to an envelope
of their normalised weights over a set of reference points:

$$
u_{ik} = \frac{w_{ik}}{R_k}, \qquad e_i = \max_k \alpha_k u_{ik}, \qquad P_i = \frac{e_i}{\max_j e_j}
$$

Here $w_{ik}$ is event $i$'s rate weight per unit exposure (for
example events per POT) at reference point $k$, $R_k = \sum_i w_{ik}$,
and $\alpha_k$ is the share of the kept sample reserved for point $k$.

A kept event's stored weight at any point is $w / P$ times the exposure
the kept set represents, $\alpha_0 / (R_0 \max_j e_j)$. Stored weights at
the first point are then at most one. Each point gets at least its share of
the kept events as effective sample size. With a single point every stored
weight is exactly one: ordinary unweighting.

```python
import numpy as np
from siren.event_selection import select_bounded

# rate weights per POT at three couplings, one row per event
sel = select_bounded(np.column_stack([w1, w2, w3]), rng=2026)
sel.indices          # input index of each kept event
sel.weights          # stored weights at the three points
sel.exposure         # POT the kept set represents
sel.event_exposure   # POT per kept event, for splitting into files
sel.stored_weights(w_new[sel.indices])   # weights at a point not in the set
```

### Heavy tails: `target_kept`

When a few events carry much of the rate, the largest envelope grows with the
sample and few events are kept. `target_kept` caps the envelope (partial
unweighting). Events below the cap are kept with probability $e/c$ and
weight one at the first point. Events above it are always kept, with weight
$e/c > 1$. The selection stays unbiased; `n_over_cap` reports how many
events exceed the cap.

### Exposure, splitting and combining

* **The kept set** represents `exposure`. The expected number of events at a
  point, for an exposure $E$, is $E/\mathrm{exposure}$ times the sum of
  stored weights there.
* **A subset** (one output file) represents `event_exposure` times its
  number of events.
* **Independent selections** combine by adding exposures and concatenating
  events.

Weights at other parameter points come from SIREN's Weighter, run on the
archived events and joined by input index. Mass changes the kinematics and
is not a reweighting: select each mass separately. Non-finite or negative
weights raise, and nothing is clipped.

## HEPEVT for TextFileGen

`write_hepevt(path, trees, position=..., time_offsets=..., trackable_at=...)`
writes one event per SIREN `InteractionTree`. Each event is a header line
`<event> <particles>`, then one 15-column line per particle:

```
status pdg mother1 mother2 daughter1 daughter2 px py pz E m x y z t
```

Indices are 1-based within the event. Units are GeV, cm and ns. Each record's
incoming particle and secondaries are contiguous.

| Status | Meaning |
| --- | --- |
| 1 | Final state that Geant4 can track (`tracked(pdg)`, default `default_tracked`), created where `trackable_at(position)` allows |
| 2 | Decays or interacts within the SIREN tree |
| 3 | Final state not to be tracked: an unknown code, or created outside the modelled region (for example a photon at the beam target) |

* **`position`** maps a SIREN position (metres, detector frame) to the output
  frame in cm.
* **`time_offsets`** gives one offset in ns per event, for example a beam
  bunch draw.
* **`read_hepevt`** reads the files back.
* **What HEPEVT cannot carry:** exposure, weights and event IDs. Write them
  alongside, one row per event in file order.

When reading SIREN samples into SBN's analysis-file maker, set
`SaveGENIEEventRecord: false`. That record is rebuilt from MCTruth, and GENIE
aborts on new-state codes in the history.
