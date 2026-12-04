A location to store cross section calculations performed within DarkNews

## Decay angles of N -> nu Z'(-> l- l+) with the Z' on shell

The HNL is polarized, so the Z' it emits is polarized too, and the Z' helicity
is correlated with its direction. For m_Z' << m_N the Z' is mostly
longitudinal, a fraction 1 / (1 + 2 r^2) with r = m_Z' / m_N, and the l- then
goes as sin^2 about the Z' direction in the Z' rest frame. DarkNews's own
generator decays the Z' isotropically. `DarkNewsDecay.py` follows the
polarization instead: the lepton pair is drawn from, and weighted with,
|M|^2 of N -> nu Z'(-> l- l+) for the parent's helicity and the Z' direction.

- The density variables are the cosine of the Z' angle in the parent's rest
  frame, measured from its direction of flight (from z for a parent at rest),
  and the l- direction in the rest frame of the Z' (`cost,cost_lepton,phi_lepton`).
- The Z' angle keeps its distribution, and the l- density given the Z'
  integrates to one, so widths, decay lengths and the Z' direction do not
  change. The opening angle of the pair and the sharing of its energy do:
  by up to about a quarter in their means, and by factors of two to four in the
  fraction of very asymmetric pairs, depending on the helicity, on
  m_Z' / m_N and on the boost.
- An HNL made by an antineutrino decays, by CP, like the HNL of the opposite
  helicity with l- and l+ exchanged. A Majorana HNL has both charge
  channels; for a massive daughter their interference is left out, with a
  warning.
- The h' has spin 0 and decays isotropically. The photon of N -> nu gamma has no
  second decay.

Samples made before this change have isotropic Z' decays.
