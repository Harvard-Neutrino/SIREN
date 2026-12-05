A location to store cross section calculations performed within DarkNews

Dirac HNLs produced by an antineutrino carry the corresponding antiparticle
type (for example, `N4Bar`). Use this type for their secondary vertex. A heavy
daughter retains its charge in a cascade. A neutrino-produced Dirac HNL and a
Majorana HNL keep their usual type.

DarkNews's decay cases describe an HNL made by a neutrino. An HNL made by an
antineutrino decays as their CP image: through the case of the opposite
helicity, with l- and l+ exchanged. An `N4Bar` of helicity h with l+ at
momentum p and l- at q decays as an `N4` of helicity -h with l- at p and l+ at
q. The three-body decay through off-shell mediators depends on which lepton is
which, through the axial coupling of the Z. For an `N4Bar`, also a decay-only
one without a projectile, and for a Majorana HNL made by an antineutrino, its
density and sampler give the l- the momentum of DarkNews's l+ and the reverse.
A Majorana HNL of one helicity therefore decays the same way whichever beam
made it.

When reweighting an archived single-beam sample that uses unsigned HNL types
and the physical helicity convention, pass `signed_hnl=False` to both loaders
when rebuilding the original beam's processes. An archive written before the
physical-helicity correction in PR #234 also requires the original convention.

`PyDarkNewsInteractionCollection` takes its beams from the model's `nu_flavors`
unless `projectile_type` names one. With neutrinos and antineutrinos in
`nu_flavors`, a Dirac model gets one set of decays for `N4` and one for `N4Bar`,
each read with the helicity its own beam gives the parent.

A Majorana HNL has the same type from both beams, and so does a Dirac HNL with
`signed_hnl=False`. Give its secondary vertex one set of decays only: the
decays of two single-beam setups in one `InteractionCollection` double the
width and halve the decay length.

- A Majorana HNL is its own antiparticle, so its decay follows from its
  helicity alone. The decays built for a neutrino beam and those built for an
  antineutrino beam describe the same decay of the same parent; either set
  serves both beams. A collection built with both beams makes one set and
  reads the parent's recorded helicity, as a single-beam collection does.
- An unsigned Dirac HNL from both beams is a particle or an antiparticle, and
  its record does not say which. A collection built with both beams makes one
  set and treats the parent as an unpolarized `N4`, so its antiparticles get
  the lepton roles of an `N4`; `signed_hnl=True` gives them their own type
  and roles.

Reopening a table directory assigns the beam identity requested by the loader.
A standalone pickled interaction retains the beam identity and helicity it had when saved.
A decay-only setup without a projectile averages the two helicity cases for either parent sign.
Pass the producing projectile explicitly to select cases using the recorded parent helicity.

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
  channels. For a massive daughter their amplitudes are combined with the
  vertex `γ^μ (g P_L − g* P_R)`, where g is the daughter–parent coupling Dih.
  Re(g²) contributes to the width and the angular distribution. Im(g²)
  gives a signed lepton azimuthal asymmetry for a polarized parent with
  both vector and axial lepton couplings. It integrates to zero in the
  width. Generation and weighting use the same distribution.
- The h' has spin 0 and decays isotropically. The photon of N -> nu gamma has no
  second decay.
- A massive daughter (N5 -> N4 Z') is given its helicity, for its own decay.
  The helicity is the physical one along its direction of flight in the lab,
  drawn with the share |M|^2 of the whole decay N5 -> N4 Z'(-> l- l+) gives
  it at the sampled directions of the parent spin, the daughter and the two
  leptons. A cut on the leptons therefore changes the helicity mix of the
  daughters it keeps. The density of a record that stores this helicity is
  the density of that helicity; a record without one (any record made before
  this was added) keeps the density summed over the two. Only the helicity is
  kept: the coherence between the daughter's two helicities (a spin
  transverse to its direction of flight) is not, so the daughter's own decay
  is azimuthally symmetric about its direction of flight. With an h' or a
  photon, and in the three-body decay through off-shell mediators, a massive
  daughter gets no helicity and decays as an unpolarized particle.

Samples made before this change have isotropic Z' decays.

A record belongs to a decay only if its parent and its daughter have the
decay's masses and, with a mediator on shell, its lepton pair has the
mediator's mass. Any other record has density zero, so two models that differ
in one of these masses do not weight each other's events. A mass squared is
compared within 1e-12 E_parent E of the particle, a few thousand times the
rounding of generated momenta: 1 and 2 MeV daughters stay distinct for parents
up to about 1.7 TeV. Momenta stored with less than double precision, or
smeared, have density zero.
