# DarkNews processes

This directory connects SIREN to DarkNews, which models heavy neutral leptons
(HNLs: `N4`, `N5`, `N6`). An HNL is made by upscattering of a neutrino on a
nucleus or a nucleon and decays in the detector. `DarkNewsCrossSection.py`
gives the cross sections, `DarkNewsDecay.py` the decays, and `processes.py`
builds both for `siren.resources.load_processes`. `SIREN_Controller` uses the
same classes through `PyDarkNewsInteractionCollection`. "The loaders" below
means these two, `processes.py` and `PyDarkNewsInteractionCollection`. Their
cross-section tables can be stored in sub-directories here.

Notation: l- and l+ are the charged leptons of the decay, Z' a vector mediator,
h' a scalar mediator, CP the combined charge conjugation and parity, and |M|^2
the squared matrix element. DarkNews describes each decay channel and parent
helicity by a separate decay case.

## Particles and antiparticles

In a Dirac model an HNL made by an antineutrino is the antiparticle, with its
own type (for example `N4Bar`). Use that type for its secondary vertex. In a
cascade, the heavy daughter of an antiparticle is an antiparticle too
(`N5Bar` -> `N4Bar`). A Dirac HNL made by a neutrino, and a Majorana HNL from
either beam, have the particle type.

DarkNews's decay cases describe an HNL made by a neutrino. An HNL made by an
antineutrino decays as their CP image: through the case of the opposite
helicity, with l- and l+ exchanged. An `N4Bar` of helicity h with l+ at
momentum p and l- at q decays as an `N4` of helicity -h with l- at p and l+ at
q.

The exchange matters for the three-body decay through off-shell mediators,
which depends on which lepton is which through the axial coupling of the Z.
SIREN's density and sampler give the l- the momentum of DarkNews's l+, and the
reverse, for every `N4Bar` (also a decay-only one, without a projectile) and
for a Majorana HNL made by an antineutrino. A Majorana HNL of one helicity
therefore decays the same way whichever beam made it.

## One set of decays per parent

`PyDarkNewsInteractionCollection` takes its beams from the model's
`nu_flavors`, unless `projectile_type` names one. With neutrinos and
antineutrinos in `nu_flavors`, a Dirac model gets one set of decays for `N4`
and one for `N4Bar`. Each set reads the parent's helicity as its own beam
gives it.

A Majorana HNL has the same type from both beams, and so does a Dirac HNL with
`signed_hnl=False`. Its secondary vertex needs one set of decays only. The
decays of two single-beam setups in one `InteractionCollection` double the
width and halve the decay length.

- A Majorana HNL is its own antiparticle, so its decay follows from its
  helicity alone. The decays built for a neutrino beam and those built for an
  antineutrino beam describe the same decay of the same parent, and either set
  serves both beams. A collection built with both beams makes one set. It reads
  the parent's recorded helicity, as a single-beam collection does.
- An unsigned Dirac HNL from both beams is a particle or an antiparticle, and
  its record does not say which. A collection built with both beams makes one
  set and treats the parent as an unpolarized `N4`, so its antiparticles get
  the lepton roles of an `N4`. With `signed_hnl=True` they have their own type
  and roles.

Reopening a table directory gives the decays the beam that the loader asks
for. A pickled interaction used on its own keeps the beam and helicity it had
when it was saved. A decay-only setup without a projectile averages the two
helicity cases, for either parent sign. To select the case from the recorded
parent helicity, pass the projectile that made the parent.

## Older samples

To reweight an archived single-beam sample with unsigned HNL types and the
physical helicity convention, pass `signed_hnl=False` to both loaders when
rebuilding the processes of the original beam.

A sample written before PR #234 stores the helicity of the upscattered HNL
with the opposite sign, and nothing in a record says which convention wrote
it. These classes would give each of its records the other helicity case, so
such a sample cannot be reweighted with them and has to be generated again.
Such samples also have isotropic Z' decays (next section).

## Decay angles of N -> nu Z'(-> l- l+) with the Z' on shell

SIREN follows the Z' polarization; DarkNews's own generator decays the Z'
isotropically. The HNL is polarized, so the Z' it emits is polarized too, and
the Z' helicity is correlated with its direction. For m_Z' << m_N the Z' is
mostly longitudinal, a fraction 1 / (1 + 2 r^2) with r = m_Z' / m_N, and the l-
then goes as sin^2 about the Z' direction in the Z' rest frame.
`DarkNewsDecay.py` draws the lepton pair from, and weights it with, |M|^2 of
N -> nu Z'(-> l- l+) for the parent's helicity and the Z' direction.

- The density variables (`cost,cost_lepton,phi_lepton`) are the cosine of the
  Z' angle in the parent's rest frame, measured from the parent's direction of
  flight (from z for a parent at rest), and the l- direction in the rest frame
  of the Z'.
- The Z' angle keeps its distribution, and the l- density given the Z'
  integrates to one. Widths, decay lengths and the Z' direction therefore do
  not change. The opening angle of the pair and the sharing of its energy do:
  by up to about a quarter in their means, and by factors of two to four in the
  fraction of very asymmetric pairs, depending on the helicity, on
  m_Z' / m_N and on the boost.
- An HNL made by an antineutrino decays, by CP, like the HNL of the opposite
  helicity with l- and l+ exchanged. A Majorana HNL has both charge channels.
  For a massive daughter their amplitudes are combined with the vertex
  `γ^μ (g P_L − g* P_R)`, where g is the daughter–parent coupling (DarkNews's
  Dih) and P_L, P_R are the chiral projectors. Re(g²) contributes to the width
  and the angular distribution. Im(g²) gives a signed azimuthal asymmetry of
  the leptons for a polarized parent with both vector and axial lepton
  couplings; it integrates to zero in the width. Generation and weighting use
  the same distribution.
- The h' has spin 0 and decays isotropically. The photon of N -> nu gamma does
  not decay.
- A massive daughter (N5 -> N4 Z') is given a helicity for its own decay: the
  physical one, along its direction of flight in the lab. It is drawn with the
  share that |M|^2 of the whole decay N5 -> N4 Z'(-> l- l+) gives it at the
  sampled directions of the parent spin, the daughter and the two leptons. A
  cut on the leptons therefore changes the helicity mix of the daughters it
  keeps. The density of a record that stores this helicity is the density of
  that helicity. A record without one, as written by earlier SIREN versions,
  keeps the density summed over the two.
- Only the daughter's helicity is kept, not the coherence between its two
  helicities (a spin transverse to its direction of flight). The daughter's
  own decay is therefore azimuthally symmetric about its direction of flight.
  With an h' or a photon, and in the three-body decay through off-shell
  mediators, a massive daughter gets no helicity and decays as an unpolarized
  particle.

## Which records a decay accepts

A record belongs to a decay only if its parent and its daughter have the
decay's masses and, with a mediator on shell, its lepton pair has the
mediator's mass. Any other record has density zero, so two models that differ
in one of these masses do not weight each other's events. A mass squared is
compared within 1e-12 E_parent E, where E is the particle's own energy. That
is a few thousand times the rounding of generated momenta: 1 and 2 MeV
daughters stay distinct for parents up to about 1.7 TeV. Momenta stored with
less than double precision, or smeared, have density zero.
