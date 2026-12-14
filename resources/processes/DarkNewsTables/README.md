# DarkNews processes

This directory connects SIREN to DarkNews, which models heavy neutral leptons
(HNLs: `N4`, `N5`, `N6`) made by a neutrino upscattering on a nucleus or a
nucleon and decaying in the detector. `DarkNewsCrossSection.py` gives the cross
sections and `DarkNewsDecay.py` the decays. Two loaders build them:
`processes.py`, for `siren.resources.load_processes`, and
`PyDarkNewsInteractionCollection`, which `SIREN_Controller` uses. Their
cross-section tables can be stored in sub-directories here.

Notation: l- and l+ are the charged leptons of the decay, Z' a vector mediator,
h' a scalar mediator, CPT charge conjugation, parity and time reversal, |M|^2
the squared matrix element. DarkNews describes each decay channel and parent
helicity by a separate decay case.

## Particles and antiparticles

In a Dirac model an HNL made by an antineutrino is the antiparticle and has its
own type (`N4Bar`); in a cascade its heavy daughter is an antiparticle too
(`N5Bar` -> `N4Bar`). A Dirac HNL made by a neutrino, and a Majorana HNL from
either beam, have the particle type.

DarkNews's decay cases describe an HNL made by a neutrino. An HNL made by an
antineutrino decays as their CPT image: an `N4Bar` of helicity h with l+ at
momentum p and l- at q decays as an `N4` of helicity -h with l- at p and l+ at
q, with the same couplings, also complex ones. SIREN exchanges the leptons this way for every `N4Bar` (also a decay-only
one, without a projectile) and for a Majorana HNL made by an antineutrino, so a
Majorana HNL of one helicity decays the same way whichever beam made it. The
exchange matters for the three-body decay through off-shell mediators (through
the axial couplings of the Z and a mass-mixed Z', and the interference of an h'
with a vector mediator when the daughter is massive) and for an on-shell Z'
with an axial lepton coupling.

## One set of decays per parent

`PyDarkNewsInteractionCollection` takes its beams from the model's
`nu_flavors`, unless `projectile_type` names one. With neutrinos and
antineutrinos, a Dirac model gets one set of decays for `N4` and one for
`N4Bar`, each reading the parent's helicity for its own beam.

A Majorana HNL, and a Dirac HNL with `signed_hnl=False`, has the same type from
both beams, so its secondary vertex takes one set of decays; two single-beam
setups in one `InteractionCollection` would double the width. A collection
built with both beams makes one set:

- for a Majorana HNL, which decays according to its helicity alone, a set that
  reads the recorded helicity;
- for an unsigned Dirac HNL, whose record does not say whether it is a particle
  or an antiparticle, a set that treats it as an unpolarized `N4` (so
  antiparticles get the lepton roles of an `N4`). With `signed_hnl=True` they
  have their own type and roles.

Reopening a table directory gives the decays the beam the loader asks for; a
pickled interaction used on its own keeps the beam and helicity it was saved
with. A decay-only setup without a projectile averages the two helicity cases.
To use the recorded parent helicity, pass the projectile that made the parent.

## Which model a record or a saved object belongs to

An upscattering record stores the mass of the upscattered fermion and the Q2
that the sampler drew (`interaction_parameters["Q2"]`). A decay record stores
the masses of the parent and of the daughter. The densities use these stored
values and then require the four-momenta to agree with them within rounding.
The momenta alone are not enough for keV fermions at GeV energies: two masses
differ by less in m^2 than the momenta round, and Q2 near its lower limit is
smaller than the rounding of the product of the two energies. A record of
another mass has density zero. An upscattering record without a stored Q2 is
evaluated from its momenta where they resolve Q2 to 1%, and raises an error
where they do not.

Table directories are named after the particles and the helicity of a process,
not after masses or couplings. A pickled cross section or decay and a saved
decay integral are therefore reused only if every DarkNews parameter of the
saved process (masses, couplings, mixings, DarkNews version) equals that of the
requested one (`saved_model.py`). Otherwise a warning is given and the object is
built for the requested model. A decay restored from a pickle passes the same
checks as a new one, whichever code unpickles it.

## Older samples

To reweight an archived single-beam sample with unsigned HNL types and the
physical helicity convention, pass `signed_hnl=False` to both loaders when
rebuilding the processes of the original beam.

Samples written before PR #234 store the helicity of the upscattered HNL with
the opposite sign, and a record does not say which convention wrote it. They
cannot be reweighted with these classes and have to be generated again. Their
Z' decays are also isotropic (next section).

## Decay angles of N -> nu Z'(-> l- l+) with the Z' on shell

The HNL is polarized, so the Z' it emits is polarized too: for m_Z' << m_N it is
mostly longitudinal, a fraction 1 / (1 + 2 r^2) with r = m_Z' / m_N, and the l-
then goes as sin^2 about the Z' direction in the Z' rest frame. DarkNews's own
generator decays the Z' isotropically. `DarkNewsDecay.py` draws and weights the
lepton pair with |M|^2 of N -> nu Z'(-> l- l+) for the parent's helicity.

- The density variables (`cost,cost_lepton,phi_lepton`) are the cosine of the
  Z' angle in the parent's rest frame, from the parent's direction of flight (z
  for a parent at rest), and the l- direction in the Z' rest frame.
- The l- density given the Z' integrates to one, so widths, decay lengths and
  the Z' direction are unchanged. The opening angle and energy sharing of the
  pair change: by up to about a quarter in their means, and by factors of two
  to four in the fraction of very asymmetric pairs, depending on the helicity,
  m_Z' / m_N and the boost.
- A Majorana HNL has both charge channels. For a massive daughter they
  interfere, with the vertex `γ^μ (g P_L − g* P_R)` and g the daughter–parent
  coupling (DarkNews's Dih). Re(g²) enters the width and the angular
  distribution. Im(g²) gives an azimuthal asymmetry of the leptons for a
  polarized parent with both vector and axial lepton couplings, and integrates
  to zero in the width.
- The h' has spin 0 and decays isotropically. The photon of N -> nu gamma does
  not decay.
- A massive daughter (N5 -> N4 Z') gets a helicity for its own decay, along its
  direction of flight in the lab, drawn with the share that |M|^2 of the whole
  decay gives it at the sampled directions. A cut on the leptons therefore
  changes the helicity mix of the daughters it keeps. A record that stores this
  helicity has the density of that helicity; a record without one (earlier
  SIREN versions) keeps the sum over both. The coherence between the two
  helicities is not kept, so the daughter's decay is azimuthally symmetric
  about its direction of flight. With an h', a photon, or off-shell mediators,
  the daughter gets no helicity and decays unpolarized.

## Which records a decay accepts

A record belongs to a decay only if its parent and daughter have the decay's
masses and, with a mediator on shell, its lepton pair has the mediator's mass.
Any other record has density zero, so models that differ in one of these masses
do not weight each other's events. A mass squared is compared within
1e-12 E_parent E, with E the particle's energy: a few thousand times the
rounding of generated momenta, and enough to keep 1 and 2 MeV daughters apart
for parents up to about 1.7 TeV. Momenta stored with less than double
precision, or smeared, have density zero.
