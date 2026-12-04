A location to store cross section calculations performed within DarkNews

Dirac HNLs produced by an antineutrino carry the corresponding antiparticle
type (for example, `N4Bar`). Use this type for their secondary vertex. A heavy
daughter retains its charge in a cascade. A neutrino-produced Dirac HNL and a
Majorana HNL keep their usual type.

When reweighting an archived single-beam sample that uses unsigned HNL types
and the physical helicity convention, pass `signed_hnl=False` to both loaders
when rebuilding the original beam's processes. An archive written before the
physical-helicity correction in PR #234 also requires the original convention.

`PyDarkNewsInteractionCollection` takes its beams from the model's `nu_flavors`
unless `projectile_type` names one. With neutrinos and antineutrinos in
`nu_flavors`, a Dirac model gets one set of decays for `N4` and one for `N4Bar`,
each read with the helicity its own beam gives the parent.

A Majorana HNL has the same type from both beams, and so does a Dirac HNL with
`signed_hnl=False`. Its record does not say which beam made it. Give its
secondary vertex one set of decays only: the decays of two single-beam setups
in one `InteractionCollection` double the width and halve the decay length.
A collection built with both beams makes that one set and treats the parent as
unpolarized. The lifetime does not depend on the helicity, and neither do the
two-body decay angles of a Majorana HNL. Its three-body decay is then the
average of the two helicity cases.

Reopening a table directory assigns the beam identity requested by the loader.
A standalone pickled interaction retains the beam identity and helicity it had when saved.
A decay-only setup without a projectile averages the two helicity cases for either parent sign.
Pass the producing projectile explicitly to select cases using the recorded parent helicity.
