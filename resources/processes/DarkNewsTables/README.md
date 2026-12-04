A location to store cross section calculations performed within DarkNews

Dirac HNLs produced by an antineutrino carry the corresponding antiparticle
type (for example, `N4Bar`). Use this type for their secondary vertex. A heavy
daughter retains its charge in a cascade. A neutrino-produced Dirac HNL and a
Majorana HNL keep their usual type.

When reweighting an archived single-beam sample that uses unsigned HNL types
and the physical helicity convention, pass `signed_hnl=False` to both loaders
when rebuilding the original beam's processes. An archive written before the
physical-helicity correction in PR #234 also requires the original convention.

Reopening a table directory assigns the beam identity requested by the loader.
A standalone pickled interaction retains the beam identity and helicity it had when saved.
A decay-only setup without a projectile averages the two helicity cases for either parent sign.
Pass the producing projectile explicitly to select cases using the recorded parent helicity.
