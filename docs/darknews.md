# DarkNews processes

[DarkNews](https://github.com/mhostert/DarkNews-generator) models heavy neutral leptons (HNLs) that couple through a dark photon $Z'$, a dark scalar $h'$ or a transition magnetic moment. The `DarkNewsTables` resource makes the processes of one DarkNews model available to SIREN:

- upscattering, $\nu A \to N A$, on a nucleus (coherent) and on its protons and neutrons (elastic);
- the decays $N \to \nu \gamma$, $N \to \nu e^+ e^-$ and $N \to \nu \mu^+ \mu^-$, through on-shell or off-shell mediators.

DarkNews supplies the physics of each process: the total and differential cross sections, and the total and differential decay widths. SIREN does the rest. It places the upscattering and the decay in the detector geometry, samples the final states, and computes the weight of each event. The weighted events give the expected rate of these processes in the detector.

## Requirements

```bash
python -m pip install "siren[DarkNews]"
```

This installs DarkNews 1.1.0 or newer, which needs Python 3.11 or newer. On older Python, pip stops with "No matching distribution found".

SIREN does not use an older DarkNews. Loading the processes then raises `ImportError: SIREN's DarkNews processes need DarkNews 1.1.0 or newer`, followed by the installed version. Without DarkNews it raises `ImportError: SIREN's DarkNews processes need DarkNews, which is not installed`.

## Loading a model

```python
import siren
from siren import utilities

NuMu = siren.dataclasses.Particle.ParticleType.NuMu
detector_model = utilities.load_detector("CCM")

# DarkNews model arguments: masses in GeV, mu_tr_mu4 in GeV^-1
model = dict(m4=0.0235, mu_tr_mu4=6e-7, UD4=0, Umu4=0, epsilon=0.0, gD=0.0,
             decay_product="photon", noHC=True, HNLtype="dirac")

primary_processes, secondary_processes, upscattering_keys, decay_keys = utilities.load_processes(
    "DarkNewsTables",
    primary_type=NuMu,
    detector_model=detector_model,   # its nuclei are the targets
    table_name=f"DarkNewsTables-v{utilities.darknews_version()}/my_dipole_model",
    **model,
)
```

- `primary_processes[NuMu]` holds the upscattering cross sections of the beam neutrino. Give it to the injector and to the weighter as the primary interactions.
- `secondary_processes` maps each heavy neutrino type to its decays. Give it as the secondary interactions.
- `decay_product` is `"photon"`, `"e+e-"` or `"mu+mu-"`.
- `table_name` is required. It names the directory of the saved tables (see below).
- The model arguments are those of DarkNews's `ThreePortalModel` or `GenericHNLModel`.

The scripts in `resources/examples/example2` show complete runs, from the model to weighted events.

## Conventions

**Units.** Cross sections are in $\mathrm{cm}^2$. Widths, masses and momenta are in GeV.

**Particle types.** A Dirac heavy neutrino made by a neutrino is `N4` (or `N5`, `N6`). One made by an antineutrino is `N4Bar`. A Majorana heavy neutrino is always `N4`.

**Helicity.** A beam neutrino has helicity $-1/2$ and an antineutrino $+1/2$. Helicity-conserving upscattering gives the heavy neutrino the same helicity, and helicity-flipping upscattering the opposite one. Each record stores this helicity. The heavy neutrino then decays with the angular distribution of its own helicity.

**Variables of the differential decay width.** Angles are in the rest frame of the parent, measured from its direction of flight.

| Decay | Variables |
|---|---|
| $N \to \nu \gamma$, and $N \to \nu h'$ with the $h'$ on shell | cosine of the angle of the photon or the $h'$ |
| $N \to \nu Z'$ with the $Z'$ on shell | cosine of the $Z'$ angle, and the $\ell^-$ direction in the $Z'$ rest frame |
| $N \to \nu \ell^- \ell^+$ with the mediators off shell | $t$, $u$, the cosine of the $\ell^+$ angle, and the azimuth of the $\nu$ about the $\ell^+$ direction |

The invariants of the three-body decay are

$$
t = (p_{\ell^-} + p_{\ell^+})^2, \qquad u = (p_{\ell^-} + p_\nu)^2 .
$$

## Saved tables

Filling the cross-section tables and integrating a three-body width take time. SIREN reads saved results from `table_name`, a directory below the `DarkNewsTables` resource directory. To save the results of a run:

```python
import os
from siren._util import get_processes_model_path

SaveDarkNewsProcesses = siren.resources.processes.DarkNewsTables.SaveDarkNewsProcesses
table_dir = os.path.join(get_processes_model_path("DarkNewsTables"), table_name)
SaveDarkNewsProcesses(table_dir, primary_processes, upscattering_keys, secondary_processes, decay_keys)
```

Use one `table_name` per model, and include the DarkNews version in it. SIREN compares each saved table with the requested model and the installed DarkNews version. If they differ, it warns and computes the table again.

## Results compared with DarkNews 0.4

DarkNews 1.0 and 1.1 corrected several cross sections and widths of DarkNews 0.4. Rates from SIREN change with them, for the same model arguments. The [DarkNews changelog](https://github.com/mhostert/DarkNews-generator/blob/main/CHANGELOG.md) lists the corrections. Events generated with DarkNews 0.4 should be generated again.
