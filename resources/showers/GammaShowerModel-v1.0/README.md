# GammaShowerModel v1.0

Shower model used by `GammaDISFromSpline`. It describes the longitudinal Cherenkov
light profile of a particle shower in ice, separately for each particle type, as a
sum of one or two gamma-function components whose parameters are sampled per shower.
This reproduces the event-to-event fluctuations of real showers (late starts, double
peaks) instead of a single average profile.

## How the model was made

**Simulation.** Single-particle showers were simulated with 
* Geant4 version 11.2.2
* physics list: `FTFP_BERT`
* 1 mm production cuts, no optical physics
* Medium: H2O at 0.917 g/cm3 (ice)
* Geometry: The primary starts on the axis of a 30 m long ice cylinder
* Cherenkov photons are not tracked; at every step of a charged particle above threshold the number
of photons is computed with the Frank–Tamm formula (n = 1.33, 300–600 nm) and added to a
histogram of depth along the primary direction (600 bins of 5 cm)
* 1000 showers were simulated per particle type and energy (500 at 100 TeV).

**Particle types.** Each type has its own entry in the model, fitted to showers of that
type only:

| PDG | particle |
|---|---|
| 11 | e⁻ (also used for e⁺) |
| 22 | γ |
| 111 | π⁰ |
| ±211 | π± |
| ±321 | K± |
| 130, 310 | K⁰_L, K⁰_S |
| 2212, 2112 | p, n |
| −2212, −2112 | p̄, n̄ |

All particle types were simulated at 10, 30, 100, 300, 1000, 3000, 10⁴, 3·10⁴ and
10⁵ GeV, so the model covers 10 GeV – 100 TeV for each of them.

[Note: Electrons and photons are therefore sampled from electromagnetic showers, not from
hadronic ones. Only the functional form is shared between particle types.]

**Fit.** Each simulated profile is fitted with one or two gamma components. A second
component is kept only if it carries at least 5% of the light. Per particle type and
energy, the model stores:

- `pm`: the probability of one or two components;
- `mean`, `cov`: for each number of components m, the mean and covariance of the
  component parameters (log centroid, log width and, for m = 2, the log ratio of the
  weights), treated as a multivariate Gaussian;
- `logN`, `logNsig`: the mean and spread of the log of the total light yield
  (lognormal).

These are interpolated on a grid in log10(E/GeV) between the lowest and highest simulated energy.

## How a shower is sampled

For a particle of kinetic energy E (total energy minus mass):

1. Draw the number of components m from `pm(E)`.
2. Draw the component parameters from the Gaussian with `mean(E)` and `cov(E)`
   (eigenvalues of the covariance are floored at 1e-3). A draw is repeated if a
   component has α ≤ 1 or lies more than 2.5σ below the mean in log centroid or log
   width; the late and wide side is not restricted. 
3. Draw the total yield N from the lognormal distribution, and give each component its
   share N·w_i.

Each component is a gamma distribution in depth z (cm) from the start of the shower:

$\frac{dN}{dz} = \text{Amplitude} \cdot \beta^{\alpha} e^{-\beta z} \frac{1}{\Gamma(\alpha)}$

Outside the simulated energy range, the parameters at the nearest end of the range are
used, and the yield is scaled linearly with energy.

## Output of GammaDISFromSpline

Pythia 8 generates the full DIS event (hard scattering, parton shower, hadronization).
Each final-state particle of that event is then either decayed, showered, returned as
a regular particle, as described below.

### 1. Particles that are decayed

Only particles with cτ < 1 µm are decayed, by Pythia: resonances (ρ, ω, Δ, K*, ...),
η, η′, Σ⁰, J/ψ, and similar. Their decay products are treated like any other final-state
particle. π⁰, π±, K, charm and b hadrons and τ leptons stay intact. 

### 2. Secondary particles of the interaction

These are the entries of the interaction record's secondary list
(`secondary_types` / `secondary_momenta` in the output of `SaveEvents`), in this order.

| position | particle |
|---|---|
| first | outgoing lepton: μ or τ (CC), or ν (NC) | 
| next 24 (= (10 + 2) × Kmax) | `GammaSubshower`: one gamma component of each of the showered particle (top 10 most energetic). Shower particles: e±, γ, π⁰, π±, K±, K⁰_S, K⁰_L, p, n, p̄, n̄ |
| last | Charmed hadron: the most energetic D⁰, D̄⁰, D±, Ds± or Λc⁺, or an empty `GammaSubshower` if the event has no charmed hadron | 

Note:

- all remaining hadrons, i.e. the ones beyond the 10 and those without a model (Λ, Σ,
  Ξ, charm hadrons other than the leading one, b hadrons, ...), combined into one π⁰ shower
  with their summed kinetic energy;
- in CC ν_e / ν̄_e, the outgoing e⁻ / e⁺, are showered into `GammaSubshower`s with the electron model. It is not a separate particle.
- The outgoing μ, τ or ν and the charm hadron are not showered. SIREN can propagate them
further if processes are registered for them, e.g. `DMesonELoss` and `CharmMesonDecay`
for D mesons. 

### 3. Interaction parameters

Single numbers attached to the interaction, written by `SaveEvents` as
`interaction_param_keys` / `interaction_param_values`.

**Shape of each `GammaSubshower`** (keyed by its position i in the secondary list; unused
slots have no entries). These are the only place where α and β are stored:

| key | meaning |
|---|---|
| `sec<i>_amp` | amplitude of the component |
| `sec<i>_alpha`, `sec<i>_beta` | gamma-function shape, dN/dz ∝ z^(α−1) e^(−βz), z in cm |
| `sec<i>_parent` | index j of the parent final state hadron in `hadron<j>_*`, or −1 for the electron |

**Bookkeeping.** The following are copies or sums of 4-momenta, used to check energy
conservation, to recompute the cross section when weighting, and to link sub-showers
to their parent final state hadrons. 

| key | meaning |
|---|---|
| `hadron<j>_pid`, `hadron<j>_E/px/py/pz`, `hadron<j>_Ekin` | each final state hadron that was showered (the π⁰ remainder included); `Ekin` is the energy given to the shower model |
| `lep_E/px/py/pz` | the outgoing lepton (the same as the first secondary; in CC ν_e the showered electron) |
| `charm_pid`, `charm_E/px/py/pz` | the charm hadron in the last slot (0 if none) |
| `had_E/px/py/pz` | the whole hadronic system, i.e. everything except the outgoing lepton |
| `muon_E/px/py/pz` | summed muons from decays inside the Pythia event (e.g. J/ψ → μ⁺μ⁻). These are rare, are not returned as particles and are not showered for simplicity |
| `invisible_E/px/py/pz` | summed neutrinos from decays inside the Pythia event; zero with the current decay setting |

They satisfy `had` = Σ `hadron<j>` + `charm` + `muon` + `invisible`, and `lep` + `had` =
incoming ν + target nucleon.

**Event kinematics:** `energy` (E_ν), `bjorken_x`, `bjorken_y`, `target_pdg` (the nucleon
Pythia used), `had_count` (number of `hadron<j>` entries).

## Usage

```python
import siren
nue = siren.dataclasses.Particle.ParticleType.NuE
procs, _ = siren.utilities.load_processes("CSMSDISSplines", primary_types=[nue],
                                          process_types=["CC"], gamma_showers=True)
```

`gamma_showers=True` uses `GammaDISFromSpline` instead of `DISFromSpline`. The shower
model is downloaded into this directory the first time it is needed (or into
`~/.siren/resources/showers/GammaShowerModel-v1.0/` if this directory is not writable).
`shower_model_path=...` uses another model file instead. SIREN must be built with
Pythia 8 (≥ 8.318) and, for the default PDF set, LHAPDF with `LHAPDF_DATA_PATH` set.

## File

The model is stored on Zenodo: https://doi.org/10.5281/zenodo.25897500 (record 25897500).

| file | SHA-256 |
|---|---|
| `shower_model.json` | `5b1ab6a94ddec43de8ce36623a0cf7a73fd9b698c28413aa9e3ef8f07688d063` |

`shower_model.json` contains `Kmax`, `species` (the arrays above, flattened row-major)
and a `metadata` block with the simulation and fit settings. The record also contains
`shower_model.npz`, the same model in the format of the Python sampler.
