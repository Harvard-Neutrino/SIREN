"""Widths of DarkNews HNL decays: on-shell vector width, helicity cases, angular
and three-body densities, serialization and the two entry points.

DarkNews makes one decay case per parent helicity, each with the parent's full
width, so a parent decays through its own case only; both would double the width.
"""

import math
import os
import pickle
from types import SimpleNamespace

import numpy as np
import pytest

siren = pytest.importorskip("siren")
dn = pytest.importorskip("DarkNews", minversion="1.1.0")

from siren import _util

ParticleType = siren.dataclasses.Particle.ParticleType

DARKNEWS_DIR = os.path.join(
    os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))),
    "resources",
    "processes",
    "DarkNewsTables",
)

HBARC_GEV_M = 1.973269804e-16  # hbar c in GeV m


def _load(name, module_name):
    """`name`.py of the source tree as a module; skips if it is absent or does not load."""
    path = os.path.join(DARKNEWS_DIR, f"{name}.py")
    if not os.path.isfile(path):
        pytest.skip(f"{name}.py not present")
    try:
        return _util.load_module(module_name, path)
    except (ImportError, OSError, RuntimeError) as exc:
        pytest.skip(f"could not load {name}: {exc}")


# ------------------------------------------- on-shell width and helicity cases
def _decay_case(h_parent, hnl_type="dirac", m4=0.106, mzprime=0.030):
    """DarkNews's N4 -> nu e- e+ for h_parent in the three-portal benchmark
    (masses in GeV); the default masses put the Z' on shell."""
    model = dn.model.ThreePortalModel(
        m4=m4, mzprime=mzprime, Umu4=math.sqrt(2.0e-10), UD4=1.0, epsilon=8e-4, gD=2.0, HNLtype=hnl_type
    )
    return dn.processes.FermionDileptonDecay(
        nu_parent=dn.pdg.neutrino4,
        nu_daughter=dn.pdg.nulight,
        final_lepton1=dn.pdg.electron,
        final_lepton2=-dn.pdg.electron,
        h_parent=h_parent,
        TheoryModel=model,
    )


def _chiral_vector_width(g2, m_parent, m_vector):
    """Gamma(N -> nu V) of a Dirac N with chiral vector coupling g, g^2 = g2, derived by hand."""
    r2 = (m_vector / m_parent) ** 2
    return g2 * m_parent**3 / (32.0 * math.pi * m_vector**2) * (1.0 - r2) ** 2 * (1.0 + 2.0 * r2)


@pytest.mark.parametrize("hnl_type,channels", [("dirac", 1.0), ("majorana", 2.0)])
@pytest.mark.parametrize("m4,mzprime", [(0.106, 0.030), (0.42, 0.030), (0.15, 0.12)])
def test_on_shell_vector_width(hnl_type, channels, m4, mzprime):
    """The width of one helicity case is Gamma(N -> nu V), with g = Dih, times the number of charge channels."""
    module = _load("DarkNewsDecay", "siren_test_darknews_decay_width")
    case = _decay_case(-1, hnl_type, m4, mzprime)
    assert case.vector_on_shell and case.scalar_off_shell
    width = module.PyDarkNewsDecay(case).HelicityStateWidth()
    expected = channels * _chiral_vector_width(abs(case.Dih) ** 2, case.m_parent, case.mzprime)
    assert width == pytest.approx(expected, rel=1e-10, abs=0)
    # DarkNews's analytic total_width() is the same width
    assert float(np.real(case.total_width())) == pytest.approx(width, rel=1e-10, abs=0)


def _helicity_pair(module, projectile_helicity=-0.5, case=None):
    """{h_parent: decay} of the two helicity cases of `case` (default _decay_case), set up as the
    entry points do for a nu_mu (projectile_helicity -1/2), nu_mu-bar (+1/2) or unknown (None) beam."""
    case = case or _decay_case
    decays = {h: module.PyDarkNewsDecay(case(h)) for h in (-1, +1)}
    projectile = None if projectile_helicity is None else (
        ParticleType.NuMu if projectile_helicity < 0 else ParticleType.NuMuBar)
    module.assign_helicity_cases(list(decays.values()), projectile)
    return decays


def _hnl_record(decay, helicity, energy=1.0):
    """The parent of `decay` with physical `helicity` (0: none stored) and `energy` GeV, along z."""
    record = siren.dataclasses.InteractionRecord()
    record.signature = decay.GetPossibleSignatures()[0]
    record.primary_mass = decay.dec_case.m_parent
    momentum = math.sqrt(energy**2 - record.primary_mass**2)
    record.primary_momentum = [energy, 0.0, 0.0, momentum]
    record.primary_helicity = helicity
    return record


def _upscattered_helicity(h_upscattered, projectile_helicity):
    """HNL helicity as PyDarkNewsCrossSection.SecondaryHelicities stores it, for the
    upscattering case h_upscattered and the beam of projectile_helicity (as in _helicity_pair)."""
    xs_module = _load("DarkNewsCrossSection", "siren_test_darknews_cross_section_width")
    projectile = SimpleNamespace(pdgid=14 if projectile_helicity < 0 else -14)
    xs = xs_module.PyDarkNewsCrossSection(SimpleNamespace(h_upscattered=h_upscattered, nu_projectile=projectile))
    record = siren.dataclasses.InteractionRecord()  # no helicity on the beam record
    return xs.SecondaryHelicities(record)[0]


@pytest.mark.parametrize("projectile_helicity", [-0.5, 0.5])
@pytest.mark.parametrize("h_upscattered", [-1, +1])
def test_parent_decays_through_its_own_helicity_case(h_upscattered, projectile_helicity):
    """An upscattered HNL decays through the helicity case that matches it, with the
    full width, and its native decay length is beta gamma c tau of that width."""
    module = _load("DarkNewsDecay", "siren_test_darknews_decay_width")
    decays = _helicity_pair(module, projectile_helicity)
    width = decays[-1].HelicityStateWidth()
    helicity = _upscattered_helicity(h_upscattered, projectile_helicity)
    # the physical helicity: the beam's for conserving production, the opposite for flipping
    assert helicity == (projectile_helicity if h_upscattered == -1 else -projectile_helicity)
    record = _hnl_record(decays[-1], helicity)

    for h_parent, decay in decays.items():
        expected = width if h_parent == h_upscattered else 0.0
        assert decay.TotalDecayWidth(record) == pytest.approx(expected, rel=1e-6, abs=0)
        assert decay.TotalDecayWidthAllFinalStates(record) == pytest.approx(expected, rel=1e-6, abs=0)

    # The native sum over decays gives the decay length of one helicity case
    # (beta gamma c tau; SIREN's hbar c is rounded at the 1e-4 level).
    collection = siren.interactions.InteractionCollection(ParticleType.N4, list(decays.values()))
    length = collection.TotalDecayLengthAllFinalStates(record)
    assert length == pytest.approx(decays[h_upscattered].TotalDecayLengthAllFinalStates(record), rel=1e-12, abs=0)
    gamma_beta = math.sqrt(record.primary_momentum[0] ** 2 - record.primary_mass**2) / record.primary_mass
    assert length == pytest.approx(gamma_beta * HBARC_GEV_M / width, rel=1e-3, abs=0)


def test_untracked_helicity_is_treated_as_unpolarized():
    """A parent without a stored helicity (0) gets half of each case's width."""
    module = _load("DarkNewsDecay", "siren_test_darknews_decay_width")
    decays = _helicity_pair(module)
    width = decays[-1].HelicityStateWidth()
    record = _hnl_record(decays[-1], helicity=0.0)
    assert sum(d.TotalDecayWidthAllFinalStates(record) for d in decays.values()) == pytest.approx(width, rel=1e-6, abs=0)
    assert decays[+1].TotalDecayWidth(record) == pytest.approx(0.5 * width, rel=1e-6, abs=0)


def test_unpolarized_without_a_projectile():
    """Without a beam to relate the stored helicity to h_parent, every parent gets half of each case's width."""
    module = _load("DarkNewsDecay", "siren_test_darknews_decay_width")
    decays = _helicity_pair(module, projectile_helicity=None)
    width = decays[-1].HelicityStateWidth()
    for helicity in (-0.5, 0.0, +0.5):
        record = _hnl_record(decays[-1], helicity)
        assert [d.TotalDecayWidth(record) for d in decays.values()] == pytest.approx([0.5 * width, 0.5 * width], rel=1e-6, abs=0)


def test_width_is_computed_once(monkeypatch):
    """The width of a decay case is computed once, however often it is asked for."""
    module = _load("DarkNewsDecay", "siren_test_darknews_decay_width")
    decay = _helicity_pair(module)[-1]
    calls = []
    original = module.PyDarkNewsDecay._compute_helicity_state_width

    def counting(self):
        calls.append(1)
        return original(self)

    monkeypatch.setattr(module.PyDarkNewsDecay, "_compute_helicity_state_width", counting)
    record = _hnl_record(decay, helicity=0.5)
    for _ in range(50):
        decay.TotalDecayWidth(record)
        decay.TotalDecayWidthAllFinalStates(record)
    assert len(calls) == 1


def test_helicity_cases_survive_pickling():
    """The helicity cases keep their set-up and widths through a pickle."""
    module = _load("DarkNewsDecay", "siren_test_darknews_decay_width")
    decays = list(_helicity_pair(module).values())
    record = _hnl_record(decays[0], helicity=-0.5)  # helicity conserving from a neutrino
    restored = pickle.loads(pickle.dumps(decays))
    for before, after in zip(decays, restored):
        assert after.helicity_siblings == 2 and after.projectile_helicity == -0.5
        assert after.TotalDecayWidth(record) == before.TotalDecayWidth(record)
    length = siren.interactions.InteractionCollection(ParticleType.N4, decays).TotalDecayLengthAllFinalStates(record)
    assert siren.interactions.InteractionCollection(ParticleType.N4, restored).TotalDecayLengthAllFinalStates(
        record) == pytest.approx(length, rel=1e-12, abs=0)


@pytest.mark.parametrize("projectile,expected_parent,expected_daughter", [
    (ParticleType.NuMu, ParticleType.N4, ParticleType.NuLight),
    (ParticleType.NuMuBar, ParticleType.N4Bar, ParticleType.NuLightBar),
])
@pytest.mark.parametrize("helicity", [-0.5, 0.5, 0.0])
def test_mixed_beams_keep_the_single_beam_lifetime(projectile, expected_parent, expected_daughter, helicity):
    """Decays of both beams in one collection give a parent the decay length of its
    own beam's decays. With signed_hnl=False the parent is recorded as N4 and
    keeps that length."""
    module = _load("DarkNewsDecay", "siren_test_darknews_decay_width")
    nu = _helicity_pair(module, -0.5)
    antinu = _helicity_pair(module, 0.5)
    own = nu if projectile == ParticleType.NuMu else antinu
    record = _hnl_record(own[-1], helicity)
    assert record.signature.primary_type == expected_parent
    assert record.signature.secondary_types[0] == expected_daughter
    mixed = siren.interactions.InteractionCollection(expected_parent, [*nu.values(), *antinu.values()])
    separate = siren.interactions.InteractionCollection(expected_parent, list(own.values()))
    length = mixed.TotalDecayLengthAllFinalStates(record)
    assert length > 0 and math.isfinite(length)
    assert length == pytest.approx(separate.TotalDecayLengthAllFinalStates(record), rel=1e-14, abs=0)

    module.assign_helicity_cases(list(own.values()), projectile, signed_hnl=False)
    unsigned_record = _hnl_record(own[-1], helicity)
    assert unsigned_record.signature.primary_type == ParticleType.N4
    assert separate.TotalDecayLengthAllFinalStates(unsigned_record) == pytest.approx(length, rel=1e-14, abs=0)


# -------------------------------------------------------- two-body densities
def _boost(p, beta):
    """Boost the four-vector p = (E, px, py, pz) by the velocity beta."""
    b2 = float(np.dot(beta, beta))
    if b2 == 0:
        return np.array(p, dtype=float)
    gamma = 1.0 / math.sqrt(1.0 - b2)
    bp = float(np.dot(beta, p[1:]))
    return np.array([gamma * (p[0] + bp), *(np.array(p[1:]) + ((gamma - 1.0) * bp / b2 + gamma * p[0]) * np.array(beta))])


def _two_body_record(decay, helicity, cost, energy=1.0, lepton_direction=(0.0, 1.0, 0.0)):
    """N -> nu + X with X at cos(theta) = cost in the N rest frame; X is a photon, or a Z' or h' -> e+ e-
    (e- along lepton_direction in the rest frame of X)."""
    record = _hnl_record(decay, helicity, energy)
    case = decay.dec_case
    m_parent = case.m_parent
    if not hasattr(case, "vector_on_shell"):
        m_x = 0.0  # a photon
    else:
        m_x = case.mzprime if case.vector_on_shell else case.mhprime
    p_star = (m_parent**2 - m_x**2) / (2.0 * m_parent)
    direction = np.array([math.sqrt(1.0 - cost**2), 0.0, cost])
    to_lab = np.array([0.0, 0.0, math.sqrt(energy**2 - m_parent**2) / energy])
    nu = _boost([p_star, *(-p_star * direction)], to_lab)
    if m_x == 0:
        visible = {ParticleType.Gamma: _boost([p_star, *(p_star * direction)], to_lab)}
    else:
        # the decay's own lepton mass: the density is zero off the mediator's mass shell
        m_e = case.mm
        p_e = math.sqrt(m_x**2 / 4.0 - m_e**2)
        x_velocity = p_star / math.sqrt(p_star**2 + m_x**2) * direction
        n = np.asarray(lepton_direction, dtype=float)
        visible = {ParticleType.EMinus: _boost(_boost([m_x / 2.0, *(p_e * n)], x_velocity), to_lab),
                   ParticleType.EPlus: _boost(_boost([m_x / 2.0, *(-p_e * n)], x_velocity), to_lab)}
    record.secondary_momenta = [list(visible.get(t, nu)) for t in record.signature.secondary_types]
    return record


def _lepton_directions(decay):
    """(e- direction in the rest frame of X, weight) pairs that integrate the density over that
    direction: exactly with 4 x 6 points for an on-shell Z' (quadratic in it), one point otherwise."""
    case = decay.dec_case
    if not (hasattr(case, "vector_on_shell") and case.vector_on_shell):
        return [((0.0, 1.0, 0.0), 1.0)]
    nodes, weights = np.polynomial.legendre.leggauss(4)
    phis = (np.arange(6) + 0.5) * 2.0 * np.pi / 6
    return [((math.sqrt(1 - c**2) * math.cos(phi), math.sqrt(1 - c**2) * math.sin(phi), c), w * 2.0 * np.pi / 6)
            for c, w in zip(nodes, weights) for phi in phis]


def _photon_case(h_parent, hnl_type="dirac"):
    """DarkNews's N4 (106 MeV) -> nu gamma through a transition magnetic moment."""
    model = dn.model.GenericHNLModel(m4=0.106, mu_tr_mu4=6e-7, HNLtype=hnl_type)
    return dn.processes.FermionSinglePhotonDecay(
        nu_parent=dn.pdg.neutrino4, nu_daughter=dn.pdg.nulight, h_parent=h_parent, TheoryModel=model)


@pytest.mark.parametrize("case", [_decay_case, _photon_case, lambda h: _photon_case(h, "majorana")],
                         ids=["vector-dilepton", "dipole-photon", "dipole-photon-majorana"])
@pytest.mark.parametrize("helicity", [-0.5, 0.0, +0.5])
def test_angular_density_integrates_to_one(case, helicity):
    """Summed over the helicity cases, the final-state density integrates to one over cos(theta)
    (and the e- direction for an on-shell Z'), also for an untracked helicity (0). DarkNews's
    differential width carries a factor Gamma(Z' -> e+ e-) that must cancel."""
    module = _load("DarkNewsDecay", "siren_test_darknews_decay_width")
    decays = list(_helicity_pair(module, case=case).values())
    nodes, weights = np.polynomial.legendre.leggauss(12)
    total = sum(decay.TotalDecayWidthAllFinalStates(_hnl_record(decay, helicity)) for decay in decays)
    assert total == pytest.approx(decays[0].HelicityStateWidth(), rel=1e-6, abs=0)
    integral = 0.0
    for decay in decays:
        for cost, weight in zip(nodes, weights):
            for direction, lepton_weight in _lepton_directions(decay):
                record = _two_body_record(decay, helicity, cost, lepton_direction=direction)
                # the native FinalStateProbability: DifferentialDecayWidth / TotalDecayWidth
                integral += (weight * lepton_weight * decay.TotalDecayWidth(record) / total
                             * decay.FinalStateProbability(record))
                assert decay.DifferentialDecayWidth(record) == pytest.approx(
                    decay.TotalDecayWidth(record) * decay.FinalStateProbability(record), rel=1e-6, abs=0)
    assert integral == pytest.approx(1.0, rel=1e-9, abs=0)


def _on_shell_mediator_case(mediator, lepton_couplings, mass=0.030):
    """N4 (106 MeV) -> nu X with X a Z' or h' of `mass` GeV on shell, which then
    goes to e+ e- through the given couplings."""
    if mediator == "vector":
        model = dn.model.GenericHNLModel(m4=0.106, mzprime=mass, d_mu4=1e-4, HNLtype="dirac", **lepton_couplings)
    else:
        model = dn.model.GenericHNLModel(
            m4=0.106, mzprime=1.25, mhprime=mass, s_mu4=1e-4, HNLtype="dirac", **lepton_couplings)
    return dn.processes.FermionDileptonDecay(
        nu_parent=dn.pdg.neutrino4, nu_daughter=dn.pdg.nulight, final_lepton1=dn.pdg.electron,
        final_lepton2=-dn.pdg.electron, h_parent=-1, TheoryModel=model)


@pytest.mark.parametrize("mediator,first,second", [
    ("vector", dict(deV=1e-3, deA=0.0), dict(deV=0.0, deA=1e-3)),
    ("scalar", dict(deS=1e-3, deP=0.0), dict(deS=0.0, deP=1e-3)),
])
def test_angular_density_does_not_depend_on_the_mediator_lepton_coupling(mediator, first, second):
    """The angular density of N -> nu X is the same for a vector (scalar) and an axial (pseudoscalar)
    X -> e+ e- coupling, although DarkNews's differential width carries Gamma(X -> e+ e-) from deV
    (deS) alone, which is zero for the second. At cos(theta) = 0 it is 1/2, as for any linear
    density. The e- direction, which differs between the two at O(m_e^2 / m_Z'^2), is integrated over."""
    module = _load("DarkNewsDecay", "siren_test_darknews_decay_width")
    densities = []
    for lepton_couplings in (first, second):
        case = _on_shell_mediator_case(mediator, lepton_couplings)
        assert case.vector_on_shell == (mediator == "vector") and case.scalar_on_shell == (mediator == "scalar")
        decay = module.PyDarkNewsDecay(case)
        module.assign_helicity_cases([decay], ParticleType.NuMu)
        densities.append([sum(weight * decay.FinalStateProbability(
                                  _two_body_record(decay, 0.0, cost, lepton_direction=direction))
                              for direction, weight in _lepton_directions(decay))
                          for cost in (-0.9, -0.3, 0.0, 0.4, 0.8)])
    assert densities[0][2] == pytest.approx(0.5, rel=1e-12, abs=0)
    assert densities[1] == pytest.approx(densities[0], rel=1e-12, abs=0)
    # not flat: the test would not notice a density that ignored the angle
    assert abs(densities[0][0] - densities[0][4]) > 0.1


@pytest.mark.parametrize("mediator,coupled", [
    ("vector", dict(deV=0.0, deA=1e-3)),
    ("scalar", dict(deS=0.0, deP=1e-3)),
])
def test_visible_channel_is_closed_without_a_mediator_lepton_coupling(mediator, coupled):
    """N -> nu X, X -> e+ e- has width zero when X does not couple to electrons (DarkNews takes
    BR(X -> e+ e-) = 1); N keeps its width. An axial-only (pseudoscalar-only) X keeps its visible width."""
    module = _load("DarkNewsDecay", "siren_test_darknews_decay_width")
    widths = {}
    for name, lepton_couplings in (("uncoupled", {key: 0.0 for key in coupled}), ("coupled", coupled)):
        case = _on_shell_mediator_case(mediator, lepton_couplings)
        assert case.vector_on_shell == (mediator == "vector") and case.scalar_on_shell == (mediator == "scalar")
        decay = module.PyDarkNewsDecay(case)
        module.assign_helicity_cases([decay], ParticleType.NuMu)
        record = _two_body_record(decay, 0.0, 0.3)
        widths[name] = {"parent": decay.TotalDecayWidthAllFinalStates(ParticleType.N4),
                        "visible": decay.TotalDecayWidth(record),
                        "differential": decay.DifferentialDecayWidth(record),
                        "probability": decay.FinalStateProbability(record)}
    uncoupled_widths, coupled_widths = widths["uncoupled"], widths["coupled"]
    parent = uncoupled_widths["parent"]
    assert parent > 0 and parent == coupled_widths["parent"]
    assert (uncoupled_widths["visible"], uncoupled_widths["differential"],
            uncoupled_widths["probability"]) == (0.0, 0.0, 0.0)
    assert coupled_widths["visible"] == parent and coupled_widths["probability"] > 0


# Pairs of mediator masses and parent energies (GeV) at which their records are compared.
# A tolerance of 1e-9 E^2 on the pair mass squared would confuse the light pairs at these energies.
MEDIATOR_MASS_PAIRS = [
    ((0.030, 0.060), (1.0, 100.0)),
    ((0.002, 0.00205), (1.0, 15.0, 100.0)),
    ((0.002, 0.003), (75.0, 1000.0)),
]


@pytest.mark.parametrize("masses,energies", MEDIATOR_MASS_PAIRS, ids=["30-60 MeV", "2.00-2.05 MeV", "2-3 MeV"])
@pytest.mark.parametrize("mediator", ["vector", "scalar"])
def test_on_shell_density_is_zero_off_the_mediator_mass(mediator, masses, energies):
    """A record whose e+ e- pair has another mass than the mediator has density zero; its own records
    keep theirs, also for parents up to 1 TeV, whose momenta are up to 5e5 times the pair mass."""
    module = _load("DarkNewsDecay", "siren_test_darknews_decay_width")
    lepton_couplings = {"vector": dict(deV=1e-3), "scalar": dict(deS=1e-3)}[mediator]
    decays = {}
    for mass in masses:
        decay = module.PyDarkNewsDecay(_on_shell_mediator_case(mediator, lepton_couplings, mass))
        module.assign_helicity_cases([decay], ParticleType.NuMu)
        decays[mass] = decay
    for mass, other_mass in (masses, masses[::-1]):
        decay, other = decays[mass], decays[other_mass]
        for energy in energies:
            for cost in (-0.6, 0.5):
                own = _two_body_record(decay, -0.5, cost, energy=energy)
                assert decay.FinalStateProbability(own) > 0
                foreign = _two_body_record(other, -0.5, cost, energy=energy)
                assert decay.DifferentialDecayWidth(foreign) == 0
                assert decay.FinalStateProbability(foreign) == 0


def _heavy_daughter_case(kind, parent_mass, daughter_mass):
    """N5 -> N4 X with the given masses of N5 and N4. X is a Z' or an h' of
    0.12 GeV on shell (-> e+ e-), a photon, or an e+ e- pair through a Z' of
    1.25 GeV off shell."""
    if kind == "photon":
        model = dn.model.GenericHNLModel(m4=daughter_mass, m5=parent_mass, mu_tr_45=6e-7, HNLtype="dirac")
        return dn.processes.FermionSinglePhotonDecay(
            nu_parent=dn.pdg.neutrino5, nu_daughter=dn.pdg.neutrino4, h_parent=+1, TheoryModel=model)
    if kind == "vector":
        # a Majorana pair with a complex coupling, whose two charge channels interfere
        model = dn.model.GenericHNLModel(m4=daughter_mass, m5=parent_mass, mzprime=0.120, d_45=0.6 + 0.8j,
                                         deV=1e-3, deA=4e-4, HNLtype="majorana")
    elif kind == "scalar":
        model = dn.model.GenericHNLModel(m4=daughter_mass, m5=parent_mass, mzprime=1.25, mhprime=0.120, s_45=1.0,
                                         deS=1e-3, HNLtype="dirac")
    else:  # "off shell"
        model = dn.model.GenericHNLModel(m4=daughter_mass, m5=parent_mass, mzprime=1.25, d_45=1.0, deV=1e-3,
                                         HNLtype="dirac")
    return dn.processes.FermionDileptonDecay(
        nu_parent=dn.pdg.neutrino5, nu_daughter=dn.pdg.neutrino4, final_lepton1=dn.pdg.electron,
        final_lepton2=-dn.pdg.electron, h_parent=+1, TheoryModel=model)


@pytest.mark.parametrize("masses,energies", [
    (((0.300, 0.100), (0.300, 0.150)), (1.0, 100.0)),
    (((0.300, 0.100), (0.350, 0.100)), (1.0, 100.0)),
    # light daughters, which a tolerance of 1e-9 E^2 in the mass squared would confuse at 60 GeV
    (((0.300, 0.001), (0.300, 0.002)), (1.0, 60.0, 1000.0)),
    # keV daughters, whose mass shells differ by less than GeV momenta round: the stored mass decides
    (((0.300, 2e-6), (0.300, 3e-6)), (1.0, 60.0)),
], ids=["daughter", "parent", "light daughter", "keV daughter"])
@pytest.mark.parametrize("kind", ["vector", "scalar", "photon", "off shell"])
def test_density_is_zero_off_the_parent_or_daughter_mass(kind, masses, energies):
    """Two models that differ only in the mass of the N5 or of the N4: each gives the other's records
    density zero and keeps its own."""
    module = _load("DarkNewsDecay", "siren_test_darknews_decay_width")
    for energy in energies:
        decays, records = [], []
        for parent_mass, daughter_mass in masses:
            decay = module.PyDarkNewsDecay(_heavy_daughter_case(kind, parent_mass, daughter_mass))
            module.assign_helicity_cases([decay], ParticleType.NuMu)
            record = _hnl_record(decay, +0.5, energy)
            sampled = siren.dataclasses.CrossSectionDistributionRecord(record)
            decay.SampleFinalState(sampled, siren.utilities.SIREN_random(234))
            sampled.finalize(record)
            decays.append(decay)
            records.append(record)
        for own, other in ((0, 1), (1, 0)):
            assert decays[own].FinalStateProbability(records[own]) > 0
            assert decays[own].DifferentialDecayWidth(records[other]) == 0
            assert decays[own].FinalStateProbability(records[other]) == 0


# ------------------------------------------- three-body decays (off-shell Z')
def _three_body_events(case, unit, energy, cos_parent, phi_parent):
    """Lab momenta of N, l-, l+, nu from DarkNews's generator at the points `unit` of the unit hypercube
    in (t, u, c3, phi34), DarkNews's differential width there, and the hypercube's volume element."""
    masses = (case.m_parent, case.mm, case.mp, case.m_daughter)
    t_min, t_max = dn.phase_space.three_body_tmin(*masses), dn.phase_space.three_body_tmax(*masses)
    t = t_min + (t_max - t_min) * unit[:, 0]
    u_min, u_max = dn.phase_space.three_body_umin(*masses, t), dn.phase_space.three_body_umax(*masses, t)
    u = u_min + (u_max - u_min) * unit[:, 1]
    c3 = 2.0 * unit[:, 2] - 1.0
    phi34 = 2.0 * math.pi * unit[:, 3]
    n = len(unit)
    momenta = dn.phase_space.three_body_decay(
        dict(t=t, u=u, c3=c3, phi34=phi34),
        boost=dict(EP_LAB=np.full(n, energy), costP_LAB=np.full(n, cos_parent), phiP_LAB=np.full(n, phi_parent)),
        m1=masses[0], m2=masses[1], m3=masses[2], m4=masses[3], rng=np.random.default_rng(1).random)
    width = dn.decay_rates.diff_gamma_Ni_to_Nj_ell_ell([t, u, sum(m * m for m in masses) - t - u, c3, phi34], case)
    return momenta, np.asarray(width, dtype=float), (t_max - t_min) * (u_max - u_min) * 4.0 * math.pi


def _three_body_record(decay, parent, lepton_minus, lepton_plus, daughter, helicity=0.0):
    """The record of N -> l- l+ nu (electrons or muons) with these lab four-momenta, the parent of
    physical `helicity`."""
    record = siren.dataclasses.InteractionRecord()
    record.signature = decay.GetPossibleSignatures()[0]
    record.primary_mass = decay.dec_case.m_parent
    record.primary_momentum = list(parent)
    record.primary_helicity = helicity
    charged = {ParticleType.EMinus: lepton_minus, ParticleType.EPlus: lepton_plus,
               ParticleType.MuMinus: lepton_minus, ParticleType.MuPlus: lepton_plus}
    record.secondary_momenta = [list(charged.get(t, daughter)) for t in record.signature.secondary_types]
    return record


def _mass_mixed_case(h_parent, hnl_type="dirac"):
    """N4 (150 MeV) -> nu e- e+ through an off-shell Z' (1.25 GeV) and Z, in the three-portal benchmark
    with Z-Z' mass mixing (epsilonZ = 1e-3), which gives the Z' an axial coupling to electrons."""
    model = dn.model.ThreePortalModel(m4=0.15, mzprime=1.25, Umu4=math.sqrt(2.0e-10), UD4=1.0, epsilon=8e-4,
                                      epsilonZ=1e-3, gD=2.0, HNLtype=hnl_type)
    assert abs(model.deA) > 0.1 * abs(model.deV)  # the axial coupling comes from the mass mixing
    return dn.processes.FermionDileptonDecay(
        nu_parent=dn.pdg.neutrino4, nu_daughter=dn.pdg.nulight, final_lepton1=dn.pdg.electron,
        final_lepton2=-dn.pdg.electron, h_parent=h_parent, TheoryModel=model)


def _scalar_and_vector_muon_case(h_parent, hnl_type="dirac"):
    """N5 (600 MeV) -> N4 (100 MeV) mu- mu+ through an off-shell Z' (1.25 GeV) and h' (1.5 GeV),
    with vector and scalar muon couplings only. The Z'-h' interference, which needs a massive daughter,
    is then the only term that tells mu- from mu+."""
    model = dn.model.GenericHNLModel(m4=0.10, m5=0.60, mzprime=1.25, mhprime=1.5, d_45=1.0, s_45=1.0,
                                     deV=1e-3, deS=1e-3, HNLtype=hnl_type)
    return dn.processes.FermionDileptonDecay(
        nu_parent=dn.pdg.neutrino5, nu_daughter=dn.pdg.neutrino4, final_lepton1=dn.pdg.muon,
        final_lepton2=-dn.pdg.muon, h_parent=h_parent, TheoryModel=model)


# Three-body decays through off-shell mediators: name -> function of (h_parent, hnl_type) giving
# DarkNews's decay case.
THREE_BODY_MODELS = {
    "Z' and Z": lambda h, hnl_type="dirac": _decay_case(h, hnl_type, m4=0.15, mzprime=1.25),
    "Z-Z' mass mixing": _mass_mixed_case,
    "h' and Z', muons": _scalar_and_vector_muon_case,
}


def _off_shell_decay(module, h_parent=-1, hnl_type="dirac", model=None):
    """The decay of THREE_BODY_MODELS[model], by default N4 (106 MeV) -> nu e- e+ through a 300 MeV Z'
    off shell, for parents from a nu_mu beam."""
    case = THREE_BODY_MODELS[model](h_parent, hnl_type) if model else _decay_case(h_parent, hnl_type, mzprime=0.300)
    assert case.vector_off_shell and case.scalar_off_shell
    decay = module.PyDarkNewsDecay(case)
    module.assign_helicity_cases([decay], ParticleType.NuMu)
    return decay


@pytest.mark.parametrize("hnl_type", ["dirac", "majorana"])
@pytest.mark.parametrize("h_parent", [-1, +1])
@pytest.mark.parametrize("model,energy,cos_parent,phi_parent", [
    pytest.param(model, *motion, id=f"{name}, {motion[0]} GeV")
    for name, model in (("Z'", None), ("mass mixing", "Z-Z' mass mixing"), ("h' and Z'", "h' and Z', muons"))
    for motion in ((1.0, 1.0, 0.0), (0.3, 0.3, 1.1), (10.0, -0.6, 4.0))
    if not (model == "h' and Z', muons" and motion[0] < 0.6)])  # that parent weighs 600 MeV
def test_off_shell_density_is_the_generator_integrand(hnl_type, h_parent, energy, cos_parent, phi_parent, model):
    """The record's differential width is DarkNews's generator integrand at the (t, u, c3, phi34) that
    made the momenta (not DarkNews's differential_width, whose t and u are about half the invariants)."""
    module = _load("DarkNewsDecay", "siren_test_darknews_decay_width")
    decay = _off_shell_decay(module, h_parent, hnl_type, model)
    decay._helicity_state_width = 1.0  # the width only normalizes; skip its VEGAS integral
    unit = np.random.default_rng(234).random((200, 4))
    momenta, expected, _ = _three_body_events(decay.dec_case, unit, energy, cos_parent, phi_parent)
    assert np.all(expected > 0)
    for i in range(len(unit)):
        record = _three_body_record(decay, *(p[i] for p in momenta))
        # TotalDecayWidth is 1 here, so this is the shape itself
        assert decay.DifferentialDecayWidth(record) == pytest.approx(expected[i], rel=1e-6, abs=0)
        assert decay.FinalStateProbability(record) == pytest.approx(expected[i], rel=1e-6, abs=0)


def _relative_phase_case(h_parent, hnl_type="dirac"):
    """N4 (150 MeV) -> nu e- e+ through an off-shell Z' (1.25 GeV) and a transition magnetic moment.
    The Z' coupling d_mu4 has the phase 0.7 relative to the moment, and the Z' couples to electrons as
    vector and axial vector. The phase makes the rate of a polarized parent depend on sin(phi34)."""
    model = dn.model.GenericHNLModel(m4=0.15, mzprime=1.25, d_mu4=1e-3 * np.exp(0.7j), mu_tr_mu4=3e-7,
                                     deV=1e-3, deA=1e-3, HNLtype=hnl_type)
    return dn.processes.FermionDileptonDecay(
        nu_parent=dn.pdg.neutrino4, nu_daughter=dn.pdg.nulight, final_lepton1=dn.pdg.electron,
        final_lepton2=-dn.pdg.electron, h_parent=h_parent, TheoryModel=model)


@pytest.mark.parametrize("hnl_type", ["dirac", "majorana"])
@pytest.mark.parametrize("h_parent", [-1, +1])
@pytest.mark.parametrize("energy,cos_parent,phi_parent", [(1.0, 0.3, 1.1), (0.15, 1.0, 0.0)],
                         ids=["in flight", "at rest"])
def test_off_shell_density_keeps_the_sign_of_phi34(hnl_type, h_parent, energy, cos_parent, phi_parent):
    """With a relative phase of the couplings, the density at phi34 differs from the density at -phi34.
    The record's density is DarkNews's integrand at the signed phi34 that made the momenta."""
    module = _load("DarkNewsDecay", "siren_test_darknews_decay_width")
    decay = module.PyDarkNewsDecay(_relative_phase_case(h_parent, hnl_type))
    module.assign_helicity_cases([decay], ParticleType.NuMu)
    decay._helicity_state_width = 1.0  # the width only normalizes; skip its VEGAS integral
    unit = np.random.default_rng(236).random((200, 4))
    momenta, expected, _ = _three_body_events(decay.dec_case, unit, energy, cos_parent, phi_parent)
    mirrored_unit = unit.copy()
    mirrored_unit[:, 3] = 1.0 - unit[:, 3]  # phi34 -> 2 pi - phi34
    _, mirrored, _ = _three_body_events(decay.dec_case, mirrored_unit, energy, cos_parent, phi_parent)
    assert np.median(np.abs(mirrored / expected - 1.0)) > 0.05
    for i in range(len(unit)):
        record = _three_body_record(decay, *(p[i] for p in momenta))
        assert decay.DifferentialDecayWidth(record) == pytest.approx(expected[i], rel=1e-6, abs=0)


@pytest.mark.parametrize("energy", [1.0, 100.0])
def test_off_shell_density_at_the_edge_of_phase_space(energy):
    """Final states at the Dalitz boundary have a finite density, though the lab momenta fix the
    invariants only to rounding and DarkNews's rate takes the square root of a difference that
    vanishes there."""
    module = _load("DarkNewsDecay", "siren_test_darknews_decay_width")
    decay = _off_shell_decay(module)
    decay._helicity_state_width = 1.0

    def densities(distance):
        """SIREN's density and DarkNews's integrand at points `distance` from the
        faces of the unit hypercube, where the generator makes momenta."""
        ends = (distance, 1.0 - distance)
        unit = np.array([(t, u, c3, phi34) for t in ends + (0.4,) for u in ends + (0.6,)
                         for c3 in ends + (0.3,) for phi34 in (0.0, 0.37, 0.5)])
        with np.errstate(invalid="ignore", divide="ignore"):
            momenta, expected, _ = _three_body_events(decay.dec_case, unit, energy, 0.3, 1.1)
        # at the corners the generator itself can return no momenta
        made = np.flatnonzero(np.all([np.all(np.isfinite(p), axis=1) for p in momenta], axis=0))
        assert len(made) > len(unit) / 3
        return np.array([decay.DifferentialDecayWidth(_three_body_record(decay, *(p[i] for p in momenta)))
                         for i in made]), expected[made]

    for distance in (1e-7, 1e-10, 1e-13, 0.0):
        density, _ = densities(distance)
        assert np.all(np.isfinite(density)) and np.all(density >= 0)
    if energy == 1.0:
        # a part in 1e5 of the range from the boundary the density is still accurate
        density, expected = densities(1e-5)
        assert density == pytest.approx(expected, rel=1e-4, abs=0)


def test_off_shell_density_is_zero_outside_phase_space():
    """A record whose e- e+ pair is heavier than the parent has density zero."""
    module = _load("DarkNewsDecay", "siren_test_darknews_decay_width")
    decay = _off_shell_decay(module)
    decay._helicity_state_width = 1.0
    momenta, _, _ = _three_body_events(decay.dec_case, np.array([[0.5, 0.5, 0.6, 0.25]]), 1.0, 1.0, 0.0)
    parent, lepton_minus, lepton_plus, daughter = (p[0] for p in momenta)
    assert decay.DifferentialDecayWidth(_three_body_record(decay, parent, lepton_minus, lepton_plus, daughter)) > 0
    # a pair heavier than the parent
    assert decay.DifferentialDecayWidth(
        _three_body_record(decay, parent, 20.0 * lepton_minus, 20.0 * lepton_plus[[0, 2, 1, 3]], daughter)) == 0


@pytest.mark.parametrize("model", [None, "h' and Z', muons"], ids=["Z'", "h' and Z'"])
def test_off_shell_density_integrates_to_one(model):
    """Over phase space the native density integrates to one, with the width DarkNews integrates by VEGAS."""
    qmc = pytest.importorskip("scipy.stats.qmc")
    module = _load("DarkNewsDecay", "siren_test_darknews_decay_width")
    decay = _off_shell_decay(module, model=model)
    unit = qmc.Sobol(4, scramble=True, seed=234).random_base2(12)
    momenta, _, volume = _three_body_events(decay.dec_case, unit, 1.0, 0.3, 1.1)
    density = np.array([decay.FinalStateProbability(_three_body_record(decay, *(p[i] for p in momenta)))
                        for i in range(len(unit))])
    assert np.all(np.isfinite(density)) and np.all(density >= 0)
    # the Sobol points and the VEGAS width are each good to a few parts in a thousand
    assert np.mean(density * volume) == pytest.approx(1.0, rel=0.01, abs=0)


@pytest.mark.parametrize("hnl_type, deP, refused", [("dirac", 1e-3, True), ("dirac", 0.0, False),
                                                    ("majorana", 1e-3, False)])
def test_dirac_three_body_decay_with_a_pseudoscalar_lepton_coupling_is_refused(hnl_type, deP, refused):
    """DarkNews's Dirac rate gives the pseudoscalar coupling a negative |M|^2: with it alone the
    width is negative, and with a vector mediator too it is positive but wrong."""
    module = _load("DarkNewsDecay", "siren_test_darknews_decay_width")
    model = dn.model.GenericHNLModel(m4=0.10, m5=0.60, mzprime=1.25, mhprime=1.5, d_45=1.0, s_45=1.0,
                                     deV=1e-3, deS=1e-3, deP=deP, HNLtype=hnl_type)
    case = dn.processes.FermionDileptonDecay(
        nu_parent=dn.pdg.neutrino5, nu_daughter=dn.pdg.neutrino4, final_lepton1=dn.pdg.muon,
        final_lepton2=-dn.pdg.muon, h_parent=-1, TheoryModel=model)
    if refused:
        with pytest.raises(NotImplementedError, match="pseudoscalar"):
            module.PyDarkNewsDecay(case)
    else:
        module.PyDarkNewsDecay(case)


@pytest.mark.parametrize("width", [-1.0e-13, float("nan")])
def test_negative_width_is_refused(monkeypatch, width):
    module = _load("DarkNewsDecay", "siren_test_darknews_decay_width")
    decay = _off_shell_decay(module)
    monkeypatch.setattr(decay, "_compute_helicity_state_width", lambda: width)
    with pytest.raises(ValueError, match="not a nonnegative number"):
        decay.HelicityStateWidth()


def test_restored_decays_are_checked(tmp_path):
    """A decay restored from a pickle, by the collection or by the loader, is refused like a new one
    (here the pickle of a decay made before the refusal), and so is a restored negative width."""
    from siren.SIREN_DarkNews import PyDarkNewsInteractionCollection
    from siren import _util
    loader = _util.import_resource("processes", "DarkNewsTables")
    settings = dict(m4=0.10, m5=0.60, mzprime=1.25, mhprime=1.5, s_45=1.0, deS=1e-3, HNLtype="dirac",
                    decay_product="mu+mu-", nuclear_targets=["Ar40"])
    table_dir = str(tmp_path / "model")
    collection = PyDarkNewsInteractionCollection(table_dir, projectile_type=ParticleType.NuMu, **settings)
    keys = {id(case): key for key, case in collection.models.dec_cases.items()}
    refused = [d for d in collection.decays
               if d.dec_case.vector_off_shell and d.dec_case.scalar_off_shell and d.dec_case.Sih != 0]
    assert refused
    for decay in refused:
        decay.dec_case.Dp = 1e-3  # a pseudoscalar coupling, as a pickle written before the refusal holds
    collection.SaveCrossSectionTables(fill_tables_at_exit=False)
    with pytest.raises(NotImplementedError, match="pseudoscalar"):
        PyDarkNewsInteractionCollection(table_dir, projectile_type=ParticleType.NuMu, **settings)

    key = keys[id(refused[0].dec_case)]
    subdir = tmp_path / "loader" / "_".join(["Decay"] + [str(x) for x in key])
    subdir.mkdir(parents=True)
    with open(subdir / "dec_object.pkl", "wb") as f:
        pickle.dump(refused[0], f)
    with pytest.raises(NotImplementedError, match="pseudoscalar"):
        loader.load_decay_from_pickle(collection.models, key, str(tmp_path / "loader"))

    decay = _off_shell_decay(_load("DarkNewsDecay", "siren_test_darknews_decay_width"))
    decay._helicity_state_width = -1.0e-13
    with pytest.raises(ValueError, match="not a nonnegative number"):
        pickle.loads(pickle.dumps(decay)).HelicityStateWidth()


# ------------------------------------- explicit-spinor reference of the three-body density
# Dirac matrices (Dirac representation, metric +,-,-,-) for the reference amplitude.
_PAULI = (np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex))
_GAMMA = [np.diag([1, 1, -1, -1]).astype(complex)] + [np.block([[np.zeros((2, 2)), s], [-s, np.zeros((2, 2))]]) for s in _PAULI]
_GAMMA5 = np.block([[np.zeros((2, 2)), np.eye(2)], [np.eye(2), np.zeros((2, 2))]]).astype(complex)
_P_L, _P_R = (np.eye(4) - _GAMMA5) / 2, (np.eye(4) + _GAMMA5) / 2
_METRIC = np.array([1.0, -1.0, -1.0, -1.0])


def _spinor(p, m, helicity, antiparticle=False):
    """u(p, h), the spinor of a fermion of `helicity` along its momentum (along
    z, SIREN's axis, at rest), or v(p, h) = i gamma^2 u(p, h)* for an antifermion
    of that helicity."""
    p = np.asarray(p, dtype=float)
    size = np.linalg.norm(p[1:])
    n = p[1:] / size if size > 0 else np.array([0.0, 0.0, 1.0])
    theta, phi = math.acos(np.clip(n[2], -1.0, 1.0)), math.atan2(n[1], n[0])
    chi = (np.array([math.cos(theta / 2), np.exp(1j * phi) * math.sin(theta / 2)]) if helicity > 0
           else np.array([-np.exp(-1j * phi) * math.sin(theta / 2), math.cos(theta / 2)]))
    u = np.concatenate([math.sqrt(p[0] + m) * chi, 2 * helicity * math.sqrt(max(p[0] - m, 0.0)) * chi])
    return 1j * _GAMMA[2] @ np.conj(u) if antiparticle else u


def _reference_density(case, parent, lepton_minus, lepton_plus, daughter, helicity, parent_kind):
    """Differential width of N -> nu l- l+ through off-shell Z', Z and h' in DarkNews's variables, from
    explicit spinors rather than DarkNews's decay_rates. The parent has `helicity`; `parent_kind`
    selects its currents, from g X_mu nubar gamma^mu P_L N + s h' nubar P_R N + h.c. (the light
    neutrino is left-handed in both):

                    vector                              scalar
        'N'         ubar(nu) gamma^mu P_L u(N)          ubar(nu) P_R u(N)
        'Nbar'      vbar(N) gamma^mu P_L v(nubar)       vbar(N) P_L v(nubar)
        'majorana'  ubar(nu) gamma^mu (P_L - P_R) u(N)  (no h')

    They contract with ubar(l-) gamma_mu (v - a gamma5) v(l+) for each X, and with ubar(l-) v(l+) Ds for
    the h'. The vector propagator -(g_mu nu - q_mu q_nu / m_X^2) / (t - m_X^2) gives the vector amplitude
    the opposite sign to the scalar one. Its q_mu q_nu term is kept for the Z' (it sees the axial lepton
    coupling of a mass-mixed Z') and dropped for the Z, as in DarkNews (a term of order m_l m_N / m_Z^2).
    The light daughter is not observed: |M|^2 is summed over its final helicities and over the daughter
    states of the case (one per light flavour), each with its own couplings c (Z), d (Z') and s (h').
    """
    assert case.Dp == 0 and (parent_kind != "majorana" or case.Sih == 0)
    m1, m_lepton, m4 = case.m_parent, case.mm, case.m_daughter
    q = lepton_minus + lepton_plus
    t = q[0] ** 2 - q[1:] @ q[1:]

    def current(left, vertex, right):  # left-bar gamma^mu vertex right, mu = 0..3
        return np.array([left.conj() @ _GAMMA[0] @ gamma @ vertex @ right for gamma in _GAMMA])

    def bilinear(left, vertex, right):  # left-bar vertex right
        return left.conj() @ _GAMMA[0] @ vertex @ right

    def dot(a, b):
        return np.sum(_METRIC * a * b)

    squared = 0.0
    for state in case.daughter_states:
        # real couplings and no W exchange in the models tested here
        assert all(np.imag(state[key]) == 0 for key in ("c", "d", "s")) and state["cc_lnc"] == state["cc_lnv"] == 0
        # (coupling to the heavy current, v, a, mass, keeps q_mu q_nu)
        bosons = ((state["d"], case.Dv, case.Da, case.mzprime, True), (state["c"], case.Cv, case.Ca, dn.const.m_Z, False))
        g_scalar = state["s"] * case.Ds / (t - case.mhprime**2)
        for h4 in (-0.5, 0.5):
            if parent_kind == "N":
                nu, n = _spinor(daughter, m4, h4), _spinor(parent, m1, helicity)
                heavy, heavy_scalar = current(nu, _P_L, n), bilinear(nu, _P_R, n)
            elif parent_kind == "Nbar":
                n, nu = _spinor(parent, m1, helicity, antiparticle=True), _spinor(daughter, m4, h4, antiparticle=True)
                heavy, heavy_scalar = current(n, _P_L, nu), bilinear(n, _P_L, nu)
            else:
                nu, n = _spinor(daughter, m4, h4), _spinor(parent, m1, helicity)
                heavy, heavy_scalar = current(nu, _P_L - _P_R, n), 0.0
            for h2 in (-0.5, 0.5):
                for h3 in (-0.5, 0.5):
                    minus = _spinor(lepton_minus, m_lepton, h2)
                    plus = _spinor(lepton_plus, m_lepton, h3, antiparticle=True)
                    amplitude = heavy_scalar * g_scalar * bilinear(minus, np.eye(4), plus)
                    for g, v, a, mass, longitudinal in bosons:
                        light = g / (t - mass**2) * current(minus, (v + a) * _P_L + (v - a) * _P_R, plus)
                        amplitude -= dot(heavy, light)
                        if longitudinal:
                            amplitude += dot(heavy, q) * dot(light, q) / mass**2
                    squared += abs(amplitude) ** 2
    return squared / (2 * m1) / (32 * m1**2 * (2 * math.pi) ** 4)


def _three_body_cases(module, hnl_type, projectile, decay_only_nbar=False, model="Z' and Z"):
    """The two helicity cases of a decay of THREE_BODY_MODELS, for parents made by `projectile`
    (None: unknown) or, with decay_only_nbar, a decay-only antiparticle. Their widths are set to one,
    so their differential widths add up to DarkNews's integrand for the parent."""
    decays = [module.PyDarkNewsDecay(THREE_BODY_MODELS[model](h, hnl_type)) for h in (-1, +1)]
    assert decays[0].dec_case.vector_off_shell and decays[0].dec_case.scalar_off_shell
    module.assign_helicity_cases(decays, projectile)
    for decay in decays:
        decay._helicity_state_width = 1.0
        if decay_only_nbar:
            decay.conjugate_hnl = True
    return decays


# (hnl_type, projectile, decay_only_nbar, parent_kind of _reference_density)
PARENTS = {
    "N from nu": ("dirac", ParticleType.NuMu, False, "N"),
    "N-bar from nubar": ("dirac", ParticleType.NuMuBar, False, "Nbar"),
    "N, unknown origin": ("dirac", None, False, "N"),
    "N-bar, decay only": ("dirac", None, True, "Nbar"),
    "Majorana from nu": ("majorana", ParticleType.NuMu, False, "majorana"),
    "Majorana from nubar": ("majorana", ParticleType.NuMuBar, False, "majorana"),
    "Majorana, unknown origin": ("majorana", None, False, "majorana"),
}


@pytest.mark.parametrize("at_rest", [False, True], ids=["in flight", "at rest"])
@pytest.mark.parametrize("helicity", [-0.5, 0.0, +0.5])
@pytest.mark.parametrize("model, hnl_type, projectile, decay_only_nbar, parent_kind", [
    pytest.param(model, *settings, id=f"{model}: {parent}")
    for model in THREE_BODY_MODELS for parent, settings in PARENTS.items()
    # _reference_density has no Majorana h'
    if not (model == "h' and Z', muons" and settings[0] == "majorana")])
def test_three_body_density_is_the_amplitude_of_the_parent(model, hnl_type, projectile, decay_only_nbar, parent_kind,
                                                           helicity, at_rest):
    """Off-shell mediators: the record's density is the explicit-spinor differential width of the
    parent's own decay, with l- and l+ where the record has them. A parent from an antineutrino decays as
    DarkNews's N of opposite helicity with l- and l+ exchanged (CP); one of unknown origin or
    without a recorded helicity is unpolarized."""
    module = _load("DarkNewsDecay", "siren_test_darknews_decay_width")
    decays = _three_body_cases(module, hnl_type, projectile, decay_only_nbar, model)
    parent_type = decays[0].GetPossibleSignatures()[0].primary_type
    assert parent_type.name.endswith("Bar") == (parent_kind == "Nbar")
    case = decays[0].dec_case
    polarized = projectile is not None and helicity != 0
    helicities = (helicity,) if polarized else (-0.5, +0.5)

    unit = np.random.default_rng(1204).random((40, 4))
    energy = case.m_parent if at_rest else 1.0
    momenta, _, _ = _three_body_events(case, unit, energy, 0.3, 1.1)
    for i in range(len(unit)):
        parent, lepton_minus, lepton_plus, daughter = (p[i] for p in momenta)
        record = _three_body_record(decays[0], parent, lepton_minus, lepton_plus, daughter, helicity)
        density = sum(decay.DifferentialDecayWidth(record) for decay in decays)
        expected = np.mean([_reference_density(case, parent, lepton_minus, lepton_plus, daughter, h, parent_kind)
                            for h in helicities])
        assert density == pytest.approx(expected, rel=1e-9, abs=0)


def test_scalar_and_vector_interference_tells_the_muons_apart():
    """In the h' and Z' model, exchanging mu- and mu+ changes the density (by about 9% at the median),
    so the test above checks which muon of an N-bar's decay takes DarkNews's l-."""
    module = _load("DarkNewsDecay", "siren_test_darknews_decay_width")
    decays = _three_body_cases(module, "dirac", ParticleType.NuMuBar, model="h' and Z', muons")
    case = decays[0].dec_case
    unit = np.random.default_rng(1205).random((40, 4))
    momenta, _, _ = _three_body_events(case, unit, 1.0, 0.3, 1.1)
    change = []
    for i in range(len(unit)):
        parent, lepton_minus, lepton_plus, daughter = (p[i] for p in momenta)
        record = _three_body_record(decays[0], parent, lepton_minus, lepton_plus, daughter, -0.5)
        exchanged = _three_body_record(decays[0], parent, lepton_plus, lepton_minus, daughter, -0.5)
        density = sum(decay.DifferentialDecayWidth(record) for decay in decays)
        change.append(sum(decay.DifferentialDecayWidth(exchanged) for decay in decays) / density - 1)
    assert np.median(np.abs(change)) > 0.02


# DarkNews's Majorana h' terms keep one charge channel, so they are not CP symmetric
@pytest.mark.parametrize("model", [model for model in THREE_BODY_MODELS if model != "h' and Z', muons"])
@pytest.mark.parametrize("at_rest", [False, True], ids=["in flight", "at rest"])
@pytest.mark.parametrize("helicity", [-0.5, +0.5])
def test_majorana_three_body_density_does_not_depend_on_the_beam(helicity, at_rest, model):
    """A Majorana N of one helicity has one three-body density whichever beam made it."""
    module = _load("DarkNewsDecay", "siren_test_darknews_decay_width")
    from_nu = _three_body_cases(module, "majorana", ParticleType.NuMu, model=model)
    from_nubar = _three_body_cases(module, "majorana", ParticleType.NuMuBar, model=model)
    case = from_nu[0].dec_case
    unit = np.random.default_rng(1205).random((40, 4))
    momenta, _, _ = _three_body_events(case, unit, case.m_parent if at_rest else 1.0, -0.6, 4.0)
    for i in range(len(unit)):
        record = _three_body_record(from_nu[0], *(p[i] for p in momenta), helicity)
        nu = sum(decay.DifferentialDecayWidth(record) for decay in from_nu)
        nubar = sum(decay.DifferentialDecayWidth(record) for decay in from_nubar)
        assert nu > 0 and nubar == pytest.approx(nu, rel=1e-10, abs=0)


@pytest.mark.parametrize("model", list(THREE_BODY_MODELS))
@pytest.mark.parametrize("hnl_type", ["dirac", "majorana"])
@pytest.mark.parametrize("projectile", [ParticleType.NuMu, ParticleType.NuMuBar], ids=["nu", "nubar"])
@pytest.mark.parametrize("h_parent", [-1, +1])
def test_three_body_density_is_darknews_differential_width(model, hnl_type, projectile, h_parent):
    """The record's density is DarkNews's differential_width of the decay case its generator makes for
    this beam: for an antineutrino beam that case has conjugate=True and exchanges l- and l+ itself.
    SIREN exchanges them once, on a case built without conjugate (_leptons_exchanged)."""
    module = _load("DarkNewsDecay", "siren_test_darknews_decay_width")
    case = THREE_BODY_MODELS[model](h_parent, hnl_type)
    decay = module.PyDarkNewsDecay(case)
    module.assign_helicity_cases([decay], projectile)
    decay._helicity_state_width = 1.0  # the width only normalizes; skip its VEGAS integral
    assert not getattr(case, "conjugate", False)
    generator_case = dn.processes.FermionDileptonDecay(
        nu_parent=case.nu_parent, nu_daughter=case.nu_daughter, final_lepton1=case.secondaries[0],
        final_lepton2=case.secondaries[1], h_parent=h_parent, TheoryModel=case.TheoryModel,
        conjugate=int(projectile) < 0)
    unit = np.random.default_rng(237).random((100, 4))
    momenta, _, _ = _three_body_events(case, unit, 2.0, 0.3, 1.1)
    expected = np.asarray(generator_case.differential_width(momenta), dtype=float)
    for i in range(len(unit)):
        record = _three_body_record(decay, *(p[i] for p in momenta))
        assert decay.DifferentialDecayWidth(record) == pytest.approx(expected[i], rel=1e-6, abs=0)


# ---------------------------------------- pickles of the older controller decay class
def _old_controller_decay(module, estimate):
    """An off-shell decay with the attributes a pickle of the older SIREN_DarkNews controller decay
    carries: the VEGAS `estimate` (or None) in decay_dict, decay_integrator and decay_norm."""
    vegas = pytest.importorskip("vegas")
    case = _decay_case(-1, mzprime=0.300)
    assert case.vector_off_shell and case.scalar_off_shell
    decay = module.PyDarkNewsDecay(case)
    decay.decay_dict = estimate
    decay.decay_integrator = vegas.Integrator([[0.0, 1.0]])
    decay.decay_norm = {"diff_decay_rate_0": 1.5e-24}
    return decay


def test_width_of_an_old_controller_pickle():
    """The width is the stored estimate times the normalization: 2.0 x 1.5e-24 GeV."""
    module = _load("DarkNewsDecay", "siren_test_darknews_decay_width")
    decay = _old_controller_decay(module, {"diff_decay_rate_0": SimpleNamespace(mean=2.0)})
    restored = pickle.loads(pickle.dumps(decay))
    assert restored.HelicityStateWidth() == pytest.approx(3.0e-24, rel=1e-12, abs=0)
    # and again, now that the width has been computed
    assert pickle.loads(pickle.dumps(restored)).HelicityStateWidth() == pytest.approx(3.0e-24, rel=1e-12, abs=0)


def test_width_is_recomputed_without_a_stored_estimate():
    """Without a stored estimate the width is DarkNews's total_width(), here a stand-in of 4e-24 GeV."""
    module = _load("DarkNewsDecay", "siren_test_darknews_decay_width")
    decay = _old_controller_decay(module, None)
    # DarkNews returns [width, integrand normalization, integrator]
    decay.dec_case.total_width = lambda return_norm, return_dec: [4.0e-24, {"diff_decay_rate_0": 1.0}, None]
    assert decay.HelicityStateWidth() == pytest.approx(4.0e-24, rel=1e-12, abs=0)


# ------------------------------------- entry points: controller, loader, collections
# The three-portal benchmark of _decay_case (Z' on shell) as entry-point settings.
VECTOR_MODEL = dict(m4=0.106, mzprime=0.030, Umu4=math.sqrt(2.0e-10), UD4=1.0,
                    epsilon=8e-4, gD=2.0, HNLtype="dirac", decay_product="e+e-")


@pytest.mark.parametrize("beam,hnl", [(ParticleType.NuMu, ParticleType.N4), (ParticleType.NuMuBar, ParticleType.N4Bar)])
def test_controller_and_loader_share_the_decays(tmp_path, beam, hnl):
    """SIREN_Controller.InputDarkNewsModel and load_processes give one decay length."""
    from siren.SIREN_Controller import SIREN_Controller
    try:
        controller = SIREN_Controller(1, experiment="CCM")
    except (AttributeError, TypeError, OSError) as exc:
        pytest.skip(f"Cannot create CCM controller: {exc}")
    model = dict(VECTOR_MODEL, nu_flavors=["nu_mu" if beam == ParticleType.NuMu else "nu_mu_bar"])
    controller.InputDarkNewsModel(beam, str(tmp_path / "controller"), **model)
    assert all(xs.GetPossibleSignatures()[0].secondary_types[0] == hnl
               for xs in controller.DN_processes.cross_sections)
    from_controller = [d for d in controller.DN_processes.decays
                       if d.GetPossibleSignatures()[0].primary_type == hnl]
    production, decays, _, _ = siren.resources.load_processes(
        "DarkNewsTables", primary_type=beam, nuclear_targets=["Ar40"],
        table_name=str(tmp_path / "loader"), **model)
    assert production[beam]
    assert all(xs.GetPossibleSignatures()[0].secondary_types[0] == hnl for xs in production[beam])
    from_loader = decays[hnl]

    assert type(from_controller[0]) is type(from_loader[0])
    assert type(controller.DN_processes.cross_sections[0]).__name__ == "PyDarkNewsCrossSection"
    assert hasattr(controller.DN_processes.cross_sections[0], "direct_evaluation_counts")
    lengths = []
    for cases in (from_controller, from_loader):
        record = _hnl_record(cases[0], helicity=+0.5)
        lengths.append(siren.interactions.InteractionCollection(hnl, list(cases)).TotalDecayLengthAllFinalStates(record))
    assert lengths[0] == pytest.approx(lengths[1], rel=1e-12, abs=0)
    # 0.1790 mm at 1 GeV: c tau0 = 1.9083e-3 cm, as DarkNews's own generator reports
    assert lengths[0] == pytest.approx(1.79014e-4, rel=1e-4, abs=0)
    assert controller.DN_min_decay_width == pytest.approx(from_loader[0].HelicityStateWidth(), rel=1e-6, abs=0)


def _collection(tmp_path, name, flavors, **settings):
    """PyDarkNewsInteractionCollection of the vector model on argon, built directly."""
    from siren.SIREN_DarkNews import PyDarkNewsInteractionCollection
    return PyDarkNewsInteractionCollection(
        str(tmp_path / name), nu_flavors=flavors, nuclear_targets=["Ar40"], **dict(VECTOR_MODEL, **settings))


def _produced(collection):
    """The HNL types that the collection's cross sections make."""
    return {xs.GetPossibleSignatures()[0].secondary_types[0] for xs in collection.cross_sections}


def _decay_length(decays, record):
    """Decay length (m) of the record's parent, from these decays together."""
    parent = record.signature.primary_type
    return siren.interactions.InteractionCollection(parent, list(decays)).TotalDecayLengthAllFinalStates(record)


# (beam, the HNL it makes, the beam's helicity)
NEUTRINO_BEAM = (ParticleType.NuMu, ParticleType.N4, -0.5)
ANTINEUTRINO_BEAM = (ParticleType.NuMuBar, ParticleType.N4Bar, +0.5)


@pytest.mark.parametrize("flavors,beams", [
    (["nu_mu"], [NEUTRINO_BEAM]),
    (["nu_mu_bar"], [ANTINEUTRINO_BEAM]),
    (["nu_mu", "nu_mu_bar"], [NEUTRINO_BEAM, ANTINEUTRINO_BEAM]),
    (["nu_e_bar", "nu_mu", "nu_mu_bar"], [NEUTRINO_BEAM, ANTINEUTRINO_BEAM]),
], ids=["nu", "nubar", "nu+nubar", "three flavors"])
def test_collection_decays_every_heavy_neutrino_it_makes(tmp_path, flavors, beams):
    """Without projectile_type, the decays are those of the beams in nu_flavors:
    an antineutrino beam's Dirac N4Bar decays, with the lifetime of N4."""
    collection = _collection(tmp_path, "model", flavors)
    assert _produced(collection) == {parent for _, parent, _ in beams}
    assert len(collection.decays) == 2 * len(beams)  # the two helicity cases, per beam

    for projectile, parent, projectile_helicity in beams:
        decays = [d for d in collection.decays if d.GetPossibleSignatures()[0].primary_type == parent]
        assert sorted(d.dec_case.h_parent for d in decays) == [-1, +1]
        assert all(d.projectile_helicity == projectile_helicity for d in decays)
        given = _collection(tmp_path, f"given-{parent.name}", flavors, projectile_type=projectile)
        for helicity in (-0.5, +0.5, 0.0):
            record = _hnl_record(decays[0], helicity)
            length = _decay_length(collection.decays, record)
            # 0.1790 mm at 1 GeV: c tau0 = 1.9083e-3 cm, as DarkNews's own generator reports
            assert length == pytest.approx(1.79014e-4, rel=1e-4, abs=0)
            assert length == pytest.approx(_decay_length(given.decays, record), rel=1e-12, abs=0)

    # The decays of a case share its pickle; reopening the directory restores each beam's
    collection.SaveCrossSectionTables(fill_tables_at_exit=False)
    reopened = _collection(tmp_path, "model", flavors)
    assert [d.GetPossibleSignatures() for d in reopened.decays] == [d.GetPossibleSignatures() for d in collection.decays]
    assert [d.projectile_helicity for d in reopened.decays] == [d.projectile_helicity for d in collection.decays]


def test_unsigned_dirac_parent_from_both_beams_has_one_unpolarized_set(tmp_path):
    """An unsigned Dirac N is N4 from either beam. A set of decays per beam would
    double its width, so one set serves both beams."""
    mixed = _collection(tmp_path, "mixed", ["nu_mu", "nu_mu_bar"], signed_hnl=False)
    single = _collection(tmp_path, "single", ["nu_mu"], signed_hnl=False)
    assert _produced(mixed) == _produced(single) == {ParticleType.N4}
    assert len(mixed.decays) == len(single.decays) == 2
    # the record does not say which beam made the parent, so its helicity selects no case
    assert all(d.projectile_helicity is None for d in mixed.decays)
    assert all(d.projectile_helicity == -0.5 for d in single.decays)
    for helicity in (-0.5, +0.5, 0.0):
        record = _hnl_record(single.decays[0], helicity)
        length = _decay_length(mixed.decays, record)
        assert length == pytest.approx(1.79014e-4, rel=1e-4, abs=0)
        assert length == pytest.approx(_decay_length(single.decays, record), rel=1e-12, abs=0)


# name: (settings, relative tolerance of decay lengths between collections); each
# three-body decay case integrates its own width by VEGAS, to about a percent.
MAJORANA_MODELS = {
    "on-shell Z'": (dict(HNLtype="majorana"), 1e-12),
    "off-shell": (dict(HNLtype="majorana", m4=0.15, mzprime=1.25), 3e-2),
}


@pytest.mark.parametrize("model", list(MAJORANA_MODELS))
def test_majorana_parent_from_both_beams_decays_by_its_helicity(tmp_path, model):
    """A Majorana N is N4 from either beam and decays by its helicity alone: a collection with both
    beams has one set of decays, which gives every final state the density of either beam's set."""
    settings, width_tolerance = MAJORANA_MODELS[model]
    mixed = _collection(tmp_path, "mixed", ["nu_mu", "nu_mu_bar"], **settings)
    alone = {beam: _collection(tmp_path, beam, [beam], **settings) for beam in ("nu_mu", "nu_mu_bar")}
    assert _produced(mixed) == {ParticleType.N4}
    assert len(mixed.decays) == 2
    assert all(d.projectile_helicity == -0.5 for d in mixed.decays)

    rng = siren.utilities.SIREN_random(1204)
    for helicity in (-0.5, +0.5):
        parent = _hnl_record(mixed.decays[0], helicity)
        length = _decay_length(mixed.decays, parent)
        selected = {}
        for name, collection in dict(alone, mixed=mixed).items():
            assert _produced(collection) == {ParticleType.N4}
            assert _decay_length(collection.decays, parent) == pytest.approx(length, rel=width_tolerance, abs=0)
            # the parent decays through one helicity case, with the full width
            cases = [d for d in collection.decays if d.HelicityFraction(parent) == 1.0]
            assert len(cases) == 1 and len(collection.decays) == 2
            selected[name] = cases[0]
        # final states drawn for either beam have the same density in all three
        for name in alone:
            for _ in range(20):
                record = _hnl_record(selected[name], helicity)
                sampled = siren.dataclasses.CrossSectionDistributionRecord(record)
                selected[name].SampleFinalState(sampled, rng)
                sampled.finalize(record)
                expected = selected[name].DifferentialDecayWidth(record)
                assert expected > 0
                for other in selected.values():
                    assert other.DifferentialDecayWidth(record) == pytest.approx(expected, rel=1e-9, abs=0)

    # a parent without a recorded helicity is unpolarized
    unpolarized = _hnl_record(mixed.decays[0], 0.0)
    assert [d.HelicityFraction(unpolarized) for d in mixed.decays] == [0.5, 0.5]


# name: (settings, relative tolerance of decay lengths between parents and loaders)
MUON_MODELS = {
    "on-shell Z'": (dict(m4=0.4, mzprime=0.25), 1e-12),
    "off-shell": (dict(m4=0.4, mzprime=1.25), 3e-2),
}


@pytest.mark.parametrize("model", list(MUON_MODELS))
def test_muon_pairs_from_both_beams(tmp_path, model):
    """decay_product="mu+mu-": N4 and N4Bar decay to mu- mu+ with one lifetime, in a collection and through
    load_processes, and the sampled muons (with the Z' on shell, their pair too) have their masses."""
    settings, width_tolerance = MUON_MODELS[model]
    settings = dict(settings, decay_product="mu+mu-")
    collection = _collection(tmp_path, "model", ["nu_mu", "nu_mu_bar"], **settings)
    assert _produced(collection) == {ParticleType.N4, ParticleType.N4Bar}
    assert len(collection.decays) == 4
    on_shell = not collection.decays[0].dec_case.vector_off_shell

    _, from_loader, _, _ = siren.resources.load_processes(
        "DarkNewsTables", primary_type=ParticleType.NuMuBar, nuclear_targets=["Ar40"],
        table_name=str(tmp_path / "loader"), **dict(VECTOR_MODEL, **settings))
    n4_length = _decay_length(collection.decays, _hnl_record(collection.decays[0], -0.5))

    rng = siren.utilities.SIREN_random(1205)
    for parent in (ParticleType.N4, ParticleType.N4Bar):
        decays = [d for d in collection.decays if d.GetPossibleSignatures()[0].primary_type == parent]
        secondary_types = decays[0].GetPossibleSignatures()[0].secondary_types
        assert ParticleType.MuMinus in secondary_types and ParticleType.MuPlus in secondary_types
        for helicity in (-0.5, +0.5):
            parent_record = _hnl_record(decays[0], helicity)
            assert _decay_length(decays, parent_record) == pytest.approx(n4_length, rel=width_tolerance, abs=0)
            if parent == ParticleType.N4Bar:
                assert _decay_length(from_loader[parent], parent_record) == pytest.approx(
                    _decay_length(decays, parent_record), rel=width_tolerance, abs=0)
            decay = next(d for d in decays if d.HelicityFraction(parent_record) == 1.0)
            for _ in range(20):
                record = _hnl_record(decay, helicity)
                sampled = siren.dataclasses.CrossSectionDistributionRecord(record)
                decay.SampleFinalState(sampled, rng)
                sampled.finalize(record)
                assert decay.DifferentialDecayWidth(record) > 0
                muons = [np.array(p) for t, p in zip(record.signature.secondary_types, record.secondary_momenta)
                         if t in (ParticleType.MuMinus, ParticleType.MuPlus)]
                for muon in muons:
                    assert muon[0] ** 2 - muon[1:] @ muon[1:] == pytest.approx(dn.const.m_mu**2, rel=1e-9, abs=0)
                if on_shell:
                    pair = muons[0] + muons[1]
                    assert pair[0] ** 2 - pair[1:] @ pair[1:] == pytest.approx(0.25**2, rel=1e-9, abs=0)


def test_collection_without_a_beam_is_unpolarized(tmp_path):
    """projectile_type=None: parents of unknown origin, whatever nu_flavors holds."""
    collection = _collection(tmp_path, "model", ["nu_mu_bar"], projectile_type=None)
    assert len(collection.decays) == 2
    for decay in collection.decays:
        assert decay.projectile_helicity is None
        assert decay.GetPossibleSignatures()[0].primary_type == ParticleType.N4


@pytest.mark.parametrize("parent,projectile,expected", [
    (ParticleType.N4, None, None), (ParticleType.N4Bar, None, None),
    (ParticleType.N4, "omitted", None), (ParticleType.N4Bar, "omitted", None),
    (ParticleType.N4, ParticleType.NuMu, -.5), (ParticleType.N4Bar, ParticleType.NuMuBar, .5),
])
def test_decay_only_beam_and_identity(tmp_path, parent, projectile, expected):
    """InputDarkNewsDecay sets up the two helicity cases of the given parent, polarized
    by the given projectile (expected: its helicity) and unpolarized without one; the
    set-up survives a pickle. A parent with the beam's helicity decays through h_parent = -1."""
    from siren.SIREN_Controller import SIREN_Controller
    controller = SIREN_Controller(1, experiment="CCM")
    # nu_flavors plays no part in a decay-only setup: without a projectile the parent is unpolarized
    beam = {} if projectile == "omitted" else dict(projectile_type=projectile)
    controller.InputDarkNewsDecay(parent, str(tmp_path / "decays"), **dict(
        VECTOR_MODEL, HNLtype="dirac", nu_flavors=["nu_mu"], **beam))
    assert len(controller.DN_processes.decays) == 2
    for decay in controller.DN_processes.decays:
        assert decay.projectile_helicity == expected
        assert decay.GetPossibleSignatures()[0].primary_type == parent
        restored = pickle.loads(pickle.dumps(decay))
        assert restored.GetPossibleSignatures() == decay.GetPossibleSignatures()
        assert restored.projectile_helicity == expected
        assert restored.helicity_siblings == decay.helicity_siblings
        record = _hnl_record(decay, expected if expected is not None else -.5)
        fraction = .5 if expected is None else float(decay.dec_case.h_parent == -1)
        assert restored.HelicityFraction(record) == fraction


@pytest.mark.parametrize("mode,signed,projectile", [
    ("majorana", True, None), ("dirac", False, None), ("dirac", True, ParticleType.NuMu),
])
def test_decay_only_incompatible_antiparent(tmp_path, mode, signed, projectile):
    """A decay-only N4Bar is refused for a Majorana HNL, with signed_hnl=False and
    with a neutrino projectile, before a table directory is written."""
    from siren.SIREN_Controller import SIREN_Controller
    controller = SIREN_Controller(1, experiment="CCM")
    with pytest.raises(ValueError, match="signed_hnl|Majorana|antineutrino"):
        controller.InputDarkNewsDecay(ParticleType.N4Bar, str(tmp_path / "decays"), **dict(
            VECTOR_MODEL, HNLtype=mode, signed_hnl=signed, projectile_type=projectile,
            nu_flavors=["nu_mu"]))
    assert not (tmp_path / "decays").exists()
