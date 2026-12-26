"""The names that a script uses: the top level, the short names of
distributions, and the three ways to give a particle."""

import pytest

siren = pytest.importorskip("siren")


def test_top_level_holds_the_script_names_only():
    for name in ("Vertex", "Injector", "Weighter", "load_flux", "load_detector",
                 "load_processes", "DecayModel", "CrossSectionModel", "Measure"):
        assert hasattr(siren, name), name
    assert siren.Injector is siren.injection.Injector
    assert siren.Weighter is siren.injection.Weighter
    for name in ("dist", "Topology"):
        assert not hasattr(siren, name), name


def test_the_weighting_modes_have_short_names():
    modes = siren.injection.VertexWeightingMode
    assert siren.Fixed is modes.Fixed
    assert siren.Propagated is modes.Propagated
    assert siren.PropagatedFromCreation is modes.PropagatedFromCreation


def test_short_names_of_distributions():
    d = siren.distributions
    assert d.ColumnDepth is d.ColumnDepthPositionDistribution
    assert d.PrimaryExternal is d.PrimaryExternalDistribution
    assert d.SecondaryBoundedVertex is d.SecondaryBoundedVertexDistribution
    # "Vertex" stays the name of siren.Vertex.
    assert not hasattr(d, "Vertex")


@pytest.mark.parametrize("given", ["NuMu", siren.dataclasses.ParticleType.NuMu, 14])
def test_a_particle_is_a_name_a_type_or_a_pdg_code(given):
    assert siren.particles.resolve(given) == siren.dataclasses.ParticleType.NuMu
    assert siren.particles.mass(given) == 0.0


def test_unknown_pdg_code_and_wrong_type():
    with pytest.raises(ValueError, match="PDG"):
        siren.particles.resolve(987654321)
    with pytest.raises(TypeError):
        siren.particles.resolve(14.0)


def test_import_siren_makes_closure_available():
    assert callable(siren.closure.check_closure)
