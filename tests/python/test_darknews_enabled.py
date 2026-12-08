"""CI guard: with SIREN_TEST_REQUIRE_DARKNEWS=1, fail rather than skip when DarkNews or
SIREN's DarkNews classes cannot be imported, so the DarkNews tests cannot skip silently in CI.
"""
import os

import pytest

siren = pytest.importorskip("siren")

REQUIRE_DARKNEWS = os.environ.get("SIREN_TEST_REQUIRE_DARKNEWS") == "1"


@pytest.mark.skipif(
    not REQUIRE_DARKNEWS,
    reason="SIREN_TEST_REQUIRE_DARKNEWS not set; DarkNews not required here",
)
def test_darknews_is_available():
    # no importorskip: a missing or unusable DarkNews must fail this test
    import DarkNews

    assert DarkNews.__version__
    # None when DarkNews is missing or lacks the interfaces SIREN uses.
    assert siren.utilities.darknews_version() is not None

    # The classes the controller and siren.resources.load_processes both build.
    from siren import SIREN_DarkNews

    assert SIREN_DarkNews.PyDarkNewsCrossSection is not None
    assert SIREN_DarkNews.PyDarkNewsDecay is not None
