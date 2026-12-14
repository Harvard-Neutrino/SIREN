"""Shared pytest fixtures."""
from __future__ import annotations

from pathlib import Path

import pytest


def pytest_addoption(parser):
    parser.addoption(
        "--run-network",
        action="store_true",
        default=False,
        help="run tests that require network access")
    parser.addoption(
        "--download-cache",
        metavar="DIR",
        default=None,
        help="serve pinned downloads from DIR and store new ones there")


def pytest_configure(config):
    config.addinivalue_line(
        "markers", "network: test requires network access")
    cache = config.getoption("--download-cache")
    if cache:
        import siren.download
        from download_cache import cached_ensure_files

        siren.download.ensure_files = cached_ensure_files(
            siren.download.ensure_files, Path(cache))


def pytest_collection_modifyitems(config, items):
    if config.getoption("--run-network"):
        return
    skip_network = pytest.mark.skip(reason="requires --run-network")
    for item in items:
        if "network" in item.keywords:
            item.add_marker(skip_network)


@pytest.fixture(scope="session")
def project_root() -> Path:
    here = Path(__file__).resolve()
    for parent in (here, *here.parents):
        if (parent / "pyproject.toml").exists() and (parent / "resources").exists():
            return parent
    raise RuntimeError(f"could not locate project root from {here}")


@pytest.fixture(scope="session")
def resources_dir(project_root: Path) -> Path:
    return project_root / "resources"


@pytest.fixture(scope="session")
def detectors_dir(resources_dir: Path) -> Path:
    return resources_dir / "detectors"


@pytest.fixture(scope="session")
def fluxes_dir(resources_dir: Path) -> Path:
    return resources_dir / "fluxes"


@pytest.fixture(scope="session")
def processes_dir(resources_dir: Path) -> Path:
    return resources_dir / "processes"


@pytest.fixture
def record_state():
    """Returns a function that lists the state of every record of an event.

    Two events are identical if their lists are equal.
    """
    def state(event):
        return [(r.signature, list(r.primary_momentum), list(r.secondary_momenta),
                 list(r.secondary_masses), list(r.secondary_helicities),
                 list(r.interaction_vertex), r.interaction_time)
                for r in (datum.record for datum in event.tree)]
    return state
