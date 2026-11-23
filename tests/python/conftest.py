"""Shared pytest fixtures for the PanGate test suite.

The tests run on a small real graph, tests/data/chrM.gbz (44 haplotypes). Its
SequenceLocate index is built once per session with bin/sri_build. Set
PANGATE_TEST_GBZ to run the same tests on another graph.

Tests that need reads or their own small graph call a vg binary. It is taken
from the VG environment variable, or from PATH. Those tests are skipped when
there is none.

The liftover_ext module must be built for the Python that runs pytest.
"""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

CHRM_GBZ = REPO_ROOT / "tests" / "data" / "chrM.gbz"
SRI_BUILD = REPO_ROOT / "bin" / "sri_build"


def pytest_configure(config):
    config.addinivalue_line("markers", "needs_vg: needs a vg binary (VG or PATH)")


def build_sri(gbz: Path, sri: Path) -> None:
    """Build the SequenceLocate index of a GBZ, or skip the test."""
    if not SRI_BUILD.exists():
        pytest.skip(f"{SRI_BUILD} is not built (make tools)")
    proc = subprocess.run([str(SRI_BUILD), str(gbz), str(sri)], capture_output=True, text=True)
    if proc.returncode != 0 or not sri.exists() or sri.stat().st_size == 0:
        pytest.fail(f"sri_build failed on {gbz}: {proc.stderr[-600:]}")


@pytest.fixture(scope="session")
def liftover():
    """The native module, or skip if it does not load."""
    try:
        import liftover_ext
    except ImportError as exc:
        pytest.skip(f"liftover_ext not importable ({exc}); build it for {sys.executable}")
    return liftover_ext


@pytest.fixture(scope="session")
def vg():
    """Path of a vg binary, or skip."""
    path = os.environ.get("VG") or shutil.which("vg")
    if not path or not Path(path).exists():
        pytest.skip("no vg binary (set VG)")
    return path


@pytest.fixture(scope="session")
def graph_gbz() -> Path:
    gbz = Path(os.environ.get("PANGATE_TEST_GBZ") or CHRM_GBZ)
    if not gbz.exists():
        pytest.skip(f"test graph not found: {gbz}")
    return gbz


@pytest.fixture(scope="session")
def graph_sri(graph_gbz, tmp_path_factory) -> Path:
    sri = tmp_path_factory.mktemp("sri") / "graph.sri"
    build_sri(graph_gbz, sri)
    return sri


@pytest.fixture(scope="session")
def coord_index(liftover, graph_gbz, graph_sri):
    """A loaded liftover_ext.Index over the test graph."""
    idx = liftover.Index()
    idx.load(str(graph_gbz), str(graph_sri))
    return idx


@pytest.fixture(scope="session")
def haplotype_names(coord_index):
    names = coord_index.get_haplotype_names()
    assert isinstance(names, list) and names, "the test graph reports no haplotypes"
    return names
