"""Shared setup: make the code/ scripts and the miami package importable from the tests."""
import shutil
import sys
from pathlib import Path

import pytest

CODE = Path(__file__).resolve().parents[1] / "code"
sys.path.insert(0, str(CODE))


@pytest.fixture(scope="session")
def code_dir():
    return CODE


@pytest.fixture(scope="session")
def has_liftover():
    return shutil.which("liftOver") is not None
