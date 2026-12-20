"""Use a fresh, writable directory for each synthetic data set."""
import pytest


@pytest.fixture
def workdir(tmp_path):
    return tmp_path
