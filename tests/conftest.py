import gzip
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
DATA = Path(__file__).parent / "data"
IDS = ["1CRN", "1UBQ", "1D3Z", "2LZM", "1AKE", "4HHB", "1J7W"]


@pytest.fixture(scope="session")
def reference():
    return json.loads(gzip.decompress((Path(__file__).parent / "reference" / "current_build.json.gz").read_bytes()))


def raw(name: str) -> bytes:
    return (DATA / name).read_bytes()
