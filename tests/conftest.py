import pytest
from pathlib import Path
from gffpandas.gffpandas import Gff3DataFrame, read_gff3


@pytest.fixture(scope="session")
def transcripts() -> Gff3DataFrame:
    return read_gff3(Path(__file__).parent / "data" / "transcripts.gff")
