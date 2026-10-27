"""Small standalone helpers replacing BioV's internal Python utilities."""

from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path
from typing import Any, BinaryIO, ClassVar

import fsspec
import pandas as pd
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord


class BioDataFrame(pd.DataFrame):
    """Pandas DataFrame preserving the optional GFF column metadata."""

    _metadata: ClassVar[list[str]] = ["_gff_columns"]

    @property
    def _constructor(self) -> type[BioDataFrame]:
        return BioDataFrame


def preprocessing(filepath_or_buffer: Any, **kwargs: Any) -> tuple[Any, Any]:
    """Apply fsspec's file cache to HTTP inputs without changing local paths."""
    if isinstance(filepath_or_buffer, str):
        *protocols, path = filepath_or_buffer.split("::")
        if path.startswith(("https://", "http://")) and (
            not protocols or protocols[-1] != "filecache"
        ):
            filepath_or_buffer = "::".join([*protocols, "filecache", path])
    return filepath_or_buffer, kwargs


def read_fasta(filepath_or_buffer: Any) -> dict[str, SeqRecord]:
    """Read FASTA records keyed by sequence ID."""
    filepath_or_buffer, _ = preprocessing(filepath_or_buffer)
    if isinstance(filepath_or_buffer, str):
        with fsspec.open(filepath_or_buffer, "rt", compression="infer") as handle:
            return SeqIO.to_dict(SeqIO.parse(handle, "fasta"))
    return SeqIO.to_dict(SeqIO.parse(filepath_or_buffer, "fasta"))


def copy_stream(reader: BinaryIO, writer: BinaryIO) -> None:
    """Copy one complete binary stream without interpreting its content."""
    shutil.copyfileobj(reader, writer)


def run_software(
    tool: str,
    arguments: tuple[str, ...],
    *,
    cwd: Path,
) -> subprocess.CompletedProcess[bytes]:
    """Run one native tool with literal argv.

    ``CRISPRPRIMER_BLAT`` can select a non-PATH BLAT executable.
    """
    executable = os.environ.get(f"CRISPRPRIMER_{tool.upper()}", tool)
    return subprocess.run(  # noqa: S603
        [executable, *arguments],
        cwd=cwd,
        check=False,
    )
