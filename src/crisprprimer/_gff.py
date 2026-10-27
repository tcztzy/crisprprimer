"""Generic Feature Format Version 3.

Specification:
    https://github.com/the-sequence-ontology/specifications/blob/master/gff3.md
"""

import os
from collections.abc import Iterator
from io import UnsupportedOperation
from pathlib import Path
from typing import Any, Literal
from urllib.parse import unquote

import pandas as pd
from pandas.api.typing.aliases import FilePath, ReadCsvBuffer, WriteBuffer
from pandas.io.common import get_handle

from ._compat import BioDataFrame, preprocessing


def quote(s: str) -> str:
    """GFF-specific quote function.

    Returns:
        Quoted string.
    """
    return s.translate(
        str.maketrans(
            {  # type: ignore[arg-type]
                ";": "%3B",
                "=": "%3D",
                "&": "%26",
                ",": "%2C",
                "%": "%25",
                chr(0x7F): "%7F",
                **{chr(i): f"%{i:02X}" for i in range(0x20)},
            }
        )
    )


GFF_COLUMNS = [
    "seqid",
    "source",
    "type",
    "start",
    "end",
    "score",
    "strand",
    "phase",
    "attributes",
]


class _FeatureLines:
    """Filter GFF directive/comment lines without treating inline hashes as comments."""

    mode = "r"

    def __init__(self, source: ReadCsvBuffer[str]) -> None:
        self._source = source
        self._lines = (line for line in source if not line.startswith("#"))
        self._pending = ""

    @property
    def closed(self) -> bool:
        return self._source.closed

    def __iter__(self) -> Iterator[str]:
        return iter(self.readline, "")

    def seekable(self) -> bool:
        return False

    def seek(self, offset: int, whence: int = 0) -> int:
        raise UnsupportedOperation("Filtered GFF input is not seekable")

    def tell(self) -> int:
        raise UnsupportedOperation("Filtered GFF input has no file offset")

    def fileno(self) -> int:
        raise UnsupportedOperation("Filtered GFF input has no file descriptor")

    def readline(self, size: int | None = -1) -> str:
        line = self._pending or next(self._lines, "")
        if size is None or size < 0:
            size = len(line)
        self._pending = line[size:]
        return line[:size]

    def read(self, size: int | None = -1) -> str:
        chunks: list[str] = []
        remaining = -1 if size is None else size
        while remaining != 0:
            line = self.readline(remaining)
            if not line:
                break
            chunks.append(line)
            if remaining > 0:
                remaining -= len(line)
        return "".join(chunks)


def read_gff3(
    filepath_or_buffer: FilePath | ReadCsvBuffer[bytes] | ReadCsvBuffer[str],
    explode_attributes: bool = True,
    **kwargs: Any,
) -> "BioDataFrame":
    """Read GFF3 with string sequence IDs and 0-based, end-exclusive coordinates.

    Args:
        filepath_or_buffer: support fsspec chain (available in pandas 3.0)
        explode_attributes: explode attributes into columns, notice that attributes with same name as primary columns (such as `score`) will be ignored.
        **kwargs: will pass to `pd.read_table`

    Returns:
        A BioDataFrame with at least 9 columns

    Raises:
        ValueError: if unintended parameters provided.

    Examples:
        You can directly pass HTTP url.

        >>> read_gff3("https://rice.uga.edu/osa1r7_download/osa1_r7.asm.repeat_masked.gff3.gz")

        You can also pass fsspec chain

        >>> read_gff3("tar://IRGSP-1.0_representative/transcripts.gff::https://rapdb.dna.affrc.go.jp/download/archive/irgsp1/IRGSP-1.0_representative_2025-03-19.tar.gz")
    """
    for param in ("comment", "na_values"):
        if param in kwargs:
            raise ValueError(f"Parameter '{param}' is not allowed")
    kwargs["na_values"] = "."
    kwargs.setdefault("keep_default_na", False)
    if "names" not in kwargs:
        kwargs["names"] = GFF_COLUMNS
    names: list[str] = list(kwargs["names"])
    filepath_or_buffer, kwargs = preprocessing(filepath_or_buffer, **kwargs)

    def explode(attributes: pd.Series):
        attr_df = pd.json_normalize(
            attributes.apply(
                lambda attrs: (
                    dict([unquote(i) for i in kv.split("=", maxsplit=1)] for kv in attrs.split(";"))
                    if isinstance(attrs, str)
                    else {}
                )
            )  # type: ignore
        )
        return attr_df[[c for c in attr_df.columns if c not in names]]

    with get_handle(
        filepath_or_buffer,
        "r",
        encoding=kwargs.pop("encoding", None),
        compression=kwargs.pop("compression", "infer"),
        memory_map=kwargs.pop("memory_map", False),
        errors=kwargs.pop("encoding_errors", "strict"),
        storage_options=kwargs.pop("storage_options", None),
    ) as handles:
        raw_df: pd.DataFrame = pd.read_table(
            _FeatureLines(handles.handle), dtype={names[0]: str}, **kwargs
        )
    raw_df[names[3]] -= 1
    if explode_attributes:
        raw_df = pd.concat(
            [raw_df[names[:-1]], explode(raw_df[names[-1]])],  # pyright: ignore
            axis=1,
        )
    bdf = BioDataFrame(raw_df)
    bdf._gff_columns = names
    return bdf


def to_gff3(
    self: "BioDataFrame",
    path: FilePath | WriteBuffer[bytes] | None = None,
    *,
    attributes: str | list[str] | Literal[True] = True,
) -> str | None:
    """Convert BioDataFrame to GFF3 format string or write to file.

    Args:
        self: The BioDataFrame to convert. Must have proper GFF columns defined.
        path: File path or buffer to write to. If None, returns the GFF3 string.
        attributes: Controls which columns are included in the GFF attributes field.
            - True: Include all non-GFF columns as attributes (default)
            - str: Include single column as attribute
            - list[str]: Include specified columns as attributes

    Returns:
        If path is not provided, returns the GFF3 formatted string, else returns None after writing to file/buffer.

    Raises:
        ValueError: If the BioDataFrame is malformed for GFF3 export or required columns are missing.

    Examples:
        >>> df = BioDataFrame(...)  # with proper GFF columns
        >>> gff_str = df.to_gff3()  # returns GFF3 string
        >>> df.to_gff3("output.gff")  # writes to file
        >>> df.to_gff3(attributes=["ID", "Name"])  # only include ID and Name in attributes
    """
    names = self._gff_columns
    if len(names) != 9:
        raise ValueError("Malformed BioDataFrame for export to GFF3.")
    if attributes is True:
        attributes = [c for c in self.columns if c not in names]
    elif isinstance(attributes, str):
        attributes = [attributes]
    gff_df = self.copy()
    gff_df[names[3]] += 1
    defaults = {
        1: "biov",  # source
        2: "gene",  # type
        5: pd.NA,  # score
        6: pd.NA,  # strand
        7: pd.NA,  # phase
    }
    for c in range(8):  # except attributes
        if (name := names[c]) not in self.columns:
            if (default := defaults.get(c)) is not None:
                gff_df[name] = default
            else:
                raise ValueError(f"Column `{name}` is required for exporting to GFF.")
    gff_df = gff_df[names[:-1]]
    if len(attributes) == 0:
        gff_df["attributes"] = pd.NA
    else:
        gff_df["attributes"] = [
            ";".join(
                f"{quote(k)}={quote(str(v))}"
                for k, v in r.items()
                if isinstance(k, str) and not pd.isna(v)
            )
            for r in self[attributes].to_dict(orient="records")  # pyright: ignore
        ]
    gff_feature = gff_df.to_csv(sep="\t", na_rep=".", index=False, header=False)
    content = f"""##gff-version 3\n{gff_feature}"""
    if path is None:
        return content
    if isinstance(path, str | os.PathLike):
        Path(path).write_text(content)
        return None
    path.write(content.encode())
    return None


class GFFMixin:
    """Mixin class providing GFF3 format support for BioDataFrame.

    This mixin adds GFF3-specific functionality including:
    - Standard GFF3 column definitions
    - Methods for converting to GFF3 format

    Attributes:
        _gff_columns: List of column names for GFF3 format. Defaults to standard GFF3 columns.
                      Can be overridden by subclasses to support custom GFF3 variants.

    Methods:
        to_gff3: Convert DataFrame to GFF3 format string or file
        to_gff: Alias for to_gff3
    """

    _gff_columns: list[str] = GFF_COLUMNS

    to_gff3 = to_gff3
    to_gff = to_gff3
