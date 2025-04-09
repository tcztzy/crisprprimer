"""
Authors: Xiangchao Gan <gan@njau.edu.cn> & Ziya Tang <tang@stu.njau.edu.cn>
License: MIT
"""

import re
from dataclasses import dataclass
from functools import reduce
from itertools import product
from operator import or_
from pathlib import Path
from typing import Sequence
from enum import StrEnum

import tqdm
import pandas as pd
from Bio import SeqIO, SeqUtils
from Bio.SearchIO import QueryResult
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from gffpandas.gffpandas import read_gff3
from pxblat import Client, Server

seqs: dict[str, SeqRecord] = {}
mm_scores = pd.read_table("cfd.mm.scores.cas9.txt", sep=" ", names=["MM", "score"], index_col=0)["score"]
pam_scores = pd.read_table("cfd.pam.scores.cas9.txt", sep=" ", names=["PAM", "score"], index_col=0)["score"]


def cfd_score(spacer: str, protospacer: str, pam: str):
    score = 1.0
    assert len(spacer) == len(protospacer) == 20
    assert len(pam) == 2
    for i, (s, p) in enumerate(zip(spacer, protospacer)):
        if s != p:
            score *= mm_scores[f"{s}{p}{i + 1}"]
    score *= pam_scores[pam]
    return score


def distance_to_cds_start_score(cds: pd.DataFrame, start: int, end: int) -> float:
    """Calculate the score of a CDS region."""
    # Cover all CDS
    if start <= cds["start"].min() and end >= cds["end"].max():
        return 1.0
    # part of design is outside
    if (
        start < cds["end"].max()
        and end > cds["start"].min()
        and not (start > cds["start"].min() and end < cds["end"].max())
    ):
        return 0.5
    olen = cds["end"].max() - cds["start"].min()
    cent = (start + end) / 2
    dist = abs(cent - cds["start"].min()) if (cds["strand"] == "+").all() else abs(cent - cds["end"].max())
    if olen <= 10:
        return 1.0
    if dist <= 10:
        return 1.0
    return max(0.5, min(1 - dist / olen, 1.0))


def length_score(start: int, end: int, dist: int = 3) -> float:
    """Calculate a score based on sequence length relative to target length.

    Args:
        start: Start position
        end: End position
        dist: Distance parameter (default=3)

    Returns:
        float: Score between 0.0 and 1.0
    """
    length = end - start
    target_length = 60 + (dist * 2)  # 60 is the window size between two cutting sites
    if length < 4:
        return 0.0
    deviation = abs(length - target_length)
    return max(0.5, 1 - (deviation / 30))


def _parse_region(reg: str) -> tuple[str, int, int]:
    m = re.match("(\w+):(\d+)(?:-|..)(\d+)", reg)
    if m:
        chrom, start, end = m.groups()
        return chrom, int(start), int(end)
    else:
        raise ValueError(f"Invalid region: {reg}")


def blat(seqs: Sequence[Seq | str], two_bit: Path, host: str = "localhost", port: int = 65000) -> list[QueryResult]:
    """Align sequences to a reference genome."""

    client = Client(
        host,
        port,
        seq_dir=two_bit.parent,
        min_score=10,
    )

    server = Server(host, port, two_bit)

    with server:
        server.wait_ready()
        return client.query(seqs)


class Style(StrEnum):
    """Style of the sequence.

    Attributes
    ----------
    DOUBLE_STRANDED
        Double-stranded sequence.
    SINGLE_STRANDED
        Single-stranded sequence.
    """

    DOUBLE_STRANDED = "DOUBLE_STRANDED"
    SINGLE_STRANDED = "SINGLE_STRANDED"


class System(StrEnum):
    """System of the sequence.

    Attributes
    ----------
    CAS9
        Cas9 system.
    CAS12A
        Cas12a system.
    """

    CAS9 = "CAS9"
    CAS12A = "CAS12A"


@dataclass
class Preset:
    dists: tuple[int, int]
    pam: Seq
    spacer_length: int


PRESETS = {
    System.CAS9: Preset(dists=(3, 3), pam=Seq("NGG"), spacer_length=20),
    System.CAS12A: Preset(dists=(18, 23), pam=Seq("TTTV"), spacer_length=21),
}


def match_pam(
    seq: str,
    min_size: int,
    max_size: int,
    system: System = System.CAS9,
    style: Style = Style.DOUBLE_STRANDED,
) -> pd.DataFrame:
    """Match PAM on sequence, will return editing window range (0-indexed like python,
    exclude leading and trailing PAM sequence)

    Parameters
    ----------
    seq : str
        Sequence
    min_size : int
        Min size
    max_size : int
        Max size
    pam : str, optional, default "NGG"
        PAM sequence
    dists : (int, int)
    spacer_length : int
    system : System.CAS9 | System.CAS12A
    style : Style.DOUBLE_STRANDED | Style.SINGLE_STRANDED

    Returns
    -------
    pd.DataFrame
        two column ["start", "end"], the index is relevant to the input seq start,
        starts with spacer1 and ends with spacer2.
    """
    seq = seq.upper()
    pam = PRESETS[system].pam
    dists = PRESETS[system].dists
    spacer_length = PRESETS[system].spacer_length
    starts: list[int] = [start + len(pam) for start in SeqUtils.nt_search(seq, pam.reverse_complement())[1:]]
    ends: list[int] = SeqUtils.nt_search(seq, pam)[1:]
    match (system, style):
        case (System.CAS9, Style.DOUBLE_STRANDED):
            matches = pd.DataFrame(
                (
                    (start, end)
                    for start, end in product(starts, ends)
                    if min_size <= end - start - 2 * dists[1] <= max_size
                ),
                columns=["start", "end"],
            )
        case (System.CAS9, Style.SINGLE_STRANDED):
            matches = pd.DataFrame(
                ((start, end) for start, end in product(ends, ends) if min_size <= end - start <= max_size),
                columns=["start", "end"],
            )
            matches["start"] -= spacer_length
        case (System.CAS12A, Style.DOUBLE_STRANDED):
            matches = pd.DataFrame(
                (
                    (start, end)
                    for start, end in product(starts, ends)
                    if min_size <= end - start - 2 * dists[1] <= max_size
                    if seq[start + dists[0] : start + dists[1]] == seq[end - dists[1] : end - dists[0]]
                ),
                columns=["start", "end"],
            )
        case (System.CAS12A, Style.SINGLE_STRANDED):
            matches = pd.DataFrame(
                (
                    (start, end)
                    for start, end in product(starts, starts)
                    if min_size <= end - start - (dists[1] - dists[0]) <= max_size
                    if seq[start + dists[0] : start + dists[1]] == seq[end + dists[0] : end + dists[1]]
                ),
                columns=["start", "end"],
            )
            matches["end"] += spacer_length
    return matches


def get_pairs(
    pairs: pd.DataFrame,
    target_sequence: SeqRecord,
    spacer_length: int,
    system: System = System.CAS9,
    style: Style = Style.DOUBLE_STRANDED,
) -> pd.DataFrame:
    pairs["spacer1_start"] = pairs["start"]
    pairs["spacer1_end"] = pairs["spacer1_start"] + spacer_length
    pairs["spacer1"] = pairs.apply(
        lambda row: str(target_sequence[row["spacer1_start"] : row["spacer1_end"]].seq).upper(),
        axis=1,
    )
    if system == System.CAS9 and style == Style.DOUBLE_STRANDED:
        pairs["spacer1"] = pairs["spacer1"].apply(lambda s: str(Seq(s).reverse_complement()))
    pairs["spacer2_end"] = pairs["end"]
    pairs["spacer2_start"] = pairs["spacer2_end"] - spacer_length
    pairs["spacer2"] = pairs.apply(
        lambda row: str(target_sequence[row["spacer2_start"] : row["spacer2_end"]].seq).upper(),
        axis=1,
    )
    if system == System.CAS12A and style == Style.DOUBLE_STRANDED:
        pairs["spacer2"] = pairs["spacer2"].apply(lambda s: str(Seq(s).reverse_complement()))
    pairs["seq_id"] = target_sequence.id
    return pairs


def get_extra_bases(
    system: System = System.CAS9,
    style: Style = Style.DOUBLE_STRANDED,
):
    """Get the extra bases for the system and style. We need extra bases plus the window
    size outside the target shared CDS region."""
    preset = PRESETS[system]
    match (system, style):
        case (System.CAS9, Style.DOUBLE_STRANDED):
            return 2 * (preset.dists[1] + len(preset.pam)) + 3
        case (System.CAS9, Style.SINGLE_STRANDED):
            return preset.spacer_length + len(PRESETS[system].pam) + 3
        case (System.CAS12A, Style.DOUBLE_STRANDED):
            return 2 * (preset.dists[1] + len(preset.pam)) + 3
        case (System.CAS12A, Style.SINGLE_STRANDED):
            return (
                len(preset.pam)
                + preset.dists[1]
                + (
                    preset.dists[1] - preset.spacer_length
                    if preset.spacer_length < preset.dists[1]
                    else preset.spacer_length - preset.dists[0]
                )
                + 3
            )


def crisprprimer(
    ref: Path,
    gff: Path,
    regions: list[str] | None = None,
    window_size: tuple[int, int] = (37, 70),
    system: System = System.CAS9,
    style: Style = Style.DOUBLE_STRANDED,
    prohibited_sequences: Sequence[Seq] = (
        Seq("GAAGAC"),  # BbsI
        Seq("GAAGAC").reverse_complement(),
        Seq("GAGACC"),  # BsaI
        Seq("GAGACC").reverse_complement(),
        Seq("TTTT"),
    ),
    link_sequence: tuple[str, str, str, str] = ("GGCG", "GTTT", "TGTG", "GTTT"),
    output_dir: Path | None = None,
    verbose: bool = False,
) -> pd.DataFrame:
    """Design CRISPR primers.

    Parameters
    ----------
    ref : Path
        The reference genome file.
    gff : Path
        The GFF file.
    regions : list[str] | None, optional
        The region to search for CRISPR primers, Locus_id (in GFF's attributes) is also accepted. If None provided, all gene in GFF will process.
        Format: "chr02:21250083..21251343" or "Os02g0559800".
    window_size : tuple[int, int], optional
        The window size to search for CRISPR primers.
        Default: (37, 70).
    system : System, optional
        The system of the sequence. Default: System.CAS9.
    style : Style, optional
        The style of the sequence. Default: Style.DOUBLE_STRANDED.
    prohibited_sequences : Sequence[Seq], optional
        The prohibited sequences. Default: BbsI, BsaI, and TTTT.
    link_sequence : tuple[str, str, str, str], optional
        The link sequence. link_sequence[0] + spacer1 + link_sequence[1], link_sequence[2] + spacer2 + link_sequence[3]
    verbose : bool, optional
        Whether to verbose output. Default: False.

    Notes
    -----
    Double-stranded
    ```
    5'                                                          ┌────> spacer2 ─────┐ 3'
    CCNNNN NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN NNNNGG
           └────────────────────────────── window ──────────────────────────────┘^└┬┘└┬┘
                                                                   cutting point─┤ │ PAM
    3' ┌───── spacer1 <────┐                                                     v └dist
    GGNNNN NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN NNNNCC
    ```

    Single-stranded
    ```
    5'                                                          ┌────> spacer1 ─────┐ 3'
    NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN NNNNGG
                                                                    cutting point┘└┬┘└┬┘
                                                                               dist┘ PAM
    ```

    Cas12a Double-stranded
    ```
    5'  ┌───── 18 bp ────┐                                   ┌─────── 23 bp ───────┐  3'
    TTTVNNNNNNNNNNNNNNNNNN NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN NNNNNNNNNNNNNNNNNNNNNNNBAAA
    └┬─┘└── spacer1 (21 bp) ─┘  └───────── window ─────────┘
    PAM
    3'  ┌─────── 23 bp ───────┐                               ┌────── spacer2 ─────┐
    AAABNNNNNNNNNNNNNNNNNNNNNNN NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN NNNNNNNNNNNNNNNNNNVTTT
    ```

    Cas12a Single-stranded
    ```
    5'  ┌───── 18 bp ────┐                                     ┌────── spacer2 ─────┐ 3'
    TTTVNNNNNNNNNNNNNNNNNN NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNTTTVNNNNNNNNNNNNNNNNNN NNNNNN
        └── spacer1 (21 bp) ─┘  └──────────────────── window ───────────────────┘
        ┌─────── 23 bp ───────┐                                ┌─────── 23 bp ───────┐
    AAABNNNNNNNNNNNNNNNNNNNNNNN NNNNNNNNNNNNNNNNNNNNNNNNNNNAAABNNNNNNNNNNNNNNNNNNNNNNN N
    """
    global seqs
    seqs = SeqIO.to_dict(SeqIO.parse(ref, "fasta"))

    annotation = read_gff3(gff)
    # build a map from transcript id to locus id
    transcript_to_locus = (
        annotation.filter_feature_of_type(["mRNA"])
        .attributes_to_columns()[["ID", "Locus_id"]]
        .set_index("ID")
        .to_dict()["Locus_id"]
    )
    reasons_path = Path.cwd() / "reasons.txt"
    if reasons_path.exists():
        reasons_path.unlink()
    if regions is None:
        targets = annotation.filter_feature_of_type(["CDS"]).attributes_to_columns()
        targets["Locus_id"] = targets["Parent"].map(transcript_to_locus)
    else:
        targets = []
        for region in regions:
            try:
                seq_id, start, end = _parse_region(region)
                target = (
                    annotation.filter_feature_of_type(["CDS"])
                    .attributes_to_columns()
                    .query("seq_id == @seq_id and start >= @start and end <= @end")
                )
                target["Locus_id"] = target["Parent"].map(transcript_to_locus)
            except ValueError:
                transcript_ids = (
                    annotation.get_feature_by_attribute("Locus_id", [region]).attributes_to_columns()["ID"].unique()
                )
                cds = (
                    annotation.filter_feature_of_type(["CDS"])
                    .get_feature_by_attribute("Parent", transcript_ids)
                    .attributes_to_columns()
                )
                cds["Locus_id"] = region
                if len(cds) == 0:
                    continue
                targets.append(cds)
        targets = pd.concat(targets)
    result = []
    total = len(targets["Locus_id"].unique())
    for locus_id, cds in tqdm.tqdm(targets.groupby("Locus_id"), total=total):
        seq_id = cds["seq_id"].unique()[0]
        extra_bases = get_extra_bases(system, style)
        size = window_size[1] + extra_bases
        start = max(1, cds["start"].min() - size)
        end = min(cds["end"].max() + size, len(seqs[seq_id]))
        for strand in "+-" if style == Style.SINGLE_STRANDED else "+":
            if (
                output_dir is not None
                and (csv_file := output_dir / f"{locus_id}_{system.name}_{style.name}_{strand}strand.csv").exists()
            ):
                continue
            target_seq = seqs[seq_id][start - 1 : end]
            if strand == "-":
                target_seq = target_seq.reverse_complement()
            windows = match_pam(str(target_seq.seq), window_size[0], window_size[1], system, style)
            if len(windows) == 0:
                print(f"{locus_id},NO_PAM_PAIRS_FOUND")
                continue
            pairs = get_pairs(
                windows,
                target_seq,
                PRESETS[system].spacer_length,
            )
            if strand == "+":
                pairs[["start", "end"]] += start
            else:
                pairs[["start", "end"]] = end - pairs[["end", "start"]]
            pairs["start"] += 1
            pairs["strand"] = strand
            pairs["locus_id"] = locus_id
            pairs["system"] = system.name
            pairs["style"] = style.name
            pairs = pairs[["system", "style", "locus_id", "seq_id", "start", "end", "strand", "spacer1", "spacer2"]]
            overlap_with_all_cds = pairs.apply(
                lambda row: ((cds["start"] <= row["end"]) & (cds["end"] >= row["start"])).all(),
                axis=1,
            )
            if verbose:
                pairs["overlap_with_all_cds"] = overlap_with_all_cds
            else:
                pairs = pairs[overlap_with_all_cds]
            if len(pairs) == 0:
                print(f"{locus_id},NOT_OVERLAP_WITH_ANY_CDS")
                continue
            # with linker
            spacer1 = link_sequence[0] + pairs["spacer1"].str.upper() + link_sequence[1]
            spacer2 = link_sequence[2] + pairs["spacer1"].str.upper() + link_sequence[3]
            s1_gc = spacer1.apply(SeqUtils.gc_fraction)
            s2_gc = spacer2.apply(SeqUtils.gc_fraction)
            s1_prohibited = reduce(
                or_,
                (spacer1.str.contains(str(prohibited_sequence)) for prohibited_sequence in prohibited_sequences),
            )
            s2_prohibited = reduce(
                or_,
                (spacer2.str.contains(str(prohibited_sequence)) for prohibited_sequence in prohibited_sequences),
            )
            if verbose:
                pairs["s1_gc"] = s1_gc
                pairs["s2_gc"] = s2_gc
                pairs["s1_prohibited"] = s1_prohibited
                pairs["s2_prohibited"] = s2_prohibited
            else:
                pairs = pairs[
                    (s1_gc >= 0.5) & (s1_gc <= 0.8) & (s2_gc >= 0.5) & (s2_gc <= 0.8) & ~s1_prohibited & ~s2_prohibited
                ]
            if len(pairs) == 0:
                reason = (
                    "GC_FRACTION_NOT_IN_RANGE"
                    if not ((s1_gc >= 0.5) & (s1_gc <= 0.8) & (s2_gc >= 0.5) & (s2_gc <= 0.8)).any()
                    else "CONTAINS_PROHIBITED_SEQUENCE"
                )
                print(f"{locus_id},{reason}")
                continue
            pairs["score"] = pairs.apply(
                lambda row: distance_to_cds_start_score(
                    cds,
                    row["start"],
                    row["end"],
                )
                * length_score(row["start"], row["end"], PRESETS[system].dists[1]),
                axis=1,
            )
            if output_dir is not None:
                pairs.sort_values("score", ascending=False).to_csv(csv_file, index=False)
            result.append(pairs)
    return (
        pd.concat(result)
        if len(result) > 0
        else pd.DataFrame(
            columns=[
                "system",
                "style",
                "seq_id",
                "start",
                "end",
                "strand",
                "spacer1",
                "spacer2",
                "score",
            ]
        )
    )


if __name__ == "__main__":
    from typing import Annotated
    import typer

    app = typer.Typer()

    # MOTIVATION: why defined main function instead of directly decorating the crisprprimer function?
    # ANSWER: need use crisprprimer function in other places.
    @app.command()
    def main(
        ref: Annotated[Path, typer.Option("-f", exists=True, help="The reference genome file.")],
        gff: Annotated[Path, typer.Option("-g", exists=True, help="The GFF file.")],
        regions: Annotated[
            list[str] | None,
            typer.Option(
                "-r",
                help="The region to search for CRISPR primers, Locus_id (in GFF's attributes) is also accepted. Format: 'chr02:21250083..21251343' or 'Os02g0559800'.",
            ),
        ] = None,
        system: Annotated[
            System,
            typer.Option(
                help="The system of the sequence.",
                show_choices=True,
            ),
        ] = System.CAS9,
        style: Annotated[
            Style,
            typer.Option(
                help="The style of the sequence.",
                show_choices=True,
            ),
        ] = Style.DOUBLE_STRANDED,
        output_dir: Annotated[Path, typer.Option("-o", help="The output file.")] = Path.cwd() / "IRGSP-1.0_ko",
    ):
        output_dir.mkdir(parents=True, exist_ok=True)
        crisprprimer(ref=ref, regions=regions or None, gff=gff, system=system, style=style, output_dir=output_dir)

    app()
