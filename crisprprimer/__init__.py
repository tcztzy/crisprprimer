"""
Authors: Xiangchao Gan <gan@njau.edu.cn> & Ziya Tang <tang@stu.njau.edu.cn>
License: MIT
"""

import json
import os
import re
from functools import partial
from itertools import product
from pathlib import Path
from typing import Literal, Sequence

import fsspec.config
import pandas as pd
import tqdm
from Bio import SeqIO
from Bio.SearchIO import QueryResult
from Bio.Seq import reverse_complement
from Bio.SeqRecord import SeqRecord
from Bio.SeqUtils import gc_fraction
from biov import BioDataFrame, Seq, read_gff3
from pxblat import Client, Server

from .nuclease import Nuclease, Nucleases
from .score import pair_score

appname = __package__ or "crisprprimer"

if (crisprprimer_home := os.getenv("CRISPRPRIMER_HOME")) is not None:
    cache_storage = crisprprimer_home
elif (xdg_cache_home := os.getenv("XDG_CACHE_HOME")) is not None:
    cache_storage = os.path.join(xdg_cache_home, appname)
else:
    from platformdirs import PlatformDirs

    cache_storage = PlatformDirs(appname=appname).user_cache_dir

fsspec.config.conf["filecache"] = {"cache_storage": cache_storage}
BASE_PATH = Path(__file__).parent
RESTRICTION_ENZYMES = json.loads((BASE_PATH / "restriction_enzymes.json").read_text())


def _parse_region(reg: str) -> tuple[str, int, int]:
    m = re.match(r"(\w+):(\d+)(?:-|\.\.)(\d+)", reg)
    if m:
        chrom, start, end = m.groups()
        return chrom, int(start) - 1, int(end)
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


def get_pairs(
    spacers: BioDataFrame,
    window_size: tuple[int, int],
    nuclease: Nuclease,
) -> BioDataFrame:
    df_plus = spacers[spacers["strand"] == "+"]
    df_minus = spacers[spacers["strand"] == "-"]
    records = []
    for (_, plus), (_, minus) in product(df_plus.iterrows(), df_minus.iterrows()):
        if nuclease.pam_side == "3prime":
            start = minus["start"]
            end = plus["end"]
            margin = abs(min(nuclease.cut_sites))
            spacer1 = minus
            spacer2 = plus
        else:
            start = plus["start"]
            end = minus["end"]
            margin = max(nuclease.cut_sites)
            spacer1 = plus
            spacer2 = minus
        if window_size[0] < (ws := end - start - 2 * margin) < window_size[1]:
            records.append(
                {
                    "start": start,
                    "end": end,
                    "spacer1": spacer1["ID"],
                    "spacer2": spacer2["ID"],
                    "window_size": ws,
                }
            )
    pairs = BioDataFrame(records)
    pairs["seqid"] = spacers["seqid"].iloc[0]
    return pairs


def get_extra_bases(
    nuclease: Nuclease,
):
    """Get the extra bases for the system and style. We need extra bases plus the window
    size outside the target shared CDS region."""
    if nuclease.pam_side == "3prime":
        return 2 * (abs(min(nuclease.cut_sites)) + len(nuclease.pam)) + 3
    else:
        return 2 * max(nuclease.cut_sites) + 3


def crisprprimer(
    ref: Literal[
        "https://rapdb.dna.affrc.go.jp/download/archive/irgsp1/IRGSP-1.0_genome.fasta.gz",
        "https://rice.uga.edu/osa1r7_download/osa1_r7.asm.fa.gz",
        "https://rice.uga.edu/osa1r7_download/osa1_r7.asm.chrs.fa.gz",
    ] = "https://rice.uga.edu/osa1r7_download/osa1_r7.asm.chrs.fa.gz",
    gff: Literal[
        "https://rice.uga.edu/osa1r7_download/osa1_r7.all_models.gff3.gz",
        "tar://IRGSP-1.0_representative/transcripts.gff::"
        "https://rapdb.dna.affrc.go.jp/download/archive/irgsp1/"
        "IRGSP-1.0_representative_2025-03-19.tar.gz",
    ] = "https://rice.uga.edu/osa1r7_download/osa1_r7.all_models.gff3.gz",
    repeat_masked: str = "https://rice.uga.edu/osa1r7_download/osa1_r7.asm.repeat_masked.gff3.gz",
    regions: list[str] | None = None,
    window_size: tuple[int, int] = (37, 70),
    system: Nucleases = Nucleases.SpCas9,
    restriction_enzymes: Sequence[str] = (
        "BbsI",
        "BsaI",
    ),
    blocks_dir: Path | None = None,
) -> BioDataFrame | Path:
    """Design CRISPR primers.

    Parameters
    ----------
    ref : str
        The reference genome file.
    gff : str
        The GFF file.
    regions : list[str] | None, optional
        The region to search for CRISPR primers, Locus_id (in GFF's attributes) is also accepted. If None provided, all gene in GFF will process.
        Format: "chr02:21250083..21251343" or "Os02g0559800" or "LOC_Os02g35329".
    window_size : tuple[int, int], optional
        The window size to search for CRISPR primers.
        Default: (37, 70).
    system : System, optional
        The system of the sequence. Default: System.CAS9.
    style : Style, optional
        The style of the sequence. Default: Style.DOUBLE_STRANDED.
    prohibited_sequences : Sequence[Seq], optional
        The prohibited sequences. Default: BbsI, BsaI, and TTTT.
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

    Cas12a Double-stranded
    ```
    5'  ┌───── 18 bp ────┐                                   ┌─────── 23 bp ───────┐  3'
    TTTVNNNNNNNNNNNNNNNNNN NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN NNNNNNNNNNNNNNNNNNNNNNNBAAA
    └┬─┘└── spacer1 (21 bp) ─┘  └───────── window ─────────┘
    PAM
    3'  ┌─────── 23 bp ───────┐                               ┌────── spacer2 ─────┐
    AAABNNNNNNNNNNNNNNNNNNNNNNN NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN NNNNNNNNNNNNNNNNNNVTTT
    ```
    """
    with fsspec.open("filecache::" + ref, "rt", compression="infer") as f:
        seqs: dict[str, SeqRecord] = SeqIO.to_dict(SeqIO.parse(f, "fasta"))

    annotation = read_gff3(gff)
    # build a map from transcript id to locus id
    osa1_r7_gff = "https://rice.uga.edu/osa1r7_download/osa1_r7.all_models.gff3.gz"
    parent = "Parent" if gff == osa1_r7_gff else "Locus_id"
    transcript_to_locus = (
        annotation.query("seqid in @seqs and type == 'mRNA'")[["ID", parent]].set_index("ID")[parent].to_dict()
    )
    rm = read_gff3(repeat_masked)
    if regions is None:
        targets = annotation.query("type == 'CDS'")
        targets["Locus_id"] = targets["Parent"].map(transcript_to_locus)
    else:
        targets = []
        for region in regions:
            try:
                seqid, start, end = _parse_region(region)
                target = annotation.query("type == 'CDS' and seqid == @seqid and start >= @start and end <= @end")
                target["Locus_id"] = target["Parent"].map(transcript_to_locus)
            except ValueError:
                transcript_ids = annotation.query(f"{parent} == @region")["ID"].unique()  # noqa: F841
                cds = annotation.query("type == 'CDS' and Parent in @transcript_ids").copy()
                cds["Locus_id"] = region
                if len(cds) == 0:
                    continue
                targets.append(cds)
        targets = pd.concat(targets)
    result = []
    total = len(targets["Locus_id"].unique())
    for locus_id, cds in tqdm.tqdm(targets.groupby("Locus_id"), total=total):
        seqid = cds["seqid"].unique()[0]
        repeat = rm[rm["seqid"] == seqid]
        extra_bases = get_extra_bases(system.model)
        size = window_size[1] + extra_bases
        start = max(0, cds["start"].min() - size)
        end = min(cds["end"].max() + size, len(seqs[seqid]))
        target_seq = seqs[seqid][start:end].upper()
        spacers = system.model.find_spacers_on(target_seq.seq)
        if spacers.empty:
            continue
        spacers["seqid"] = seqid
        spacers["locus_id"] = locus_id
        spacers[["start", "end"]] += start
        spacers["ID"] = (
            seqid
            + ":"
            + (spacers["start"] + 1).astype(str)
            + ".."
            + spacers["end"].astype(str)
            + " ("
            + spacers["strand"]
            + "strand)"
        )
        spacer = spacers["spacer"]
        spacers["gc_fraction"] = spacer.apply(gc_fraction)
        spacers = spacers[spacers["gc_fraction"] >= 0.2]
        if spacers.empty:
            continue
        spacers = spacers[spacers["gc_fraction"] <= 0.8]
        if spacers.empty:
            continue
        spacers = spacers.loc[~spacer.str.contains("TTTT")]
        if spacers.empty:
            continue
        for e in restriction_enzymes:
            spacers[e] = spacer.str.contains(RESTRICTION_ENZYMES[e]) | spacer.str.contains(
                reverse_complement(RESTRICTION_ENZYMES[e])
            )
        spacers["in_repeat"] = spacers.apply(lambda row: ((row["start"] >= repeat["start"]) & (row["end"] <= repeat["end"])).any(), axis=1)
        spacers["nuclease"] = system.name
        if blocks_dir is not None:
            spacers.to_parquet(blocks_dir / f"{locus_id}_spacers.parquet", index=False)
        result.append(spacers)
        pairs = get_pairs(spacers, window_size, system.model)
        if pairs.empty:
            continue
        pairs["nuclease"] = system.name
        pairs["overlap_with_all_CDS"] = pairs.apply(
            lambda row: ((cds["start"] <= row["end"]) & (cds["end"] >= row["start"])).all(),
            axis=1,
        )
        pairs["score"] = pairs.apply(
            partial(pair_score, cds=cds, dist=abs(system.model.cut_sites[1])),
            axis=1,
        )
        if blocks_dir is not None:
            pairs.to_parquet(blocks_dir / f"{locus_id}_pairs.parquet", index=False)
        result.append(pairs)
    if blocks_dir is None:
        return BioDataFrame(pd.concat(result))
    else:
        return blocks_dir
