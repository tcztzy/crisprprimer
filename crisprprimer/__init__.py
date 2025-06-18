"""
Authors: Xiangchao Gan <gan@njau.edu.cn> & Ziya Tang <tang@stu.njau.edu.cn>
License: MIT
"""

import json
import logging
import os
import re
from functools import partial
from itertools import product
from pathlib import Path
from typing import Literal, Sequence

import fsspec.config
import pandas as pd
import tqdm
from Bio.Seq import reverse_complement
from Bio.SeqRecord import SeqRecord
from Bio.SeqUtils import gc_fraction
from biov import BioDataFrame, read_fasta, read_gff3

from .id_converter import guess_id_system
from .nuclease import Nuclease, Nucleases
from .score import pair_score

appname = __package__ or "crisprprimer"

logger = logging.getLogger("crisprprimer")

if (crisprprimer_home := os.getenv("CRISPRPRIMER_HOME")) is not None:
    cache_storage = crisprprimer_home
elif (xdg_cache_home := os.getenv("XDG_CACHE_HOME")) is not None:
    cache_storage = os.path.join(xdg_cache_home, appname)
else:
    from platformdirs import PlatformDirs

    cache_storage = PlatformDirs(appname=appname).user_cache_dir

fsspec.config.conf["filecache"] = {
    "cache_storage": cache_storage,
    "expire_time": float("inf"),
}
BASE_PATH = Path(__file__).parent
RESTRICTION_ENZYMES = json.loads((BASE_PATH / "restriction_enzymes.json").read_text())


def _parse_region(reg: str) -> tuple[str, int, int] | None:
    m = re.match(r"(\w+):(\d+)(?:-|\.\.)(\d+)", reg)
    if m:
        chrom, start, end = m.groups()
        return chrom, int(start) - 1, int(end)
    return None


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


def _exclude_gc(spacers: BioDataFrame) -> BioDataFrame:
    _gc_fraction = spacers["spacer"].apply(gc_fraction)
    return spacers[(_gc_fraction >= 0.2) & (_gc_fraction <= 0.8)]


def _exclude_polyT(
    spacers: BioDataFrame,
) -> BioDataFrame:
    return spacers[~spacers["spacer"].str.contains("TTTT")]


def _exclude_restriction_enzymes(
    spacers: BioDataFrame,
    restriction_enzymes: Sequence[str],
    flanking: tuple[tuple[str, str], tuple[str, str]],
    strand: Literal["+", "-"] = "+",
) -> BioDataFrame:
    for enzyme in restriction_enzymes:
        flanking5 = spacers["strand"].apply(lambda x: flanking[int(x == strand)][0])
        flanking3 = spacers["strand"].apply(lambda x: flanking[int(x == strand)][1])
        spacer_with_flanking = flanking5 + spacers["spacer"] + flanking3
        enzyme_seq = RESTRICTION_ENZYMES[enzyme]
        rc_enzyme_seq = reverse_complement(enzyme_seq)
        spacers = spacers[
            (
                (~spacer_with_flanking.str.contains(enzyme_seq).astype(bool))
                & (~spacer_with_flanking.str.contains(rc_enzyme_seq).astype(bool))
            )
        ]
    return spacers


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
    regions: list[str] | None = None,
    window_size: tuple[int, int] = (37, 70),
    system: Nucleases = Nucleases.SpCas9,
    flanking: tuple[tuple[str, str], tuple[str, str]] = (("GGCG", "GTTT"), ("TGTG", "GTTT")),
    restriction_enzymes: Sequence[str] = (
        "BbsI",
        "BsaI",
    ),
    blocks_dir: Path | None = None,
    strand: Literal["+", "-"] = "+",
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
    flanking : Sequence[tuple[str, str]], optional
        The flanking sequences, each tuple is a pair of flanking sequences. Default: (("GGCG", "GTTT"), ("TGTG", "GTTT")). It makes pairs of spacer different among strands.
    restriction_enzymes : Sequence[str], optional
        The restriction enzymes to exclude. Default: ("BbsI", "BsaI").
    blocks_dir : Path | None, optional
        The directory to store the intermediate results. If None, the results will not be stored.
    strand : Literal["+", "-"], optional
        The strand to search for CRISPR primers. Default: "+".

    Returns
    -------
    BioDataFrame | Path
        The spacers and pairs. If `blocks_dir` is provided, return the path to the directory.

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
    seqs: dict[str, SeqRecord] = read_fasta(ref)

    # build a map from transcript id to locus id
    annotation = read_gff3("https://rice.uga.edu/osa1r7_download/osa1_r7.all_models.gff3.gz")
    irgsp_anno = read_gff3(
        "tar://IRGSP-1.0_representative/transcripts.gff::"
        "https://rapdb.dna.affrc.go.jp/download/archive/irgsp1/"
        "IRGSP-1.0_representative_2025-03-19.tar.gz"
    )
    if regions is None:
        regions = annotation.query("type == 'gene' and seqid in @seqs")["ID"].to_list()
    spacer_dfs = []
    pair_dfs = []
    for region in tqdm.tqdm(regions):
        parsed = _parse_region(region)
        if parsed is not None:
            seqid, start, end = parsed
            cds = annotation.query("type == 'CDS' and seqid == @seqid and start >= @start and end <= @end")
        else:
            id_system = guess_id_system(region)
            if id_system is None:
                raise ValueError(f"Your input id {region} is not RAP id or MSU id.")
            if id_system == "MSU":
                cds = annotation.query("type == 'CDS' and ID.str.startswith(@region)")
                seqid = cds["seqid"].unique()[0]
            else:
                cds = irgsp_anno.query("type == 'CDS' and Parent.str.startswith(@region.replace('g', 't'))")
                seqid = f"Chr{int(region[2:4])}"
        if len(cds) == 0:
            logger.warning(f"Your input id {region} could not find any CDS.")
            continue
        extra_bases = get_extra_bases(system.model)
        size = window_size[1] + extra_bases
        start = max(0, cds["start"].min() - size)
        end = min(cds["end"].max() + size, len(seqs[seqid]))
        target_seq = seqs[seqid][start:end].upper()
        spacers = system.model.find_spacers_on(target_seq.seq)
        if spacers.empty:
            continue
        spacers["nuclease"] = system.name
        spacers["seqid"] = seqid
        spacers["locus_id"] = region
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
        spacers = _exclude_gc(spacers)
        if spacers.empty:
            continue
        spacers = _exclude_polyT(spacers)
        if spacers.empty:
            continue
        spacers = _exclude_restriction_enzymes(spacers, restriction_enzymes, flanking, strand)
        if blocks_dir is not None:
            d = blocks_dir / "spacers" / f"seqid={seqid}"
            d.mkdir(parents=True, exist_ok=True)
            spacers.to_parquet(d / f"{region}.parquet")
        spacer_dfs.append(spacers)
        if system.name != "SpCas9":
            continue
        pairs = get_pairs(spacers, window_size, system.model)
        if pairs.empty:
            continue
        pairs["locus_id"] = region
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
            d = blocks_dir / "pairs" / f"seqid={seqid}"
            d.mkdir(parents=True, exist_ok=True)
            pairs.to_parquet(d / f"{region}.parquet")
        pair_dfs.append(pairs)
    if blocks_dir is None:
        return BioDataFrame(pd.concat(spacer_dfs)), BioDataFrame(pd.concat(pair_dfs))
    else:
        return blocks_dir / "spacers", blocks_dir / "pairs"
