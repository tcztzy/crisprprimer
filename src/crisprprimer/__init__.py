"""Deterministic CRISPR primer and guide design.

Authors: Xiangchao Gan <gan@njau.edu.cn> & Ziya Tang <tang@stu.njau.edu.cn>
License: MITNC-1.0 (SPDX: LicenseRef-MITNC-1.0)
"""

import json
import logging
import os
import re
from collections.abc import Sequence
from functools import partial
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import BinaryIO, Literal, cast

import fsspec
import pandas as pd
from Bio.Seq import reverse_complement
from Bio.SeqRecord import SeqRecord
from Bio.SeqUtils import gc_fraction, nt_search

from ._compat import (
    BioDataFrame,
    copy_stream,
    preprocessing,
    read_fasta,
    run_software,
)
from ._gff import read_gff3
from .id_converter import guess_id_system
from .nuclease import AsCas12, Nuclease, Nucleases, SpCas9
from .score import cfd_score, pair_score

logger = logging.getLogger("crisprprimer")

BASE_PATH = Path(__file__).parent
RESTRICTION_ENZYMES = json.loads((BASE_PATH / "restriction_enzymes.json").read_text())
GENE_FAMILIES = {
    "EL5": {
        "Os02g0559800",
        "Os02g0560200",
        "Os02g0560600",
        "Os02g0561000",
        "Os02g0561400",
        "Os02g0561800",
        "LOC_Os02g35329",
        "LOC_Os02g35365",
        "LOC_Os02g35347",
    },
}
_BLAT_COLUMNS = [  # Same as output from https://genome.ucsc.edu/cgi-bin/hgBlat
    "matches",
    "misMatches",
    "repMatches",
    "nCount",
    "qNumInsert",
    "qBaseInsert",
    "tNumInsert",
    "tBaseInsert",
    "strand",
    "qName",
    "qSize",
    "qStart",
    "qEnd",
    "tName",
    "tSize",
    "tStart",
    "tEnd",
    "blockCount",
    "blockSizes",
    "qStarts",
    "tStarts",
]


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
    """Enumerate the existing opposite-strand pairs within the window.

    Returns:
        Pairs with coordinates and existing calculated annotations.
    """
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
                    "spacer1_seq": spacer1["spacer"],
                    "spacer2_seq": spacer2["spacer"],
                    "spacer1_with_linker": "gcggtctcaggcg"
                    + spacer1["spacer"]
                    + "gttttagagctagaaatagcaag",
                    "spacer2_with_linker": "ttggtctctaaac"
                    + reverse_complement(spacer2["spacer"])
                    + "cacacaagcgacagc",
                    "window_size": ws,
                }
            )
    pairs = BioDataFrame(records)
    pairs["seqid"] = spacers["seqid"].iloc[0]
    return pairs


def get_extra_bases(nuclease: Nuclease) -> int:
    """Compute the original search margin outside the target CDS.

    Returns:
        Number of additional bases.
    """
    if nuclease.pam_side == "3prime":
        return 2 * (abs(min(nuclease.cut_sites)) + len(nuclease.pam)) + 3
    else:
        return 2 * max(nuclease.cut_sites) + 3


def _exclude_gc(spacers: BioDataFrame) -> BioDataFrame:
    _gc_fraction = spacers["spacer"].apply(gc_fraction)
    return cast(BioDataFrame, spacers[(_gc_fraction >= 0.2) & (_gc_fraction <= 0.8)])


def _exclude_polyT(
    spacers: BioDataFrame,
) -> BioDataFrame:
    return cast(BioDataFrame, spacers[~spacers["spacer"].str.contains("TTTT")])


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
        spacers = cast(
            BioDataFrame,
            spacers[
                (
                    (~spacer_with_flanking.str.contains(enzyme_seq).astype(bool))
                    & (~spacer_with_flanking.str.contains(rc_enzyme_seq).astype(bool))
                )
            ],
        )
    return spacers


def _blat(
    ref: str,
    seq: str,
    cache_dir: Path | None = None,
) -> pd.DataFrame:
    """Run the existing BLAT comparison through BioV's native software executor.

    Returns:
        Native PSL columns, optionally reused from the caller's reference cache.

    Raises:
        ValueError: If native execution points at a different host.
    """
    cached = pd.DataFrame(columns=_BLAT_COLUMNS)
    if cache_dir is not None:
        cache_dir.mkdir(parents=True, exist_ok=True)
        subdir = cache_dir / f"5-mer={seq[:5]}"
        if subdir.exists():
            cached = pd.read_parquet(subdir)
            if seq in cached["qName"].to_numpy():
                return cast(pd.DataFrame, cached[cached["qName"] == seq].copy())
    with TemporaryDirectory(prefix="crisprprimer-blat-") as directory:
        work = Path(directory)
        query = work / "query.fa"
        query.write_text(f">{seq}\n{seq}\n")
        output = work / "hits.psl"
        reference = ref
        if "://" in ref or ref.endswith(".gz"):
            reference = str(work / "reference.fa")
            source, options = preprocessing(ref)
            with (
                fsspec.open(source, "rb", compression="infer", **options) as reader,
                Path(reference).open("wb") as writer,
            ):
                copy_stream(cast(BinaryIO, reader), writer)
        run_software(
            "blat",
            (
                "-noHead",
                "-minMatch=0",
                "-minScore=18",
                "-stepSize=5",
                "-fine",
                reference,
                str(query),
                str(output),
            ),
            cwd=Path.cwd(),
        ).check_returncode()
        result = pd.read_table(output, names=_BLAT_COLUMNS)
    if cache_dir is not None and not result.empty:
        combined = pd.concat([cached, result], ignore_index=True)
        combined["5-mer"] = seq[:5]
        combined.to_parquet(
            cache_dir,
            partition_cols=["5-mer"],
            existing_data_behavior="delete_matching",
        )
    return result


def _search_spacer(
    ref: str,
    seqs: dict[str, SeqRecord],
    query: str,
    cache_dir: Path | None,
    nuclease: Nuclease,
) -> pd.DataFrame:
    # Round 8 rice uses exact Cas12a matches. Preserve BLAT for other
    # searches, including Cas9 mismatch scoring and its existing cache.
    if nuclease is not AsCas12 or os.environ.get("CRISPRPRIMER_RICE_EXACT") != "1":
        return _blat(ref, query, cache_dir=cache_dir)

    forward = query.upper()
    if len(forward) != nuclease.spacer_length or set(forward) - set("ACGT"):
        raise ValueError("Rice Cas12a exact search requires a full, unambiguous spacer")
    reverse = reverse_complement(forward)
    size = len(forward)
    hits = []
    for name, record in seqs.items():
        if record.seq is None:
            raise ValueError(f"Reference record {name} has no sequence")
        sequence = record.seq.upper()
        for strand, pattern in (("+", forward), ("-", reverse)):
            start = sequence.find(pattern)
            while start != -1:
                end = start + size
                # Match the PSL column contract, including 0-based half-open
                # target coordinates. Do not reuse or overwrite BLAT caches.
                hits.append(
                    (
                        size,
                        0,
                        0,
                        0,
                        0,
                        0,
                        0,
                        0,
                        strand,
                        query,
                        size,
                        0,
                        size,
                        name,
                        len(sequence),
                        start,
                        end,
                        1,
                        f"{size},",
                        "0,",
                        f"{start},",
                    )
                )
                start = sequence.find(pattern, start + 1)
    return pd.DataFrame(hits, columns=_BLAT_COLUMNS)


def get_pam(row: pd.Series, seqs: dict[str, SeqRecord], nuclease: Nuclease = SpCas9) -> str:
    """Extract the PAM beside a native PSL alignment.

    Returns:
        Uppercase oriented PAM sequence.

    Raises:
        ValueError: If the referenced record has no sequence.
    """
    tName = cast(str, row["tName"])
    tStart = row["tStart"]
    tEnd = row["tEnd"]
    strand = row["strand"]
    sequence = seqs[tName].seq
    if sequence is None:
        raise ValueError(f"Reference record {tName} has no sequence")
    if nuclease.pam_side == "3prime":
        if strand == "+":
            return str(
                sequence[
                    tEnd + nuclease.spacer_range[1] : tEnd
                    + nuclease.spacer_range[1]
                    + len(nuclease.pam)
                ]
            ).upper()
        else:
            return str(
                sequence[
                    tStart - nuclease.spacer_range[1] - len(nuclease.pam) : tStart
                    - nuclease.spacer_range[1]
                ].reverse_complement()
            ).upper()
    else:
        if strand == "+":
            return str(
                sequence[
                    tStart - nuclease.spacer_range[0] : tStart
                    - nuclease.spacer_range[0]
                    + len(nuclease.pam)
                ]
            ).upper()
        else:
            return str(
                sequence[
                    tEnd + nuclease.spacer_range[0] - len(nuclease.pam) : tEnd
                    + nuclease.spacer_range[0]
                ].reverse_complement()
            ).upper()


def get_protospacer(row: pd.Series, seqs: dict[str, SeqRecord]) -> str:
    """Extract the existing aligned protospacer context.

    Returns:
        Uppercase oriented protospacer sequence.

    Raises:
        ValueError: If the referenced record has no sequence.
    """
    tName = cast(str, row["tName"])
    sequence = seqs[tName].seq
    if sequence is None:
        raise ValueError(f"Reference record {tName} has no sequence")
    strand = row["strand"]
    if row["blockCount"] == 2:
        blockSizes = [int(size) for size in cast(str, row["blockSizes"]).split(",")[:-1]]
        qStarts = [int(start) for start in cast(str, row["qStarts"]).split(",")[:-1]]
        tStarts = [int(start) for start in cast(str, row["tStarts"]).split(",")[:-1]]
        # get biggest block's qStart & tStart
        if blockSizes[0] > blockSizes[1]:
            qStart = qStarts[0]
            qEnd = qStart + blockSizes[0]
            tStart = tStarts[0]
            tEnd = tStart + blockSizes[0]
        else:
            qStart = qStarts[1]
            qEnd = qStarts[1] + blockSizes[1]
            tStart = tStarts[1]
            tEnd = tStart + blockSizes[1]
    else:
        tStart = row["tStart"]
        tEnd = row["tEnd"]

        qStart = row["qStart"]
        qEnd = row["qEnd"]
    if strand == "+":
        return str(sequence[tStart - qStart : tEnd - qEnd + 20]).upper()
    else:
        return str(sequence[tStart - qStart : tEnd - qEnd + 20].reverse_complement()).upper()


def _has_valid_pam(row: pd.Series, seqs: dict[str, SeqRecord], nuclease: Nuclease) -> bool:
    pam = get_pam(row, seqs, nuclease)
    if len(pam) != len(nuclease.pam) or set(pam) - set("ACGT"):
        return False
    _, *pos = nt_search(pam, str(nuclease.pam))
    return len(pos) == 1 and pos[0] == 0


def _cut_interval(row: pd.Series, nuclease: Nuclease) -> tuple[int, int]:
    if nuclease.pam_side == "5prime":
        if row["strand"] == "+":
            pam_start = int(row["start"]) - nuclease.spacer_range[0]
            return pam_start + min(nuclease.cut_sites), pam_start + max(nuclease.cut_sites)
        pam_5prime = int(row["end"]) + nuclease.spacer_range[0]
        return pam_5prime - max(nuclease.cut_sites), pam_5prime - min(nuclease.cut_sites)
    if row["strand"] == "+":
        pam_start = int(row["end"]) - nuclease.spacer_range[1]
        return pam_start + min(nuclease.cut_sites), pam_start + max(nuclease.cut_sites)
    pam_3prime = int(row["start"]) + nuclease.spacer_range[1]
    return pam_3prime - max(nuclease.cut_sites), pam_3prime - min(nuclease.cut_sites)


def _filter_cut_sites_in_cds(
    spacers: BioDataFrame, cds: pd.DataFrame, nuclease: Nuclease
) -> BioDataFrame:
    def in_cds(row: pd.Series) -> bool:
        cut_start, cut_end = _cut_interval(row, nuclease)
        if cut_start == cut_end:
            return bool(((cds["start"] <= cut_start) & (cds["end"] > cut_start)).any())
        return bool(((cds["start"] <= cut_start) & (cds["end"] >= cut_end)).any())

    return cast(BioDataFrame, spacers[spacers.apply(in_cds, axis=1)])


def _write_parquet_atomic(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = path.with_name(f".{path.name}.tmp")
    df.to_parquet(tmp_path)
    os.replace(tmp_path, path)


def _remove_stale_outputs(blocks_dir: Path, region: str) -> None:
    for kind in ("spacers", "pairs"):
        for path in (blocks_dir / kind).glob(f"seqid=*/{region}.parquet"):
            path.unlink(missing_ok=True)


def _write_empty_outputs(
    blocks_dir: Path | None,
    seqid: str,
    region: str,
    system: Nucleases,
    *,
    write_spacers: bool = True,
) -> None:
    if blocks_dir is None:
        return
    if write_spacers:
        _remove_stale_outputs(blocks_dir, region)
        empty_spacers = pd.DataFrame(
            {
                "start": pd.Series(dtype="int64"),
                "end": pd.Series(dtype="int64"),
                "pam": pd.Series(dtype="str"),
                "strand": pd.Series(dtype="str"),
                "spacer": pd.Series(dtype="str"),
                "nuclease": pd.Series(dtype="str"),
                "seqid": pd.Series(dtype="str"),
                "locus_id": pd.Series(dtype="str"),
                "ID": pd.Series(dtype="str"),
            }
        )
        _write_parquet_atomic(
            empty_spacers, blocks_dir / "spacers" / f"seqid={seqid}" / f"{region}.parquet"
        )
    if system.name == "SpCas9":
        empty_pairs = pd.DataFrame(
            {
                "start": pd.Series(dtype="int64"),
                "end": pd.Series(dtype="int64"),
                "spacer1": pd.Series(dtype="str"),
                "spacer2": pd.Series(dtype="str"),
                "spacer1_seq": pd.Series(dtype="str"),
                "spacer2_seq": pd.Series(dtype="str"),
                "spacer1_with_linker": pd.Series(dtype="str"),
                "spacer2_with_linker": pd.Series(dtype="str"),
                "window_size": pd.Series(dtype="int64"),
                "seqid": pd.Series(dtype="str"),
                "locus_id": pd.Series(dtype="str"),
                "nuclease": pd.Series(dtype="str"),
                "overlap_with_all_CDS": pd.Series(dtype="bool"),
                "score": pd.Series(dtype="float64"),
            }
        )
        _write_parquet_atomic(
            empty_pairs, blocks_dir / "pairs" / f"seqid={seqid}" / f"{region}.parquet"
        )


def _off_target(
    ref: str,
    seqs: dict[str, SeqRecord],
    gff: BioDataFrame,
    locus_id: str,
    query: str,
    blat_cache_dir: Path | None = None,
    nuclease: Nuclease = SpCas9,
    target_locus: tuple[str, int, int, str] | None = None,
    exempt_gene_families: bool = False,
):
    family_genes_df: pd.DataFrame | None = None
    if exempt_gene_families:
        for genes in GENE_FAMILIES.values():
            if locus_id in genes:
                family_genes_df = gff[gff["ID"].isin(list(genes))]
                break

    conditions: list[str] = ["blockCount <= 2"]
    if target_locus is not None:
        t_seqid, t_start, t_end, t_strand = target_locus
        conditions.append(
            f"(tName != '{t_seqid}' or tStart != {t_start} or tEnd != {t_end} or strand != '{t_strand}')"
        )
    elif family_genes_df is None:
        genes_df = gff.query("ID == @locus_id").copy()
        conditions.extend(
            f"(tName != '{gene['seqid']}' or tStart >= {gene['end']} or tEnd <= {gene['start']})"
            for _, gene in genes_df.iterrows()
        )

    if family_genes_df is not None:
        conditions.extend(
            f"(tName != '{gene['seqid']}' or tStart >= {gene['end']} or tEnd <= {gene['start']})"
            for _, gene in family_genes_df.iterrows()
        )

    qs = " and ".join(conditions)
    spacer_hits = _search_spacer(ref, seqs, query, blat_cache_dir, nuclease)
    candidates = spacer_hits.query(qs).copy()
    if len(candidates) == 0:
        return False
    candidates["pam"] = candidates.apply(partial(get_pam, seqs=seqs, nuclease=nuclease), axis=1)
    candidates["protospacer"] = candidates.apply(partial(get_protospacer, seqs=seqs), axis=1)
    candidates = candidates[
        ~candidates["protospacer"].str.contains("N") & ~candidates["pam"].str.contains("N")
    ]
    if candidates.empty:
        return False
    if str(nuclease.pam) == "NGG":
        candidates["score"] = candidates.apply(
            lambda row: cfd_score(row["qName"], row["protospacer"], row["pam"][1:]),
            axis=1,
        )
        return (candidates["score"] > 0.2).any()
    exact_hits = candidates.query(f"matches == {nuclease.spacer_length} and blockCount == 1")
    if exact_hits.empty:
        return False
    valid_hits = exact_hits[
        exact_hits.apply(partial(_has_valid_pam, seqs=seqs, nuclease=nuclease), axis=1)
    ]
    return len(valid_hits.drop_duplicates(subset=["tName", "tStart", "tEnd", "strand"])) > 0


def _exclude_off_targets(
    spacers: BioDataFrame,
    ref: str,
    seqs: dict[str, SeqRecord],
    gff: BioDataFrame,
    blat_cache_dir: Path | None = None,
    nuclease: Nuclease = SpCas9,
    exempt_gene_families: bool = False,
) -> BioDataFrame:
    return cast(
        BioDataFrame,
        spacers[
            ~spacers.apply(
                lambda row: _off_target(
                    ref,
                    seqs,
                    gff,
                    row["locus_id"],
                    row["spacer"],
                    blat_cache_dir,
                    nuclease,
                    target_locus=(
                        row["seqid"],
                        int(row["start"]),
                        int(row["end"]),
                        row["strand"],
                    ),
                    exempt_gene_families=exempt_gene_families,
                ),
                axis=1,
            )
        ],
    )


def _on_target(
    ind: str,
    ind_seqs: dict[str, SeqRecord],
    query: str,
    ind_blat_cache_dir: Path | None = None,
    nuclease: Nuclease = SpCas9,
):
    result = _search_spacer(ind, ind_seqs, query, ind_blat_cache_dir, nuclease).query(
        f"matches == {nuclease.spacer_length} and blockCount == 1"
    )
    if result.empty:
        return False
    valid_hits = result[
        result.apply(partial(_has_valid_pam, seqs=ind_seqs, nuclease=nuclease), axis=1)
    ]
    return len(valid_hits.drop_duplicates(subset=["tName", "tStart", "tEnd", "strand"])) == 1


def _on_target_in_ind(
    ind: str,
    ind_seqs: dict[str, SeqRecord],
    spacers: BioDataFrame,
    ind_blat_cache_dir: Path | None = None,
    nuclease: Nuclease = SpCas9,
) -> BioDataFrame:
    return cast(
        BioDataFrame,
        spacers[
            spacers.apply(
                lambda row: _on_target(ind, ind_seqs, row["spacer"], ind_blat_cache_dir, nuclease),
                axis=1,
            )
        ],
    )


def _crispr_for_one_region(
    region: str,
    annotation: BioDataFrame,
    system: Nucleases,
    window_size: tuple[int, int],
    seqs: dict[str, SeqRecord],
    ref: str,
    restriction_enzymes: Sequence[str],
    flanking: tuple[tuple[str, str], tuple[str, str]],
    strand: Literal["+", "-"] = "+",
    blocks_dir: Path | None = None,
    ind: str | None = None,
    ind_seqs: dict[str, SeqRecord] | None = None,
    ref_blat_cache_dir: Path | None = None,
    ind_blat_cache_dir: Path | None = None,
    processing: Literal["pre", "post"] = "pre",
    exempt_gene_families: bool = False,
):
    if system != Nucleases.SpCas9 and processing == "post":
        raise ValueError("processing='post' is only supported for SpCas9 paired design")
    parsed = _parse_region(region)
    if parsed is not None:
        seqid, start, end = parsed
        cds = annotation.query(
            "type == 'CDS' and seqid == @seqid and start >= @start and end <= @end"
        )
    else:
        id_system = guess_id_system(region)
        if id_system is None:
            raise ValueError(f"Your input id {region} is not RAP id or MSU id.")
        if id_system != "MSU":
            raise ValueError(
                "Use an MSU identifier or genomic region; RAP annotation lookup is not implemented"
            )
        cds = annotation.query("type == 'CDS' and ID.str.startswith(@region)")
    if len(cds) == 0:
        logger.warning(f"Your input id {region} could not find any CDS.")
        if blocks_dir is not None:
            if parsed is not None:
                _write_empty_outputs(blocks_dir, parsed[0], region, system)
            else:
                _remove_stale_outputs(blocks_dir, region)
        return
    seqid = cast(str, cds["seqid"].iloc[0])
    extra_bases = get_extra_bases(system.model)
    size = window_size[1] + extra_bases
    start = max(0, cds["start"].min() - size)
    end = min(cds["end"].max() + size, len(seqs[seqid]))
    sequence = seqs[seqid].seq
    if sequence is None:
        raise ValueError(f"Reference record {seqid} has no sequence")
    spacers = system.model.find_spacers_on(sequence[start:end].upper())
    if spacers.empty:
        _write_empty_outputs(blocks_dir, seqid, region, system)
        return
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
    if system.name != "SpCas9":
        spacers = _filter_cut_sites_in_cds(spacers, cds, system.model)
        if spacers.empty:
            _write_empty_outputs(blocks_dir, seqid, region, system)
            return
    spacers = _exclude_gc(spacers)
    if spacers.empty:
        _write_empty_outputs(blocks_dir, seqid, region, system)
        return
    spacers = _exclude_polyT(spacers)
    if spacers.empty:
        _write_empty_outputs(blocks_dir, seqid, region, system)
        return
    spacers = _exclude_restriction_enzymes(spacers, restriction_enzymes, flanking, strand)
    if spacers.empty:
        _write_empty_outputs(blocks_dir, seqid, region, system)
        return
    if processing == "pre":
        spacers = _exclude_off_targets(
            spacers,
            ref,
            seqs,
            annotation,
            ref_blat_cache_dir,
            system.model,
            exempt_gene_families=exempt_gene_families,
        )
        if spacers.empty:
            _write_empty_outputs(blocks_dir, seqid, region, system)
            return
        if ind_seqs is not None and ind is not None:
            spacers = _on_target_in_ind(ind, ind_seqs, spacers, ind_blat_cache_dir, system.model)
            if spacers.empty:
                _write_empty_outputs(blocks_dir, seqid, region, system)
                return
    if blocks_dir is not None:
        _remove_stale_outputs(blocks_dir, region)
        _write_parquet_atomic(
            spacers, blocks_dir / "spacers" / f"seqid={seqid}" / f"{region}.parquet"
        )
    if system.name != "SpCas9":
        return
    pairs = get_pairs(spacers, window_size, system.model)
    if pairs.empty:
        _write_empty_outputs(blocks_dir, seqid, region, system, write_spacers=False)
        return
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
    if processing == "post":
        for i, row in pairs.iterrows():
            if not _off_target(
                ref,
                seqs,
                annotation,
                cast(str, row["locus_id"]),
                cast(str, row["spacer1_seq"]),
                ref_blat_cache_dir,
                exempt_gene_families=exempt_gene_families,
            ) and not _off_target(
                ref,
                seqs,
                annotation,
                cast(str, row["locus_id"]),
                cast(str, row["spacer2_seq"]),
                ref_blat_cache_dir,
                exempt_gene_families=exempt_gene_families,
            ):
                if ind_seqs is not None and ind is not None:
                    if _on_target(
                        ind, ind_seqs, cast(str, row["spacer1_seq"]), ind_blat_cache_dir
                    ) and _on_target(
                        ind, ind_seqs, cast(str, row["spacer2_seq"]), ind_blat_cache_dir
                    ):
                        pairs = pairs.iloc[[i]]
                        break
                else:
                    pairs = pairs.iloc[[i]]
                    break
        else:
            _write_empty_outputs(blocks_dir, seqid, region, system, write_spacers=False)
            return
    if blocks_dir is not None:
        _write_parquet_atomic(pairs, blocks_dir / "pairs" / f"seqid={seqid}" / f"{region}.parquet")


def crisprprimer(
    ref: Literal[
        "https://rapdb.dna.affrc.go.jp/download/archive/irgsp1/IRGSP-1.0_genome.fasta.gz",
        "https://rice.uga.edu/osa1r7_download/osa1_r7.asm.fa.gz",
        "https://rice.uga.edu/osa1r7_download/osa1_r7.asm.chrs.fa.gz",
    ] = "https://rice.uga.edu/osa1r7_download/osa1_r7.asm.chrs.fa.gz",
    gff: Literal[
        "https://rice.uga.edu/osa1r7_download/osa1_r7.all_models.gff3.gz",
        (
            "tar://IRGSP-1.0_representative/transcripts.gff::"
            "https://rapdb.dna.affrc.go.jp/download/archive/irgsp1/"
            "IRGSP-1.0_representative_2025-03-19.tar.gz"
        ),
    ] = "https://rice.uga.edu/osa1r7_download/osa1_r7.all_models.gff3.gz",
    regions: list[str] | None = None,
    window_size: tuple[int, int] = (37, 70),
    system: Nucleases = Nucleases.SpCas9,
    flanking: tuple[tuple[str, str], tuple[str, str]] = (
        ("GGCG", "GTTT"),
        ("TGTG", "GTTT"),
    ),
    restriction_enzymes: Sequence[str] = (
        "BbsI",
        "BsaI",
    ),
    blocks_dir: Path | None = None,
    strand: Literal["+", "-"] = "+",
    ind: str | None = None,
    ref_blat_cache_dir: Path | None = None,
    ind_blat_cache_dir: Path | None = None,
    processing: Literal["pre", "post"] = "pre",
    exempt_gene_families: bool = False,
):
    """Design CRISPR primers.

    Parameters
    ----------
    ref : str
        The reference genome file.
    gff : str
        The GFF file.
    regions : list[str] | None, optional
        The region to search for CRISPR primers, Locus_id (in GFF's attributes) is also accepted. If None provided, all gene in GFF will process.
        Format: "chr02:21250083..21251343" or "LOC_Os02g35329". RAP annotation lookup is not implemented.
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
    ind : str | None, optional
        The individual genome sequence to search for CRISPR primers. Default: None.
    ref_blat_cache_dir : Path | None, optional
        The directory to store the BLAT results for reference genome. If None, the results will not be stored.
    ind_blat_cache_dir : Path | None, optional
        The directory to store the BLAT results for cultivar. If None, the results will not be stored.
    processing : Literal["pre", "post"], optional
        Whether to process the spacers before or after pairing, post-processing would be much faster but would not filter out all off-targets. Only supported for SpCas9. Default: "pre".
    exempt_gene_families : bool, optional
        If True, ignore off-target hits within other members of the same configured gene family (e.g. EL5). Default: False (strict genome-wide uniqueness).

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
    if system != Nucleases.SpCas9 and processing == "post":
        raise ValueError("processing='post' is only supported for SpCas9 paired design")
    seqs: dict[str, SeqRecord] = read_fasta(ref)

    # build a map from transcript id to locus id
    annotation = read_gff3(gff)
    if regions is None:
        regions = cast(
            list[str],
            annotation.query("type == 'gene' and seqid in @seqs")["ID"].to_list(),
        )
    ind_seqs = read_fasta(ind) if ind is not None else None
    for region in regions:
        _crispr_for_one_region(
            region,
            annotation,
            system,
            window_size,
            seqs,
            ref,
            restriction_enzymes,
            flanking,
            strand,
            blocks_dir,
            ind,
            ind_seqs,
            ref_blat_cache_dir,
            ind_blat_cache_dir,
            processing=processing,
            exempt_gene_families=exempt_gene_families,
        )
