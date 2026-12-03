"""Regression coverage for migrated sequence and annotation boundaries."""

from pathlib import Path

import pandas as pd
import pytest
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

import crisprprimer
from crisprprimer import id_converter
from crisprprimer._compat import BioDataFrame
from crisprprimer.nuclease import AsCas12, Nuclease, Nucleases, SpCas9


@pytest.mark.parametrize(
    "sequence,start,end,strand,nuclease,expected",
    [
        ("TT" + "ACGT" * 5 + "AGG", 2, 22, "+", SpCas9, "AGG"),
        ("CCT" + "ACGT" * 5, 3, 23, "-", SpCas9, "AGG"),
        ("TTTA" + "ACGT" * 5, 4, 24, "+", AsCas12, "TTTA"),
        ("ACGT" * 5 + "TAAA", 0, 20, "-", AsCas12, "TTTA"),
    ],
)
def test_native_alignment_pam_orientation(
    sequence: str, start: int, end: int, strand: str, nuclease: Nuclease, expected: str
) -> None:
    """Retain both PAM orientations for existing nuclease presets."""
    row = pd.Series({"tName": "ref", "tStart": start, "tEnd": end, "strand": strand})
    assert crisprprimer.get_pam(row, {"ref": SeqRecord(Seq(sequence))}, nuclease) == expected


@pytest.mark.parametrize("strand,expected", [("+", "AGTC" * 5), ("-", "GACT" * 5)])
def test_native_protospacer_orientation(strand: str, expected: str) -> None:
    """Preserve the native PSL context when slicing a sequence record."""
    row = pd.Series(
        {
            "tName": "ref",
            "tStart": 3,
            "tEnd": 23,
            "qStart": 0,
            "qEnd": 20,
            "blockCount": 1,
            "strand": strand,
        }
    )
    records = {"ref": SeqRecord(Seq("CCC" + "AGTC" * 5 + "GGG"))}
    assert crisprprimer.get_protospacer(row, records) == expected


def test_alignment_context_rejects_missing_sequence() -> None:
    """Report missing reference bases instead of consuming a null sequence."""
    row = pd.Series({"tName": "ref", "tStart": 0, "tEnd": 20, "strand": "+"})
    records = {"ref": SeqRecord(None)}
    with pytest.raises(ValueError, match="ref has no sequence"):
        crisprprimer.get_pam(row, records)
    with pytest.raises(ValueError, match="ref has no sequence"):
        crisprprimer.get_protospacer(row, records)


def test_region_lookup_handles_missing_cds_and_unsupported_rap() -> None:
    """Empty MSU results terminate safely and unimplemented RAP lookup is explicit."""
    annotation = BioDataFrame(columns=["type", "ID", "seqid", "start", "end"])
    assert (
        crisprprimer._crispr_for_one_region(
            "LOC_Os01g00001",
            annotation,
            Nucleases.SpCas9,
            (37, 70),
            {},
            "unused.fa",
            (),
            (("", ""), ("", "")),
        )
        is None
    )
    with pytest.raises(ValueError, match="RAP annotation lookup is not implemented"):
        crisprprimer._crispr_for_one_region(
            "Os01g0000100",
            annotation,
            Nucleases.SpCas9,
            (37, 70),
            {},
            "unused.fa",
            (),
            (("", ""), ("", "")),
        )


def test_public_identifier_conversion_retains_mapping(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Public RAP/MSU lookup does not depend on the unpublished NAU table."""
    monkeypatch.setattr(id_converter, "RAP2MSU", {"Os01g0000100": ["LOC_Os01g00001.1"]})
    monkeypatch.setattr(id_converter, "MSU2RAP", {"LOC_Os01g00001.1": "Os01g0000100"})
    monkeypatch.setattr(id_converter, "_mapping_loaded", True)
    assert id_converter.convert("Os01g0000100") == ["LOC_Os01g00001.1"]
    assert id_converter.convert("LOC_Os01g00001") == "Os01g0000100"
    assert not hasattr(id_converter, "NAU2MSU")
    assert not hasattr(id_converter, "MSU2NAU")


def test_unsupported_identifier_rejected_before_download(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Unsupported identifier schemes cannot silently return an empty mapping."""

    def unexpected_download() -> None:
        pytest.fail("Unsupported identifier triggered a mapping download")

    monkeypatch.setattr(id_converter, "_load_mapping", unexpected_download)
    with pytest.raises(ValueError, match="not RAP id or MSU id"):
        id_converter.convert("unsupported-id")


def test_cas12a_off_target_counts_valid_pam_outside_candidate(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Cas12a off-target rejects a single extra valid-PAM hit and ignores invalid PAMs."""
    monkeypatch.setenv("CRISPRPRIMER_RICE_EXACT", "1")
    spacer = "ACGTCGATCGATCGATCGATCGA"  # 23 bp
    gff = BioDataFrame(
        [
            {"type": "gene", "ID": "LOC_Os01g00001", "seqid": "Chr1", "start": 0, "end": 60},
            {"type": "gene", "ID": "LOC_Os02g35329", "seqid": "Chr2", "start": 0, "end": 60},
            {"type": "gene", "ID": "LOC_Os02g35365", "seqid": "Chr2", "start": 100, "end": 160},
        ]
    )

    # 1 hit inside gene + 1 hit outside gene with valid TTTV PAM -> off-target (True)
    seqs_two_valid = {
        "Chr1": SeqRecord(Seq(f"AAAAATTTA{spacer}CCCCC" + "G" * 50 + f"TTTC{spacer}AAAAA"))
    }
    assert (
        crisprprimer._off_target(
            "unused.fa",
            seqs_two_valid,
            gff,
            "LOC_Os01g00001",
            spacer,
            nuclease=AsCas12,
            target_locus=("Chr1", 9, 32, "+"),
        )
        is True
    )
    # Legacy call without target_locus should also catch the extra valid-PAM hit
    assert (
        crisprprimer._off_target(
            "unused.fa",
            seqs_two_valid,
            gff,
            "LOC_Os01g00001",
            spacer,
            nuclease=AsCas12,
        )
        is True
    )

    # 1 hit inside gene + 1 hit outside gene with invalid PAM (TTTT) -> not off-target (False)
    seqs_one_invalid = {
        "Chr1": SeqRecord(Seq(f"AAAAATTTA{spacer}CCCCC" + "G" * 50 + f"TTTT{spacer}AAAAA"))
    }
    assert (
        crisprprimer._off_target(
            "unused.fa",
            seqs_one_invalid,
            gff,
            "LOC_Os01g00001",
            spacer,
            nuclease=AsCas12,
            target_locus=("Chr1", 9, 32, "+"),
        )
        is False
    )

    # Coordinate-region query: unique candidate is not flagged as its own off-target
    seqs_single = {"Chr1": SeqRecord(Seq(f"AAAAATTTA{spacer}CCCCC"))}
    assert (
        crisprprimer._off_target(
            "unused.fa",
            seqs_single,
            gff,
            "Chr1:1..50",
            spacer,
            nuclease=AsCas12,
            target_locus=("Chr1", 9, 32, "+"),
        )
        is False
    )

    # Coordinate-region query: two identical valid-PAM sites in the same region IS off-target
    seqs_dup_in_region = {"Chr1": SeqRecord(Seq(f"AAAAATTTA{spacer}GGGGGTTTG{spacer}CCCCC"))}
    assert (
        crisprprimer._off_target(
            "unused.fa",
            seqs_dup_in_region,
            gff,
            "Chr1:1..100",
            spacer,
            nuclease=AsCas12,
            target_locus=("Chr1", 9, 32, "+"),
        )
        is True
    )

    # Default is strict genome-wide unique even for gene-family members (EL5)
    seqs_family = {"Chr2": SeqRecord(Seq(f"AAAAATTTA{spacer}" + "G" * 70 + f"TTTC{spacer}AAAAA"))}
    assert (
        crisprprimer._off_target(
            "unused.fa",
            seqs_family,
            gff,
            "LOC_Os02g35329",
            spacer,
            nuclease=AsCas12,
            target_locus=("Chr2", 9, 32, "+"),
        )
        is True
    )
    # Explicit opt-in preserves the legacy gene-family exemption
    assert (
        crisprprimer._off_target(
            "unused.fa",
            seqs_family,
            gff,
            "LOC_Os02g35329",
            spacer,
            nuclease=AsCas12,
            target_locus=("Chr2", 9, 32, "+"),
            exempt_gene_families=True,
        )
        is False
    )


def test_on_target_filters_pam_before_counting_unique_loci(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """_on_target counts only distinct loci with valid PAMs."""
    monkeypatch.setenv("CRISPRPRIMER_RICE_EXACT", "1")
    spacer = "ACGTCGATCGATCGATCGATCGA"

    # Two exact spacer hits, only one has a valid TTTV PAM -> True
    ind_one_valid = {
        "Chr1": SeqRecord(Seq(f"AAAAATTTA{spacer}GGGGGCCCC{spacer}AAAAA")),
    }
    assert crisprprimer._on_target("unused.fa", ind_one_valid, spacer, nuclease=AsCas12) is True

    # Two exact spacer hits, both have valid TTTV PAMs -> False
    ind_two_valid = {
        "Chr1": SeqRecord(Seq(f"AAAAATTTA{spacer}GGGGGTTTC{spacer}AAAAA")),
    }
    assert crisprprimer._on_target("unused.fa", ind_two_valid, spacer, nuclease=AsCas12) is False

    # Duplicate alignment rows for the same locus still count as 1 -> True
    ind_single = {"Chr1": SeqRecord(Seq(f"AAAAATTTA{spacer}AAAAA"))}
    orig_search = crisprprimer._search_spacer

    def dup_search(*args, **kwargs):
        df = orig_search(*args, **kwargs)
        return pd.concat([df, df], ignore_index=True)

    monkeypatch.setattr(crisprprimer, "_search_spacer", dup_search)
    assert crisprprimer._on_target("unused.fa", ind_single, spacer, nuclease=AsCas12) is True


def test_cas12a_keeps_only_spacers_whose_cut_site_falls_in_cds(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """Cas12a single-target design excludes flanking spacers and edge-grazing cuts outside CDS."""
    monkeypatch.setenv("CRISPRPRIMER_RICE_EXACT", "1")
    # Build a synthetic chromosome with CDS at [200, 320):
    # - Upstream flanking site at ~50 (outside CDS)
    # - Edge-grazing '+' spacer: PAM at [186, 190), spacer [190, 213), cut [208, 213) -> INSIDE CDS
    # - Edge-grazing '-' spacer: spacer [190, 213), PAM [213, 217), cut [190, 195) -> OUTSIDE CDS!
    # - Downstream flanking site at ~360 (outside CDS)
    flank_up_spacer = "AGTCAGTCAGTCAGTCAGTCAGT"
    inside_plus_spacer = "CGATCGATCGATCGATCGATCGA"
    edge_minus_spacer_rc = "GCTAGCTAGCTAGCTAGCTAGCT"  # reverse_complement on '-' strand
    flank_down_spacer = "TGACTGACTGACTGACTGACTGA"

    seq_list = list("C" * 500)

    def place(pos: int, text: str) -> None:
        seq_list[pos : pos + len(text)] = list(text)

    # 1. Upstream outside CDS: PAM [50, 54), spacer [54, 77), cut [72, 77) < 200
    place(50, "TTTA" + flank_up_spacer)
    # 2. Inside CDS '+' strand: PAM [220, 224), spacer [224, 247), cut [242, 247) in [200, 320)
    place(220, "TTTC" + inside_plus_spacer)
    # 3. Grazing CDS '-' strand: spacer [190, 213) overlaps CDS [200, 320),
    #    but PAM is at [213, 217) ("GAAA" -> revcomp "TTTC"), so cut is [190, 195) < 200!
    place(190, edge_minus_spacer_rc + "GAAA")
    # 4. Downstream outside CDS: PAM [360, 364), spacer [364, 387), cut [382, 387) >= 320
    place(360, "TTTG" + flank_down_spacer)

    seqs = {"Chr1": SeqRecord(Seq("".join(seq_list)))}
    annotation = BioDataFrame(
        [
            {"type": "gene", "ID": "LOC_Os01g00001", "seqid": "Chr1", "start": 200, "end": 320},
            {"type": "CDS", "ID": "LOC_Os01g00001.1", "seqid": "Chr1", "start": 200, "end": 320},
        ]
    )

    crisprprimer._crispr_for_one_region(
        "LOC_Os01g00001",
        annotation,
        Nucleases.AsCas12a,
        (37, 70),
        seqs,
        "unused.fa",
        (),
        (("", ""), ("", "")),
        blocks_dir=tmp_path,
    )

    out_path = tmp_path / "spacers" / "seqid=Chr1" / "LOC_Os01g00001.parquet"
    assert out_path.exists()
    out = pd.read_parquet(out_path)
    assert list(out["spacer"]) == [inside_plus_spacer]


def test_rerun_clears_or_overwrites_stale_parquet_outputs(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """Re-running with no CDS or zero surviving spacers must not leave stale parquet rows."""
    monkeypatch.setenv("CRISPRPRIMER_RICE_EXACT", "1")
    stale_dir = tmp_path / "spacers" / "seqid=Chr1"
    stale_dir.mkdir(parents=True)
    stale_file = stale_dir / "LOC_Os01g00001.parquet"
    pd.DataFrame({"spacer": ["STALE_SPACER"]}).to_parquet(stale_file)

    # Case 1: no CDS found for this locus -> stale file must be removed
    empty_annotation = BioDataFrame(columns=["type", "ID", "seqid", "start", "end"])
    crisprprimer._crispr_for_one_region(
        "LOC_Os01g00001",
        empty_annotation,
        Nucleases.AsCas12a,
        (37, 70),
        {},
        "unused.fa",
        (),
        (("", ""), ("", "")),
        blocks_dir=tmp_path,
    )
    assert not stale_file.exists()

    # Case 2: CDS exists, stale file exists, 0 spacers survive -> overwritten with empty table
    stale_dir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({"spacer": ["STALE_SPACER"]}).to_parquet(stale_file)
    annotation = BioDataFrame(
        [
            {"type": "gene", "ID": "LOC_Os01g00001", "seqid": "Chr1", "start": 50, "end": 150},
            {"type": "CDS", "ID": "LOC_Os01g00001.1", "seqid": "Chr1", "start": 50, "end": 150},
        ]
    )
    seqs = {"Chr1": SeqRecord(Seq("C" * 300))}  # no TTTV PAM anywhere
    crisprprimer._crispr_for_one_region(
        "LOC_Os01g00001",
        annotation,
        Nucleases.AsCas12a,
        (37, 70),
        seqs,
        "unused.fa",
        (),
        (("", ""), ("", "")),
        blocks_dir=tmp_path,
    )
    assert stale_file.exists()
    out = pd.read_parquet(stale_file)
    assert out.empty
    assert "spacer" in out.columns


def test_cas12a_rejects_post_processing(tmp_path: Path) -> None:
    """AsCas12a single-target mode rejects processing='post' instead of skipping filters."""
    annotation = BioDataFrame(columns=["type", "ID", "seqid", "start", "end"])
    with pytest.raises(ValueError, match="processing='post' is only supported for SpCas9"):
        crisprprimer._crispr_for_one_region(
            "LOC_Os01g00001",
            annotation,
            Nucleases.AsCas12a,
            (37, 70),
            {},
            "unused.fa",
            (),
            (("", ""), ("", "")),
            blocks_dir=tmp_path,
            processing="post",
        )
    with pytest.raises(ValueError, match="processing='post' is only supported for SpCas9"):
        crisprprimer.crisprprimer(
            ref="unused.fa",
            gff="unused.gff",
            regions=["LOC_Os01g00001"],
            system=Nucleases.AsCas12a,
            blocks_dir=tmp_path,
            processing="post",
        )
