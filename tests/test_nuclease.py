from Bio.Seq import Seq

from crisprprimer import Nuclease, Nucleases


def test_nuclease():
    SpCas9 = Nuclease(cut_sites=-3, pam="NGG", spacer_range=(-20, 0))
    assert Nucleases.SpCas9.model == SpCas9
    assert SpCas9.pam == "NGG" and isinstance(SpCas9.pam, Seq)
    assert SpCas9.prototype == "N" * 20 + "NGG"
    spacers = SpCas9.find_spacers_on(Seq("A" * 20 + "GGG"))
    assert len(spacers) == 1
    spacer = spacers.iloc[0]
    assert spacer["start"] == 0 and spacer["end"] == 20 and spacer["pam"] == "GGG" and spacer["spacer"] == "A" * 20
    AsCas12a = Nucleases.AsCas12a.model
    assert AsCas12a.spacer_length == 23
    spacers = AsCas12a.find_spacers_on(Seq("TTTA" + ("ACGT" * 20)))
    spacer = spacers.iloc[0]
    assert spacer["start"] == 4 and spacer["end"] == 27 and spacer["pam"] == "TTTA" and spacer["spacer"] == ("ACGT" * 6)[:23]
