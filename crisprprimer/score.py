import pandas as pd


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
