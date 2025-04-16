import re

import fsspec

RAP2MSU: dict[str, list[str] | None] = {}
MSU2RAP: dict[str, str | None] = {}

map_file = "https://rapdb.dna.affrc.go.jp/download/archive/RAP-MSU_2025-03-19.txt.gz"
with fsspec.open(
    f"filecache::{map_file}",
    mode="rt",
    compression="gzip",
) as f:
    for line in f:
        rap_id, msu_ids = line.strip().split("\t")
        if rap_id == "None":
            for i in msu_ids.split(","):
                MSU2RAP[i] = None
        elif msu_ids == "None":
            RAP2MSU[rap_id] = None
        else:
            RAP2MSU[rap_id] = ids = msu_ids.split(",")
            for i in ids:
                MSU2RAP[i] = rap_id


def convert(id: str) -> str | list[str] | None:
    rap_mo = re.match(r"Os(?:0[1-9]|1[012])g\d{7}", id)
    if rap_mo is not None:
        return RAP2MSU.get(id)
    else:
        msu_mo = re.match(r"LOC_Os(?:0[1-9]|1[012])g\d{5}(\.\d+)?", id)
        if msu_mo is None:
            raise ValueError(f"Your input id {id} is not RAP id or MSU id.")
        if not msu_mo.group(1):
            id += ".1"
        return MSU2RAP.get(id)
