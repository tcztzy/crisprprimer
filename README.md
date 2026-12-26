# crisprprimer

Deterministic CRISPR primer and guide design for plant genomes, extracted from
the former GEEPilot/BioV distribution into a standalone Python package.

This package owns its scientific code, bundled score tables and restriction
enzymes. It does not require BioV at runtime.

## Install

```sh
uv tool install crisprprimer
# or
pip install crisprprimer
```

The default design workflow invokes native `blat` from `PATH` (or the executable
named by `CRISPRPRIMER_BLAT`). BLAT is not bundled. For the rice AsCas12a workflow,
set `CRISPRPRIMER_RICE_EXACT=1` to use exact spacer matching instead. SpCas9
continues to use BLAT.

AsCas12a requires `processing="pre"`; `processing="post"` is reserved for paired
SpCas9 designs. The Python API does not exempt other members of the target gene
family by default; pass `exempt_gene_families=True` only to retain the previous
behavior.

## CLI

```sh
crisprprimer output/ -r Chr1:1..10000 --system SpCas9
crisprprimer output/ -r LOC_Os01g01010 --system AsCas12a
```

`-r` accepts a genomic region (`chr:start..end`, 1-based inclusive) or a locus
identifier. `--system` selects `SpCas9` or `AsCas12a`.

The legacy Docker report bridge remains available:

```sh
crisprprimer-docker --help
```

## Python

```python
from crisprprimer.nuclease import SpCas9
from crisprprimer.score import cfd_score

matches = SpCas9.find_spacers_on("ACGT" * 5 + "AGG")
score = cfd_score("A" * 20, "A" * 20, "GG")
```

`crisprprimer.nuclease`, `crisprprimer.score` and
`crisprprimer.id_converter` expose the deterministic library interfaces. The
workflow writes ordinary files under the requested output directory; no external
database or BioV installation is required.

## Scope and scientific limits

- This is a software distribution, not a new biological validation of the
  original scoring models, guide-efficiency assumptions or restriction enzymes.
- CFD, pair scores and distance/length heuristics are the bundled deterministic
  formulas; they are not measured editing efficiencies.
- BLAT is a heuristic search. A missing reported hit does not prove absence of an
  off-target site.
- The workflow is intended for the supported plant genomes and identifier
  systems; unsupported identifiers fail explicitly.
- No automatic remote execution or file transfer is performed.

## Development

```sh
uv sync
uv run pytest
uv run pre-commit run --all-files
uv build
```

## License and provenance

[MIT + NO CLAUDE License (MITNC-1.0)](LICENSE), a source-available license.
Previously released versions and third-party materials retain their existing license terms.
The implementation and bundled score tables were originally distributed by
GEEPilot/BioV; authors and provenance are retained in the source headers and
package metadata.
