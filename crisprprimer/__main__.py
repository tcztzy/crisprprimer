from typing import Annotated
from pathlib import Path
import typer

from . import System, Style, crisprprimer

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
