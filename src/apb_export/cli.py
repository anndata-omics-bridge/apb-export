"""``apb-export``: vendor output in, the file or directory a downstream tool opens.

One subcommand per target, each reading the APB2 levels its export rule names: APB2 converts
the vendor files, apb2's sample annotation attaches ``--annotation`` or ``--sdrf``, apb-fasta
checks the peptides and protein groups against ``--fasta``, and
:class:`~apb_export.api.Exporter` builds the file. Existing files are never overwritten. A target
an installed plugin adds gets a generated subcommand.
"""

from __future__ import annotations

import sys
from collections.abc import Mapping
from functools import partial
from pathlib import Path
from typing import Annotated, Any, cast

from apb2.api import (
    AnnotationCompiler,
    ParsedLevel,
    ParsedLevels,
    ParseRuleCompiler,
    QuantificationLevel,
    SdrfSource,
)
from apb_catalog.api import UnresolvedField
from apb_fasta.api import FastaAnnotator
from cyclopts import App, Parameter
from loguru import logger

from apb_export.api import Exporter

app = App(
    name="apb-export",
    help="Export vendor output as downstream AnnData, MuData, CSV, Perseus tables or QPX Parquet.",
)

Data = Annotated[Path, Parameter(help="Vendor table or vendor-result directory")]
Params = Annotated[
    tuple[Path, ...],
    Parameter(
        help="Vendor parameter file; repeat for a tool that writes two (MetaMorpheus, quantms)"
    ),
]
Software = Annotated[
    str | None, Parameter(help="Restrict recognition to one vendor, as in apb2 convert")
]
Abundance = Annotated[
    str | None,
    Parameter(help="Layer of the target's level to become X; the export rule's choice by default"),
]
SampleAnnotation = Annotated[
    Path | None,
    Parameter(help="SDRF or prolfquapp-style CSV/TSV sample annotation, as apb2 annotate reads"),
]
Sdrf = Annotated[
    Path | None,
    Parameter(
        help="SDRF-Proteomics sample table: every run must match one of its rows, whose columns "
        "fill the sample metadata"
    ),
]
Strict = Annotated[
    bool, Parameter(negative=False, help="Make an effectively empty layer an error, not left out")
]
Fasta = Annotated[
    tuple[Path, ...],
    Parameter(
        negative=False,
        help="Optional FASTA files, or their protein-fasta database: check the peptides and "
        "annotate the protein groups first, and log how many the FASTA holds; msmu also flags "
        "the FASTA's contaminants",
    ),
]


def _parse(
    data: Path,
    params: tuple[Path, ...],
    levels: tuple[QuantificationLevel, ...],
    *,
    software: str | None,
    strict: bool,
) -> ParsedLevels:
    """Read the vendor files into the levels the target reads, those the vendor has.

    Without a parameter file the software's columns alone choose the rule, as ``apb2
    convert --software`` does.
    """
    checks = "strict" if strict else "standard"
    compiler = (
        ParseRuleCompiler.from_software(data, software, levels, checks)
        if not params and software is not None
        else ParseRuleCompiler.detect(data, params or None, levels, checks, software)
    )
    return compiler.compile().parse()


def _exported(
    target: str,
    data: Path,
    output: Path,
    *,
    params: tuple[Path, ...],
    software: str | None,
    abundance: str | None,
    annotation: Path | None,
    strict: bool,
    fasta: tuple[Path, ...] = (),
    sdrf: Path | None = None,
) -> ParsedLevels | None:
    """Convert, annotate, FASTA-check and export; ``None`` after logging why not."""
    exporter = Exporter(target, abundance)
    if output.suffix not in exporter.extensions:
        logger.error(f"{target} opens {' or '.join(exporter.extensions)} files, not {output}")
        return None
    if output.exists():
        logger.error(f"refusing to overwrite {output}")
        return None
    try:
        parsed = _parse(data, params, exporter.levels, software=software, strict=strict)
        if annotation is not None:
            parsed = AnnotationCompiler().compile(annotation).parse(parsed).annotate().parsed
        if sdrf is not None:
            SdrfSource.read(sdrf)  # refuses a table that is no SDRF before matching its rows
            compiled = AnnotationCompiler(unmatched="error").compile(sdrf)
            parsed = compiled.parse(parsed).annotate().parsed
        if fasta:
            parsed = _fasta_checked(parsed, fasta)
        return exporter.export(parsed)
    except (OSError, ValueError) as error:
        logger.error(str(error))
    except UnresolvedField as error:
        # Unknown is not missing: a step that writes the field has not run, and the error names
        # it, or the catalogue has not reviewed this exact vendor rule. Guessing would export a
        # silent gap.
        logger.error(
            f"apb-catalog cannot answer for this vendor rule ({error}); unless it names a step "
            "to run, re-review the catalogues against this APB2 revision"
        )
    return None


def _fasta_checked(parsed: ParsedLevels, fasta: tuple[Path, ...]) -> ParsedLevels:
    """Verify the peptides and annotate the protein lists the result's levels hold against the
    FASTA, and log the coverage; a level's protein list is apb2's ``fasta_accessions`` role."""
    annotator = FastaAnnotator.read(fasta)
    if set(parsed.levels) - {"protein"}:
        verified = annotator.verify_peptides(parsed)
        for level, coverage in verified.reports.peptide_levels.items():
            logger.info(
                f"fasta level={level} peptides_in_fasta={coverage.matched_feature_count}/"
                f"{coverage.feature_count - coverage.decoy_feature_count} "
                f"unmatched={coverage.unmatched_feature_count} "
                f"decoys={coverage.decoy_feature_count}"
            )
        parsed = verified.parsed
    if any("fasta_accessions" in level.var.roles for level in parsed.levels.values()):
        annotated = annotator.merge_annotations(parsed)
        for level, groups in annotated.reports.protein_groups.items():
            logger.info(
                f"fasta level={level} members_in_fasta={groups.matched_member_count}/"
                f"{groups.member_count} unmatched={groups.unmatched_member_count} "
                f"ambiguous={groups.ambiguous_member_count}"
            )
        parsed = annotated.parsed
    return parsed


def _shape(n_obs: int, n_vars: int, export: Mapping[str, Any]) -> str:
    """A level's shape and, from the export's record, the APB layer behind each matrix."""
    sources = export["provenance"]["sources"]
    layers = [
        f"{key.split('.', 1)[1]}={value.get('name', value.get('location'))}"
        for key, value in sources.items()
        if key.startswith("layers.")
    ]
    return f"{n_obs} x {n_vars} ({', '.join(layers)})"


def _record(level: ParsedLevel) -> dict[str, Any]:
    """The export's own record of one level of a ``ParsedLevels`` export."""
    return cast(dict[str, Any], level.metadata["export"])


def _write(target: str, result: ParsedLevels | None, output: Path) -> int:
    if result is None:
        return 1
    output.parent.mkdir(parents=True, exist_ok=True)
    try:
        Exporter(target).write(result, output)
    except (OSError, ValueError) as error:
        logger.error(str(error))
        return 1
    shapes = "; ".join(
        f"{name} {_shape(level.obs.frame.height, level.var.frame.height, _record(level))}"
        for name, level in result.levels.items()
    )
    logger.info(f"wrote {output}: {shapes}")
    return 0


@app.command
def msmu(
    data: Data,
    output: Annotated[Path, Parameter(help="New .h5mu file for msmu.read_h5mu")],
    /,
    *,
    params: Params = (),
    software: Software = None,
    abundance: Abundance = None,
    strict: Strict = False,
    fasta: Fasta = (),
) -> int:
    """APB2's peptidoform_ion level as msmu's psm modality, precursors by runs; experimental."""
    result = _exported(
        "msmu",
        data,
        output,
        params=params,
        software=software,
        abundance=abundance,
        annotation=None,
        strict=strict,
        fasta=fasta,
    )
    if result is not None:
        # The PSM table names the identification file its rows came from, by base name.
        result.levels["psm"].export_uns["identification_file"] = data.name
    return _write("msmu", result, output)


@app.command
def prolfqua(
    data: Data,
    output: Annotated[
        Path,
        Parameter(help="New .h5ad file for LFQData_from_anndata, or .parquet directory (APB2's)"),
    ],
    /,
    *,
    params: Params = (),
    software: Software = None,
    abundance: Abundance = None,
    annotation: SampleAnnotation = None,
    strict: Strict = False,
    fasta: Fasta = (),
) -> int:
    """APB2's peptidoform_ion level for prolfquapp; the annotation's columns become its factors."""
    return _write(
        "prolfqua",
        _exported(
            "prolfqua",
            data,
            output,
            params=params,
            software=software,
            abundance=abundance,
            annotation=annotation,
            strict=strict,
            fasta=fasta,
        ),
        output,
    )


@app.command
def prolfqua_protein(
    data: Data,
    output: Annotated[
        Path,
        Parameter(help="New .h5ad file for LFQData_from_anndata, or .parquet directory (APB2's)"),
    ],
    /,
    *,
    params: Params = (),
    software: Software = None,
    abundance: Abundance = None,
    annotation: SampleAnnotation = None,
    strict: Strict = False,
    fasta: Fasta = (),
) -> int:
    """APB2's protein level for prolfquapp; the annotation's columns become its factors."""
    return _write(
        "prolfqua-protein",
        _exported(
            "prolfqua-protein",
            data,
            output,
            params=params,
            software=software,
            abundance=abundance,
            annotation=annotation,
            strict=strict,
            fasta=fasta,
        ),
        output,
    )


@app.command
def msstats(
    data: Data,
    output: Annotated[Path, Parameter(help="New .csv file for MSstats::dataProcess")],
    /,
    *,
    params: Params = (),
    software: Software = None,
    abundance: Abundance = None,
    annotation: SampleAnnotation = None,
    strict: Strict = False,
    fasta: Fasta = (),
) -> int:
    """APB2's peptidoform_ion level as MSstats' long table; the annotation gives Condition and
    BioReplicate."""
    return _write(
        "msstats",
        _exported(
            "msstats",
            data,
            output,
            params=params,
            software=software,
            abundance=abundance,
            annotation=annotation,
            strict=strict,
            fasta=fasta,
        ),
        output,
    )


@app.command
def perseus(
    data: Data,
    output: Annotated[Path, Parameter(help="New .txt file for Perseus")],
    /,
    *,
    params: Params = (),
    software: Software = None,
    abundance: Abundance = None,
    annotation: SampleAnnotation = None,
    strict: Strict = False,
    fasta: Fasta = (),
) -> int:
    """APB2's protein level as Perseus loads MaxQuant's proteinGroups.txt; each annotation
    column becomes a categorical row."""
    return _write(
        "perseus",
        _exported(
            "perseus",
            data,
            output,
            params=params,
            software=software,
            abundance=abundance,
            annotation=annotation,
            strict=strict,
            fasta=fasta,
        ),
        output,
    )


@app.command
def proteopy(
    data: Data,
    output: Annotated[Path, Parameter(help="New .h5ads directory for ProteoPy")],
    /,
    *,
    params: Params = (),
    software: Software = None,
    annotation: SampleAnnotation = None,
    strict: Strict = False,
    fasta: Fasta = (),
) -> int:
    """APB2's protein and peptidoform_ion levels, those the result holds, for ProteoPy: one
    ``.h5ad`` each in the directory, ``protein.h5ad`` with sample_id and protein_id and
    ``peptide.h5ad`` with one ion per peptide_id; ions naming several proteins are left out, as
    ProteoPy's DIA-NN reader does, and ProteoPy rolls the ions up itself."""
    return _write(
        "proteopy",
        _exported(
            "proteopy",
            data,
            output,
            params=params,
            software=software,
            abundance=None,
            annotation=annotation,
            strict=strict,
            fasta=fasta,
        ),
        output,
    )


@app.command
def explorede(
    data: Data,
    output: Annotated[Path, Parameter(help="New .h5ads directory for exploreDE")],
    /,
    *,
    params: Params = (),
    software: Software = None,
    annotation: SampleAnnotation = None,
    strict: Strict = False,
    fasta: Fasta = (),
) -> int:
    """APB2's protein, peptide and peptidoform_ion levels, those the result holds, as
    exploreDE/1.0 files without differential expression, one .h5ad each; SDRF factor values
    and prolfquapp grouping columns become their factors."""
    return _write(
        "explorede",
        _exported(
            "explorede",
            data,
            output,
            params=params,
            software=software,
            abundance=None,
            annotation=annotation,
            strict=strict,
            fasta=fasta,
        ),
        output,
    )


@app.command
def qpx(
    data: Data,
    output: Annotated[Path, Parameter(help="New .qpx directory containing QPX Parquet tables")],
    /,
    *,
    params: Params = (),
    software: Software = None,
    annotation: SampleAnnotation = None,
    strict: Strict = False,
    fasta: Fasta = (),
) -> int:
    """Existing precursor and protein quantities as QPX 1.1; either level suffices."""
    return _write(
        "qpx",
        _exported(
            "qpx",
            data,
            output,
            params=params,
            software=software,
            abundance=None,
            annotation=annotation,
            strict=strict,
            fasta=fasta,
        ),
        output,
    )


@app.command
def alphapepttools(
    data: Data,
    output: Annotated[Path, Parameter(help="New .h5mu file for mulink_from_anndatas")],
    /,
    *,
    params: Params = (),
    software: Software = None,
    annotation: SampleAnnotation = None,
    strict: Strict = False,
    fasta: Fasta = (),
) -> int:
    """APB2's peptidoform_ion, peptide and protein levels as AlphaPeptTools modalities, each primary layer."""
    return _write(
        "alphapepttools",
        _exported(
            "alphapepttools",
            data,
            output,
            params=params,
            software=software,
            abundance=None,
            annotation=annotation,
            strict=strict,
            fasta=fasta,
        ),
        output,
    )


@app.command
def qfeatures(
    data: Data,
    output: Annotated[Path, Parameter(help="New .h5mu file for MuData::readH5MU and QFeatures")],
    /,
    *,
    params: Params = (),
    software: Software = None,
    annotation: SampleAnnotation = None,
    strict: Strict = False,
    fasta: Fasta = (),
) -> int:
    """APB2's peptidoform_ion, peptide and protein levels as QFeatures assays, linked by id columns."""
    return _write(
        "qfeatures",
        _exported(
            "qfeatures",
            data,
            output,
            params=params,
            software=software,
            abundance=None,
            annotation=annotation,
            strict=strict,
            fasta=fasta,
        ),
        output,
    )


def _plugin_command(
    target: str,
    data: Data,
    output: Annotated[Path, Parameter(help="New file in the plugin target's layout")],
    /,
    *,
    params: Params = (),
    software: Software = None,
    fasta: Fasta = (),
    sdrf: Sdrf = None,
    strict: Strict = False,
) -> int:
    """APB2's levels as an installed plugin target's export rule declares them."""
    return _write(
        target,
        _exported(
            target,
            data,
            output,
            params=params,
            software=software,
            abundance=None,
            annotation=None,
            strict=strict,
            fasta=fasta,
            sdrf=sdrf,
        ),
        output,
    )


def add_plugin_commands() -> None:
    """Give each installed plugin target without a command of its own a generated one."""
    for target in Exporter.targets():
        if target not in app:
            app.command(
                partial(_plugin_command, target),
                name=target,
                help=f"APB2's levels as the installed plugin target {target} declares them; each "
                "level's primary layer becomes X.",
            )


add_plugin_commands()


def main() -> None:
    """Run the command line and exit with its status."""
    sys.exit(app(sys.argv[1:]))
