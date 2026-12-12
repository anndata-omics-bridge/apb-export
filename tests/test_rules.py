"""Export rule documents: published schemas, the packaged rule and refused declarations."""

from __future__ import annotations

import json
from collections.abc import Callable
from importlib import resources
from typing import Any

import pytest

from apb_export.engine import CompiledExport
from apb_export.export_rules.layout import format_rule, packaged_rule_files
from apb_export.export_rules.loader import effective_rules, packaged_documents, packaged_rules
from apb_export.export_rules.schema import ExportRuleDocument, SourcedEntry
from apb_export.export_rules.schema_artifact import SCHEMA_DIRECTORY, json_schemas

type Change = Callable[[dict[str, Any]], None]


def _msmu_document() -> dict[str, Any]:
    rules = resources.files("apb_export.export_rules").joinpath("documents/msmu/v0_4/rules.json")
    return json.loads(rules.read_text(encoding="utf-8"))


def _ion(document: dict[str, Any]) -> dict[str, Any]:
    return document["tables"][0]["levels"]["peptidoform_ion"]


def _var(document: dict[str, Any], name: str) -> dict[str, Any]:
    (entry,) = [entry for entry in _ion(document)["columns"]["var"] if entry["name"] == name]
    return entry


def test_the_published_artifacts_are_the_schemas_the_models_declare() -> None:
    for name, schema in json_schemas().items():
        committed = json.loads((SCHEMA_DIRECTORY / name).read_text(encoding="utf-8"))
        assert committed == schema, "rerun python -m apb_export.export_rules.schema_artifact"


def test_every_packaged_rule_validates_and_compiles() -> None:
    assert packaged_documents() == (
        "alphapepttools/v0_4/rules.json",
        "explorede/v1_0/rules.json",
        "msmu/v0_4/rules.json",
        "msstats/v4_20/rules.json",
        "perseus/v2/rules.json",
        "prolfqua/v2_11/rules.json",
        "prolfqua-protein/v2_11/rules.json",
        "proteopy/v0_1/rules.json",
        "qfeatures/v1_22/rules.json",
        "qpx/v1_1/rules.json",
    )
    extensions = {
        name.split("/", 1)[0]: CompiledExport(packaged_rules(name.split("/", 1)[0])).extension
        for name in packaged_documents()
    }

    assert extensions == {
        "alphapepttools": ".h5mu",
        "explorede": ".h5ads",
        "msmu": ".h5mu",
        "msstats": ".csv",
        "perseus": ".txt",
        "prolfqua": ".h5ad",
        "prolfqua-protein": ".h5ad",
        "proteopy": ".h5ads",
        "qfeatures": ".h5mu",
        "qpx": ".qpx",
    }


def test_base_blocks_reach_every_level() -> None:
    (msmu,) = packaged_rules("msmu")
    precursors, peptides, proteins = packaged_rules("alphapepttools")

    assert "msmu" in msmu.rule.accession_syntax
    assert {rule.rule.measurements.primary_layer for rule in (precursors, peptides, proteins)} == {
        "intensity"
    }


def test_a_level_entry_replaces_the_bases_of_its_name() -> None:
    """prolfqua's ion level replaces the base's feature_id, APB's peptide, where it stands with
    APB's ion and adds its own precursor_Id; the peptide level keeps the base's."""
    peptides, ions = packaged_rules("prolfqua")
    peptide_id, ion_id = peptides.rule.columns.var[0], ions.rule.columns.var[0]

    assert isinstance(peptide_id, SourcedEntry) and isinstance(ion_id, SourcedEntry)
    assert (peptide_id.name, peptide_id.source.model_dump(exclude_defaults=True)) == (
        "feature_id",
        {"catalog": "apb_alpha", "var": "peptide"},
    )
    assert (ion_id.name, ion_id.source.model_dump(exclude_defaults=True)) == (
        "feature_id",
        {"catalog": "apb_alpha", "var": "peptidoform_ion"},
    )
    assert [entry.name for entry in ions.rule.columns.var][-1] == "precursor_Id"
    assert "precursor_Id" not in [entry.name for entry in peptides.rule.columns.var]


def test_every_packaged_rule_keeps_its_layout() -> None:
    """``make format`` lays the rules out: an object on one line where it fits, else one item
    per line."""
    unformatted = [
        str(path.relative_to(path.parents[2]))
        for path in packaged_rule_files()
        if format_rule(json.loads(path.read_text(encoding="utf-8")))
        != path.read_text(encoding="utf-8")
    ]
    assert unformatted == [], "run make format"


def test_an_unknown_target_is_refused() -> None:
    with pytest.raises(ValueError, match="expected one export rule for 'nope'"):
        packaged_rules("nope")


def _unknown_key(document: dict[str, Any]) -> None:
    _ion(document)["colour"] = "red"


def _undeclared_primary(document: dict[str, Any]) -> None:
    _ion(document)["measurements"]["primary_layer"] = "missing"


def _undeclared_axis(document: dict[str, Any]) -> None:
    _ion(document)["axis"]["var_key"] = "nope"


def _undeclared_syntax(document: dict[str, Any]) -> None:
    document["tables"][0]["base"] = {}


def _width_on_text(document: dict[str, Any]) -> None:
    _var(document, "peptide")["width"] = 32


def _unknown_minimum_layer(document: dict[str, Any]) -> None:
    _var(document, "q_value")["layer"] = "nope"


def _no_modality(document: dict[str, Any]) -> None:
    del _ion(document)["modality"]


def _repeated_name(document: dict[str, Any]) -> None:
    _ion(document)["columns"]["var"].append(_var(document, "peptide"))


def _map_in_columns(document: dict[str, Any]) -> None:
    _ion(document)["columns"]["var"].append({"name": "factors", "how": "annotation_map"})


def _mapping_constant_in_columns(document: dict[str, Any]) -> None:
    _ion(document)["columns"]["var"].append({"name": "x", "how": "constant", "value": {"a": 1}})


def _two_tables(document: dict[str, Any]) -> None:
    document["tables"].append(json.loads(json.dumps(document["tables"][0])))


def _h5ad_with_two_levels(document: dict[str, Any]) -> None:
    table = document["tables"][0]
    table["output"] = ".h5ad"
    table["levels"]["protein"] = json.loads(json.dumps(_ion(document)))


@pytest.mark.parametrize(
    ("change", "message"),
    [
        (_unknown_key, "Extra inputs are not permitted"),
        (_undeclared_primary, "primary_layer='missing' matches no layer"),
        (_undeclared_axis, "axis.var_key='nope' matches no columns.var entry"),
        (_unknown_minimum_layer, "entry 'q_value' names no measurement layer 'nope'"),
        (_undeclared_syntax, "names no accession_syntax 'msmu'"),
        (_width_on_text, "width applies only to type number"),
        (_no_modality, "writes .h5mu but names no modality"),
        (_repeated_name, "columns.var entry names must be unique"),
        (_map_in_columns, "'factors' can only be written to uns"),
        (_mapping_constant_in_columns, "'x' can only be written to uns"),
        (_two_tables, "an export rule writes one table, not 2"),
        (
            _h5ad_with_two_levels,
            r"\.h5ad levels \['peptidoform_ion'\] precede another but name no software",
        ),
    ],
)
def test_inconsistent_declarations_are_refused(change: Change, message: str) -> None:
    document = _msmu_document()
    change(document)

    with pytest.raises(ValueError, match=message):
        effective_rules(ExportRuleDocument.model_validate(document), "test")
