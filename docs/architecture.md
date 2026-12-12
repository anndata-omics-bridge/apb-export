# Architecture

Export rules declare what each target reads; one engine applies them. APB2 owns conversion and canonical APB persistence. HDF5 exports use its writer; QPX, the `.csv` long table and the `.txt` Perseus table have target-specific serializers of the exported quantities.

## Modules

Modules compose downward only:

| Module | Role |
| --- | --- |
| `cli` | One subcommand per target: APB2 reads the target's levels, `--annotation` is applied, then `Exporter` exports |
| `api` | `Exporter(target, abundance=...).export(parsed)` and `.write(exported, path)` through APB2's writer; `targets()`, `levels` and `extension` describe the packaged rules |
| `engine` | `CompiledExport`: one target's rules checked once; picks the levels for the result's software, aligns several on one observation axis, and builds a `ParsedLevels` for APB2's `write_parsed_levels`, a rule's feature links as one of its directed feature relations |
| `rows` | Polars only; aligns sources to cell, feature, observation and `uns` rows |
| `computed` | The conversions a computed entry's `how` names |
| `sources` | APB references resolved against one level; catalogue lookups through apb-catalog; protein-level fields read through each protein group |
| `outputs` | Selects the serializer by the output's suffix, one of those the target declares: HDF5 or APB2's Parquet result through APB2, one APB2 `.h5ad` per level in a `.h5ads` directory, target-specific QPX Parquet, the `.csv` long table or the `.txt` Perseus table; each format says whether it holds one level, and a target's suffixes agree on it |
| `long_table` | One level as a CSV: a row per observation and feature some layer holds, obs columns, var columns and layers side by side, categories as their labels, missing as `NA` |
| `perseus_table` | One level as a Perseus table: a row per feature, var columns, then `<layer> <sample>` columns typed main, flags as `+`, annotation columns as `#!{C:…}` rows |
| `qpx` | QPX 1.1 nested types, sparse quantities, run/sample metadata and export manifest; RT read through the catalogue as the tool reports it |
| `export_rules` | Schema models, loader, and the packaged `documents/<target>/<version>/rules.json` |

## Rules

- Export rules keep APB2's key names: an entry's `name` is the target field and its `source` an APB reference every vendor shares
- Meanings come from apb-catalog: a vendor without a catalogued field, or a field apb2 left out, gets no column (q-value) or NaN (PEP); an unreviewed rule is an error
- A software name only chooses a level: a level block's `software` picks the level a target reads, as prolfquapp reads MaxQuant's peptides.txt
- Names follow each tool's own readers: msmu's `read_diann` sets column names, q-value precedence and protein canonicalisation; the layout is APB2's wide level, for msmu marked experimental
- `make schema` rewrites the JSON Schemas in `documents/_schema` from the models
- `make format` lays out the packaged rules (`export_rules/layout.py`); a test checks every rule keeps that layout
