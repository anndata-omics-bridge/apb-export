# Command-line interface

```bash
apb-export --help
```

One subcommand per target. Each takes the vendor output and a new output file, converts with APB2, and writes the file the target opens.

```bash
apb-export TARGET DATA OUTPUT [OPTIONS]
```

| Command | Writes |
| --- | --- |
| `msmu` | APB2's peptidoform_ion level as msmu's `psm` modality, precursors by runs; experimental |
| `msstats` | APB2's peptidoform_ion level as MSstats' long table in a new `.csv`; the annotation gives Condition and BioReplicate |
| `perseus` | APB2's protein level as Perseus loads MaxQuant's proteinGroups.txt, in a new `.txt`; each annotation column becomes a categorical row |
| `prolfqua` | APB2's peptidoform_ion level for prolfquapp, in a new `.h5ad` or `.parquet`; the annotation's columns become its factors |
| `prolfqua-protein` | APB2's protein level for prolfquapp, in a new `.h5ad` or `.parquet`; the annotation's columns become its factors |
| `proteopy` | APB2's protein and `peptidoform_ion` levels, those the result holds, for ProteoPy: a `.h5ads` directory with `protein.h5ad` (`sample_id`, `protein_id`) and `peptide.h5ad` (one ion per `peptide_id`, with `protein_id`; ions naming several proteins are left out) |
| `explorede` | APB2's protein, peptide and peptidoform_ion levels, those the result holds, as exploreDE/1.0 files without differential expression, one `.h5ad` each in a new `.h5ads` directory |
| `alphapepttools` | APB2's peptidoform_ion, peptide and protein levels as AlphaPeptTools modalities, each primary layer |
| `qfeatures` | APB2's peptidoform_ion, peptide and protein levels as QFeatures assays, linked by id columns |
| `qpx` | Existing peptidoform_ion and/or protein primary quantities as QPX 1.1 Parquet in a new `.qpx` directory |
| plugin target | Each target an installed plugin adds; see [plugin targets](targets.md#plugin-targets) |

## Arguments

- `DATA`: vendor table or vendor-result directory
- `OUTPUT`: new `.h5ad`/`.h5mu`/`.csv`/`.txt` file, or `.qpx` or `.h5ads` directory; the command refuses to overwrite and refuses the wrong file type

## Options

| Option | Commands | Meaning |
| --- | --- | --- |
| `--params` | all | Vendor parameter file |
| `--software` | all | Restrict recognition to one vendor, as in `apb2 convert` |
| `--abundance` | `msmu`, `msstats`, `perseus`, `prolfqua`, `prolfqua-protein` | Layer of the target's level to become X; by default the rule's choice: APB2's primary layer, or for msstats and prolfqua the catalogued intensity without normalization |
| `--annotation` | `msstats`, `perseus`, `prolfqua`, `prolfqua-protein`, `proteopy`, `explorede`, `alphapepttools`, `qfeatures`, `qpx` | SDRF or prolfquapp-style CSV/TSV sample annotation, as `apb2 annotate` reads |
| `--strict` | all | An effectively empty layer is an error, not left out with a finding |
| `--fasta` | all | FASTA files, or their protein-fasta database: check the peptides and annotate the protein groups first |
| `--sdrf` | plugin targets | SDRF-Proteomics sample table: every run must match one of its rows, whose columns fill the sample metadata |

`--abundance` applies only to targets that write one level, so `alphapepttools`, `explorede`, `qfeatures` and `qpx` have none. With `--fasta`, msmu also flags the FASTA's contaminants.

The command reports catalogue answers that are not yet reviewed and stops on them.
