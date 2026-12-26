# busco-alg-painter

`busco-alg-painter` plots BUSCO genes at their positions along chromosomes or
scaffolds, colouring each marker by its assigned ancestral linkage group (ALG).
These plots are for use in genome notes and also for viewing draft assemblies. One shared mapper and plotter supports Lepidoptera, Diptera and Coleoptera by using versioned profile files.

## A brief history

Lewis Stevens’s BUSCO mapping and plotting scripts were adapted by Charlotte Wright to
show Merian elements along lepidopteran chromosomes, and `busco-alg-painter`
extends her approach to Diptera and Coleoptera for genome notes.
[Stevens’s original scripts](https://github.com/lstevens17/buscopainter) ·
[Wright’s Merian element painter](https://github.com/charlottewright/lep_busco_painter)

An earlier example is Pablo Gonzalez de la Rosa’s `vis_ALG` (2020), which
used BUSCO genes to map Nigon elements along nematode chromosomes. Tandonnet
and colleagues described these ancestral linkage groups in 2019.
[Tandonnet *et al.* (2019)](https://doi.org/10.1534/g3.119.0011) ·
[Nigon painting script (2020)](https://github.com/pgonzale60/vis_ALG/commit/593ad7129) ·
[Gonzalez de la Rosa *et al.* (2021)](https://doi.org/10.1093/g3journal/jkaa020)

## Batch mode: the main workflow

The shell script `busco_to_algs.sh` is useful for producing a batch of plots with one command.
It reads a ToLID/accession table, finds each assembly's BUSCO results, selects the
appropriate ALG profile and produces the mapping tables and plots for each assembly.

It expects BUSCO results at
`${BUSCO_DIR}/${ToLID}/full_table.tsv` and a tab-separated accession table whose
first two columns are `ToLID` and the assembly accession:

```text
ToLID	assembly_accession
ilHelArmi9	GCA_963930815.1
idWinCrue1	GCA_965649395.1
```

Additional columns, such as species name, are allowed; the batch script reads
the first two columns.

```bash
DATA_ROOT=/path/to/project_data \
BUSCO_DIR=/path/to/project_data/busco \
OUTPUT_DIR=/path/to/project_data/algs \
ACCESSION_FILE=/path/to/tolid_accessions.tsv \
PROFILE=auto \
bash busco_to_algs.sh
```

ALG text beside chromosome bars is shown by default only for Merian plots;
chromosome names and the ALG legend remain on every profile. Override the
profile-aware default with `BAR_ALG_LABELS=1` or `BAR_ALG_LABELS=0`.

Single-assembly `run`, `paint` and `plot` commands are also available for
individual Genome Notes, draft assemblies and testing.

## Included profiles

The reference assignments are keyed to specific BUSCO lineage dataset
releases. The `odb10` and `odb12` suffixes below identify lineage dataset
releases, not versions of the BUSCO software itself. No particular BUSCO
software release is pinned; compatibility is determined from the lineage
dataset recorded in `full_table.tsv`.

| Profile | Groups | BUSCO lineage dataset | Reference assignments |
| --- | ---: | --- | ---: |
| `merian` | MZ, M1–M31 | `lepidoptera_odb12` (default) | 4,336 |
| `merian` | MZ, M1–M31 | `lepidoptera_odb10` | 4,112 |
| `diptera` | d1–d6 | `diptera_odb12` | 3,804 |
| `brachycera` | db1a–db6 | `diptera_odb12` | 4,785 |
| `coleoptera` | C1–C7, CX | `coleoptera_odb12` | 3,603 |

Profiles define the expected BUSCO dataset, NCBI taxon, reference-table
format, ordered ALG labels, palette, legend and taxon-specific plot defaults.
They are stored under
`src/busco_alg_painter/data/profiles/`.

## Scientific references

Please cite the paper associated with the profile used:

- **Lepidoptera / Merian elements:** Wright, C. J., Stevens, L.,
  Mackintosh, A., Lawniczak, M. & Blaxter, M. (2024).
  [Comparative genomics reveals the dynamics of chromosome evolution in
  Lepidoptera](https://doi.org/10.1038/s41559-024-02329-4).
  *Nature Ecology & Evolution*.
- **Diptera and Brachycera ALGs:** Gries, J. *et al.* (2026).
  [340 dipteran genomes reveal the origin of Muller elements and sex
  chromosomes in Diptera](https://doi.org/10.64898/2026.06.01.729285).
  bioRxiv preprint.
- **Coleoptera ALGs:** Maulana, A. *et al.* (2026).
  [338 coleopteran genomes reveal exceptional rearrangement variation compared
  to other insect orders](https://doi.org/10.64898/2026.07.17.739156).
  bioRxiv preprint.

## Reference table sources

Fixed copies of the reference tables are included, so that a run remains reproducible and does not
depend on a live download:

- Merian elements:
  [Charlotte Wright’s ODB10 reference](https://github.com/charlottewright/lep_busco_painter/blob/cf2081c28f39111599d709883c279375dfd84697/reference_data/Merian_elements_full_table.odb10.tsv)
  and [ODB12 reference](https://github.com/charlottewright/lep_busco_painter/blob/cf2081c28f39111599d709883c279375dfd84697/reference_data/Merian_elements_full_table.odb12.tsv).
  Both tables use the same 32 Merian element names (MZ and M1–M31).
  ODB12 assigns 4,336 BUSCO markers to these elements, compared with 4,112
  for ODB10.
- Diptera (for non-Brachycera dipteran species):
  [`ALGs_syngraph_diptera.tsv`](https://raw.githubusercontent.com/Obscuromics/diptera-ALGs/refs/heads/main/tables/ALGs_syngraph_diptera.tsv)
- Brachycera:
  [`ALGs_syngraph_brachycera.tsv`](https://raw.githubusercontent.com/Obscuromics/diptera-ALGs/refs/heads/main/tables/ALGs_syngraph_brachycera.tsv)
- Coleoptera:
  [`TableS2.csv`](https://raw.githubusercontent.com/Obscuromics/coleoptera-ALGs/refs/heads/main/tables/TableS2.csv)

SHA-256 values for these tables are recorded in `REFERENCE_CHECKSUMS.sha256`.

The Coleoptera source table contains 3,729
`coleoptera_odb12` BUSCOs: 3,603 assigned to C1–C7 or CX and 126 reported as
`unassigned`. The latter are excluded from the reference mapping.

## Installation

```bash
cd /Users/kh18/code/busco-alg-painter
python3 -m pip install -e .
```

Installed commands:

```text
busco-alg-painter
bap
diptera-busco-painter
dbp
merian-busco-painter
mbp
buscopainter
plot-buscopainter
```


## Single assembly mode

Run the complete mapping and plotting workflow:

```bash
busco-alg-painter run \
  --query-table full_table.tsv \
  --profile coleoptera \
  --prefix output/
```

The command works with all four profiles: `merian`, `diptera`,
`brachycera` and `coleoptera`.

`--profile auto` reads the BUSCO dataset header:

- `lepidoptera_odb10` and `lepidoptera_odb12` select `merian` with the
  matching reference table. Explicit `--profile merian` also uses the
  dataset recorded in the header and defaults to `lepidoptera_odb12` when
  the lineage header is missing.
- `coleoptera_odb12` selects `coleoptera`
- `diptera_odb12` selects `diptera`, or `brachycera` when an accession, taxid
  or taxonomy string establishes Brachycera membership

Use `--profile diptera` or `--profile brachycera` to bypass taxonomic detection
and force a particular compatible reference.

For example:

```bash
busco-alg-painter run \
  --query-table full_table.tsv \
  --profile auto \
  --accession GCA_965649395.1 \
  --prefix output/ \
  --write-summary
```

Without an accession, provide a local FASTA index for true scaffold lengths:

```bash
busco-alg-painter run \
  --query-table full_table.tsv \
  --profile merian \
  --lengths assembly.fa.fai \
  --assembly-mode draft \
  --prefix output/
```

When `--accession` is supplied, chromosome lengths and public GenBank
accessions are obtained from the NCBI Datasets API. In keeping with EBP
"assigned to chromosomes" accounting, each plotted chromosome length is the
assembled chromosome sequence plus scaffolds assigned to that chromosome whose
exact placement is unknown.

Those unlocalised scaffolds are appended to the chromosome in a pseudo-layout and is hatched in the plot so it cannot be mistaken for a
known physical placement. The BUSCO coordinates are offset into the
appended region. `sequence_layout.tsv` records every source sequence,
offset and placement status. Unplaced scaffolds are recorded as excluded and
are not added to a chromosome.

Accurate plots require either `--accession` or `--lengths`. An exploratory plot
may opt into last-BUSCO length estimates with `--allow-estimated-lengths`, but
such a plot cannot include sequences without BUSCOs and must not be treated as
having true chromosome lengths.

## BUSCO compatibility checks

The check uses the lineage dataset named by `# The lineage dataset is:` in the
BUSCO table header; it does not require a particular value in the
`# BUSCO version is:` header. BUSCO identifiers are lineage-dataset-specific,
so a profile/input mismatch is an error rather than a warning:

```text
BUSCO table reports coleoptera_odb12, but profile 'merian'
expects lepidoptera_odb12
```

`--allow-lineage-mismatch` is available for a reference table known to be
compatible with a differently named BUSCO dataset.

## Outputs

`run` produces:

- `all_location.tsv`
- `chrom_lengths.tsv` when `--accession` is used
- `sequence_layout.tsv` when `--accession` is used
- `summary.tsv` when `--write-summary` is used
- PNG and SVG plots
- `metadata.json`, describing the completed plot's assembly, profile, BUSCO
  dataset, reference, painter version and image/assignment filenames

For Genome Notes, run the painter with
`--prefix /path/to/gn_assets/algs/<ToLID>/ --accession <GCA_accession>`.
GNB reads the prepared PNG, `all_location.tsv` and `metadata.json` from this
directory; it does not select references or rerun the analysis. Use a separate
output directory for each assembly result.

The standardized location columns are:

```text
buscoID    query_chr    position    assigned_alg    status    source_sequence    sequence_role    position_status
```

`chrom_lengths.tsv` retains the human-readable megabase value and includes
exact base-pair totals, localized and unlocalized subtotals, and the number of
unlocalized scaffolds. `Assigned_Molecule` retains the assembled chromosome's
NCBI `chr_name` (for example, `1`, `X` or `Y`). Plotting uses the exact base-pair
column.

For backward compatibility, `plot` can also read `all_location.tsv` files
created by older versions of the Merian painter, where the assignment column
was named `assigned_chr`. New output uses `assigned_alg`.

The lower-level commands are:

```bash
busco-alg-painter paint --help
busco-alg-painter plot --help
```

## Plot controls

For `diptera`, `brachycera` and `coleoptera`, NCBI-assigned sex chromosomes are
labelled `X` or `Y` beside their bars, including chromosomes without BUSCO hits.
Numbered assignments such as `X1` and `X2` retain their numbers. These labels use
`Assigned_Molecule` from `chrom_lengths.tsv`, populated by `--accession`; they
are independent of ALG assignments and remain visible with
`--no-bar-alg-labels`. When ALG text is enabled, it follows the assigned name in
parentheses, for example `X (CX)`. Merian labels are unchanged.

Older length tables and `.fai` files remain supported but contain no assigned
molecule metadata. Rerun `paint` or `run` with `--accession` to obtain these
labels; sex chromosomes are never inferred from sequence names or ALG colours.

ALG text beside chromosome bars defaults to visible for the `merian` profile
and hidden for every other profile. Override that default while retaining the
chromosome names and colour legend with:

```bash
busco-alg-painter plot \
  --file output/all_location.tsv \
  --profile diptera \
  --bar-alg-labels
```

Chromosome labels can either include every ALG represented by at least
`--label-threshold` BUSCOs or use the dominant assignment in genomic windows:

```bash
busco-alg-painter run \
  --query-table full_table.tsv \
  --profile auto \
  --prefix output/ \
  --label-window-mb 10 \
  --label-window-min-buscos 5 \
  --label-window-min-fraction 0.5
```

Windowing changes only the optional text beside chromosome bars. Every assigned
BUSCO is still drawn at its exact midpoint as a fixed-width graphical line.
Window fractions include unassigned BUSCO hits in the denominator, and tied
leading ALGs are not labelled.

Merian additionally retains the named palettes `merianbow4`, `merianbow`,
`categorical` and `spectrum`:

```bash
busco-alg-painter plot \
  --file output/all_location.tsv \
  --profile merian \
  --palette merianbow4 \
  --prefix output/merian
```

## Custom profiles

Copy one of the TOML files and edit its biological metadata, reference
schema, labels and palette. Relative reference-table paths are resolved from
the custom configuration file:

```bash
busco-alg-painter run \
  --config /path/to/my_profile.toml \
  --query-table full_table.tsv \
  --prefix output/
```

`--reference-table` overrides only the table. `--config` is needed when the
labels, palette or table schema also differ.

## Code and reference table sources

- **BUSCO mapping and plotting scripts**
  [`lstevens17/buscopainter`](https://github.com/lstevens17/buscopainter)
- **Merian element painter and Lepidoptera reference assignments**
  [`charlottewright/lep_busco_painter`](https://github.com/charlottewright/lep_busco_painter)
- **Diptera and Brachycera reference assignments**
  [`Obscuromics/diptera-ALGs`](https://github.com/Obscuromics/diptera-ALGs)
- **Coleoptera reference assignments**
  [`Obscuromics/coleoptera-ALGs`](https://github.com/Obscuromics/coleoptera-ALGs)

The Merian painter's MIT licence and attribution are retained in `LICENSE`.

## Development

Run the test suite without installing:

```bash
PYTHONPATH=src MPLCONFIGDIR=/tmp/busco-alg-painter-mpl \
  python3 -m unittest discover -s tests -v
```
