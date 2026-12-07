# Prepare An Identify Directory

Use `scripts/prepare_identify.sh` to create a Sensommatic `Identify/` structure from a directory of genome FASTA files.

## Naming

Standard files named `Genus_species.fna[.gz]`, `.fa[.gz]`, or `.fasta[.gz]` are converted to a six-letter abbreviation:

```text
Homo_sapiens.fna -> Homsap/Homsap.fna
```

Nonstandard filenames require a tab-delimited mapping:

```text
genome_file	species_name
GCF_000001405.40_genomic.fna.gz	Homo_sapiens
```

The script performs a complete preflight before modifying files. It stops on abbreviation collisions, duplicate mappings, unsupported filenames, invalid gzip files, or existing target directories.

## Confirm the query

Ask which family or families the user wants, show the proposed reference source, and wait for their confirmation before extracting the query. For mammals, the bundled file is the unmodified [Sensommatic MammalReceptors.fa at commit 74327ff](https://github.com/GMHughes/Sensommatic/blob/74327ff3f7cfc54a17abeb9b2be6c90cff6420e7/ReferenceFiles/MammalReceptors.fa). For other taxa or a custom reference, confirm the relevant nucleotide FASTA with the user.

After confirmation, extract a project-local query and report its record count. Supported labels are OR, TAS1R, TAS2R, TAAR, V1R, V2R, and OPN (opsins and rhodopsins). For multiple families, extract each confirmed subset and concatenate the FASTA files into one query.

```bash
bash scripts/select_mammal_query.sh TAS2R TAS2R.query.fasta
```

## Prepare Identify

Run preflight and review `Identify.prepare.tsv`:

```bash
bash scripts/prepare_identify.sh Genomes Identify mapping.tsv
```

Apply with the confirmed query as argument 4. Use `""` as argument 3 when no species mapping is needed.

```bash
APPLY=1 bash scripts/prepare_identify.sh Genomes Identify mapping.tsv TAS2R.query.fasta
```

The script copies the query into each species directory as `MammalReceptors.fa`, the filename read by Sensommatic.

For `.gz` inputs, the approved behavior is `gzip -d`: the source compressed file is removed after successful decompression.

The generated `Identify/commands.txt` follows the official Sensommatic command:

```bash
cd Homsap && perl sensommatic.pl Homsap.fna >> Homsap.sen.fa
```

Do not start `commands.txt` without explicit confirmation. Before rerunning a command, stop if its `.sen.fa` already exists and is nonempty, because `>>` would append duplicate results.
