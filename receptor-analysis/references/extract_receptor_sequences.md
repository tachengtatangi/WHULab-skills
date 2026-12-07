# Extract And Filter Receptor Sequences

Run from the project directory containing `Identify/`.

## Inputs

- Default input: `Identify/<species>/<species>.sen.fa`
- Default output: `Seqs/`
- T2R header filters:
  - intact candidates: a `_TAS2R` or `_T2R` label and `_functional_`
  - native pseudogenes: a `_TAS2R` or `_T2R` label and `_pseudogene_`

Inspect the input headers and list existing `Seqs/` outputs before running.

## Reusable T2R Workflow

Use the scripts in this order:

```bash
OVERWRITE=1 bash scripts/01_extract_filter_length.sh Identify Seqs
bash scripts/02_dedup_cds.sh Seqs
bash scripts/03_deeptmhmm_and_pseudo.sh Identify Seqs
```

Copy the scripts from this skill into the analysis directory when the user wants a local, editable workflow. Do not rewrite them for each project.

### Step 1: Extract And Filter Length

- Extract functional TAS2R CDS.
- Rename records as `<species>_<number>`.
- Translate intact candidates with `seqkit translate --trim -w 0`.
- Keep proteins at least 270 aa in `Seqs/total.*`.
- Hold shorter functional candidates for later inclusion in pseudo.

### Step 2: Deduplicate CDS

- Compare exact CDS only within each species.
- Keep the first record and remove later exact-CDS copies.
- Do not add removed duplicates to pseudo.
- Keep identical peptides when their CDS differ.

### Step 3: DeepTMHMM And Pseudo

- Run DeepTMHMM on the current `Seqs/total.pep.fasta`.
- Keep only records with exactly seven predicted TMRs.
- Add explicit non-7TM predictions to pseudo.
- Stop if any input ID lacks a prediction.
- Add native Sensommatic pseudogenes and the short functional candidates.
- Rename pseudo records as `<species>_pseudo_<number>`.
- Translate pseudo with `seqkit translate -w 0`; retain internal and terminal `*`.
- Write all four final FASTA files with one complete sequence per line (`-w 0`).

To test parsing without running DeepTMHMM, provide an existing GFF3:

```bash
bash scripts/03_deeptmhmm_and_pseudo.sh Identify Seqs test_TMRs.gff3
```

## Fixed Public Outputs

```text
Seqs/total.cds.fasta
Seqs/total.pep.fasta
Seqs/total.pseudo.cds.fasta
Seqs/total.pseudo.pep.fasta
Seqs/report/
Seqs/DeepTMHMM/
```

Intermediate data are kept in `Seqs/.receptor_work/`.

## Required Validation

Confirm:

- functional CDS and peptide IDs are identical and in the same order;
- all final functional proteins are at least 270 aa;
- final functional CDS have no within-species exact duplicates;
- every final functional protein has exactly seven predicted TMRs;
- short and non-7TM candidates entered pseudo;
- exact-CDS duplicate copies did not enter pseudo;
- pseudo CDS and peptide IDs match;
- all four final FASTA files contain one sequence line per record;
- the count summary is conserved.
