---
name: receptor-analysis
description: Extract and quality-filter OR, TAS1R/T1R, or TAS2R/T2R receptor CDS and proteins from Sensommatic Identify directories; confirm the target receptor family, select its reference query, and prepare Identify directories from genome FASTA files; run length filtering, within-species CDS deduplication, DeepTMHMM 7TM filtering, pseudogene collection.
---

# Receptor Analysis

Use readable shell workflows and reuse the bundled scripts instead of rewriting them.

## Choose The Sub-Workflow

- Identify receptors from genome FASTA files: ask which receptor family or families to identify, state the proposed query source, and obtain the user’s confirmation before creating the query. Use the confirmed family subset of the bundled mammalian reference or a confirmed custom nucleotide reference. Read `references/prepare_identify.md`.
- Extract and filter receptor sequences: read `references/extract_receptor_sequences.md`.
- Model protein structures: use the standalone [ProteinModeling skill](../ProteinModeling/SKILL.md).

## Required Communication

- If the user writes in Chinese, translate the request to English before answering.
- State the input directory, receptor type, per-species FASTA pattern, and output directory.
- List existing outputs before setting `OVERWRITE=1`.
- Show the exact Sensommatic, DeepTMHMM, Docker, GPU, ParaFly, or `nohup` command before running it.
- Ask for explicit confirmation before starting Sensommatic, DeepTMHMM, Docker, GPU, ParaFly, or long `nohup` jobs.

## Safety

- Do not delete existing `Identify/`, `Seqs/`, `Function/`, `ProteinModel/`, `AllPdb/`, or `Vina/` contents without listing exact paths and asking first.
- Treat missing DeepTMHMM predictions as technical failures, not pseudogenes.
- Keep exact-CDS deduplication within species.
- Do not place exact-CDS duplicate copies into the pseudogene set.
- For AlphaFold3 modeling, follow ProteinModeling; ownership restoration is automatic.
