# WHULab Bioinformatics Skills

[简体中文](README.zh-CN.md)

This repository contains our lab's bioinformatics skills for receptor identification and protein structure prediction. Each skill includes workflow instructions, scripts, and any reference files it uses. Start with the relevant `SKILL.md`.

| Skill | Inputs | What it does |
| --- | --- | --- |
| [Receptor identification](receptor-analysis/SKILL.md) | Genome FASTA files, species names, and target receptor families | Selects family-specific queries from the Sensommatic mammalian reference and prepares the `Identify/` directories and command list. The TAS2R workflow also filters sequences by length, removes identical CDS copies within each species, screens for seven transmembrane domains, and collects pseudogenes. |
| [Protein structure prediction](ProteinModeling/SKILL.md) | Protein FASTA or existing AlphaFold3 MSA JSON files | Runs batch single-chain structure prediction with AlphaFold3 or ESMFold2-Fast. At our lab, AlphaFold3 can run CPU-based MSA generation on 5290 and GPU inference on 5280. |

For receptor identification, confirm the target family and reference source before generating the query and command list. Check the commands and concurrency before launching the jobs. [Receptor identification setup](receptor-analysis/references/prepare_identify.md)

The scripts use software, container, database, and host paths configured for our lab servers. Check those paths before running the workflows elsewhere.
