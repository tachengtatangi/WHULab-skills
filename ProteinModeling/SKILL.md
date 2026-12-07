---
name: proteinmodeling
description: Model proteins from multi-sequence FASTA with local AlphaFold3 or ESMFold2-Fast. Prepare per-protein JSON, run CPU-only MSA on server 5290 with Singularity or parallel CPU MSA and sequential single-GPU inference, split MSA between the GPU host and 5290 then merge for inference when the user asks, or organize existing MSA JSON for inference. Use for protein structure prediction and batch protein modeling (蛋白建模、蛋白结构预测、批量建模); use database skills for retrieving existing structures.
---

# ProteinModeling

Use the reusable scripts below and native, inspectable Docker/Singularity/ParaFly commands. The display name is `ProteinModeling`; the skill identifier is `proteinmodeling`. This single copy is shared by Codex, Claude Code and agy via ~/.agents/skills.

## GPU host tools and defaults

- General Python: `/data/jhh/miniconda2/envs/hgt/bin/python`.
- SeqKit: `/data/jhh/miniconda2/envs/hgt/bin/seqkit`.
- ParaFly: `/data/jhh/biosoft/parafly-r2013-01-21/bin/bin/ParaFly`.
- Docker: `/usr/bin/docker`; image: `alphafold3`.
- AF3 databases: `/alpha/DataBaseAlpha`; weights: `/alpha/WeightAlpha`.
- Open Babel: `/data/jhh/miniconda2/envs/hgt/bin/obabel`.
- ESM Python: `/data/jhh/miniconda2/envs/esmfold2/bin/python`.
- Hardware observed: 192 physical cores / 384 logical CPUs, one RTX 3090 (24 GB).
- AF3 MSA: `ParaFly -CPU 25`, meaning 25 concurrent commands, one protein per command. Preserve the installed AF3 internal MSA thread settings unless the user changes them; 25 is not a cap on total CPU use.
- AF3 inference: one GPU process at a time; `--input_dir` per batch, default at most 1,000 proteins per batch. One batch when there are at most 1,000 proteins. Share the run's JAX compilation directory across batches.
- AF3 template cutoff: `2025-12-31`; new FASTA JSON: one chain A, seed `[1]`, version 1.
- Run Docker MSA and inference as the submitting user with `--user "$(id -u):$(id -g)"`, `--env HOME=/tmp`, and one `--group-add` per group from `id -G`. Outputs and JAX cache files are created with that user's identity; do not run the entire script with sudo or use routine post-run chown.
- Mount inputs, outputs, databases, weights and JAX cache at `/af_input`, `/af_output`, `/public_databases`, `/models` and `/jax_cache`, never below `/root`; update all AF3 path flags accordingly, including `--db_dir`. Keep inputs, databases and weights read-only.
- Before starting, verify that the submitting user can traverse/read the shared database and weight directories and their required files, and write the output directory. `/alpha/WeightAlpha` was observed as `drwxr--r--` owned by jhh: other users need administrator-provided group/ACL access. Do not silently fall back to root or broaden shared-directory permissions.
- Existing root-owned outputs need a separately scoped one-time repair. Previously generated command files retain their old Docker options; inspect and update them before recovery, preserving ParaFly completion records. New commands capture the user generating them and must not be reused by another user unchanged.

## Inspect the request

Translate Chinese requests into English before answering. State the method, input path, output path, sequence/job count and visible execution command. Default to AlphaFold3 when the user requests this local MSA workflow; use ESMFold2 when requested. If method choice is material and unclear, ask while inspecting input.

Read-only input inspection and script preparation may proceed immediately. For execution, honor the user's existing authorization; if only a review or script creation was requested, do not start a modeling run. Follow environment-required escalation for Docker, sudo or paths outside writable roots. Never install packages or download weights without authorization.

Use SeqKit to inspect FASTA headers and count records. The shared script uses the visible native command `seqkit fx2tab --no-qual --seq-type protein INPUT`. For manual duplicate inspection:

```bash
/data/jhh/miniconda2/envs/hgt/bin/seqkit seq -n proteins.fasta | sort | uniq -d
```

Stop and report duplicate full headers, empty sequences, invalid residues or collisions in output filenames before writing protein inputs. Keep complete headers in JSON names and ESM confidence tables. Filename normalization changes case, spaces and unsupported characters only for filesystem use; report collisions rather than silently renaming. Distinct headers with identical amino acid sequences remain distinct jobs.

These scripts predict one protein chain per job. Multi-sequence FASTA records are separate monomers, not subunits of a complex. Do not silently transform multimer or ligand JSON into monomer inputs.

Use a fresh, explicitly chosen output directory. Do not move user input FASTA or change user-supplied JSON files. Existing result directories require inspection before reuse; the end-to-end scripts reject existing directories.

## Server 5290: CPU-only AlphaFold3 MSA

On SSH host `5290` (hostname `NF5290`), use `scripts/run_af3_msa_5290.sh` for FASTA-to-MSA jobs. Do not use the Docker/GPU end-to-end script or ESMFold2 on this CPU-only host. The existing GPU-host workflow remains available on the GPU server.

Verified paths and hardware:

- Singularity/Apptainer: `/usr/bin/singularity` (Apptainer 1.5.3).
- AF3 image: `/nvme/AF3/alphafold3.sif`; entrypoint: `python /app/alphafold/run_alphafold.py`.
- Databases: `/nvme/AF3/DataBaseAlpha`, including `mmcif_files` and `pdb_seqres_2022_09_28.fasta`.
- Python, SeqKit and ParaFly use the same absolute paths listed for the GPU host above.
- 192 physical cores / 384 logical CPUs; approximately 503 GiB RAM; no GPU.
- **Default `MSA_PARALLEL=20`, explicitly requested by the user.** This is 20 concurrent proteins, not a total CPU thread limit. Preserve the image's internal thread defaults: four concurrent protein database searches, each with Jackhmmer defaulting to 8 threads. At 20 jobs, searches can request roughly 640 threads plus overhead; inspect CPU load and memory before large runs. Do not silently change the user-selected concurrency.
- No GPU flag, model weights, Docker, sudo or ownership restoration is needed for this Singularity MSA workflow; outputs belong to the invoking user.

Run on 5290 with a fresh output directory, preferably under `/nvme/jhh/`:

```bash
SKILL_DIR=/home/jhh/.agents/skills/ProteinModeling
MSA_PARALLEL=20 bash "$SKILL_DIR/scripts/run_af3_msa_5290.sh" /absolute/proteins.fasta /nvme/jhh/Tmp/ProteinMSA
```

For a detached run:

```bash
setsid nohup bash "$SKILL_DIR/scripts/run_af3_msa_5290.sh" /absolute/proteins.fasta /nvme/jhh/Tmp/ProteinMSA > /nvme/jhh/Tmp/ProteinMSA.log 2>&1 < /dev/null &
```

The script validates FASTA and prepares `input/` using the shared parser, writes one native Singularity command per protein to `data_commands.txt`, runs ParaFly with `-CPU 20`, and validates output names, sequences and counts with `check_outputs.py`. MSA and template results are in `msa_output/`; the stage log is `zdata.log`. All `*_data.json` files are retained regardless of job count because these are the required handoff to GPU inference. No structure prediction, PDB conversion or cleanup runs here.

For recovery, inspect failed commands and rerun the same `data_commands.txt` from the work directory using the explicit ParaFly executable and desired `-CPU`; retain its `.completed` file. Then rerun:

```bash
/data/jhh/miniconda2/envs/hgt/bin/python "$SKILL_DIR/scripts/check_outputs.py" /nvme/jhh/Tmp/ProteinMSA/input /nvme/jhh/Tmp/ProteinMSA/msa_output msa
```

Transfer only the selected run's `msa_output/` tree to the GPU host, then invoke the existing `run_alphafold3.sh TRANSFERRED_MSA_DIR NEW_WORK_DIR --msa-json` there. Transfer is performed when requested, using explicit source and destination paths. Do not mix outputs from different runs. The greater-than-500 cleanup policy below applies only after successful GPU inference, never to this CPU-only MSA stage or its external source files.

## Two-host split: MSA on GPU host + 5290, inference on GPU host

Use only when the user asks to split MSA across both servers. The user chooses how many records run locally (`N_LOCAL`, first N records) and the concurrency on each side; defaults are `LOCAL_PARALLEL=40` (Docker, GPU host) and `REMOTE_PARALLEL=25` (Singularity, 5290). 5290 does not mount `/alpha`, so its base directory must be under `/nvme/jhh/` (e.g. `/nvme/jhh/Tmp/<Run>`). The GPU host is 5280 (`/alpha`); run this script there.

```bash
SKILL_DIR=/home/jhh/.agents/skills/ProteinModeling
LOCAL_PARALLEL=40 REMOTE_PARALLEL=25 \
setsid nohup bash "$SKILL_DIR/scripts/run_af3_two_hosts.sh" /absolute/proteins.fasta \
    /alpha/.../ProteinModeling /nvme/jhh/Tmp/ProteinModeling 1000 \
    > /alpha/.../ProteinModeling/pipeline.log 2>&1 < /dev/null &
```

Stages (each verified with `check_outputs.py`; finished stages leave a `msa_ok`/`merge_ok` marker so rerunning the same command resumes):

1. `seqkit range` splits the FASTA into `split_local.fasta` / `split_remote.fasta` in the local base; counts must add up to the input.
2. The remote part is rsynced to 5290 and `run_af3_msa_5290.sh` is started there detached (`MSA_PARALLEL=$REMOTE_PARALLEL`), writing `MSA_remote/`, `MSA_remote.log` and its exit status to `MSA_remote.exit`. The remote start uses `ssh -n` and `cd DIR || exit 1; setsid -f bash -c '...' >/dev/null 2>&1 </dev/null`, so ssh returns immediately (fixed 2026-11-10; the old `cd DIR && setsid nohup ... &` form backgrounded a subshell that held ssh's stdout and blocked the local MSA until the remote one finished). It uses the skill copy at `REMOTE_SCRIPTS` (default `/home/jhh/.agents/skills/ProteinModeling/scripts` on 5290, which must exist there).
3. Local MSA in `MSA_local/`, same Docker command as `run_alphafold3.sh`, running directly with the submitting user's UID/GID and supplementary groups.
4. Poll 5290 every `POLL` seconds (default 300) for `MSA_remote.exit`; non-zero stops the run. Rsync `input/`, `msa_output/`, logs into local `MSA_remote/` with `--no-owner --no-group` so local files belong to the receiving user, then verify.
5. Hard-link both sides' inputs and `*_data.json` into `MSA_all/{input,msa}` and verify the full set (catches filename collisions across the two halves).
6. `run_alphafold3.sh MSA_all/msa Infer --msa-json`; models in `Infer/AllPdb`. Its greater-than-500 cleanup removes only the data JSON copies inside `Infer/`; the hard-linked MSA in `MSA_local/`, `MSA_remote/`, `MSA_all/` are kept until the user removes them. The 5290 copy also remains; tell the user so they can delete it.

Monitor that the 5290 Singularity jobs actually start (`MSA_remote.log`, `zdata.log`, running processes) before leaving the run unattended. Data JSON is about 30 MB per protein; check free space on both hosts for large runs.

## AlphaFold3 from FASTA

Resolve `SKILL_DIR` to the directory containing this SKILL.md. Run:

```bash
bash "$SKILL_DIR/scripts/run_alphafold3.sh" /absolute/proteins.fasta /absolute/ProteinModel
```

For a detached run, show and execute the complete pipeline command:

```bash
setsid nohup bash "$SKILL_DIR/scripts/run_alphafold3.sh" /absolute/proteins.fasta /absolute/ProteinModel > /absolute/ProteinModel.log 2>&1 < /dev/null &
```

The linear workflow is:

1. Inspect all FASTA records and prepare one JSON per protein in `input/`.
2. Generate `data_commands.txt`, one MSA Docker invocation per protein, then run ParaFly with 25 concurrent commands. MSA output goes to `msa_output/`; logs to `zdata.log`.
3. Check that MSA data JSON counts equal original FASTA counts; also compare job identities and sequences. Stop on any failure, missing, extra or duplicate output.
4. Hard-link MSA JSON into `batches/batch_001/input/`, etc., avoiding duplicated file content. Generate `infer_commands.txt` using `--input_dir`, and execute it with ParaFly `-CPU 1`. Inference log: `zinfer.log`.
5. Verify one nonempty final `*_model.cif` per input job, and convert final models to `AllPdb/` with Open Babel. Keep native CIF models and confidence outputs.
6. If the original input contains **more than 500 proteins**, automatically delete all `*_data.json` files inside this run's work directory, including MSA outputs, inference input links and inference-written copies, **only after every inference and PDB conversion succeeds and output checks pass**. With exactly 500 or fewer, retain them. If any stage fails, retain data JSON. Never delete user-supplied JSON sources outside the work directory or intermediate candidate models under this cleanup rule.

`MSA_PARALLEL` and `BATCH_SIZE` may be changed explicitly without editing a script:

```bash
MSA_PARALLEL=25 BATCH_SIZE=1000 bash "$SKILL_DIR/scripts/run_alphafold3.sh" proteins.fasta /absolute/ProteinModel
```

Do not launch competing inference jobs on the single GPU. A batch means sequential proteins within one model process, not simultaneous GPU folding. Batch size does not solve memory failures for an individual long protein.

## AlphaFold3 with existing MSA JSON

Accept a single ready JSON or a directory containing `*_data.json` (searched recursively); if none match, use top-level `*.json`. Inspect directory contents first: a mixed collection or duplicates from previous inference runs needs a clearly selected source directory.

```bash
bash "$SKILL_DIR/scripts/run_alphafold3.sh" /absolute/ready_json_dir /absolute/ProteinModel --msa-json
```

This skips MSA. Validate one protein chain per JSON with populated `unpairedMsa`, `pairedMsa` and `templates` (explicit empty values are allowed). Copy into the work directory, preserving seeds and JSON settings. Embed external MSA/template paths into the copied JSON so Docker paths stay valid. Organize batches and infer as above. Here the original job count is the number of supplied monomer JSON files; apply the same greater-than-500 cleanup threshold to work copies only.

## ESMFold2 from FASTA

Source workflows inspected: `/data/jhh/biosoft/EsmFold2/runModel.py` and `runESMC.py`. The former predicts structures with `biohub/ESMFold2-Fast`; the latter produces embeddings only and is not a structure predictor.

Use the installed `esmfold2` environment, cached `biohub/ESMFold2-Fast` / `biohub/ESMC-6B` weights, bf16 ESMC, chunk size 16, three loops, 50 sampling steps, one diffusion sample and random seed 1:

```bash
HF_HUB_OFFLINE=1 CUDA_VISIBLE_DEVICES=0 /data/jhh/miniconda2/envs/esmfold2/bin/python "$SKILL_DIR/scripts/run_esmfold2.py" /absolute/proteins.fasta /absolute/ESMFold2
```

The script validates/counts FASTA using SeqKit, loads models once, and predicts each protein sequentially. ESMC moves to host RAM before folding and returns to GPU for the next protein, preserving the original script's memory-saving separation without discarding reusable weights. It writes one PDB and confidence NPZ per protein plus `confidence.tsv`, retaining full headers. ESMFold2 does not run the AF3 MSA stage and the AF3 data JSON cleanup rule does not apply.

## Failures, inspection and reporting

Report the visible error and failed protein/job. Do not automatically lower scientific settings, truncate sequences or proceed with incomplete MSA results. For AF3, inspect `zdata.log`, `zinfer.log` and ParaFly's stage-specific failed command files. ParaFly's native `.completed` files allow rerunning the same command files; do not delete them during recovery. Re-run output validation and the remaining stages explicitly instead of rerunning preparation into an existing directory. After greater-than-500 cleanup, inference reruns require regenerating MSA JSON or new supplied JSON.

Report FASTA/JSON input count, verified MSA count if applicable, final model count, output directory, log paths, and whether data JSON was retained or removed. GPU predictions are not validated merely by passing script syntax checks; state what was actually executed.
