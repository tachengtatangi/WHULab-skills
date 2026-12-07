#!/usr/bin/env bash
set -euo pipefail
shopt -s nullglob

# Usage: bash run_alphafold3.sh proteins.fasta /absolute/work_dir
#        bash run_alphafold3.sh ready_json_dir /absolute/work_dir --msa-json
PYTHON=/data/jhh/miniconda2/envs/hgt/bin/python
PARAFLY=/data/jhh/biosoft/parafly-r2013-01-21/bin/bin/ParaFly
DOCKER=/usr/bin/docker
OBABEL=/data/jhh/miniconda2/envs/hgt/bin/obabel
IMAGE=alphafold3
DATABASES=/alpha/DataBaseAlpha
WEIGHTS=/alpha/WeightAlpha
MSA_PARALLEL=${MSA_PARALLEL:-25}
BATCH_SIZE=${BATCH_SIZE:-1000}
MAX_TEMPLATE_DATE=2025-12-31
GPU=0

if [[ $# -lt 2 || $# -gt 3 ]]; then
    echo 'Usage: bash run_alphafold3.sh INPUT WORK_DIR [--msa-json]' >&2
    exit 1
fi
source_input=$(realpath "$1")
work=$(realpath -m "$2")
ready=${3:-}
scripts=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
owner=$(id -u):$(id -g)
if [[ $(id -u) == 0 ]]; then
    echo 'Run this script as the submitting user, not with sudo.' >&2
    exit 1
fi
# Preserve supplementary groups used to read shared databases and weights.
container_user=(--user "$owner" --env HOME=/tmp)
for group_id in $(id -G); do
    container_user+=(--group-add "$group_id")
done
[[ -z "$ready" || "$ready" == --msa-json ]]
[[ "$MSA_PARALLEL" =~ ^[1-9][0-9]*$ && "$BATCH_SIZE" =~ ^[1-9][0-9]*$ ]]
if [[ -e "$work" ]]; then
    echo "Work directory already exists; choose a new directory: $work" >&2
    exit 1
fi
for tool in "$PYTHON" "$PARAFLY" "$DOCKER" "$OBABEL"; do
    [[ -x "$tool" ]]
done
[[ -d "$WEIGHTS" ]]
if [[ -z "$ready" ]]; then [[ -d "$DATABASES" ]]; fi
"$DOCKER" image inspect "$IMAGE" > /dev/null

prepare_args=("$source_input" "$work/input")
if [[ -n "$ready" ]]; then prepare_args+=(--msa-json); fi
"$PYTHON" "$scripts/protein_inputs.py" "${prepare_args[@]}"
cd "$work"
inputs=(input/*.json)
protein_count=${#inputs[@]}
echo "Modeling jobs: $protein_count; MSA parallel commands: $MSA_PARALLEL"

if [[ -z "$ready" ]]; then
    mkdir msa_output
    # One command per protein. ParaFly -CPU controls concurrent commands.
    for json in "${inputs[@]}"; do
        name=$(basename "$json" .json)
        mkdir "msa_output/$name"
        command=("$DOCKER" run --rm "${container_user[@]}"
            --volume "$work/input:/af_input:ro"
            --volume "$work/msa_output/$name:/af_output"
            --volume "$DATABASES:/public_databases:ro"
            "$IMAGE" python run_alphafold.py
            "--json_path=/af_input/$(basename "$json")"
            --output_dir=/af_output --db_dir=/public_databases
            --norun_inference "--max_template_date=$MAX_TEMPLATE_DATE")
        printf '%q ' "${command[@]}" >> data_commands.txt
        printf '\n' >> data_commands.txt
    done
    msa_status=0
    "$PARAFLY" -c data_commands.txt -CPU "$MSA_PARALLEL" -failed_cmds msa_failed.commands > zdata.log 2>&1 || msa_status=$?
    if (( msa_status != 0 )); then
        echo "MSA failed; inspect $work/zdata.log and msa_failed.commands" >&2
        exit "$msa_status"
    fi
    "$PYTHON" "$scripts/check_outputs.py" input msa_output msa
    mapfile -d '' msa_jsons < <(find msa_output -type f -name '*_data.json' -print0 | sort -z)
else
    msa_jsons=("${inputs[@]}")
    "$PYTHON" "$scripts/check_outputs.py" input input msa
fi
[[ ${#msa_jsons[@]} -eq "$protein_count" ]]

mkdir -p batches jax_cache
for index in "${!msa_jsons[@]}"; do
    printf -v batch '%03d' "$((index / BATCH_SIZE + 1))"
    mkdir -p "batches/batch_$batch/input" "batches/batch_$batch/model_output"
    # Hard links avoid duplicating large MSA JSON content on the same filesystem.
    ln "${msa_jsons[$index]}" "batches/batch_$batch/input/$(basename "${msa_jsons[$index]}")"
done
for batch_dir in batches/batch_*; do
    command=("$DOCKER" run --rm "${container_user[@]}"
        --volume "$work/$batch_dir/input:/af_input:ro"
        --volume "$work/$batch_dir/model_output:/af_output"
        --volume "$work/jax_cache:/jax_cache"
        --volume "$WEIGHTS:/models:ro" --gpus "device=$GPU"
        "$IMAGE" python run_alphafold.py
        --input_dir=/af_input --output_dir=/af_output
        --model_dir=/models --norun_data_pipeline
        --jax_compilation_cache_dir=/jax_cache "--max_template_date=$MAX_TEMPLATE_DATE")
    printf '%q ' "${command[@]}" >> infer_commands.txt
    printf '\n' >> infer_commands.txt
done
infer_status=0
"$PARAFLY" -c infer_commands.txt -CPU 1 -failed_cmds infer_failed.commands > zinfer.log 2>&1 || infer_status=$?
if (( infer_status != 0 )); then
    echo "Inference failed; inspect $work/zinfer.log and infer_failed.commands" >&2
    exit "$infer_status"
fi
"$PYTHON" "$scripts/check_outputs.py" input batches model

mkdir AllPdb
while IFS= read -r -d '' cif; do
    name=$(basename "$cif" _model.cif)
    "$OBABEL" -i cif "$cif" -o pdb -O "AllPdb/$name.pdb"
    [[ -s "AllPdb/$name.pdb" ]]
done < <(find batches -type f -name '*_model.cif' -print0 | sort -z)
pdbs=(AllPdb/*.pdb)
[[ ${#pdbs[@]} -eq "$protein_count" ]]

# Authorized policy: delete only this run's data JSON after every model succeeds.
# User-supplied JSON sources outside work are never changed.
if (( protein_count > 500 )); then
    echo 'All final models verified. Removing generated MSA data JSON:'
    find "$work" -type f -name '*_data.json' -print -delete
fi
echo "Completed $protein_count models. PDB directory: $work/AllPdb"
