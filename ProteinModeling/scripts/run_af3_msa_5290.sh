#!/usr/bin/env bash
set -euo pipefail
shopt -s nullglob

# CPU-only AF3 MSA/template search on 5290; one FASTA record per job.
PYTHON=/data/jhh/miniconda2/envs/hgt/bin/python
PARAFLY=/data/jhh/biosoft/parafly-r2013-01-21/bin/bin/ParaFly
SINGULARITY=/usr/bin/singularity
IMAGE=/nvme/AF3/alphafold3.sif
DATABASES=/nvme/AF3/DataBaseAlpha
MSA_PARALLEL=${MSA_PARALLEL:-20}
MAX_TEMPLATE_DATE=2025-12-31

if [[ $# -ne 2 ]]; then
    echo 'Usage: bash run_af3_msa_5290.sh proteins.fasta /absolute/work_dir' >&2
    exit 1
fi
source_input=$(realpath "$1")
work=$(realpath -m "$2")
scripts=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
[[ "$MSA_PARALLEL" =~ ^[1-9][0-9]*$ ]]
if [[ -e "$work" ]]; then
    echo "Work directory already exists; choose a new directory: $work" >&2
    exit 1
fi
for tool in "$PYTHON" "$PARAFLY" "$SINGULARITY"; do
    [[ -x "$tool" ]]
done
[[ -r "$IMAGE" && -d "$DATABASES/mmcif_files" ]]
for database in bfd-first_non_consensus_sequences.fasta mgy_clusters_2022_05.fa \
    uniprot_all_2021_04.fa uniref90_2022_05.fa \
    nt_rna_2023_02_23_clust_seq_id_90_cov_80_rep_seq.fasta \
    rfam_14_9_clust_seq_id_90_cov_80_rep_seq.fasta \
    rnacentral_active_seq_id_90_cov_80_linclust.fasta pdb_seqres_2022_09_28.fasta; do
    [[ -s "$DATABASES/$database" ]] || { echo "Missing database: $DATABASES/$database" >&2; exit 1; }
done

"$PYTHON" "$scripts/protein_inputs.py" "$source_input" "$work/input"
cd "$work"
inputs=(input/*.json)
protein_count=${#inputs[@]}
echo "MSA jobs: $protein_count; parallel commands: $MSA_PARALLEL"
mkdir msa_output
for json in "${inputs[@]}"; do
    name=$(basename "$json" .json)
    mkdir "msa_output/$name"
    command=("$SINGULARITY" exec --cleanenv
        --bind "$work/input:/af_input:ro"
        --bind "$work/msa_output/$name:/af_output"
        --bind "$DATABASES:/public_databases:ro"
        "$IMAGE" python /app/alphafold/run_alphafold.py
        "--json_path=/af_input/$(basename "$json")"
        --output_dir=/af_output --db_dir=/public_databases
        --run_data_pipeline --norun_inference "--max_template_date=$MAX_TEMPLATE_DATE")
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
echo "Completed $protein_count MSA jobs. Retained all data JSON: $work/msa_output"
