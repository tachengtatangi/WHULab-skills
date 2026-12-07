#!/usr/bin/env bash
# Split AF3 MSA between the GPU host (Docker, this machine) and 5290 (Singularity),
# merge both MSA sets here, then run inference here with run_alphafold3.sh --msa-json.
# Usage: bash run_af3_two_hosts.sh proteins.fasta /absolute/local_base /absolute/remote_base N_LOCAL
#   The first N_LOCAL records run on this host, the rest on $REMOTE.
# Rerunning resumes: stages with an *_ok marker are skipped; unfinished existing dirs stop the run.
set -euo pipefail
shopt -s nullglob

PYTHON=/data/jhh/miniconda2/envs/hgt/bin/python
SEQKIT=/data/jhh/miniconda2/envs/hgt/bin/seqkit
PARAFLY=/data/jhh/biosoft/parafly-r2013-01-21/bin/bin/ParaFly
DOCKER=/usr/bin/docker
IMAGE=alphafold3
DATABASES=/alpha/DataBaseAlpha
MAX_TEMPLATE_DATE=2025-12-31
LOCAL_PARALLEL=${LOCAL_PARALLEL:-40}
REMOTE_PARALLEL=${REMOTE_PARALLEL:-25}
REMOTE=${REMOTE:-5290}
REMOTE_SCRIPTS=${REMOTE_SCRIPTS:-/home/jhh/.agents/skills/ProteinModeling/scripts}
POLL=${POLL:-300}

if [[ $# -ne 4 ]]; then
    echo 'Usage: bash run_af3_two_hosts.sh proteins.fasta /absolute/local_base /absolute/remote_base N_LOCAL' >&2
    exit 1
fi
source_input=$(realpath "$1")
base=$(realpath -m "$2")
remote_base=$3
n_local=$4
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
ssh_remote() { ssh -n -o BatchMode=yes "$REMOTE" "$@"; }
log() { echo "[$(date '+%F %T')] $*"; }
[[ "$n_local" =~ ^[1-9][0-9]*$ && "$remote_base" == /* ]]
[[ "$LOCAL_PARALLEL" =~ ^[1-9][0-9]*$ && "$REMOTE_PARALLEL" =~ ^[1-9][0-9]*$ ]]

# 1. Split FASTA; both parts must add up to the input.
mkdir -p "$base"
total=$("$SEQKIT" fx2tab -n "$source_input" | wc -l)
(( n_local < total )) || { echo "N_LOCAL ($n_local) must be smaller than record count ($total)" >&2; exit 1; }
if [[ ! -s "$base/split_remote.fasta" ]]; then
    "$SEQKIT" range -r "1:$n_local" "$source_input" > "$base/split_local.fasta"
    "$SEQKIT" range -r "$((n_local + 1)):-1" "$source_input" > "$base/split_remote.fasta"
fi
n1=$("$SEQKIT" fx2tab -n "$base/split_local.fasta" | wc -l)
n2=$("$SEQKIT" fx2tab -n "$base/split_remote.fasta" | wc -l)
(( n1 + n2 == total )) || { echo "Split counts $n1 + $n2 != $total" >&2; exit 1; }
log "Input $total proteins: local $n1 (ParaFly -CPU $LOCAL_PARALLEL), $REMOTE $n2 (-CPU $REMOTE_PARALLEL)"

# 2. Start remote MSA detached; its exit status goes to MSA_remote.exit.
#    Detach with `setsid -f` and redirect its fds. Do NOT write `cd DIR && cmd ... &`:
#    bash backgrounds the whole `cd && cmd` list as a subshell that keeps ssh's
#    stdout/stderr open, so ssh blocks until the remote MSA finishes.
if ! ssh_remote "test -e $remote_base/MSA_remote || test -e $remote_base/MSA_remote.exit"; then
    ssh_remote "mkdir -p $remote_base"
    rsync -a "$base/split_remote.fasta" "$REMOTE:$remote_base/"
    ssh_remote "cd $remote_base || exit 1; setsid -f bash -c 'MSA_PARALLEL=$REMOTE_PARALLEL bash $REMOTE_SCRIPTS/run_af3_msa_5290.sh split_remote.fasta $remote_base/MSA_remote > MSA_remote.log 2>&1; echo \$? > MSA_remote.exit' > /dev/null 2>&1 < /dev/null"
    log "Remote MSA started: $REMOTE:$remote_base/MSA_remote (log MSA_remote.log)"
fi

# 3. Local MSA; same Docker command as run_alphafold3.sh's MSA stage.
work=$base/MSA_local
if [[ ! -e "$work/msa_ok" ]]; then
    [[ ! -e "$work" ]] || { echo "Exists but unfinished, inspect manually: $work" >&2; exit 1; }
    "$PYTHON" "$scripts/protein_inputs.py" "$base/split_local.fasta" "$work/input"
    cd "$work"
    mkdir msa_output
    for json in input/*.json; do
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
    log "Local MSA start: $(wc -l < data_commands.txt) jobs"
    status=0
    "$PARAFLY" -c data_commands.txt -CPU "$LOCAL_PARALLEL" -failed_cmds msa_failed.commands > zdata.log 2>&1 || status=$?
    (( status == 0 )) || { log "Local MSA failed, see $work/zdata.log and msa_failed.commands"; exit "$status"; }
    "$PYTHON" "$scripts/check_outputs.py" input msa_output msa
    touch msa_ok
    log "Local MSA done and verified"
fi

# 4. Wait for remote MSA, pull it back and verify again here.
work=$base/MSA_remote
if [[ ! -e "$work/msa_ok" ]]; then
    log "Waiting for $REMOTE MSA"
    until ssh_remote "test -s $remote_base/MSA_remote.exit"; do sleep "$POLL"; done
    remote_status=$(ssh_remote "cat $remote_base/MSA_remote.exit")
    [[ "$remote_status" == 0 ]] || { log "$REMOTE MSA failed (exit $remote_status), see $remote_base/MSA_remote.log"; exit 1; }
    mkdir -p "$work"
    log "rsync $REMOTE MSA"
    rsync -a --no-owner --no-group "$REMOTE:$remote_base/MSA_remote/input" "$REMOTE:$remote_base/MSA_remote/msa_output" \
        "$REMOTE:$remote_base/MSA_remote/data_commands.txt" "$REMOTE:$remote_base/MSA_remote/zdata.log" "$work/"
    "$PYTHON" "$scripts/check_outputs.py" "$work/input" "$work/msa_output" msa
    touch "$work/msa_ok"
fi

# 5. Merge: hard-link both sides' *_data.json and verify against the full input set.
all=$base/MSA_all
if [[ ! -e "$all/merge_ok" ]]; then
    [[ ! -e "$all" ]] || { echo "Exists but unfinished, inspect manually: $all" >&2; exit 1; }
    mkdir -p "$all/input" "$all/msa"
    cp -l "$base"/MSA_local/input/*.json "$base"/MSA_remote/input/*.json "$all/input/"
    find "$base/MSA_local/msa_output" "$base/MSA_remote/msa_output" -type f -name '*_data.json' \
        -exec ln -t "$all/msa" {} +
    "$PYTHON" "$scripts/check_outputs.py" "$all/input" "$all/msa" msa
    touch "$all/merge_ok"
    log "Merged $(ls "$all/msa" | wc -l) MSA JSON"
fi

# 6. Inference on this host.
log "Inference start"
bash "$scripts/run_alphafold3.sh" "$all/msa" "$base/Infer" --msa-json
log "All done: $base/Infer/AllPdb"
