#!/bin/bash
# Run all queued ligands through run_ligand.sh with bounded parallelism.
# Usage: run_batch.sh <max_parallel> <md_steps> <queue_csv> [skip_ligand ...]
set -u
PROJ="/mnt/c/Users/ATUL SUNDAR/hanta_vina_project"
MAX_PARALLEL="${1:-4}"
MD_STEPS="${2:-10000}"
QUEUE_CSV="${3:-mmgbsa_run/job_queue.csv}"
shift 3 || true
SKIP_LIST=("$@")

cd "$PROJ"
LOGDIR="mmgbsa_run/batch_logs"
mkdir -p "$LOGDIR"

should_skip() {
    local lig="$1"
    for s in "${SKIP_LIST[@]}"; do
        [ "$s" == "$lig" ] && return 0
    done
    return 1
}

while IFS=, read -r ligand smiles net_charge pose_file; do
    if should_skip "$ligand"; then
        echo "skipping $ligand (already running/done)"
        continue
    fi
    while [ "$(jobs -r -p | wc -l)" -ge "$MAX_PARALLEL" ]; do
        wait -n
    done
    echo "launching $ligand"
    bash mmgbsa_run/run_ligand.sh "$ligand" "$smiles" "$pose_file" "$MD_STEPS" "$net_charge" \
        > "$LOGDIR/${ligand}.log" 2>&1 &
done < <(tail -n +2 "$QUEUE_CSV")

wait
echo "BATCH COMPLETE"
