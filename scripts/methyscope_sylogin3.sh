#!/usr/bin/env bash
# Run on an allocated node, or set METHYSCOPE_SLURM_PREP=1 for scheduled indexing.
set -euo pipefail
umask 077
ROOT=$(cd "$(dirname "$0")/.." && pwd)
IGV_DIR=${1:?Usage: bash scripts/methyscope_sylogin3.sh IGV_DIR [PORT] [WORK_DIR]}
PORT=${2:-8050}
WORK=${3:-"$HOME/.methyscope/$(basename "$IGV_DIR")"}
GENOME=${GENOME:-mm39}
PY=${PYTHON:-python3}
export PYTHONPATH="$ROOT/src${PYTHONPATH:+:$PYTHONPATH}"
export PYTHONUNBUFFERED=1
"$PY" -c 'import sys,sqlite3; assert sys.version_info >= (3,9), "Load Python 3.9+ first"'
[[ -d "$IGV_DIR" ]] || { echo "Missing track directory: $IGV_DIR" >&2; exit 1; }
mkdir -p "$WORK"
CFG="$WORK/project.json"
DB="$WORK/index.sqlite"
SOURCE="$(cd "$IGV_DIR" && pwd -P) $GENOME"
if [[ -f "$CFG" ]]; then
    [[ -f "$WORK/source.txt" && "$(cat "$WORK/source.txt")" == "$SOURCE" ]] ||
        { echo 'Choose another WORK_DIR for this source.' >&2; exit 1; }
else
    "$PY" -m methyscope.cli init --igv-dir "$IGV_DIR" -g "$GENOME" -o "$WORK/new-$$.json"
    "$PY" -c 'import json,sys; assert json.load(open(sys.argv[1], encoding="utf-8"))["samples"], "No .bw samples detected"' "$WORK/new-$$.json"
    echo "$SOURCE" > "$WORK/source.txt"
    mv "$WORK/new-$$.json" "$CFG"
fi
if [[ ! -f "$DB" || "$CFG" -nt "$DB" || "${REBUILD:-0}" == 1 ]]; then
    runner=()
    if [[ "${METHYSCOPE_SLURM_PREP:-0}" == 1 && -z "${SLURM_JOB_ID:-}" ]]; then
        runner=(srun -p "${PARTITION:-64c512g}" -N 1 -n 1 -c 1 -t 00:45:00 --job-name=methyscope-prep)
    fi
    "${runner[@]}" "$PY" -m methyscope.cli prep -c "$CFG" --cache "$WORK/build-$$.sqlite"
    mv "$WORK/build-$$.sqlite" "$DB"
fi
echo "Host: $(hostname) / port: $PORT"
exec "$PY" -m methyscope.cli serve -c "$CFG" --cache "$DB" --host 127.0.0.1 --port "$PORT" --no-browser
