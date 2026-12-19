#!/usr/bin/env bash
# Convert TGEANT ASCII output (.tgeant.gz) into ROOT files with the McMule event
# identity and weights re-attached (Code/tgeant_to_root.cpp, tree layout there).
# For every <runName>_runNNN.tgeant.gz in TGEANT_DIR the input batch file
# INPUT_DIR/<runName>.root is used for the matching.
# Never overwrites existing ROOT outputs and never touches the .tgeant.gz files.
#
# Usage: bash commands/command_tgeant_to_root.sh [config]
#        (default config: inputs/input_tgeant_to_root.conf)
set -euo pipefail

scriptdir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "${scriptdir}/.." && pwd)"
config="${1:-${TGEANT_TO_ROOT_CONFIG:-${scriptdir}/../inputs/input_tgeant_to_root.conf}}"
[[ -f "$config" ]] || { echo "ERROR: config not found: $config" >&2; exit 1; }
source "$config"

: "${TGEANT_DIR:?Missing TGEANT_DIR}"
: "${TGEANT_GLOB:?Missing TGEANT_GLOB}"
: "${INPUT_DIR:?Missing INPUT_DIR}"
: "${ROOT_OUTPUT_DIR:?Missing ROOT_OUTPUT_DIR}"
: "${BUILD_DIR:?Missing BUILD_DIR}"
: "${ROOT_SETUP:?Missing ROOT_SETUP}"
SETTINGS_DIR="${SETTINGS_DIR:-}"
RUNINFO_FROM="${RUNINFO_FROM:-}"
EXTRA_OPTIONS="${EXTRA_OPTIONS:-}"
MAX_FILES="${MAX_FILES:-0}"
NPARALLEL="${NPARALLEL:-1}"

for v in MAX_FILES NPARALLEL; do
    [[ "${!v}" =~ ^[0-9]+$ ]] || { echo "ERROR: $v must be a nonnegative integer (got '${!v}')" >&2; exit 1; }
done
(( NPARALLEL >= 1 )) || { echo "ERROR: NPARALLEL must be >= 1" >&2; exit 1; }
[[ -d "$TGEANT_DIR" ]] || { echo "ERROR: TGEANT_DIR does not exist: $TGEANT_DIR" >&2; exit 1; }
[[ -d "$INPUT_DIR" ]] || { echo "ERROR: INPUT_DIR does not exist: $INPUT_DIR" >&2; exit 1; }
[[ -z "$SETTINGS_DIR" || -d "$SETTINGS_DIR" ]] || { echo "ERROR: SETTINGS_DIR does not exist: $SETTINGS_DIR" >&2; exit 1; }
[[ -z "$RUNINFO_FROM" || -f "$RUNINFO_FROM" ]] || { echo "ERROR: RUNINFO_FROM not found: $RUNINFO_FROM" >&2; exit 1; }
[[ -f "$ROOT_SETUP" ]] || { echo "ERROR: ROOT setup not found: $ROOT_SETUP" >&2; exit 1; }

# ------------------------------------------------------------
# Environment and compilation (binary outside the repo)
# ------------------------------------------------------------
if type module &>/dev/null; then module load gcc/13.2.0; fi
set +u
source "$ROOT_SETUP"
set -u
source_file="${repo}/Code/tgeant_to_root.cpp"
exe="${BUILD_DIR}/tgeant_to_root"
[[ -f "$source_file" ]] || { echo "ERROR: missing $source_file" >&2; exit 1; }
mkdir -p "$BUILD_DIR"
if [[ ! -x "$exe" || "$source_file" -nt "$exe" ]]; then
    echo "Compiling $source_file -> $exe"
    g++ -O2 -std=c++17 "$source_file" $(root-config --cflags --libs) -lz -o "$exe"
fi

# ------------------------------------------------------------
# File list
# ------------------------------------------------------------
mapfile -t files < <(compgen -G "${TGEANT_DIR}/${TGEANT_GLOB}" | sort -V)
(( ${#files[@]} > 0 )) || { echo "ERROR: no files match ${TGEANT_DIR}/${TGEANT_GLOB}" >&2; exit 1; }
if (( MAX_FILES > 0 )); then files=("${files[@]:0:${MAX_FILES}}"); fi
logdir="${ROOT_OUTPUT_DIR}/logs"
mkdir -p "$ROOT_OUTPUT_DIR" "$logdir"

echo "============================================================"
echo "TGEANT ASCII -> ROOT"
echo "TGEANT files:   ${#files[@]} from $TGEANT_DIR"
echo "Input batches:  $INPUT_DIR"
echo "Output folder:  $ROOT_OUTPUT_DIR (logs: $logdir)"
echo "Options:        ${EXTRA_OPTIONS:-none}${RUNINFO_FROM:+ --runinfo-from $RUNINFO_FROM}"
echo "Parallel:       $NPARALLEL"
echo "============================================================"

# Settings XML of a run: settings_<runName>_job*_task*_seed*.xml; with several
# candidates (resubmissions) the one whose <outputPath> is TGEANT_DIR, else the newest.
find_settings() {
    local run="$1" f best=""
    [[ -n "$SETTINGS_DIR" ]] || return 0
    shopt -s nullglob
    local cands=("${SETTINGS_DIR}/settings_${run}_job"*_task*_seed*.xml)
    shopt -u nullglob
    (( ${#cands[@]} > 0 )) || return 0
    for f in "${cands[@]}"; do
        if grep -q "<outputPath>${TGEANT_DIR%/}</outputPath>" "$f"; then
            [[ -z "$best" || "$f" -nt "$best" ]] && best="$f"
        fi
    done
    if [[ -z "$best" ]]; then best="$(ls -t "${cands[@]}" | head -1)"; fi
    printf '%s' "$best"
}

# Returns: 0 converted, 10 skipped (output exists), 3 converted with unmatched
# events, 4 TGEANT file incomplete (kept as .incomplete.root), other = failure.
convert_one() {
    local tg="$1" base run input out tmp log settings rc
    base="$(basename "$tg")"
    base="${base%.tgeant.gz}"
    base="${base%.tgeant}"
    run="${base%_run[0-9]*}"
    input="${INPUT_DIR}/${run}.root"
    out="${ROOT_OUTPUT_DIR}/${base}.root"
    tmp="${ROOT_OUTPUT_DIR}/.${base}.partial.root"
    log="${logdir}/${base}.log"
    if [[ -e "$out" ]]; then return 10; fi
    if [[ ! -f "$input" ]]; then
        echo "ERROR: input batch file missing for $base: $input" > "$log"
        return 2
    fi
    if [[ -e "$tmp" ]]; then
        echo "ERROR: leftover partial output $tmp (another conversion running or crashed?); not touched" > "$log"
        return 2
    fi
    settings="$(find_settings "$run")"
    local args=(-t "$tg" -i "$input" -o "$tmp")
    [[ -n "$settings" ]] && args+=(--settings "$settings")
    [[ -n "$RUNINFO_FROM" ]] && args+=(--runinfo-from "$RUNINFO_FROM")
    # shellcheck disable=SC2206
    [[ -n "$EXTRA_OPTIONS" ]] && args+=($EXTRA_OPTIONS)
    set +e
    "$exe" "${args[@]}" > "$log" 2>&1
    rc=$?
    set -e
    case "$rc" in
        0|3) mv -- "$tmp" "$out" ;;
        4)   mv -- "$tmp" "${ROOT_OUTPUT_DIR}/${base}.incomplete.root" ;;
    esac
    return "$rc"
}

n_ok=0; n_skip=0; n_unmatched=0; n_incomplete=0; n_fail=0
declare -A job_file=()
collect() {   # wait for one finished job and count its result
    local pid rc=0
    wait -n -p pid || rc=$?
    local f="${job_file[$pid]}"
    unset "job_file[$pid]"
    case "$rc" in
        0)  n_ok=$((n_ok+1)) ;;
        10) n_skip=$((n_skip+1)) ;;
        3)  n_unmatched=$((n_unmatched+1)); echo "WARNING: unmatched events in $(basename "$f") (see log)" ;;
        4)  n_incomplete=$((n_incomplete+1)); echo "WARNING: incomplete TGEANT file $(basename "$f") -> .incomplete.root" ;;
        *)  n_fail=$((n_fail+1)); echo "ERROR: conversion failed (code $rc) for $(basename "$f") (see log)" ;;
    esac
}

i=0
for tg in "${files[@]}"; do
    i=$((i+1))
    while (( ${#job_file[@]} >= NPARALLEL )); do collect; done
    convert_one "$tg" &
    job_file[$!]="$tg"
    if (( i % 100 == 0 )); then echo "  started $i / ${#files[@]}"; fi
done
while (( ${#job_file[@]} > 0 )); do collect; done

echo "============================================================"
echo "Done. converted: $n_ok, with unmatched events: $n_unmatched, incomplete: $n_incomplete,"
echo "      skipped (output exists): $n_skip, failed: $n_fail"
echo "Per-file match statistics: logs in $logdir and tree FileInfo in each output"
echo "============================================================"
(( n_fail == 0 ))
