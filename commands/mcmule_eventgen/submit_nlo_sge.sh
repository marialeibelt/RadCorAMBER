#!/usr/bin/env bash
# Submit one McMule NLO SGE job.
# Usage: bash submit_nlo_sge.sh [CU|NCU|N|C] [nenter] [itmx] [seed]
#   CU  : only CU (cellular resampling + unweighting)  <- default, what we need
#   C   : only C (cellular resampling, NO unweighting -> weighted events)
#   NCU : weighted N run first, then CU (old behaviour; N is NOT needed for CU)
#   N   : only the weighted N run
# Example: bash submit_nlo_sge.sh CU 5000 20 10010
#
# Every seed is checked against and recorded in inputs/used_seeds_evtgen.txt,
# so a seed can never be used twice for event generation.
#
# SINGLE_PIECE=1 (in the config or the environment, since 21.12.2026): only the NLO0 integration is used
# (npieces = 1), e.g. for the production rest sample = NLO0 only (R(E_gamma <= eps) dropped, ToDo KW52 point 10).
# SINGLE_PIECE=R (since 23.12.2026): only the R integration (mcmuleR_xi<label>), e.g. for the production photon sample
# (R with E_gamma > eps). SINGLE_PIECE=NLO0 is the same as 1.
# Default 0: NLO0 + R as before.
set -euo pipefail

REPO="/nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor"
CONFIG="${EVTGEN_CONFIG:-$REPO/inputs/input_evtgen_mcmule.conf}"  # override for tests via EVTGEN_CONFIG
JOB_SCRIPT="$REPO/commands/mcmule_eventgen/run_nlo_sge.job"
GENERATOR="${MCMULE_GENERATOR:-/nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/mcmule-event-generator/build/src/mcmule}"  # test override, e.g. Code/mcmule_oversample/mcmule_oversample
SEED_REGISTRY="${SEED_REGISTRY:-$REPO/inputs/used_seeds_evtgen.txt}"

[[ -r "$CONFIG" ]] || { echo "ERROR: Missing $CONFIG" >&2; exit 1; }
[[ -r "$JOB_SCRIPT" ]] || { echo "ERROR: Missing $JOB_SCRIPT" >&2; exit 1; }
[[ -x "$GENERATOR" ]] || { echo "ERROR: Missing executable $GENERATOR" >&2; exit 1; }
[[ -f "$SEED_REGISTRY" ]] || { echo "ERROR: Missing seed registry $SEED_REGISTRY" >&2; exit 1; }
command -v qsub >/dev/null 2>&1 || { echo "ERROR: qsub not available" >&2; exit 1; }

# Existing configuration supplies the xi-dependent integration filenames and source folder.
# shellcheck source=/dev/null
source "$CONFIG"

SINGLE_PIECE="${SINGLE_PIECE:-0}"
[[ "$SINGLE_PIECE" == NLO0 ]] && SINGLE_PIECE=1
[[ "$SINGLE_PIECE" == 0 || "$SINGLE_PIECE" == 1 || "$SINGLE_PIECE" == R ]] || { echo "ERROR: SINGLE_PIECE must be 0, 1 (= NLO0) or R" >&2; exit 1; }

MODE="${1:-CU}"
NENTER="${2:-50000}"
ITMX="${3:-20}"
SEED="${4:-}"
[[ "$MODE" == "CU" || "$MODE" == "NCU" || "$MODE" == "N" || "$MODE" == "C" ]] || {
    echo "ERROR: Mode must be CU, NCU, N or C." >&2; exit 1;
}
[[ -n "$SEED" ]] || { echo "ERROR: Seed is required (see $SEED_REGISTRY for used seeds)." >&2; exit 1; }
[[ "$NENTER" =~ ^[1-9][0-9]*$ && "$ITMX" =~ ^[1-9][0-9]*$ && "$SEED" =~ ^[1-9][0-9]*$ ]] || {
    echo "ERROR: nenter, itmx and seed must be positive integers" >&2; exit 1;
}
[[ "$xi" =~ ^[0-9]+$ ]] || { echo "ERROR: Unsupported xi label '$xi' (digits only, e.g. 10, 01, 0001)" >&2; exit 1; }

# Stages and their seeds. In NCU mode the N seed is offset to stay unique.
RUN_N=0; RUN_CU=0; RUN_C=0
case "$MODE" in
    CU)  RUN_CU=1; N_SEED=0 ;;
    C)   RUN_C=1; N_SEED=0 ;;
    NCU) RUN_N=1; RUN_CU=1; N_SEED=$((SEED + 1000000)) ;;
    N)   RUN_N=1; N_SEED="$SEED" ;;
esac

seed_used() { awk -v s="$1" '!/^#/ && $1 == s {found=1} END {exit !found}' "$SEED_REGISTRY"; }
check_seeds=()
[[ "$RUN_CU" -eq 1 || "$RUN_C" -eq 1 ]] && check_seeds+=("$SEED")
[[ "$RUN_N" -eq 1 ]] && check_seeds+=("$N_SEED")
for s in "${check_seeds[@]}"; do
    if seed_used "$s"; then
        echo "ERROR: Seed $s was already used (see $SEED_REGISTRY). Choose a new seed." >&2
        exit 1
    fi
done

# Output folder: by default next to the integration it uses.
# Override using: ANA_FOLDER='my/new/path' bash submit_nlo_sge.sh CU 5000 20 10010
ANA_FOLDER="${ANA_FOLDER:-$anafolder/evtgen_${MODE}_${NENTER}_seed${SEED}}"
case "$ANA_FOLDER" in
    /*|*..*) echo "ERROR: ANA_FOLDER must be a relative path without '..'" >&2; exit 1 ;;
esac
SRC_DIR="$basefolder/$anafolder"
RUN_DIR="$basefolder/$ANA_FOLDER"

[[ -f "$SRC_DIR/user.so" ]] || { echo "ERROR: Missing source user.so: $SRC_DIR/user.so" >&2; exit 1; }
# Integration files from the config: mcmuleNLO0_xi<label>, mcmuleR_xi<label> (e.g. xi="10" -> mcmuleNLO0_xi10)
nlo0_var="mcmuleNLO0_xi${xi}"; r_var="mcmuleR_xi${xi}"
INPUT_NLO0="${!nlo0_var:-}"
INPUT_R="${!r_var:-}"
if [[ "$SINGLE_PIECE" == 1 ]]; then
    [[ -n "$INPUT_NLO0" ]] || { echo "ERROR: Config needs $nlo0_var for xi='$xi'" >&2; exit 1; }
    INPUT_R="none"; NPIECES=1          # "none": placeholder, the job then passes only the NLO0 file
    INPUTS=("$INPUT_NLO0")
elif [[ "$SINGLE_PIECE" == R ]]; then
    [[ -n "$INPUT_R" ]] || { echo "ERROR: Config needs $r_var for xi='$xi'" >&2; exit 1; }
    INPUT_NLO0="none"; NPIECES=1       # "none": placeholder, the job then passes only the R file
    INPUTS=("$INPUT_R")
else
    [[ -n "$INPUT_NLO0" && -n "$INPUT_R" ]] || { echo "ERROR: Config needs $nlo0_var and $r_var for xi='$xi'" >&2; exit 1; }
    NPIECES=2
    INPUTS=("$INPUT_NLO0" "$INPUT_R")
fi

for f in "${INPUTS[@]}"; do
    [[ -f "$SRC_DIR/input/$f" ]] || { echo "ERROR: Missing integration: $SRC_DIR/input/$f" >&2; exit 1; }
done

mkdir -p "$RUN_DIR/input" "$RUN_DIR/out" "$RUN_DIR/log/sge"
# Keep the exact compiled userfile and integration data as in the original run.
for f in "user.so" "${INPUTS[@]/#/input/}"; do
    if [[ -e "$RUN_DIR/$f" ]]; then
        cmp -s "$SRC_DIR/$f" "$RUN_DIR/$f" || {
            echo "ERROR: Existing $RUN_DIR/$f differs from the source (refusing to overwrite)." >&2; exit 1;
        }
    else
        cp -p "$SRC_DIR/$f" "$RUN_DIR/$f"
    fi
done

OUT_REL_N="out/gen-N-1-${xi}-${N_SEED}.lhe"
OUT_REL_CU="out/gen-CU-1-${xi}-${SEED}.lhe"
OUT_REL_C="out/gen-C-1-${xi}-${SEED}.lhe"
LOG_FILE_N="$RUN_DIR/log/gen-N-1-${xi}-${N_SEED}.log"
LOG_FILE_CU="$RUN_DIR/log/gen-CU-1-${xi}-${SEED}.log"
LOG_FILE_C="$RUN_DIR/log/gen-C-1-${xi}-${SEED}.log"
for existing in "$RUN_DIR/$OUT_REL_N" "$RUN_DIR/$OUT_REL_CU" "$RUN_DIR/$OUT_REL_C"; do
    if [[ -e "$existing" ]]; then
        echo "ERROR: Output LHE already exists: $existing" >&2
        echo "Use a new seed or ANA_FOLDER to protect existing data." >&2
        exit 1
    fi
done

# Optional scheduler choices (must match locally configured queue/parallel environment):
#   SGE_QUEUE=medium
#   SGE_PE=smp SGE_SLOTS=5  (check available PE using: qconf -spl)
#   SGE_MEMORY_REQUEST='mem_free=2G' (check resource names with cluster admins)
SLOTS="${SGE_SLOTS:-1}"
[[ "$SLOTS" =~ ^[1-9][0-9]*$ ]] || { echo "ERROR: SGE_SLOTS must be a positive integer" >&2; exit 1; }
qsub_args=(-cwd -V -j y -N "mcNLO_${MODE}_${SEED}" -o "$RUN_DIR/log/sge")
if [[ -n "${SGE_QUEUE:-}" ]]; then qsub_args+=(-q "$SGE_QUEUE"); fi
if [[ "$SLOTS" -gt 1 ]]; then
    [[ -n "${SGE_PE:-}" ]] || {
        echo "ERROR: For SGE_SLOTS>1, set a valid SGE_PE (check qconf -spl)." >&2; exit 1;
    }
    qsub_args+=(-pe "$SGE_PE" "$SLOTS")
fi
if [[ -n "${SGE_MEMORY_REQUEST:-}" ]]; then
    qsub_args+=(-l "$SGE_MEMORY_REQUEST")
fi

export NPIECES
export RUN_DIR MODE RUN_N RUN_CU RUN_C NENTER ITMX SEED N_SEED OUT_REL_N OUT_REL_CU OUT_REL_C LOG_FILE_N LOG_FILE_CU LOG_FILE_C GENERATOR INPUT_NLO0 INPUT_R xi
# qsub -V passes these variables from the submission shell to the job.
echo "Submitting NLO job: mode=$MODE, nenter=$NENTER, itmx=$ITMX, seed=$SEED, xi=$xi"
echo "Integration ($NPIECES piece(s)): ${INPUTS[*]/#/$SRC_DIR/input/}"
[[ "$RUN_N" -eq 1 ]] && echo "STAGE N : seed=$N_SEED, LHE=$RUN_DIR/$OUT_REL_N"
[[ "$RUN_CU" -eq 1 ]] && echo "STAGE CU: seed=$SEED, LHE=$RUN_DIR/$OUT_REL_CU"
[[ "$RUN_C" -eq 1 ]] && echo "STAGE C : seed=$SEED, LHE=$RUN_DIR/$OUT_REL_C (weighted, parse with mode=C)"
echo "Scheduler logs: $RUN_DIR/log/sge/"
echo "Requested SGE slots: $SLOTS"
qsub "${qsub_args[@]}" "$JOB_SCRIPT"

# Record the seeds only after a successful submission.
now="$(date -Is)"
[[ "$RUN_CU" -eq 1 ]] && printf '%s\tCU\t%s\t%s\n' "$SEED" "$now" "$RUN_DIR" >> "$SEED_REGISTRY"
[[ "$RUN_C" -eq 1 ]] && printf '%s\tC\t%s\t%s\n' "$SEED" "$now" "$RUN_DIR" >> "$SEED_REGISTRY"
[[ "$RUN_N" -eq 1 ]] && printf '%s\tN\t%s\t%s\n' "$N_SEED" "$now" "$RUN_DIR" >> "$SEED_REGISTRY"
exit 0
