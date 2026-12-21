#!/bin/bash
#$ -S /bin/bash
#$ -N McMule_Gen4vecs
#$ -q long_epyc,long_xeon2,long_xeonsb
#$ -l long_queue=TRUE
#$ -wd /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor
#$ -V
#$ -j y
# job logs go to logs/McMule_Gen4vecs (moved out of the repo root 21.12.2026)
#$ -o /nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor/logs/McMule_Gen4vecs/

# Copy of submit_mcmule_gen4vecs.sh (2026-12-15). Only difference: USERFILE and OUTPUTFOLDER can be
# passed at submission, so several jobs can be queued without editing the conf in between:
#   qsub -v USERFILE=userfile_X.f95,OUTPUTFOLDER=/nfs/momos/user/mleibelt/McMule_Runs/<run> submit_mcmule_gen4vecs_env.sh
# Without them, the conf is read as before.

set -e

# Project directories
PROJECT="/nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/AMBER_RadCor"
MCMULE="/nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/mcmule-event-generator"

# Read input (only if not given via qsub -v)
if [[ -z "$USERFILE" || -z "$OUTPUTFOLDER" ]]; then
    source "$PROJECT/inputs/input_mcmule_gen4vecs.conf"
fi
echo "USERFILE=$USERFILE"
echo "OUTPUTFOLDER=$OUTPUTFOLDER"

# Userfile to compile
USERFILE_PATH="$PROJECT/userfiles/$USERFILE"

# Check userfile
if [[ ! -f "$USERFILE_PATH" ]]; then
    echo "ERROR: Userfile not found: $USERFILE_PATH"
    exit 1
fi

# Create output and input directories
mkdir -p "$OUTPUTFOLDER/input"

# Go to individual output folder
cd "$OUTPUTFOLDER" || exit 1

# Compile selected userfile
gfortran -fPIC \
    -I "$MCMULE/build/src/libmcmule.so.p" \
    -shared \
    -o user.so \
    "$USERFILE_PATH"

# Start McMule
pymule batch shell menu-mp2mp.menu
