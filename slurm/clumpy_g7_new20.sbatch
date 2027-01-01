#!/bin/bash -l
# =============================================================================
# SLURM array: new full-sky (360 deg) CLUMPY galaxies. One task = one manifest row.
#
# Differs from clumpy_g8_ensemble.sbatch:
#   * runs -g7, not -g8. With GALLIST=none, -g8 aborts at "calculating list
#     component (-1)" before any map is written. The clumps are identical.
#   * passes -p: otherwise CLUMPY waits for its plot windows to be closed.
#   * checks the results, and fails visibly if something is missing.
#   * can place clumps in a non-spherical halo (see clumpy_triaxial/).
#
# From the project folder:
#   0. Short test first (a few minutes each: spherical, then non-spherical)
#      MANIFEST=clumpy_config/galaxy_smoketest.txt sbatch --array=0 --time=01:00:00 slurm/clumpy_g7_new20.sbatch
#      MANIFEST=clumpy_config/galaxy_smoketest.txt PARAMS=clumpy_config/clumpy_params_g7_triaxial.txt \
#          sbatch --array=0 --time=01:00:00 slurm/clumpy_g7_new20.sbatch
#   1. 20 new galaxies, 100 GeV
#      sbatch slurm/clumpy_g7_new20.sbatch
#   2. Same 20 galaxies, 500 GeV (flux maps; adds no clump statistics)
#      MANIFEST=clumpy_config/galaxy_new20_500GeV.txt SAVE=fits sbatch slurm/clumpy_g7_new20.sbatch
#   3. 4 non-spherical galaxies, 100 GeV (500 GeV: galaxy_triaxial4_500GeV.txt and SAVE=fits)
#      MANIFEST=clumpy_config/galaxy_triaxial4_100GeV.txt PARAMS=clumpy_config/clumpy_params_g7_triaxial.txt \
#          sbatch --array=0-3 slurm/clumpy_g7_new20.sbatch
#
# Time: about 2-2.5 days per galaxy (from the earlier runs), six at a time.
# Shortcut for step 2: with these parameters (b-bbar, 1-99 GeV) the 500 GeV maps are
# the 100 GeV maps times 0.09922 (gamma) and 0.11693 (neutrino), in every pixel;
# the J-factor maps are identical.
#
# Settings (environment): MANIFEST PARAMS PROJECT SIF SCRATCH OUTPUT
#   SAVE="drawn fits"   what to keep; about 0.6 GB (drawn) and 3.8 GB (fits) per galaxy
# =============================================================================

#SBATCH --job-name=clumpy-new20
#SBATCH --array=0-19%6
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32gb
#SBATCH --time=240:00:00
#SBATCH --signal=B:TERM@900           # 15 min before the limit: save what exists
#SBATCH --output=clumpy-new20-%A_%a.out
#SBATCH --error=clumpy-new20-%A_%a.err

set -euo pipefail
die() { echo "ERROR: $*" >&2; exit 1; }

PROJECT=${PROJECT:-$HOME/TestArea/DMclumps}
SIF=${SIF:-$PROJECT/clumpy.sif}
MANIFEST=${MANIFEST:-clumpy_config/galaxy_new20_100GeV.txt}
PARAMS=${PARAMS:-clumpy_config/clumpy_params_g8.txt}
OUTPUT=${OUTPUT:-$PROJECT/output/new20}
SCRATCH=${SCRATCH:-/scratch/$USER}
SAVE=${SAVE:-drawn fits}
FIXLIB=clumpy_triaxial/libclumpy_triaxial.so

[[ -f "$SIF" ]]               || die "image not found: $SIF"
[[ -f "$PROJECT/$MANIFEST" ]] || die "manifest not found: $PROJECT/$MANIFEST"
[[ -f "$PROJECT/$PARAMS" ]]   || die "parameter file not found: $PROJECT/$PARAMS"
RUNNER=$(command -v apptainer || command -v singularity) || die "apptainer/singularity not found"

# ---- this task's galaxy ----------------------------------------------------
i=${SLURM_ARRAY_TASK_ID:-0}
ROW=$(grep -vE '^[[:space:]]*(#|$)' "$PROJECT/$MANIFEST" | sed -n "$((i + 1))p")
[[ -n "$ROW" ]] || { echo "No row $i in $MANIFEST: nothing to do."; exit 0; }
read -r ID SEED MDM NCLUMPS MMIN MMAXFR PSI THETA NSIDE GALLIST LABEL <<< "$ROW"
[[ -n "${LABEL:-}" ]]     || die "row $i does not have 11 columns: $ROW"
[[ "$SEED" =~ ^[1-9][0-9]*$ ]] || die "bad seed: $SEED"
[[ "$GALLIST" == none ]]  || die "this script is for GALLIST=none; use clumpy_g8_ensemble.sbatch for list galaxies"

# ---- non-spherical halo? ---------------------------------------------------
TRIAX=$(awk '$1 == "gMW_TRIAXIAL_IS" {print $3}' "$PROJECT/$PARAMS")
PRE=(); SHAPE=""
if [[ "$TRIAX" == 1 ]]; then
    [[ -f "$PROJECT/$FIXLIB" ]] || die "missing $FIXLIB (stock CLUMPY would place the clumps spherically)"
    PRE=( env "LD_PRELOAD=/work/$FIXLIB" ); SHAPE="_triaxial"
elif [[ "$ID" == tri* ]]; then
    die "$ID is a non-spherical galaxy: set PARAMS=clumpy_config/clumpy_params_g7_triaxial.txt"
fi

# 1e-07 -> 1E-7, as in the existing file names
sci() { LC_ALL=C printf '%.15E\n' "$1" | sed -E 's/\.?0*E/E/; s/E([+-])0*([0-9])/E\1\2/; s/E\+/E/'; }
NAME="clumpy_gal2D_${ID}${SHAPE}_${MDM}GeV_seed${SEED}_nClumps${NCLUMPS}_Mmin$(sci "$MMIN")_MmaxFrac$(sci "$MMAXFR")_nside${NSIDE}"
DEST="$OUTPUT/$NAME"
[[ ! -e "$DEST/COMPLETE" ]] || { echo "Already finished: $DEST"; exit 0; }
WORKDIR="$SCRATCH/clumpy_${SLURM_ARRAY_JOB_ID:-manual$$}_$i"
mkdir -p "$DEST"; mkdir -p "$SCRATCH"; mkdir "$WORKDIR" || die "scratch folder already exists: $WORKDIR"
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
LOG="$WORKDIR/$NAME.log"

CMD=( clumpy -g7 -i "$PARAMS"
      --gSIM_SEED="$SEED" --gPP_DM_MASS_GEV="$MDM" --gSIM_HEALPIX_NSIDE="$NSIDE"
      --gSIM_PSI_OBS_DEG="$PSI" --gSIM_THETA_OBS_DEG="$THETA"
      --gSIM_THETA_ORTH_SIZE_DEG=d --gSIM_THETA_SIZE_DEG=360
      --gMW_SUBS_N_INM1M2="$NCLUMPS" --gDM_SUBS_MMIN="$MMIN" --gDM_SUBS_MMAXFRAC="$MMAXFR"
      --gSIM_IS_WRITE_ROOTFILES=0 --gSIM_OUTPUT_DIR=/out/ -p )

# Record exactly what was run
{
    echo "galaxy    $ID  ($LABEL)"
    echo "manifest  $MANIFEST: $ROW"
    echo "params    $PARAMS  sha256 $(sha256sum < "$PROJECT/$PARAMS" | cut -d' ' -f1)"
    echo "image     $SIF  $(stat -Lc '%s bytes, %y' "$SIF")"
    echo "triaxial  $TRIAX"
    echo "job       ${SLURM_ARRAY_JOB_ID:-manual}_$i on $(hostname), started $(date -Is)"
    echo "command   ${PRE[*]:-} ${CMD[*]}"
} | tee "$DEST/run_info.txt"
cp "$PROJECT/$PARAMS" "$DEST/"

# ---- run (in the background, so a time-limit signal is handled) ------------
PID=""
trap 'echo "Time limit close: stopping CLUMPY and saving." >&2; [[ -z "$PID" ]] || kill "$PID" 2>/dev/null || true' TERM
"$RUNNER" exec --bind "$PROJECT":/work,"$WORKDIR":/out --pwd /work "$SIF" \
    ${PRE[@]+"${PRE[@]}"} "${CMD[@]}" > "$LOG" 2>&1 < /dev/null &
PID=$!
RC=0; wait "$PID" || RC=$?
while kill -0 "$PID" 2>/dev/null; do sleep 2; done
echo "CLUMPY exit code: $RC"; tail -n 5 "$LOG" || true

# ---- check and save --------------------------------------------------------
shopt -s nullglob
DRAWN=( "$WORKDIR"/annihil_gal2D_*.drawn ); FITS=( "$WORKDIR"/annihil_gal2D_*.fits )
BAD=0; bad() { echo "PROBLEM: $*" >&2; BAD=1; }
# save FILE NAME: copy, then compare
save() { cp "$1" "$DEST/$2" && cmp -s "$1" "$DEST/$2" || bad "copying $2 failed"; }

(( RC == 0 )) || bad "CLUMPY stopped with exit code $RC"
[[ "$TRIAX" != 1 ]] || grep -q 'triaxial-positions\] active, gMW_TRIAXIAL_IS=1' "$LOG" \
    || bad "the non-spherical clump placement was not active"
cp "$LOG" "$DEST/" || bad "copying the log failed"

# A finished catalogue ends with a newline, and its last clump is above 1e8 Msol
if (( ${#DRAWN[@]} != 1 )); then bad "no clump catalogue"
else
    f=${DRAWN[0]}; out=$NAME.drawn
    if [[ "$(tail -c 1 "$f" | od -An -tx1 | tr -d ' ')" != 0a ]] ||
       ! tail -n 1 "$f" | LC_ALL=C awk '{ok = (NF == 21 && $16 + 0 >= 1e8)} END {exit !ok}'; then
        bad "clump catalogue is incomplete"; out=${NAME}_INCOMPLETE.drawn
    fi
    echo "clumps    $(grep -vc '^#' "$f" || true)" | tee -a "$DEST/run_info.txt"
    echo "drawn     sha256 $(sha256sum < "$f" | cut -d' ' -f1)" | tee -a "$DEST/run_info.txt"
    [[ " $SAVE " != *" drawn "* ]] || save "$f" "$out"
fi
if (( ${#FITS[@]} != 1 )) || [[ ! -s "${FITS[0]}" ]]; then bad "no sky map"
elif (( RC == 0 )) && [[ " $SAVE " == *" fits "* ]]; then save "${FITS[0]}" "$NAME.fits"
fi

echo "finished  $(date -Is)" >> "$DEST/run_info.txt"
if (( BAD )); then
    echo "FAILED: $ID. Scratch files kept in $WORKDIR" >&2
    exit 1
fi
touch "$DEST/COMPLETE"
rm -rf "$WORKDIR"
echo "OK: $DEST"
