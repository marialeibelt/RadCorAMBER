#!/usr/bin/env bash
# Build mcmule_oversample against the UNCHANGED mcmule-event-generator build (no McMule rebuild).
# Same compiler (system gfortran 11.5) and flags as build/src/mcmule; links build/src/libmcmule.so.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
B=/nfs/freenas/tuph/e18/project/prm/mleibelt/AMBER_Repo/mcmule-event-generator/build
OUT="${1:-$HERE/mcmule_oversample}"
OBJ="$(mktemp -d)"
trap 'rm -r "$OBJ"' EXIT

cd "$B"
/usr/bin/gfortran -Isrc/libmcmule.so.p -I../src -D_FILE_OFFSET_BITS=64 -O0 -cpp -fdefault-double-8 -fdefault-real-8 \
    -ffree-line-length-0 -ffpe-summary=invalid,zero,overflow,underflow -J"$OBJ" \
    -o "$OBJ/mcmule_oversample.o" -c "$HERE/mcmule_oversample.f95"

RP="$B/src:$B/subprojects/collier:$B/subprojects/alphaQED/alphaQEDc12:$B/subprojects/alphaQED/rhad"
RP="$RP:$B/subprojects/alphaQED/alphaQEDc17:$B/subprojects/alphaQED/alphaQEDc19:$B/subprojects/alphaQED/alphaQEDc23"
RP="$RP:$B/subprojects/alphaQED/nsk-v2.9:$B/subprojects/alphaQED/kntw-v3.1:$B/subprojects/OpenLoops/lib_src/olcommon"
RP="$RP:$B/subprojects/OpenLoops/lib_src/oneloop:$B/subprojects/OpenLoops/lib_src/cuttools:$B/subprojects/OpenLoops/lib_src/trred"
RP="$RP:$B/subprojects/OpenLoops/lib_src/openloops:$B/subprojects/OpenLoops/proclib"

/usr/bin/gfortran -o "$OUT" "$OBJ/mcmule_oversample.o" -Wl,--as-needed -Wl,-export-dynamic -Wl,-rpath,"$RP" \
    -Wl,--start-group src/libmcmule.so subprojects/collier/libcollier.so subprojects/handyG/src/liblibhandyg.a \
    subprojects/alphaQED/alphaQEDc12/libqedc12.so subprojects/alphaQED/alphaQEDc17/libqedc17.so \
    subprojects/alphaQED/alphaQEDc19/libqedc19.so subprojects/alphaQED/alphaQEDc23/libqedc23.so \
    subprojects/alphaQED/nsk-v2.9/libnks_v2.9.so subprojects/alphaQED/kntw-v3.1/libkntw_v3_1.so hplog/libhplog.a \
    subprojects/OpenLoops/lib_src/olcommon/libolcommon.so subprojects/OpenLoops/lib_src/oneloop/liboneloop.so \
    subprojects/OpenLoops/lib_src/cuttools/libcuttools.so subprojects/OpenLoops/lib_src/trred/libtrred.so \
    subprojects/OpenLoops/lib_src/openloops/libopenloops.so \
    subprojects/OpenLoops/proclib/libopenloops_eea_qed_nfl1_est3_nofl_lt.so \
    subprojects/OpenLoops/proclib/libopenloops_eea_qed_nfl1_est3_disp_lt.so \
    pre/libmcmule_pre.a gstar/libmcmule_gstar.a nucl/libnucl.a -ldl \
    /usr/lib/gcc/x86_64-redhat-linux/11/libquadmath.so -lgfortran -lm -Wl,--end-group
echo "Built $OUT"
