#!/usr/bin/env bash
# Build PETSc and the DREAM release of the reference data sets, from the directory
# that holds pixi.toml. Usage: bash build_all.sh   (NJOBS sets the compile jobs)
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p logs
export NJOBS="${NJOBS:-8}"
timed() {  # timed <log name> <command...>
    local start=$(date +%s)
    "${@:2}" > "logs/$1.log" 2>&1
    echo "$1: $(( $(date +%s) - start )) s" | tee -a logs/build-times.txt
}
build_dream() {  # build_dream <build name> <DREAM ref> <DREAM commit>
    local set_dir="$PWD/$1"
    mkdir -p "$set_dir"
    ln -sfn ../petsc "$set_dir/petsc"   # the case scripts read ROOT/petsc/include/petscversion.h
    SET_DIR="$set_dir" DREAM_REF="$2" DREAM_COMMIT="$3" timed "build-$1" nice -n 10 pixi run --frozen build-dream
}
SET_DIR="$PWD/dream-v26.12" timed build-petsc nice -n 10 pixi run --frozen build-petsc
build_dream dream-v26.12 v26.12 d93fc3ba9ed8a55ddae1823a3787954bf15d4af3
