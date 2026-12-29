#!/usr/bin/env bash
# Shared paths for the reference DREAM build. Sourced by the other scripts.
set -euo pipefail
ROOT="${PIXI_PROJECT_ROOT:?run through pixi}"
# SET_DIR holds the DREAM checkout and build, next to petsc/.
export PETSC_DIR="$ROOT/petsc"
SET_DIR="${SET_DIR:?the directory of the DREAM build, e.g. \$PIXI_PROJECT_ROOT/dream-v26.12}"
export DREAM_DIR="$SET_DIR/DREAM"
export DREAM_BUILD="$SET_DIR/build"
NJOBS="${NJOBS:-$(nproc)}"
# conda-forge c-compiler >= 2 provides plain gcc/g++ without exporting CC/CXX.
export CC="$CONDA_PREFIX/bin/gcc"
export CXX="$CONDA_PREFIX/bin/g++"
