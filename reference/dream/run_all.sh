#!/usr/bin/env bash
# Regenerate the public reference data sets of Runes2P from the case scripts in cases/ and
# the GSL program in ../gsl/.
#
# Usage: bash run_all.sh [<data directory>] [set ...]
#   sets: dream-v26.12, dream-v26.12-disruption, dream-v26.12-initial-state, dream-v26.12-runaway-grid,
#   dream-v26.12-avalanche-rp, dream-boltzmann-eqterm-93d27e17, gsl-2.8 (default: all)
#   The data directory defaults to the folder of this script. A first argument that is not
#   the name of a set is taken as the data directory.
#   ONLY="<script> ..." in the environment runs only those case scripts of the DREAM sets.
#
# The data directory holds pixi.toml, pixi.lock and scripts/ of this folder, and what
# build_all.sh builds there: petsc/ and one directory per DREAM build with DREAM/ and build/
# (dream-v26.12-disruption, dream-v26.12-initial-state, dream-v26.12-runaway-grid and
# dream-v26.12-avalanche-rp run on the build of dream-v26.12).
# The case scripts are copied into <build>/cases/, because they find dreami, the DREAM checkout
# and PETSc relative to their own folder. The outputs go to out/<set>/, the working files to
# work/<set>/ and the logs to logs/.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
SET_NAMES=(dream-v26.12 dream-v26.12-disruption dream-v26.12-initial-state dream-v26.12-runaway-grid
    dream-v26.12-avalanche-rp dream-boltzmann-eqterm-93d27e17 gsl-2.8)
DATA_DIR="$HERE"
if [[ $# -gt 0 && " ${SET_NAMES[*]} " != *" $1 "* ]]; then
    DATA_DIR="$(cd "$1" && pwd)"
    shift
fi
SETS=("$@")
[[ ${#SETS[@]} -gt 0 ]] || SETS=("${SET_NAMES[@]}")

# cases of each DREAM set: <script> <output file> [arguments]; runaway_rates before
# dreicer_kinetic, which reads the fields of dream_runaway_rates.h5 from the same set.
V2612_CASES=(
    "collision_frequencies dream_collisions.h5"
    "cold_energy_fluid dream_cold_energy.h5"
    "cooling_positivity dream_cooling_positivity.h5 np=200 nxi=5 nt=1000 t_final=10 t_end=1e-3 reltol=1e-10 save=10 variants=centred,tcdf"
    # the published file holds the two phases
    "disruption_kinetic dream_disruption_small.h5 --test-data-runs ionization,quench"
    "runaway_rates dream_runaway_rates.h5"
    "dreicer_kinetic dream_dreicer_kinetic.h5"
    "example_runaway dream_example_runaway.h5"
    "flux_limiters dream_flux_limiters.h5"
    "ion_energy_fluid dream_ion_energy.h5"
    "ion_rates_fluid dream_ion_rates.h5"
    # kinetic_ionization sets absolute tolerances for j_ohm, j_tot, I_p and psi_p: these hold
    # round-off at E = 0, and without the tolerances DREAM's Newton iteration can stall on them
    "kinetic_ionization dream_kinetic_ionization.h5"
    "kinetic_operator dream_kinetic_operator.h5"
    "pmax_boundary dream_pmax_boundary.h5"
    "radial_transport dream_radial_transport.h5"
    "rp_avalanche dream_rp_avalanche.h5"
    "self_consistent_field dream_self_consistent_field.h5"
)
# the disruption case of test/test_disruption_dream.jl from its initialization, runs 0 to 4,
# fully kinetic (read by test/test_disruption_initialization_dream.jl and
# test/test_disruption_chain_dream.jl) and superthermal (test/test_disruption_superthermal_dream.jl)
DISRUPTION_CASES=(
    "disruption_kinetic dream_disruption_chain_small.h5"
    "disruption_kinetic dream_disruption_superthermal_small.h5 --mode superthermal"
)
# the starts of a run (the coronal start, the runaway shapes; test/test_initial_state_dream.jl) and the
# heating of the cold electrons by a runaway grid and by the hot tail of the superthermal disruption,
# with DREAM's channels of T_cold (test/test_collisional_heating_dream.jl)
INITIAL_STATE_CASES=(
    "initial_state dream_coronal_start.h5 case=coronal"
    "initial_state dream_runaway_shapes.h5 case=shapes"
    "initial_state dream_runaway_heating.h5 case=heating"
    "disruption_kinetic dream_disruption_superthermal_channels_small.h5 --mode superthermal --test-data-runs ionization,quench --test-data-channels"
)
# the disruption of scenario 1 with DREAM's runaway grid, in a window of 10 steps of phase 2 from its
# step 170; its own arguments in place of DISRUPTION_ARGS (RUNAWAY_GRID_ARGS)
RUNAWAY_GRID_CASES=(
    "disruption_kinetic dream_disruption_runaway_small.h5 --runaway-grid --window-start 170"
)
# the kinetic Rosenbluth-Putvinski avalanche at three values of p_max of the hot-tail grid
# (test/test_avalanche_rp_pmax_dream.jl)
AVALANCHE_RP_CASES=(
    "avalanche_kinetic dream_avalanche_rp_pmax5.h5 source=rp pmax=5 tmax=0.16 nt=384 windows=8 pcut=0.13 store=test"
    "avalanche_kinetic dream_avalanche_rp_pmax10.h5 source=rp pmax=10 tmax=0.16 nt=384 windows=8 pcut=0.13 store=test"
    "avalanche_kinetic dream_avalanche_rp_pmax20.h5 source=rp pmax=20 tmax=0.16 nt=384 windows=8 pcut=0.13 store=test"
)
BOLTZMANN_CASES=(
    "knockon_operator dream_knockon_operator.h5"
    "avalanche_kinetic dream_avalanche_kinetic.h5 source=boltzmann pmax=200 tmax=0.08 nt=192 windows=4 pcut=0.13 store=test"
    "example_avalanche dream_example_avalanche.h5"
    "time_stepping dream_time_stepping.h5"
    "time_stepping_adaptive dream_time_stepping_adaptive.h5"
    "two_grids dream_two_grids.h5"
)
# the test-size disruption of test/test_disruption_dream.jl, with the MKL linear solver
DISRUPTION_ARGS="--nr 2 --np1 10 --np2 20 --nxi 4 --nt-ioniz 10 --t-ioniz 4e-7 --nt-quench 10 --t-quench 1.4e-6 --linear-solver mkl"
# the same grid with phase 1 in 500 steps over 2e-5 s and phase 2 in 429 steps over 3e-4 s
RUNAWAY_GRID_ARGS="--nr 2 --np1 10 --np2 20 --nxi 4 --nt-ioniz 500 --t-ioniz 2e-5 --nt-quench 429 --t-quench 3e-4 --linear-solver mkl"

run_dream_set() {  # run_dream_set <set> <build> <commit> <branch label> <case lines...>
    local set=$1 build=$2 commit=$3 branch=$4
    shift 4
    local set_dir="$DATA_DIR/$build" out="$DATA_DIR/out/$set" work="$DATA_DIR/work/$set"
    mkdir -p "$set_dir/cases" "$out" "$work" "$DATA_DIR/logs"
    cp "$HERE"/cases/*.py "$set_dir/cases/"
    [[ "$(git -C "$set_dir/DREAM" rev-parse HEAD)" == "$commit" ]] || { echo "DREAM of $set is not at $commit" >&2; exit 1; }
    for line in "$@"; do
        read -r script file args <<< "$line"
        [[ -z ${ONLY:-} || " $ONLY " == *" $script "* ]] || continue
        local extra=()
        if [[ $script == disruption_kinetic ]]; then
            read -r -a extra <<< "$DISRUPTION_ARGS ${args:-}"
            # the working directory is the file's name without dream_ and .h5 (disruption_small)
            local stem=${file#dream_}
            extra+=(--outdir "$work/${stem%.h5}" --test-data "$out/$file")
        else
            extra=("$out/$file")
            [[ -z ${args:-} ]] || { local a; read -r -a a <<< "$args"; extra+=("${a[@]}"); }
        fi
        local start=$(date +%s)
        (cd "$work" && nice -n 10 pixi run --frozen --manifest-path "$DATA_DIR/pixi.toml" \
            env DREAMPATH="$set_dir/DREAM" PYTHONPATH="$set_dir/DREAM/py" \
                DREAM_COMMIT="$commit" DREAM_BRANCH="$branch" \
            python "$set_dir/cases/$script.py" "${extra[@]}") \
            > "$DATA_DIR/logs/run-$set-${file%.*}.log" 2>&1 \
            || { echo "$set $file FAILED (logs/run-$set-${file%.*}.log)"; continue; }
        echo "$set $file: $(( $(date +%s) - start )) s"
    done
}

for set in "${SETS[@]}"; do
    case $set in
        dream-v26.12)
            run_dream_set "$set" "$set" d93fc3ba9ed8a55ddae1823a3787954bf15d4af3 v26.12 "${V2612_CASES[@]}" ;;
        dream-v26.12-disruption)
            run_dream_set "$set" dream-v26.12 d93fc3ba9ed8a55ddae1823a3787954bf15d4af3 v26.12 "${DISRUPTION_CASES[@]}" ;;
        dream-v26.12-initial-state)
            run_dream_set "$set" dream-v26.12 d93fc3ba9ed8a55ddae1823a3787954bf15d4af3 v26.12 "${INITIAL_STATE_CASES[@]}" ;;
        dream-v26.12-runaway-grid)
            # the assignment holds for this call only
            DISRUPTION_ARGS="$RUNAWAY_GRID_ARGS" \
                run_dream_set "$set" dream-v26.12 d93fc3ba9ed8a55ddae1823a3787954bf15d4af3 v26.12 "${RUNAWAY_GRID_CASES[@]}" ;;
        dream-v26.12-avalanche-rp)
            run_dream_set "$set" dream-v26.12 d93fc3ba9ed8a55ddae1823a3787954bf15d4af3 v26.12 "${AVALANCHE_RP_CASES[@]}" ;;
        dream-boltzmann-eqterm-93d27e17)
            run_dream_set "$set" "$set" 93d27e1763827e19dafb1fe790e99c2688ad6d62 boltzmann-eqterm "${BOLTZMANN_CASES[@]}" ;;
        gsl-2.8)
            mkdir -p "$DATA_DIR/out/$set" "$DATA_DIR/work/$set"
            pixi run --frozen --manifest-path "$DATA_DIR/pixi.toml" bash -c 'set -euo pipefail
                test "$(gsl-config --version)" = 2.8
                gcc -O0 -I"$CONDA_PREFIX/include" "$0" -L"$CONDA_PREFIX/lib" -lgsl -lgslcblas -lm -o "$1/bicubic_reference"
                LD_LIBRARY_PATH="$CONDA_PREFIX/lib" "$1/bicubic_reference" > "$2/gsl_bicubic_reference.txt"' \
                "$HERE/../gsl/bicubic_reference.c" "$DATA_DIR/work/$set" "$DATA_DIR/out/$set"
            echo "$set: done" ;;
        *) echo "unknown set $set" >&2; exit 1 ;;
    esac
done
