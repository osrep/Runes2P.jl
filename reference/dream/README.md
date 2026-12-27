# Reference data of DREAM and GSL

This folder holds the generator scripts of the public reference data sets of Runes2P.
The tests compare Runes2P with these data instead of running DREAM.

The cases are DREAM's public examples, run with their own settings and a few stated overrides, and synthetic cases written for one comparison each.
Each script in `cases/` states its case, its overrides and the test that reads its output.
`../gsl/bicubic_reference.c` writes the values of GSL's 2D interpolation as DREAM uses it, on a synthetic table.

## The sets

| Set | Source | Files |
|---|---|---|
| `dream-v26.12` | DREAM release v26.12, commit `d93fc3ba9ed8a55ddae1823a3787954bf15d4af3` | 16 |
| `dream-v26.12-disruption` | DREAM release v26.12, commit `d93fc3ba9ed8a55ddae1823a3787954bf15d4af3`: the disruption chain from its initialization | 2 |
| `dream-v26.12-initial-state` | DREAM release v26.12, commit `d93fc3ba9ed8a55ddae1823a3787954bf15d4af3`: the starts of a run (the coronal start, the runaway shapes) and the heating of the cold electrons by a runaway grid and by the superthermal hot tail | 4 |
| `dream-v26.12-runaway-grid` | DREAM release v26.12, commit `d93fc3ba9ed8a55ddae1823a3787954bf15d4af3`: the disruption with the runaway grid, in a window of 10 steps of phase 2 | 1 |
| `dream-v26.12-avalanche-rp` | DREAM release v26.12, commit `d93fc3ba9ed8a55ddae1823a3787954bf15d4af3`: the kinetic Rosenbluth-Putvinski avalanche at `p_max` = 5, 10 and 20 | 3 |
| `dream-boltzmann-eqterm-93d27e17` | DREAM branch `boltzmann-eqterm`, commit `93d27e1763827e19dafb1fe790e99c2688ad6d62` | 6 |
| `gsl-2.8` | GSL 2.8 of conda-forge | 1 |

DREAM is at <https://github.com/chalmersplasmatheory/DREAM>.
Release v26.12 holds a rewritten form of the Boltzmann knock-on operator of the branch `boltzmann-eqterm`.
The rewritten form places the knock-ons differently in pitch.
The set `dream-boltzmann-eqterm-93d27e17` is made at commit `93d27e1` of the branch.
The knock-on operator of Runes2P with `dream_compatible = true` follows that commit.

The DREAM file and line citations in the code refer to DREAM commit `93d27e1` (branch `boltzmann-eqterm`) unless they name another version.

Each set is published as a tarball at `https://deep.reak.bme.hu/~data/runes2p/reference/<set>/<set>.tar.gz`:

- https://deep.reak.bme.hu/~data/runes2p/reference/dream-v26.12/dream-v26.12.tar.gz
- https://deep.reak.bme.hu/~data/runes2p/reference/dream-v26.12-disruption/dream-v26.12-disruption.tar.gz
- https://deep.reak.bme.hu/~data/runes2p/reference/dream-v26.12-initial-state/dream-v26.12-initial-state.tar.gz
- https://deep.reak.bme.hu/~data/runes2p/reference/dream-v26.12-runaway-grid/dream-v26.12-runaway-grid.tar.gz
- https://deep.reak.bme.hu/~data/runes2p/reference/dream-v26.12-avalanche-rp/dream-v26.12-avalanche-rp.tar.gz
- https://deep.reak.bme.hu/~data/runes2p/reference/dream-boltzmann-eqterm-93d27e17/dream-boltzmann-eqterm-93d27e17.tar.gz
- https://deep.reak.bme.hu/~data/runes2p/reference/gsl-2.8/gsl-2.8.tar.gz

The files sit at the top level of each tarball.
Every DREAM file records `dream_commit`, `dream_branch` and `petsc_version` as attributes.

## Build

The toolchain comes from the pixi environment of `pixi.toml` and `pixi.lock`: conda-forge GCC, MKL, HDF5 without MPI, GSL 2.8 and Python 3.13.
PETSc v3.25.5 is built from source without MPI and with MKL PARDISO, as DREAM recommends.
One PETSc serves both DREAM builds.

```bash
cd reference/dream
pixi install --frozen
bash build_all.sh          # NJOBS sets the number of compile jobs, default 8
```

`build_all.sh` clones PETSc and DREAM, checks out the commit of each set and builds them.
The logs go to `logs/`.

## Regenerate

```bash
bash run_all.sh                       # all seven sets
bash run_all.sh gsl-2.8               # named sets only
ONLY="kinetic_operator" bash run_all.sh dream-v26.12
```

A first argument that is not the name of a set is the data directory, which defaults to this folder.
`run_all.sh` checks that the DREAM checkout of each set is at its commit before it runs a case.
The sets `dream-v26.12-disruption`, `dream-v26.12-initial-state`, `dream-v26.12-runaway-grid` and `dream-v26.12-avalanche-rp` run on the build of `dream-v26.12`, so they need no checkout of their own.

## Layout

- `cases/`: the 23 case scripts of the DREAM sets.
- `scripts/`: the fetch and build steps that `pixi.toml` runs as tasks.
- `petsc/`: the shared PETSc, made by `build_all.sh`.
- `<build>/DREAM/`, `<build>/build/`: the DREAM checkout and build of a set, named after the set.
  `dream-v26.12-disruption`, `dream-v26.12-initial-state`, `dream-v26.12-runaway-grid` and `dream-v26.12-avalanche-rp` use that of `dream-v26.12`.
  `<build>/petsc` links to the shared PETSc.
- `<build>/cases/`: the copies of the case scripts that `run_all.sh` runs.
  They find `dreami`, the DREAM checkout and PETSc relative to their own folder.
- `out/<set>/`: the output files of a set, the content of its tarball.
- `work/<set>/` and `logs/`: working files and the log of every case.

None of these build and output folders is tracked.

## Reproducibility

The HDF5 files hold a `created` time stamp.
A rerun reproduces the numbers, not the bytes of the files.
A rerun of `dream_disruption_small.h5` also writes the conductivity of each phase, which the published file has not; its other datasets are the same.

A tarball is packed from `out/<set>/`, with the files at mode 644:

```bash
export LC_ALL=en_US.UTF-8      # the shell expands * in this order
cd out/<set>
tar --sort=name --mtime='2026-01-01 00:00Z' --owner=0 --group=0 --numeric-owner \
    --mode='u=rw,go=r' -cf - * | gzip -n -9 > ../<set>.tar.gz
```

The file order inside the published tarballs is that of a UTF-8 locale (`dream_time_stepping_adaptive.h5` before `dream_time_stepping.h5`).
A repack needs `LC_ALL=en_US.UTF-8` to give the same order.
