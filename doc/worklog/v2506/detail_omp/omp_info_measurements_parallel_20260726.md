# OMP `infoMeasurements()` parallel scan: experiment log

Date: 2026-07-26

## Scope

Target case: `run/hyStrath/dsmcFoam+/xcx_test/zb-cylinder-react/omp8`.

The target is the parcel-wide scalar accumulation in
`dsmcCloud::infoMeasurements()`, called from `dsmcCloud::info()` every
`nTerminalOutputs=10` steps. The case runs 300 steps, so the path is called
30 times. This directly targets the `dsmc.info` portion of the new v2 profile;
it does not change move, collision, cell occupancy construction, file output,
MPI reductions, or porous-measurement output.

## Source basis

1. `dsmcCloud::info()` calls `infoMeasurements()` before its MPI reductions.
2. `infoMeasurements()` only reads each parcel and `coordSystem().nParticles`.
3. In the normal OMP evolve path, `buildCellOccupancy()` creates
   `occupancyOrderedParcels_` and sets `occupancyOrderedParcelsValid_ = true`.
4. The planned implementation reads that existing pointer list with fixed
   per-thread ranges and independent seven-scalar local accumulators, then
   merges locals in ascending thread order.
5. If the cache is unavailable, or OpenMP is disabled/single-threaded, the
   original serial IDLList loop remains in force.

The expected numerical difference is limited to floating-point summation
order. Particle state is not modified. The validation compares the final
particle count, free/stuck count and reported energy values in addition to
normal termination.

## Environment

```
source /home/superxcx/code/OpenFoam/OF-1706/hyStrath_dlb/doc/scripts/env.sh
export OMP_NUM_THREADS=8
export OMP_DYNAMIC=false
export OMP_PROC_BIND=spread
export OMP_PLACES=cores
dsmcFoam+ -case .
```

The executable reported `OpenFOAM-v1706`, build `v1706`, from
`platforms/linux64IccDPInt32Opt/bin/dsmcFoam+`.

## Experiment ledger

| ID | Source/configuration | Log | Status | Key result |
|---|---|---|---|---|
| A0 | Unmodified source; case originally used `collisionFastRng true` | `log.codex_omp8_current_baseline_oldrng_20260726` | complete | 300 steps; `total_loop=137.541794 s`, `dsmc.info=3.747461 s`, `coll=81.246869 s` |
| A1 | Unmodified source; `fastRng true` | `log.codex_omp8_current_baseline_fastRng_20260726` | complete | 300 steps; `total_loop=63.517448 s`, `dsmc.info=3.556601 s`, `coll=8.573945 s` |
| B1 | Parallel `infoMeasurements()`; `fastRng true` | `log.codex_omp8_infoMeasurements_parallel_B1_20260726` | complete | 300 steps; `total_loop=58.188175 s`, `dsmc.info=0.808193 s` |
| B2 | B1 repeat; `fastRng true` | `log.codex_omp8_infoMeasurements_parallel_B2_20260726` | complete | 300 steps; `total_loop=61.772127 s`, `dsmc.info=0.871949 s` |
| S1 | Parallel source with serial fallback: 1 thread, 1 step, one info call | `log.codex_infoMeasurements_serial_fallback_smoke_20260726` | complete | `OpenMP max threads = 1`; `Total Iterations = 1`; `End main` |

## Configuration audit

The current source reads `fastRng` in both the OpenMP move path and the
no-time-counter collision model. It has no reader for the older
`collisionFastRng` key. The original control dictionary is retained at
`system/controlDict.codex_bak_20260726_before_fastRng`; A0 is therefore
configuration evidence only. A1 and later runs use `fastRng true`.

## Acceptance checks

1. Log contains `Total Iterations = 300` and `End main`.
2. Log contains no fatal error, segmentation fault, MPI abort, NaN or FPE.
3. Final free/stuck particle counts and printed energies are physically
   consistent with the A1 baseline; small floating-point last-digit changes
   from local reduction order are documented rather than hidden.
4. Profile v2 accounting remains non-negative and self-consistent.
5. Timing comparison is restricted to A1 versus B1/B2 under identical
   runtime controls.

## Build

The changed header was compiled by rebuilding `src/lagrangian/dsmc` with
`wmake -j libso` and then
`applications/solvers/discreteMethods/dsmc/dsmcFoam+` with `wmake -j`.
The build completed with exit code zero. The Intel/OpenFOAM template warnings
already present in this codebase remained, and no error or warning referred to
the new `infoMeasurements()` code. The resulting files were updated at
2026-07-27 00:01 CST:

```
platforms/linux64IccDPInt32Opt/lib/libdsmcFoam+.so
platforms/linux64IccDPInt32Opt/bin/dsmcFoam+
```

## Timing results

All entries below are the profile-v2 local max wall time for one OMP rank.
The case has no communication or DLB activity. `real` is retained in the raw
log but includes startup and is not used for component attribution.

| Run | total_loop [s] | full evolve [s] | move [s] | coll [s] | build [s] | dsmc.info [s] | io_info [s] |
|---|---:|---:|---:|---:|---:|---:|---:|
| A1 serial measurement baseline | 63.517448 | 59.954890 | 44.992864 | 8.573945 | 4.822467 | 3.556601 | 3.561561 |
| B1 parallel measurement | 58.188175 | 57.374386 | 43.064267 | 8.209925 | 4.637794 | 0.808193 | 0.812893 |
| B2 parallel measurement | 61.772127 | 60.894330 | 45.718194 | 8.776533 | 4.859113 | 0.871949 | 0.876788 |
| B1/B2 mean | 59.980151 | 59.134358 | 44.391231 | 8.493229 | 4.748453 | 0.840071 | 0.844840 |

Directly attributable result:

1. `dsmc.info` is reduced from `3.556601 s` to the B1/B2 mean
   `0.840071 s`: `4.23x` speedup and `76.38%` reduction.
2. `io_info` is reduced from `3.561561 s` to `0.844840 s`: `4.22x` speedup
   and `76.28%` reduction.
3. With 30 info calls, the direct saving is `2.716530 s` per 300 steps, or
   `90.551 ms` per call. Holding the non-info phases fixed, this predicts
   `total_loop=60.800918 s` and `1.045x` end-to-end speedup.
4. The observed B1/B2 mean is `59.980151 s` (`1.059x` versus A1), but B1 and
   B2 differ by `3.583951 s` in total loop time because move/collision also
   vary. The extra approximately `0.82 s` beyond the direct saving is not
   attributed to this read-only change.

## Correctness and fallback checks

All A1/B1/B2 logs contain `Total Iterations = 300` and `End main`; no log
contains fatal errors, segmentation faults, MPI aborts, FPE or NaN markers.
The final states remain physically consistent:

| Run | free particles | stuck particles | total energy |
|---|---:|---:|---:|
| A1 | 1,957,863 | 0 | 0.001962263515 |
| B1 | 1,957,718 | 0 | 0.001962167033 |
| B2 | 1,957,942 | 0 | 0.001962348467 |

The largest particle-count departure from A1 is 145 particles (`0.0074%`),
and the largest total-energy departure is `0.0049%`. The current fast RNG
with dynamic collision scheduling already produces distinct stochastic
trajectories between A1/B1/B2. Since the new loop only reads parcel state,
these comparisons establish normal termination and physical consistency, not
bitwise identity.

S1 exercised the `ompNumThreads_ == 1` serial fallback after temporarily
setting `nTerminalOutputs=1`, `endTime=deltaT`, and `openmpThreads=1`.
It completed one step and emitted the normal info report. The formal case
control dictionary was then restored to 300 steps, `openmpThreads 8`, and
`fastRng true`.

## Decision and boundary

Keep the parallel `infoMeasurements()` implementation. It is narrowly scoped,
uses the already-built occupancy pointer view only when it covers every
particle, and otherwise leaves the original serial IDLList scan intact. The
tested evidence is OMP8 only; no MPI execution was performed in this pass.
Before claiming MPI x OMP production benefit, repeat the same profile with
`fastRng true` at representative MPI ranks and retain a multi-run baseline.
