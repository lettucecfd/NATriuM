# Thermal checkpoint recovery

Mission 3b.2 uses 55b16921 as the reference. This report supersedes the
thermal restart limitations in [Mission 3b.1](MPI_CHECKPOINT_VALIDATION.md).
It covers native deal.II 9.8 checkpoints on the original discretization.

## What was saved and what was lost

The compressible solver writes post-collision populations into two
deal.II SolutionTransfer archives. Each archive contains one mesh and
one vector per stencil direction. The primary file family starts with
`checkpoint_` and the thermal family with `checkpointG_`. Both use
the same time, iteration, stencil scaling, FE order and DoFHandler.

At the reference revision the base solver loaded f. The compressible
constructor checked for g files, ignored their payload, and synthesized
g from the single-distribution energy in f. This lost independent thermal
information even when the files were complete. Temperature recovery also
looked up velocity by lattice direction instead of spatial DoF. That
could read a nonlocal value in a distributed run.

`git log --all -S'gamma_old' -- src/library/natrium/solver/CompressibleCFDSolver.h`
traces the single-distribution code and commented load to b94b5050.
The combined history in that commit mentions better guesses for g,
variable heat capacity and checkpoint testing. The expression for
gamma_old assumes (dim + 2) / dim. It does not read a saved heat capacity
ratio. This is evidence for an initialization use case. It does not
establish an intended general conversion between two thermal states.

## Restart contract

* The two-argument compressible constructor restores both archives.
  To explicitly invoke the legacy single-distribution guess, pass
  `ThermalRestartMode::initialize_from_f` as its third argument. This
  discards any stored g and assumes the original one-distribution model.
  It is an initialization experiment with the original formula, without
  a claim of conservation or general gamma conversion. There is no
  automatic fallback. Fresh runs use the existing initialization.
* Before loading f, preserve a copy of the coarse triangulation. Read
  both status files on rank zero, check the pair, and broadcast errors.
  The latest-iteration selector scans each prefix separately. A missing
  half of the latest pair fails explicitly.
* The base solver sets up the live mesh, DoFs, operators, f, density and
  velocity. Deserialize g on a temporary triangulation and DoFHandler
  using the same FE. Compare global counts, active cell IDs, partitions,
  ownership, relevant indices and local cell DoF numbering collectively.
  Only after agreement transfer the thermal vectors and refresh ghosts.
  The temporary mesh is released after construction. The live handler
  is never redistributed for g. This costs an extra mesh during restart.
* Recompute temperature at each owned DoF using the existing central
  second moment of f plus the sum of g, divided by twice density times
  Cv, with the f moment scaled by the squared lattice sound speed.
  No collision or streaming step is inserted.

## Files and compatibility

The binary files are unchanged. For compressible runs both status files
retain the original four lines and append a shared `thermal-v1` line
with dimension, stencil, advection, support points, scaling and gamma.
The last two doubles use max_digits10. Old readers consume the first
four fields. Four-line files are accepted with a warning because gamma
and stencil identity cannot be inferred. Use the original configuration.
Timestamps lost to older rounding cannot be recovered.

The reader checks file presence, lengths, matching mesh and info bytes,
iteration, time, order, scaling and matching metadata against the requested
configuration. These checks are specific to the fixed-size deal.II 9.8
archive used here. They are not a payload checksum. Reuse the same problem
geometry, mapping and boundary configuration. A saved topology alone
cannot identify a physical problem. Refinement during thermal recovery
is unsupported.

## Reproduction

Use the [9.8 build](BUILD.md) and [MPI environment](MPI_CHECKPOINT_VALIDATION.md#environment-and-protocol).
Solver revision 1b75e32c, test harness 30019461. The validation used
rootless Podman with the cached Noble image, GCC 13.3, release builds with
assertions, two compilation jobs per build, 20 GiB per container and
one thread per MPI rank. All checkpoint launches have a 90 s timeout
and a 10 s kill grace period.

To also test prior files, first generate an archive in a separate
checkout. Skip this block for native-only validation. The old runner
reports the known SDP failures. Inspect its status and retain the output.

```bash
ref=$(mktemp -d "$PWD/bin/thermal-reference.XXXXXXXX")
git worktree add --detach "$ref" 55b16921
(cd "$ref" && OFFLINE=1 JOBS=2 UNITY=ON scripts/podman-build --target natrium)
(cd "$ref" && UNITY=ON scripts/validate-checkpoints > bin/reference.log 2>&1)
before=$(sed -n 's/^Results in //p' "$ref/bin/reference.log")
cat "$before/status.txt"
```

From the updated repository root, run the following for each mode.
Omit the optional directory argument when there is no previous archive.

```bash
export JOBS=2 OFFLINE=1 UNITY=ON  # repeat with UNITY=OFF
scripts/podman-build
scripts/validate-checkpoints ${before:+"$before"} > "bin/thermal-$UNITY.log" 2>&1
run=$(sed -n 's/^Results in //p' "bin/thermal-$UNITY.log")
cat "$run/status.txt"
tail -1 "bin/thermal-$UNITY.log"
cat "$run/differences.csv"

scripts/validate-mpi
scripts/validate-9.8 > "bin/regression-$UNITY.log" 2>&1
results=$(sed -n 's/^Results in //p' "bin/regression-$UNITY.log")
python3 scripts/compare-baseline.py "$results" > "bin/comparison-$UNITY.csv"
cmp docs/MIGRATION_9_8.csv "bin/comparison-$UNITY.csv"
scripts/podman-build --target tests
```

Use a shell without errexit for the historical and aggregate commands.
The paired checkpoint runner requires zero failed checks. The existing
MPI and aggregate suites return nonzero for the documented differences
and failures. Inspect the logs and comparison files.

## Protocol and results

The observer records the solver state before run on restart, then after
each normal collision. Writers stop at step 4, readers continue to 8,
and independent uninterrupted controls run to 8. Each flow uses all nine
1/2/4 writer-reader combinations. The driver uses BGK, semi-Lagrangian
advection and order 2. Taylor–Green and Couette retain the 3b.1 settings.
The thermal cases all use D2Q25H, scaling 1, quartic equilibrium and
refinement 2.

* Step-13 smooth density propagation uses viscosity 1e-6, horizontal
  velocity 0.1 sqrt(1.4/3), CFL 0.4 and gamma 1.4 or 2. For gamma 2,
  g vanishes in this 2D configuration.
* Step-10 Sod shock tube uses length 2, viscosity 0.002, zero starting
  velocity, kappa 1.4, gamma 1.4 and CFL 0.05. This short run tests a
  nonuniform thermal field. It is not a shock accuracy study.

The [380 comparison rows](THERMAL_3B2_DELTAS.csv) are identical between
builds. All 1,105 corresponding per-rank snapshots match byte for byte.
Each build had 100 launches including 11 deliberate rejections. All
229 processes per build reported MPI finalization. Each build's 224
uninterrupted per-rank snapshots for the four original flows match the
3b.1 snapshots byte for byte after excluding the new total-energy column.

Scalar deltas are observed minus reference. Field deltas are maximum
absolute differences over owned support points, using Euclidean velocity
norm. Energy is integrated kinetic energy. Total energy adds the integral
of rho times temperature multiplied by cs² / (gamma − 1). For D2Q9
total energy contains only kinetic energy and thermal columns are zero.
The runner checks finite values, coordinate coverage, iteration, time,
time step and rank agreement. It independently evaluates D2Q25H moments
in stencil order from the loaded f and g. Density, velocity and temperature
matched those moments exactly. No acceptance tolerance was introduced.

All 60 writer observations matched uninterrupted controls. All 45 loads
preserved f and every one of the 27 thermal loads preserved g exactly.
Times, time steps and iterations matched throughout. The following
absolute maxima compare recovered moments at step 4 with the writer's
macros from the collision. Recovering moments from post-collision
populations introduces rounding even with identical serialized vectors.

| Case | Density | Velocity | Temperature | Mass | Kinetic | Total |
|---|---:|---:|---:|---:|---:|---:|
| SDP 1.4 | 1.33e-15 | 1.67e-16 | 1.55e-15 | 6.66e-16 | 3.04e-18 | 8.88e-16 |
| SDP 2 | 1.11e-15 | 2.16e-16 | 1.11e-15 | 6.66e-16 | 4.34e-18 | 6.11e-16 |
| Sod | 5.33e-15 | 8.63e-17 | 1.11e-15 | 5.33e-15 | 8.13e-19 | 8.88e-15 |

**Every same-rank continuation was exact** at steps 5–8, including all
measured fields and integrals. The 12 four-line filesets from 55b16921
also loaded with exact populations and continued exactly on their original
partitions. The following maxima cover steps 5–8 for six changed-rank
pairs per case, relative to uninterrupted runs on the reader's partition.

| Case | f | g | Density | Velocity | Temperature | Mass | Kinetic | Total |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| SDP 1.4 | 2.44e-15 | 3.77e-15 | 2.89e-15 | 6.41e-16 | 4.11e-15 | 3.33e-16 | 2.60e-18 | 4.44e-16 |
| SDP 2 | 2.22e-15 | 0 | 2.22e-15 | 4.95e-16 | 3.33e-15 | 2.22e-16 | 3.47e-18 | 1.67e-16 |
| Sod | 4.22e-15 | 7.11e-15 | 7.99e-15 | 2.34e-16 | 1.78e-15 | 1.78e-15 | 1.30e-18 | 1.78e-15 |

The CSV partition rows compare independent uninterrupted runs at step 4.
Sod already differs by up to 6.22e-15 in g across partitions at that
point. Local arithmetic has a partition-dependent history. Global sums
also depend on reduction order. Reductions alone cannot explain pointwise
differences. The zero load deltas and exact same-rank trajectories isolate
the previous SDP 1.4 error (g up to 4.97e-3 at load) from these effects.

Latest selection matched explicit selection over all five observations.
A separate f-only gamma-2 source explicitly initialized at gamma 1.4
retained f and produced nonzero g. Two-rank rejection tests exercised
missing mesh, status and info, truncated thermal payload, altered time,
iteration, order, scaling, mesh bytes, missing metadata on one side and
a mismatched configured gamma. Both ranks diagnosed each failure and the
probe returned 5 after finalization. These tests use disposable copies.

## Wider regression checks

Both incremental builds completed all 28 targets. Peak container memory
including the library builds was 4,127,199,232 bytes for unity and
3,273,269,248 bytes for separate compilation. The paired checkpoint
runners peaked below 1.7 GB each. Existing compiler diagnostics remain.

* The step-one Boost.Test case
  `Checkpoint_test/Checkpoint_PostCollisionRestart` passed seven assertions
  on 1, 2 and 4 ranks in each mode. The full unit reports matched all 161
  prior outcomes by name, with 153 passes and eight known failures.
  The failures remain CollisionSelection2D and 3D, VmultLimiter_apply,
  Checkpoint_ResumeOtherMa, the configuration file read and the three
  DealIIWrapper cases. The last four abort. Changing Mach number during
  restart is a separate scaling issue.
* The original MPI runner finished all 38 launches in each mode, with
  86 finalization markers each. The 50 nonzero comparisons out of 60
  remain unchanged. Both comparisons.csv and field-deltas.csv match
  the 3b.1 output byte for byte.
* Both runs retained all nine historical isolated integration passes and
  five instrumented passes. The original aggregate integration still
  completes case 15 then aborts in case 14 on an unimplemented collision
  selection. The partial HTML reports differ from 3b.1 only in run
  metadata and elapsed time. Isolated cases 4, 6, 10, 12, 13 and 14 and
  probes 12 and 13 remain unsuccessful. Advection passed.
* Both CTest runs pass mpi_shutdown and report the existing aggregate
  unit and integration failures.
* Both full-precision 138-row comparisons match
  [MIGRATION_9_8.csv](MIGRATION_9_8.csv) byte for byte. The 61 nonzero
  differences relative to deal.II 9.3 are unchanged.

## Limits

These results support thermal continuation for the tested native 2D
configurations. They do not establish correctness for 3D, other stencils,
multiple nodes, changed discretizations, different equation-of-state
parameters or long trajectories. Legacy archives cannot prove common
provenance. Even for new files, swapping same-size payloads with
identical metadata or silent bit corruption may escape detection.
The project still has the historical aggregate test failures listed
above. No collision, streaming, boundary or tolerance changes were made.
