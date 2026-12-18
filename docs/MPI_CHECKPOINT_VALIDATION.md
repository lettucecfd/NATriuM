# MPI and checkpoint validation

**Current status.** [Mission 3b.2](THERMAL_CHECKPOINT_RECOVERY.md) supersedes
the thermal restart findings and supplies the current checkpoint commands.
[Mission 3b.1](#mission-3b1-checkpoint-correctness) covers the earlier shared
checkpoint fixes. Historical instructions below refer to their respective
revisions. Use the harness at 55b16921 for the 3b.1 reference overlay.

Mission 3b uses d279e376 as the reference. The experiments use an external
driver linked against each solver archive. The driver does not replace
production streaming, collision, boundary or checkpoint code. The only
solver change in this mission concerns collective timing output.

## Environment and protocol

* Rootless Podman, networking disabled, 20 GiB per container. See
  [BUILD.md](BUILD.md) and [HISTORICAL_BASELINE.md](HISTORICAL_BASELINE.md)
  for image builds. The 9.8.0 Noble amd64 base digest is
  `sha256:cddf9443748f1da02be258e62d3f73e72ba2e92c2b4eee9a899f691755ed7d12`.
  Release, GCC 13.3, GNU C++20 with C assertions retained. The historical
  comparison uses f07fbfca, deal.II 9.3.0 and GCC 9.3.
* One node, 1, 2 and 4 ranks, one thread per rank. Open MPI 4.1.6
  (historical 4.0.3). Both images set `OMPI_MCA_btl=^vader`. With
  networking off this left only self transport, so MPI initialization
  failed before the solver started. Use `self,vader` with
  `btl_vader_single_copy_mechanism=none` for local shared memory.
  Each MPI launch has a 90 s timeout and 10 s kill grace.
* Two short unforced D2Q9 tests use semi-Lagrangian streaming, BGK_STANDARD,
  polynomial degree 2, CFL 0.4 and RUNGE_KUTTA_5STAGE configuration.
  No additional processors or stabilizers. Taylor–Green uses refinement
  3, viscosity 1, sound speed 20 and scaling sqrt(3)/0.05. Unsteady Couette
  uses refinement 2, length 1, scaling 1, wall speed 0.05/sqrt(3),
  viscosity equal to that speed divided by 2000, and analytical time
  offset 40. These are short rank comparisons, separate from the
  [migration convergence suite](MIGRATION_9_8.md).
* Compare an eight-step uninterrupted run with independent four-step
  writers and fresh processes restarting from step 4 to step 8. Use all
  nine writer/reader combinations for each flow. Compare each restart
  with the uninterrupted run on the **reader** rank count. Output is
  enabled for checkpoint writers. The data are read in place. Only the
  time-precision control modifies a disposable copy.
* Gather owned continuous DoFs by exact physical support coordinates,
  independent of their global numbering. Reject duplicates, missing points
  and nonfinite fields. Record 17 significant digits for density, both
  velocity components and all nine populations, solver mass and kinetic
  energy, step, time, time step, DoFs and summed local boundary hits.
  The velocity moment check uses sum(f_i e_i)/sum(f_i) for these unforced
  flows. Record the solver's integrated L2 errors and maximum density
  error. Its maximum velocity error uses the x component only, so the
  observer also evaluates the maximum Euclidean velocity error.
* Numerical comparisons use no acceptance threshold. Summary differences
  are observed minus reference. Field maxima use absolute density,
  Euclidean velocity and the largest individual population difference.
  Lowercase l2 columns are unweighted discrete norms of field differences,
  distinct from the integrated analytical L2 errors. The generated
  `field-deltas.csv` records every changed component, signed difference
  and absolute relative difference (undefined at zero reference).

## MPI failure at the reference revision

The 9.3 Taylor–Green executable returned 0 at all three rank counts.
At d279e376, unity and separate executables returned 0 on one rank and
134 on two and four ranks. In the separate run this affected both flows,
including writers and native restarts with multiple reader ranks. It
occurred after stepping. A successful checkpoint write alone did not
establish a successful run.

A temporary PMPI trace of the two-rank failure recorded the divergent
calls to MPI_Allreduce on MPI_COMM_WORLD. Rank 0 entered
`TimerOutput::print_summary → Timer::wall_time → min_max_avg` (40-byte
record). Rank 1 reached the observer's unsigned long hit-count sum
(8 bytes). Open MPI reported MPI_ERR_BUFFER. The call inside the final
rank-zero guard in CFDSolver::run had become collective under 9.8. The
next collective could therefore fail or hang even with valid buffers.
The same guard occurred in the compressible driver. Timing summaries must
be entered on all ranks. No time integration or physics changes follow
from making that call collective.

## Boundary hit investigation

At epsilon = 1e-10, label the three points 0, 1, 2 in order of increasing
x = 0, 0.75 epsilon, 1.5 epsilon with y = 0. The probe inserts real
BoundaryHit objects into HitListAtCell. For each permutation it verifies
each destination appears once. It then uses FEBoundaryValues and
VelocityNeqBounceBack with a synthetic linear tangential wall velocity
u_x(p) = p[0], u_y = 0 on a separate distribution vector initialized
to zero in direction 5. All three destinations use that direction.

| Insertion order | Groups by destination | Representatives in epsilon units for 0, 1, 2 | Added populations for 0, 1, 2 |
| --- | --- | --- | --- |
| 012, 021, 201 | {0,1}, {2} | 0, 0, 1.5 | 0, 0, 1e-10 |
| 102, 120 | {0,1,2} | 0.75, 0.75, 0.75 | 5e-11, 5e-11, 5e-11 |
| 210 | {0}, {1,2} | 0, 1.5, 1.5 | 0, 1e-10, 1e-10 |

The strict comparator is valid for finite points. The separate proximity
test is nontransitive. Only representatives are stored as keys, and a
scan selects the first matching key in sorted order. A middle point
inserted first absorbs both ends. Inserting both ends first assigns the
middle point to the smaller key. All three hits survive in all six orders.
Maximum physical displacement from the chosen representative is 7.5e-11.

The boundary handler evaluates once per representative. On this first
Couette cell of width 0.25, makeQuadratureAtPoints maps physical coordinates
to the unit cell. FEBoundaryValues::getPoint returns that quadrature point.
The linear profile thus sees four times the physical x, and the D2Q9
direction-5 correction multiplies it by 1/6. The middle destination can
change by about 1e-10 across orders. These are measured local corrections,
not a bound on a full simulation or proof that this chain occurs in either
benchmark. A uniform wall cannot expose this sampling difference in its
prescribed velocity. Choosing physical versus reference coordinates and
a deterministic clustering or per-hit evaluation policy requires scientific
review. The comparator, coincidence threshold and boundary formulas remain
unchanged.

The two original assembled boundary tests pass on 1 and 2 ranks. On 4,
both builds and the historical executable return 201. The tests assume
equal local work. Two ranks have 24 hits and two have 27 (102 globally),
while integer division predicts 25 each. For the larger step the counts
are 48, 48, 54, 54 (204 globally), against 51 each. Local cell counts
are 5, 5, 6, 6 against 4. Cell lists on different ranks can refer to
the same physical cell. These unchanged assertions fail historically.

## Reproduction

Run from the checkout root with the cached rootless images and original
9.3 archive available. See the historical build instructions if the
archive has not yet been created. The historical option copies tracked
source and the existing archive into the new run directory. Neither the
historical worktree nor its build directory is mounted for writing.

```bash
mkdir -p bin/m3b
for mode in OFF ON; do
    export UNITY="$mode"
    OFFLINE=1 JOBS=2 scripts/podman-build > "bin/m3b/$mode.build" 2>&1 || break
    scripts/validate-boundary-mpi > "bin/m3b/$mode.boundary" 2>&1
    history=0
    if [ "$mode" = OFF ]; then history=1; fi
    HISTORY="$history" scripts/validate-mpi > "bin/m3b/$mode.mpi" 2>&1
    scripts/validate-9.8 > "bin/m3b/$mode.validation" 2>&1
    run=$(sed -n 's/^Results in //p' "bin/m3b/$mode.validation")
    python3 scripts/compare-baseline.py "$run" > "bin/m3b/$mode.csv"
    cmp docs/MIGRATION_9_8.csv "bin/m3b/$mode.csv"
done
UNITY=historical scripts/validate-boundary-mpi
split=$(sed -n 's/^Results in //p' bin/m3b/OFF.mpi)
unity=$(sed -n 's/^Results in //p' bin/m3b/ON.mpi)
python3 scripts/mpi-checkpoint/compare.py "$split" "$unity"
cat "$split/status.txt" "$unity/status.txt"
cat "$split/couette-full-1/groups.csv"
```

Use a shell without errexit for the validation commands. The boundary
runner fails for the original four-rank assertions. The original suite
returns nonzero for historical failures. The MPI comparison returns 1 for
any numerical difference, 2 for execution or data failures (including an
incompatible legacy read). Inspect the log paths even on failure. The first
line of each runner log identifies its fresh results directory. Each row
of status.txt gives case, ranks, process exit and the count of modern ranks
that observed MPI_Finalized after leaving MPIScope. The historical code
does not provide this marker. The final cross-build command regenerates
the separate-build CSVs with additional build comparisons.

To reproduce the pre-fix failure without modifying a working checkout,
use a separate worktree at b636f7fe, with the same solver sources as
d279e376 and the observer scripts available. Build in that worktree and
run the same modern MPI commands with HISTORY=0.

## Verified results at ecdb38d2

The [metrics](MPI_CHECKPOINT_METRICS.csv) and [signed deltas and field
norms](MPI_CHECKPOINT_DELTAS.csv) contain the full-precision summaries.
The former records the separate build and historical data. The latter
includes every successful comparison, including the two build modes.
Blank error columns at initialization were not evaluated by ErrorStats.
No numerical row is fabricated for the incompatible historical load.

Both builds completed 28 targets before and after the timing correction.
Peak cgroup bytes were 5,007,536,128 (clean unity) and 6,176,489,472
(incremental separate) at the reference, then 3,255,054,336 and
3,306,500,096 for the respective incremental rebuilds. No compile errors.
Existing warnings remain as discussed in [Mission 3a](RUNTIME_CORRECTNESS.md).
D2Q777 was excluded from experiments and unchanged.

Each build completed 38 modern launches (86 rank exits) with code zero
and every rank reporting finalization. All 76 start/end snapshot pairs
matched exactly between builds, including all sampled fields, and the six
permutation results were identical. The direct cross-version attempt is
reported separately below.

The original single-rank tests target ran under a 300 s timeout in each
build. The separate shutdown test passed. Both aggregate suites remain
red. The detailed runs each retained 149/149 historical passes plus three
new passes, with eight failures including four aborts. The integration
HTML ends after case 15 before case 14 aborts. Isolated cases retained
9/9 prior passes and the same six failures. Both 138-row comparisons
matched the migration CSV byte for byte. The 61 historical differences
are unchanged. No failed assertion was removed or weakened.

### Rank sensitivity

All uninterrupted runs reached step 8. Step size, final time, DoFs and
global hit counts agree exactly across ranks and native restarts preserve
the step size, DoFs and hits. Restart time differs as described below.

| Flow | dt | Final time | DoFs | Hits | One-rank mass change | One-rank final kinetic energy |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Taylor–Green | 0.0016031872877023301 | 0.01282549830161864 | 289 | 0 | +8.52236e-6 | 9.421752227157143 |
| Couette | 0.017677669529663688 | 0.14142135623730948 | 81 | 54 | +2.22045e-16 | 1.753705026361333e-5 |

Maximum absolute step-8 differences from one rank over two and four ranks follow.

| Flow | Mass | Energy | Density field | Velocity field | Population | L2 density error | L2 velocity error |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Taylor–Green | 1.137e-13 | 7.106e-15 | 4.441e-16 | 3.972e-15 | 2.221e-16 | 3.882e-17 | 1.874e-16 |
| Couette | 1.222e-15 | 6.777e-21 | 1.222e-15 | 3.005e-16 | 6.662e-16 | 3.184e-17 | 1.171e-17 |

Initial fields matched exactly while integrated totals differed, showing
summation-order effects. Small final pointwise differences also occur,
consistent with partition-dependent arithmetic in the solve. They cannot
be attributed solely to the reporting reductions. Taylor–Green's mass
drift is much larger than its rank spread and already present in 9.3.
At matching rank counts all Taylor–Green final population, density and
velocity values matched 9.3 exactly. Only the two-rank integrated velocity
L2 error changed, by -6.938893903907228e-18. No conservation correction
or acceptance tolerance was introduced.

### Native checkpoint defects

**All 18 writer/reader pairs per build restored all nine populations
exactly. None reproduced the complete uninterrupted trajectory.** This
includes six same-rank and twelve changed-rank runs. Step-8 maximum
absolute differences over all nine combinations per flow follow.

| Flow | Time | Mass | Energy | Density field | Velocity field | Population |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Taylor–Green | 8.492e-10 | 4.301e-7 | 0.035689 | 9.154e-6 | 0.00182827 | 2.641e-5 |
| Couette | 2.189e-8 | 4.441e-16 | 3.462e-9 | 1.444e-15 | 1.829e-5 | 1.444e-4 |

Three distinct findings explain the discrepancy.

1. Immediately after loading, density differs by at most 4.441e-16,
   but speed and kinetic energy are zero. The loaded population moments
   give peak speeds of 0.989696 and 0.0288675. In
   `CFDSolver::calculateDensitiesAndVelocities` the normalization reads
   the existing velocity instead of the accumulated momentum in the
   writable vector. This invalidates immediately reported macros.
2. The checkpoint contains post-collision populations. The normal
   `CFDSolver::run` applies another collision on entry. The diagnostic
   control uses the same loaded state, then advances the public stream,
   filter and collide loop without that extra call. From a one-rank writer,
   one-rank final fields then match exactly for both cases. With two and
   four readers maximum velocity differences fall to 3.597e-15 and
   3.008e-16 respectively. These controls have no data processors.
3. Default text precision rounds the step-4 times to 0.00641275 and
   0.0707107. The Taylor–Green stencil scaling is also stored as 34.641.
   The scaling transfer is inactive. Replacing only the time line on a
   copy with the original 17-digit time and using the no-extra-collision
   control gives exact one-rank equality of all measured quantities,
   including analytical errors.

The original 9.3 one-rank Taylor–Green writer, reader and control reproduced
the zero loaded speed, extra-collision discrepancy and time offset. These
are pre-existing restart defects. No checkpoint semantics were changed.
A production fix needs explicit phase handling and tests for initialization,
forcing, multistep history and compressible state before generalization.

### Historical format and scope

The historical writer produced a version-4 distributed triangulation.
The native 9.3 restart succeeded. The 9.8 reader exited 1 in
`Triangulation::load` requiring version 5, before a snapshot was available.
No version bytes were edited. A future conversion should read with the
original library and verify mesh and population transfer independently.

A supplementary compressible D2Q25H smoke run used the built
`examples/step-13/sdp` executable inside the same container environment.
For each n in 1, 2 and 4, run the following from the build directory.

```bash
timeout -k 10s 60s mpirun --oversubscribe --mca btl self,vader \
    --mca btl_vader_single_copy_mechanism none -np "$n" \
    examples/step-13/sdp 2 --horizontal 0.1 --order-fe 2 --cfl 0.4 \
    --streaming sl --equilibrium quartic --tmax 0.01
```

The reference unity binary exited 0 on one rank and timed out on two
and four. Both rebuilt modes exited 0 on all three sizes. All completed
runs printed one step with density errors 0.000247038 and 0.00138532 at
display precision. This is a liveness check only. No claim is made for
compressible checkpoint accuracy, other MPI transports, multi-node
scaling, longer trajectories, mesh adaptation or changed polynomial order.

## Mission 3b.1 checkpoint correctness

Reference 91bac030. Solver fixes through 8cc057ea. The reference and
updated runs use the same deal.II 9.8 image, MPI transport, release
configuration, assertion settings and thread counts described above.

### Changes and compatibility

* The shared constructor path now divides the accumulated momentum by
  density at each locally owned DoF, then updates ghosted values. This
  also covers the compressible solver's second reconstruction.
* Both run methods perform their initial collision only on a fresh start.
  A saved step already contains post-collision populations. The compressible
  path also preserves loaded populations at step one instead of running
  fresh-start initialization. Normal streaming, filtering, collision
  and data processor order within the loop are unchanged.
* The existing four-line status file writes time with double max_digits10
  (17 significant digits), then restores the previous precision. File
  names, line order, other fields, mesh, population payloads and readers
  are unchanged. Both f and g writers use this path. This preserves the
  binary double on a decimal round trip. It cannot recover digits lost
  in an older file.

### Trajectory experiment

The external observer records the loaded state **before** calling run,
then uses a read-only data processor after each normal collision. It
compares owned fields at exact physical coordinates and checks every
rank's metadata, point coverage, finite values, iteration, time step,
time, mass, energy and MPI finalization. The two D2Q9 configurations
above were retained. Smooth density propagation (SDP) uses the step-13
problem on a periodic unit square, refinement 2, order 2, D2Q25H, quartic
equilibrium, BGK, scaling 1, CFL 0.4, viscosity 1e-6 and horizontal
speed 0.1 sqrt(1.4/3). The primary run uses the default heat capacity
ratio 1.4. A separate control varies only that ratio to 2, making
2 Cv - dim zero. This removes the independent thermal population in
this configuration. It does not validate general thermal restarts.

Each case uses three uninterrupted runs through step 8, three independent
writers through step 4, and all nine 1/2/4 writer-reader combinations.
The [384 comparisons](CHECKPOINT_3B1_DELTAS.csv) include these checks
and twelve older 9.8 checkpoint reads in unity mode. Scalar differences are signed
(observed minus reference). Field differences are maximum absolute
values, with Euclidean velocity norm. Thermal columns are zero for
D2Q9 where no thermal field exists.

| CSV comparison | Reference for each row |
| --- | --- |
| reference | Uninterrupted run at 91bac030 with the same rank count |
| write | Uninterrupted run through the same step, output disabled |
| load | Step-4 writer before serialization versus reader before run |
| resume | Uninterrupted run on the reader's rank count at steps 5–8 |
| previous | Earlier 9.8 files compared with the current writer at 4 and uninterrupted runs at 5–8 |

All 96 uninterrupted step comparisons with 91bac030 and 48 independent
writer comparisons were exactly equal. All 36 new loads preserved every
f population exactly. Every new timestamp, time step and iteration counter
matched. The 60 reference launches and 138 updated launches (66 separate,
72 unity, including older reads) exited successfully. All 322 updated
rank processes reported finalization. All 826 comparable per-rank
snapshot files matched byte for byte between the builds. Successful process exit does not imply matching thermal data.

Maximum absolute step-4 differences across all nine loads follow.
Density and velocity are reconstructed from post-collision populations.
The writer's stored macros were evaluated during collision. Rounding
in moment recovery and the order of summation can affect these values
even with identical populations.

| Case | Density | Velocity | Mass | Energy | g | Temperature |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Taylor–Green | 4.44e-16 | 1.45e-15 | 9.24e-14 | 2.31e-14 | n/a | n/a |
| Couette | 4.44e-16 | 6.97e-17 | 1.33e-15 | 1.69e-20 | n/a | n/a |
| SDP 1.4 | 1.33e-15 | 1.67e-16 | 6.66e-16 | 3.04e-18 | 4.97e-3 | 2.16e-3 |
| SDP 2 | 1.11e-15 | 2.16e-16 | 6.66e-16 | 4.34e-18 | 0 | 8.39e-5 |

At steps 5–8, all measured values matched exactly for all same-rank
Taylor–Green, Couette and SDP 2 restarts. The following maxima are over
the six **changed-rank** combinations and all four continued steps.

| Case | Density | Velocity | f | Mass | Energy |
| --- | ---: | ---: | ---: | ---: | ---: |
| Taylor–Green | 6.66e-16 | 3.79e-15 | 2.78e-16 | 7.11e-15 | 5.33e-15 |
| Couette | 1.44e-15 | 3.52e-16 | 6.66e-16 | 2.22e-16 | 4.41e-20 |
| SDP 1.4 | 7.06e-5 | 2.67e-4 | 1.16e-3 | 1.72e-6 | 5.05e-8 |
| SDP 2 | 2.22e-15 | 4.95e-16 | 2.22e-15 | 2.22e-16 | 3.47e-18 |

Changing ranks changes the arithmetic history of the first four steps.
The small differences for the three reproducible cases are consistent
with partition-dependent local arithmetic and reductions. Pointwise
differences cannot be explained solely by the final global reduction.
No new tolerance was used. SDP 1.4 differs even at identical ranks.

The six original Mission 3b Taylor–Green and Couette checkpoints loaded
on their original ranks. The old stored time was recovered exactly.
All measured continued fields, mass and energy matched at steps 5–8.
Time retained offsets up to 8.492e-10 and 2.189e-8 respectively.
The unity run also read all twelve filesets generated with the 91bac030
archive, including the two compressible configurations. Every f field
was exact. The default thermal case again lost g information. The SDP
time offset was the same as for Couette. Time-dependent boundary data
or stopping criteria may be sensitive to these unrecoverable offsets.

### Findings for separate issues

1. **Thermal population recovery.** The default compressible run writes
   both checkpoint and checkpointG. In `CompressibleCFDSolver::applyCheckpointToG`
   the presence of the second file is checked, but its load call is
   commented out. The code constructs g from f. The largest g difference
   at load is 0.00496690411077827, already present in the reference.
   Every same-rank default SDP continuation diverged. Over steps 5–8
   the same-rank peak velocity difference was 2.67e-4 and the population
   differences reached 1.16e-3 for f and 4.96e-3 for g. In a separate
   diagnostic executable only, the observer copied the writer's 25
   thermal populations at each matching coordinate into the reader via
   getG(), updated ghosts and entered run normally. It left the loaded
   temperature untouched. All steps 5–8 then matched exactly on 1, 2 and
   4 ranks for same-rank restarts. This isolates the cause without
   changing production thermal reconstruction.
2. **Loaded temperature.** Even the zero-g control has an initial temperature
   discrepancy. The compressible constructor's temperature loop indexes
   velocity by stencil direction instead of the current DoF. This can
   also select a nonlocal index. Review temperature reconstruction and
   distributed access independently. The velocity field itself is
   recovered using the correct owned DoFs.
3. **Automatic selection.** Source inspection shows iteration 1 requests
   a scan of all status files. The prefix removal is specific to either f
   or g while the directory may contain both. A nonnumeric stem can reach
   stoi. The step-one regression covers the single-distribution path.
   The compressible experiments use explicit step 4.

No thermal loading, checkpoint discovery, scaling conversion or unrelated
historical defects were addressed. These tests do not establish restart
equivalence for forced, adaptive or multistep methods, mesh changes,
different stencils or multiple nodes.

### Reproduce the checkpoint checks

Use the cached 9.8 image and the build environment above. The new
Boost.Test case `Checkpoint_test/Checkpoint_PostCollisionRestart`
checks a real step-one save and load, time, iteration, populations,
independently accumulated density and momentum, and continuation to step
3. The external runner tests all rank combinations. It returns nonzero
for the unresolved default SDP population and trajectory failures.
The CSV reports numerical differences directly. No tolerance is applied
to decide whether a cross-rank deviation is significant.

```bash
export OFFLINE=1 JOBS=2 UNITY=OFF
scripts/podman-build
scripts/validate-checkpoints > bin/checkpoints.log 2>&1
run=$(sed -n 's/^Results in //p' bin/checkpoints.log)
cat "$run/status.txt"
cat "$run/differences.csv"
```

For an independent reference, use a temporary detached checkout of
91bac030 with a copy of the current test harness. Only the harness
files are overlaid. The main and historical worktrees remain unchanged.

```bash
ref=$(mktemp -d "$PWD/bin/checkpoint-reference.XXXXXXXX")
git worktree add --detach "$ref" 91bac030
cp scripts/validate-checkpoints "$ref/scripts/"
cp scripts/mpi-checkpoint/{CMakeLists.txt,checkpoint.cpp,checkpoint-run,checkpoints.py} \
    "$ref/scripts/mpi-checkpoint/"
(cd "$ref" && OFFLINE=1 UNITY=ON JOBS=2 scripts/podman-build --target natrium)
(cd "$ref" && UNITY=ON scripts/validate-checkpoints > bin/reference.log 2>&1)
before=$(sed -n 's/^Results in //p' "$ref/bin/reference.log")
UNITY=ON OFFLINE=1 JOBS=2 scripts/podman-build
UNITY=ON scripts/validate-checkpoints "$before" > bin/checkpoints-unity.log 2>&1
after=$(sed -n 's/^Results in //p' bin/checkpoints-unity.log)
python3 scripts/mpi-checkpoint/checkpoints.py "$after" --reference "$before" --previous "$before"
```

Run the commands without shell errexit so the known failures do not
prevent inspection. The optional argument to validate-checkpoints is a
prior 9.8 results directory mounted read-only. The runner also accepts
the original Mission 3b MPI output for the two D2Q9 flows. For the
measurements recorded here, the reference archive and matching source
were copied before the solver rebuild. Each case ran in a separate
process with a 90 s timeout, 10 s kill grace and one thread per rank.

### Regression and release assessment

Both incremental builds completed all 28 targets. Peak container memory
during compilation was 4,126,343,168 bytes (unity) and 3,273,482,240
bytes (separate including the library build). Previously documented
compiler warnings remain, including deal.II deprecation diagnostics.
No new warning in the added test or observer was identified.

* The new case passed all seven assertions separately on 1, 2 and 4
  ranks in both modes. Each full unit report recorded 153 of 161 cases
  passing, including all 152 passes at 91bac030. Eight historical
  failures remain, including four aborts. The existing different-Mach
  restart case remains a separate scaling issue.
* Both validation runs retained nine isolated integration passes and
  five instrumented passes. The original aggregate integration run
  completes case 15 and aborts in case 14 as before. Both CTest runs
  retain the failed unit and integration targets and pass mpi_shutdown.
* Both 138-row comparisons match MIGRATION_9_8.csv byte for byte.
  The original 38-launch modern MPI runner completed with all rank
  finalization markers. Its six same-rank resume comparisons are exact.
  Its comparison exit remains 1 because it reports any nonzero difference.
* The per-step checkpoint runner reports 21 failed checks in separate
  mode and 24 in unity mode. All are default SDP. Nine native g loads
  differ and three same-rank continuations differ at each of four steps.
  The unity run also checks three older default SDP checkpoints, which
  exhibit the same g defect. No failure was filtered or tolerance added.

The three targeted defects are resolved in the exercised paths.
The D2Q9 results support same-configuration restart for the two tested
flows. General compressible checkpoint equivalence remains a release
blocker. Thermal reconstruction needs a separate issue before that
capability is advertised.
