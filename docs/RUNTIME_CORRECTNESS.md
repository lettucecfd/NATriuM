# Runtime correctness on deal.II 9.8.0

Mission 3a starts from local annotated tag `dealii-9.8-baseline` (c85fe417).
The [migration results](MIGRATION_9_8.md) describe that revision. The
[historical reference](baseline-9.3.json) and [migration CSV](MIGRATION_9_8.csv)
remain unchanged.

## Shutdown and ownership

The old unit executable printed the complete test report and then exited
139. The historical backtrace led from destruction of the static MPI guard
through deal.II finalization to `GrowingVectorMemory::release_unused_memory`
for distributed host vectors. The 9.8 fault address resolved to the same
cleanup routine. In the inspected deal.II headers, the pool is a lazy
function-local static. Its destructor deletes the storage, and the cleanup
routine can subsequently try to clear it. A singleton initialized before
the pool can finalize MPI after pool destruction. This order explains both
traces. No dependency code was patched.

Configured MPI executables now create an automatic `natrium::MPIScope`
before solver objects. Boost.Test uses the same class as a global fixture.
The outer owner releases the MPI timer, its backing stream and finally the
guard holding deal.II's `MPI_InitFinalize`. This lets deal.II clean up while
its static pools still exist. Nested scopes borrow the runtime. The probe
drivers retain a fallback for the unmodified historical checkout.

External drivers must also create the scope before any implicit guard
acquisition and destroy all solver objects and shared guard or initialization
handles before scope exit. A pre-existing singleton remains its creator's
responsibility. MPI restart, concurrent ownership changes, non-local exits,
and shutdown after an explicit MPI abort are outside this guarantee.

### Second failure exposed by orderly shutdown

With scoped ownership alone the process exited 134 at libsc Finalize.
A simple Boost.Test control exited 0. Running the limiter test alone
reproduced the assembly assertion followed by the libsc abort. The test
called `reassemble()` with an empty matrix. Recovery from the assertion
appears to bypass destruction of the live mesh. Restoring the existing
`setDeltaT(dt)` call after DoF setup constructs the sparsity pattern with
the same time step. This change is confined to the test.

The original upper bound now fails with 1.146377748306407 > 1. Both
`VmultLimiter::apply` bodies were commented out already at f07fbfca.
The overshoot therefore survives the call. Implementing a limiter would
change scientific behavior and needs separate review. The test remains
enabled and the assertion is unchanged.

## Semi-Lagrangian boundary hits

The migrated comparator orders finite coordinates lexicographically.
`HitListAtCell::addHit` checks exact identity first and then searches for
a representative at Euclidean distance strictly below 1e-10. No comparator
or boundary code changed in this mission.

* `BoundaryPointStrictOrdering` checks irreflexivity, asymmetry, transitivity
  of order and equivalence, exact duplicates, mixed coordinates and very
  close but distinct points in 3D.
* `BoundaryHitPermutations` checks all 120 insertion orders of five labeled
  hits in 2D. It verifies three groups, exact duplicates, a sub-threshold
  hit, a pair exactly at the cutoff, and each original destination and
  coordinate exactly once.
* Existing assembled Couette tests check 102 and 204 hits on one rank.

Proximity itself is nontransitive. For a chain with adjacent distances
below the cutoff and endpoints beyond it, the first representative can
affect grouping. Permutation invariance here covers separated groups.
The tests do not prescribe a new clustering rule or support NaN keys.

## Warning audit

Reviewed GCC 13.3 diagnostics from the migration unity and separate builds
and the current unity rebuild, following template instantiations to their
callers. D2Q777 is excluded. No warning category was suppressed.

| Diagnostic | Finding and action |
| --- | --- |
| Returning a reference to a temporary | `BenchmarkCompressibleCFDSolver::getBenchmark()` converted the stored derived shared pointer to a temporary base shared pointer. Return that base pointer by value so the caller owns a valid copy. External callers must rebuild. |
| Uninitialized input | Both shock-tube drivers passed an indeterminate `u0` to the Sod constructor. The member is stored but has no active read. Initialize the argument to zero, consistent with the stationary initial velocity. Scaling and model inputs used by the solve are unchanged. |
| Missing return | The diamond initial velocity and turbulent channel mean profile covered only valid component indices. Throw `std::out_of_range` on fallthrough. All existing valid branches remain intact. |
| Array bounds | GCC inlines a default Trilinos block vector's size query in `SemiParallelMatrix::reinit`. The default block index has zero blocks and one offset. In the inspected deal.II header `total_size()` returns zero before indexing in this state. No invalid access established on that path. The warning remains visible. |

Initializer order warnings in Taylor-Green 3D, cylinder, sphere, adaptive
forcing and thermal and equilibrium boundaries did not reveal a read of
a later-initialized member in the inspected initializers. Other categories
include missing braces, suggested overrides, unused names, signed comparisons,
deprecated calls and an extra semicolon. This audit is limited to compiled
paths and compiler diagnostics. It does not establish memory safety under
all inputs or substitute for sanitizer coverage.

## Reproduction

Use the [rootless build environment](BUILD.md) and its cached local image.
The pinned Linux amd64 base digest is
`sha256:cddf9443748f1da02be258e62d3f73e72ba2e92c2b4eee9a899f691755ed7d12`.
The build uses Release with C assertions retained, GCC 13.3, GNU C++20,
Boost 1.83, MPI and Trilinos. Validation uses one rank and one thread.
The container memory limit is 20 GiB.

```bash
OFFLINE=1 JOBS=2 scripts/podman-build
# Both commands below return nonzero while historical failures remain.
OFFLINE=1 JOBS=2 scripts/podman-build --target tests
scripts/validate-9.8 > bin/runtime-validation.log 2>&1
run=$(sed -n 's/^Results in //p' bin/runtime-validation.log)
cat "$run/status.txt"
python3 scripts/compare-baseline.py "$run" > bin/runtime.csv
cmp docs/MIGRATION_9_8.csv bin/runtime.csv
```

Read the detailed unit report, partial `natrium.html` and individual case
logs in the printed directory. The comparison script checks names,
outcomes and finite measurements against Mission 2a. For the unit process
it requires the Boost.Test exit corresponding to the report (201 for
failures, 0 for success). A signal after the report is now a regression.
Negative controls with simulated 139 and 134 exits, a lost original pass
and a failing new case were rejected. The separate byte comparison checks
all numerical fields against the 9.8 tag with no tolerance.

## Results

All 27 original targets and the new shutdown executable built in unity
configuration. The largest observed build peak was 5,895,655,424 bytes
(5.49 GiB) with four jobs. The final incremental build used two jobs.
The automated single-rank suite ran after each correctness change.

| Change | Unit exit | Original unit passes | Isolated integration passes | Changed fields among 138 measurements vs c85fe417 |
| --- | ---: | ---: | ---: | ---: |
| 32038f04 scoped MPI | 134 | 149/149 | 9/9 | 0 |
| dfa68c8b limiter setup with new tests | 201 | 149/149 | 9/9 | 0 |
| b40a31ef benchmark ownership | 201 | 149/149 | 9/9 | 0 |
| 48c5db18 shock-tube initialization | 201 | 149/149 | 9/9 | 0 |
| 0f957be8 component bounds | 201 | 149/149 | 9/9 | 0 |

All five CSVs matched the tagged file byte for byte, including the same 61
nonzero differences from deal.II 9.3.0 detailed in the migration report.
Taylor-Green, unsteady Couette, Poiseuille and SL advection measurements
showed no additional deviation. Five of seven instrumented cases passed,
12 and 13 aborted as before, and the advection driver exited 0.

* The process test creates a timer, uses a distributed vector pool and
  checks `MPI_Finalized` after scope exit. It passed ten consecutive fresh
  processes with `ctest -R '^mpi_shutdown$' --repeat until-fail:10` in the
  container build directory and again in the complete tests target.
* The nested ownership case and both boundary tests also passed alone
  (3,155 assertions). The isolated limiter case exited 201 without a
  shutdown signal.
* The final unit run reported 152/160 passed and 10,867/10,894 assertions
  passed. The eight failing cases include four aborts. The two collision
  selection tests, checkpoint resume at another Mach number, configuration
  file reader and three deal.II wrapper cases retain their historical
  outcomes. Only the limiter changed from aborted to a failed bound check.
* The aggregate integration log and partial HTML show case 15 completing
  before case 14 invokes MPI abort with exit 1. Isolated cases 1, 2, 3, 5,
  7, 8, 9, 11 and 15 passed. Cases 4 and 6 lack the requested implicit RK
  method, 10 rejects a non-DG boundary, 12 and 13 assert on empty SL
  matrices, and 14 lacks the requested collision model.
* The tests target therefore remains red for unit and integration. The raw
  validation runner returned 1 and the final baseline comparison returned 0.
  No test was disabled or threshold changed.

The separate compilation results in Mission 2b apply to the tag. This
mission revalidated unity only. The regression suite does not directly
exercise every standalone example, invalid component path or external API
caller. Multi-rank and checkpoint validation remain for Mission 3b.
