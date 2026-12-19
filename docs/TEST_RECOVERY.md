# Historical test recovery

Mission 3b.3 starts at eaeb1fad. The original reports are described in
[Thermal checkpoint recovery](THERMAL_CHECKPOINT_RECOVERY.md) and
[the migration report](MIGRATION_9_8.md). Passing means the original
assertions or numerical limits were met. An expected failure is still
a failure. Nothing is marked WILL_FAIL, disabled or filtered out of the
full suite.

## Equilibrium retirement after Mission 3b.3

The original developer chose to retire the steady-state and
incompressible equilibria. Both lacked active collision dispatch since
87f43e21. Existing inputs must select a scientifically appropriate model
explicitly. There is no automatic conversion to standard BGK.

| Input | Retired selections |
|---|---|
| Collision / Equilibrium scheme | `Steady-state equilibrium`, `Incompressible equilibrium` |
| Collision / Collision scheme | `BGK steady state`, `BGK incompressible` |
| Command line | `--collision ss`, `--collision inc` |

The parameter reader rejects these values. The CLI and C++ setters
report retirement before solver construction. Enum values stay reserved
to preserve other IDs. The advanced equilibrium templates and associated
preconditioning path have been removed. The legacy steady-state gamma
field remains readable for old files and has no solver effect. The
thermal heat capacity ratio and ordinary incompressible flow simulations
are unaffected. The standalone legacy BGK classes retain their direct
tests and are unavailable via solver configuration.

The 2D and 3D selection tests retain ten active dispatch checks. The
other twenty requests now check rejection and preservation of the prior
selection. Cases `14.incompressible` and `14.steady` verify XML rejection
with a quartic positive control. These results establish configuration
behavior only. Neither case measures a Poiseuille profile. The separate
regularized BGK case retains its original velocity criterion.

### Validation at ee230abb

Both modes built all 28 targets with two jobs per build in the pinned
deal.II 9.8 environment. The largest recorded build peaks were
3,237,650,432 bytes (unity) and 3,284,447,232 bytes (separate).
Use the commands under [Running the tests](#running-the-tests).

| Check | d4e987de | After retirement, both modes |
|---|---:|---:|
| Unit cases | 155/161 | 159/163 |
| Individual integration entries | 14/19 | 16/19 |
| Original integration IDs | 12/15 | 12/15 |

All previous unit passes were retained by name. VmultLimiter and three
DealIIWrapper unit tests remain red. Integration cases 4, 6 and
14.regularized still fail. The aggregate reaches case 1 and returns
status 1. An initial unity aggregate timed out. The complete rerun
finished under the original 300 s limit. CTest passed 17/21 entries
in both modes, including MPI shutdown.
All 138 measurement rows match MIGRATION_9_8.csv byte for
byte, including the 61 previously documented historical differences.

In each mode all 395 checkpoint comparisons passed and 1,105 snapshots
matched the thermal reference byte for byte. Two earlier unity runs
reported a missing diagnostic for invalid iteration and missing info,
respectively. Both ranks returned the expected rejection and finalized,
but their output interleaved as `REJECTED REJECTED Thermal restart`.
A fresh run passed the unchanged diagnostic checks. The log parser
remains sensitive to MPI output ordering. Both MPI comparison files
matched the reference, including the known 50/60 nonzero pairs.
Boundary checks passed with one, two and four ranks.

## Original inventory and decisions

A denotes a production defect, B an outdated test, C missing setup or
infrastructure, D inactive or unsupported functionality and E an open
scientific question. Where a repair uncovered another problem the table
shows both stages. A case number refers to the original integration ID.

| Original unit failure | Class | Root cause and disposition |
|---|---|---|
| CFDSolverConfiguration_ReadFromFile_test | A, B | deal.II rejected the obsolete Time step size entry in the deliberately invalid fixture. The XML reader leaked a deal.II exception and the valid-file check swallowed exceptions. Restored the API contract and made both checks mandatory. |
| Checkpoint_ResumeOtherMa | A, C | The loader read old populations directly in the new velocity units. Restored the D2Q9 moment transfer and isolated the writer directory. |
| CollisionSelection2D_test | D | 3/9 assertions pass. D2Q9 BGK equilibrium dispatches standard BGK, regularized BGK and MRT. The six remaining requests combine those three with incompressible or steady-state equilibria that have no dispatch entry. |
| CollisionSelection3D_test | D | 7/21 pass. BGK equilibrium dispatches standard and regularized BGK on D3Q15, D3Q19 and D3Q27 plus MRT on D3Q19. Neither alternative equilibrium dispatches any of these seven. |
| VmultLimiter_apply_test | D | Both apply overloads are empty. The constructed overshoot remains 1.146377748306407 against the bound 1. |
| DealIIWrapper_Convergence_test | D | The scalar integration path reaches a step function with no implementation. |
| DealIIWrapper_MultiBlock_test | D | The block-matrix test enters the same inactive template. |
| DealIIWrapper_MPI_test | D | The distributed test enters the same inactive template. No distributed time-step result is available. |

| Original integration failure | Class | Root cause and disposition |
|---|---|---|
| 4 Implicit LBM | A → D | An ordinal cast chose an unrelated method. The correct SDIRK constructor now succeeds, then the wrapper reports its missing step. |
| 6 DealIIWrapper | A → D | This case also explicitly selects SDIRK_TWO_STAGES and OTHER. It has the same two defects as 4. |
| 10 Forcing schemes 3D | B | The benchmark changed to thermal walls incompatible with isothermal SEDG. Restored the original no-slip fixture for this test only. |
| 12 Smooth SL advection | C | No sparsity pattern existed at reassembly. The benchmark now sets its actual dt after distributing DoFs. |
| 13 Nonsmooth SL advection | C | Same initialization defect, independent nonsmooth reference and error formula. |
| 14 Collision schemes | D, E | Incompressible and steady-state dispatch are inactive. Isolation exposed a separate forced regularized BGK error. Standard BGK and MRT pass. The original case still fails. |

## Evidence and scope of repairs

### Configuration

The pre-cf1da70a XML reader translated a false result into
`ConfigurationException`. The conversion to parse_input_from_xml lost
that translation. The invalid fixture dates to 93d9e293. It is still
rejected with the parser diagnostic intact. No option to ignore unknown
keys is enabled. The test sets CFL to 10 before reading the distributed
sample and checks it becomes 0.4. It also checks a missing file.
The filename constructor, dating to 2ab5000c, constructed a temporary
default configuration and discarded it. It now delegates to the default
constructor on the actual object. Valid and invalid constructor paths
are tested separately.

### Changed Mach number

c3994f2a introduced the solution-transfer loader and the existing moment
transformation. b94b5050 commented out the call while retaining the
construction of an old stencil. D2Q9's basis uses scaled directions and
contains density and physical first moments in rows 0, 3 and 5. The
existing routine applies the inverse new basis to the old moments at
each owned DoF. That is the quantity the original test checks. It is
not evidence that every lattice has an appropriate basis for changing
units or that transport coefficients automatically match after a change.

The loader invokes this routine only for a changed D2Q9 scaling. It keeps
the routine's existing small-change guard. Scaling is written with
max_digits10 in the same third status line. To protect old files it also
recognizes the requested scaling rounded to the previous six significant
digits. An intentional change indistinguishable from that rounding cannot
be inferred. No other stencil gains rescaling support. Keep the original
scaling for those stencils. The paired thermal reader still rejects
incompatible metadata.

The test now uses its own temporary output directory shared by all ranks.
It compares density and both velocity components immediately after loading
and again after the original explicit collision. The solver does not
perform an extra restart collision. The former velocity squared norms
of about 758965 fell to at most 4.36e-29 on one rank for scaling 1 to
110.5. The original squared-norm bound remains 1e-4. This verifies recovery
of moments, not full trajectory equivalence between Mach numbers.

### Advection and forcing fixtures

daefe1fa introduced the SL advection regressions. 7a4c8e3b put the sparsity update
in setDeltaT. cf1da70a removed the update from setupDoFs. The benchmark
omitted the setDeltaT call used by CFDSolver. Both profiles now run all four points
(refinements 2 and 3, orders 4 and 8) at the original settings. The
largest deviations in log10 sup error were 0.289 smooth and 0.570
nonsmooth (rounded up), below the existing 0.8 limit.

The 3D forcing benchmark dates to de371b5d. The velocity walls in
7a4c8e3b were replaced in b94b5050 by ThermalBounceBack at temperatures
0.8 and 1.2. The test checks a force-driven parabolic profile and uses
the isothermal solver. Its fixture now reuses the benchmark's two
periodic pairs and sets stationary VelocityNeqBounceBack on faces 4
and 5 as in the original setup. The benchmark, thermal walls and
boundary algorithms are unchanged. Only D3Q19 with shifting velocity
is exercised by the existing loop.

### Collision selection and regularization

78c56c7f introduced the equilibrium checks and explicitly reported
steady-state and regularized forcing problems. 87f43e21 commented out
the incompressible and steady-state dispatch entries. At d4e987de the
configuration still exposed these options. There is no evidence that
simply enabling them restores correct forcing. At that revision 20 of
30 dispatch assertions failed. Successful dispatch
alone does not validate forced dynamics.

Case 14 uses D2Q9 and shifting velocity. Each variant has the same
reference peak velocity of 0.0001 and absolute threshold of 0.000005.

| Variant | Observed peak | Result |
|---|---:|---|
| Standard BGK | 0.00010088263817999622 | Pass |
| Incompressible BGK | No result | Missing dispatch |
| Steady-state BGK | No result | Missing dispatch |
| MRT | 0.00010135549340071636 | Pass |
| Regularized BGK | 0.000057413138622428112 | Fail, 42.59% low |

The [impulse diagnostic](../scripts/historical-probe/impulse.cpp)
starts from unit-density rest weights using the case 14 configuration.
It measures momentum after one production collision without streaming
or walls. The time step is 306.1862178478973 and tau is
0.5653197264742181. Dividing the observed impulse by the requested
force times dt gives approximately 1.00000000000016 for standard BGK,
1.00000000000020 for MRT and 0.56531972647436 for regularized BGK.

In AuxiliaryCollisionFunctions.h shifting velocity adds a term
proportional to tau times the force. Standard BGK relaxation divides
the equilibrium difference by tau. Regularized::relax instead projects
the nonequilibrium part onto a second-order tensor. On symmetric D2Q9
that correction has zero first moment, so the shifted equilibrium
contributes the full tau-scaled impulse. There is no compensating
post-collision term for this forcing option. This explains the local
deficit independently of the convergence threshold. It does not
uniquely specify a physically appropriate replacement for all forces
and stencils. No collision or forcing formula was changed.

### Time stepping and limiting

The wrapper tests in 161d5b0c predate the deal.II update cf1da70a,
which commented out the step body and both limiter implementations.
1791b9f7 made the missing step throw instead of falling through.
The wrapper tests start at forward Euler and abort there. They cannot
certify any later integrators. In cases 4 and 6, NATriuM's SDIRK value
6 previously indexed a low-storage explicit method in deal.II 9.8.
Both wrapper constructors now translate enumerators by name. The two
cases now diagnose the missing step instead of a misleading implicit
method error. The commented theta alternative is not the selected
scientific method.

The limiter test was made safe to assemble in 5a51f591. It constructs
an overshoot from the signs in one matrix row, then checks the upper
bound. The old implementation uses Epetra row access, nonlocal import
and per-block clipping. Restoring it without determining the intended
bounds for block sums, negative data and remote source entries could
alter the method. The option remains a no-op and must not be relied on.

## Running the tests

Use [the rootless build instructions](BUILD.md) from the repository root.
Run these commands without shell errexit because the full suites still
return nonzero for unresolved tests. Repeat with UNITY=ON.

```bash
export OFFLINE=1 JOBS=2 UNITY=OFF
scripts/podman-build
scripts/podman-build --target tests
build="$PWD/bin/dealii-9.8.0-$UNITY"
less "$build/Testing/Temporary/LastTest.log"

scripts/validate-9.8 > "bin/recovery-$UNITY.log" 2>&1
run=$(sed -n 's/^Results in //p' "bin/recovery-$UNITY.log")
cat "$run/status.txt" "$run/cases.txt" "$run/impulse.log"
python3 scripts/compare-baseline.py "$run" > "bin/recovery-$UNITY.csv"
cmp docs/MIGRATION_9_8.csv "bin/recovery-$UNITY.csv"

scripts/validate-checkpoints
scripts/validate-mpi
scripts/validate-boundary-mpi
```

Supply a prior 9.8 results directory to `scripts/validate-checkpoints`
to include older-file reads. Use separate build directories for concurrent
Podman runs because each build mount gets a private SELinux label.
The MPI comparison reports any nonzero difference, including the known
partition differences. Compare both CSV files with the previous run.

For a single case use the executable inside the same environment. For
example, after setting build as above, this reproduces the regularized
BGK failure with its own report.

```bash
podman run --rm --network=none --userns=keep-id --memory=20g \
  -v "$PWD/src:/work/src:ro,z" -v "$build:/build:Z" \
  -e NATRIUM_DIR=/work -e NATRIUM_HOME=/build/home -e HOME=/build/home \
  -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e DEAL_II_NUM_THREADS=1 \
  -w /build/test/integration-14.regularized localhost/natrium:9.8.0-noble \
  timeout -k 15s 300s /build/test/NATriuM_Test --case 14.regularized
```

The original driver always returned zero after a completed numerical
failure. It now returns 0 for success, 1 for failed checks or caught
exceptions and 2 for invalid selection. Failed MPI processes can still
terminate via MPI_Abort. Case selection uses 1–15 or 14.bgk,
14.incompressible, 14.steady, 14.mrt and 14.regularized. No argument
retains the aggregate run. It still stops at the first MPI abort.
Use CTest or validate-9.8 for exhaustive execution. Each runs every
variant with a 300 s timeout, separate working directory and report.
CTest has 19 integration entries, one unit executable and mpi_shutdown.
The validation script keeps one status per original case and writes the
individual variant statuses to cases.txt. Each completed numerical
measurement is printed with 17 significant digits. The pass condition
now requires a difference within the original threshold, so a NaN
cannot pass by making a greater-than comparison false.

## Additional MPI test defect (B)

Repeating the boundary checks reproduced the historical four-rank
[failure in Mission 3b](MPI_CHECKPOINT_VALIDATION.md). The two tests
introduced with the boundary framework (c5bc6a78 through c3bc845b)
assumed equal work. Integer division predicted 25 support hits on
each rank, accounting for only 100 of the required 102. Wall cells
can appear in more than one rank's hit list. Summing those local
cell counts also gives the wrong answer.

Both tests now compute the exact destination DoF and direction pairs
whose upstream points lie outside the unit Couette channel. They check
local membership, multiplicity, physical wall membership, the union
of 16 unique cell IDs and global totals of 102 and 204 hits. A const
view exposes the assembled hit list for inspection. No path tracking,
coincidence rules or boundary values changed. The 1-, 2- and 4-rank
checks use the same test names and no numerical tolerance.

## Recommended scope and decisions

* Support the tested XML configurations, same-configuration native
  checkpoint paths, SL and SEDG cases that pass, and the tested
  isothermal D2Q9 and D3Q19 forcing configurations. For changed D2Q9
  Mach number, claim only the measured density and velocity recovery.
  Do not advertise general thermodynamic or cross-stencil conversion.
* **Choose a consistent regularized forcing formulation.** Require the
  intended first-moment increment, stress behavior and a converged
  Poiseuille profile before claiming support. The local impulse evidence
  does not justify silently changing the equilibrium shift.
* **Decide whether deal.II time integration is still a feature.** If
  retained, specify the required methods, linear solve and error-control
  contracts for scalar, block and MPI vectors. Validate these before
  using cases 4 and 6 as evidence of implicit stability. Otherwise
  explicitly deprecate the wrapper and its menu options.
* **Define or retire the limiter.** Specify the source neighborhood,
  sign handling, block aggregation and conservation requirements. Until
  then, treat runs requesting VmultLimiter as unverified. In particular
  users should not assume the current option enforces bounds.

These decisions remain with the scientific maintainers. The failing
checks remain visible pending those decisions.

## Mission 3b.3 results before equilibrium retirement

The final code revision is c0f0707a. Both modes built all 28 targets
using the cached 9.8 Noble amd64 environment in [BUILD.md](BUILD.md),
two jobs per build, assertions enabled, 20 GiB per container. The
instrumented incremental library builds peaked at 2,953,838,592 bytes
(unity) and 2,994,069,504 bytes (separate). These are not peaks for
the entire campaign. Existing deal.II deprecation and initializer
warnings remain.

| Check | eaeb1fad | Recovered, both modes |
|---|---:|---:|
| Unit cases | 153/161 | 155/161, all prior passes retained by name |
| Integration cases by original ID | 9/15 | 12/15, all prior passes retained |
| Individual integration entries | Not registered separately | 14/19 |
| Four-rank boundary tests | 0/2 | 2/2 |
| MPI shutdown | Pass | Pass |

CTest completed 21 entries in both modes. The six red entries are the
unit aggregate, 4, 6, 14.incompressible, 14.steady and 14.regularized.
The regularized HTML report marks the measured value red. Invalid
selection returned 2. Case 10 measured 9.972556304742417e-5 against
0.0001 ± 0.000005. The two checkpoint unit cases also passed together
on 1, 2 and 4 ranks during recovery.

Each final checkpoint matrix passed 395 comparisons including reads of
prior Sod files. All 1,105 corresponding snapshots per build matched
eaeb1fad byte for byte. The two original MPI comparison files matched
exactly in each mode, including 50/60 nonzero pairs. Boundary checks
passed at all three rank counts.

Both final runs at c0f0707a completed through the advection probe.
All seven instrumented integration cases passed in both modes. The
two full-precision 138-row comparisons matched each other and
[MIGRATION_9_8.csv](MIGRATION_9_8.csv) byte for byte. The 61 nonzero
differences from deal.II 9.3 were already present in the 9.8 baseline.
No new numerical discrepancy was observed in these measurements.

The validation scripts returned 1 because the unresolved unit and
integration failures remain active. Both baseline comparisons returned 0.
The outstanding decisions are listed above under recommended scope.
