# Historical baseline for NATriuM

## Provenance and scope

Mission 2a uses the original source at `f07fbfcababe38810c353594c7c521cb21f68179`, the parent of the Mission 1 infrastructure commit. The detached worktree under bin/historical-source remains unmodified. Its src tree is mounted read-only. No Mission 1 CMake changes apply to the historical tests.

The full Docker Hub tag listing for dealii/dealii returned only v9.3.0-focal in the 9.3 series. The [historical Containerfile](../scripts/Containerfile.historical) pins the verified amd64 manifest. The table distinguishes this reconstruction from the environment documented in [INSTALL.txt](../src/doc/INSTALL.txt).

| Component | Documented | Reconstructed |
| --- | --- | --- |
| deal.II | 9.3.3 | 9.3.0, Ubuntu Focal PPA |
| Boost | 1.76 | 1.71.0 |
| Trilinos | 13.0.1 | 12.14.1 Epetra |
| p4est | 2.2 | 2.2 |
| MPI | enabled | Open MPI 4.0.3 |
| Compiler | GCC 9 or later recommended | GCC 9.3.0, GNU C++17 |
| Build | CMake | CMake 3.16.3, Release, -O2, original unity build |

The base failed Boost.Filesystem discovery. The local derivative adds the missing Filesystem, Program_options and Test packages. Focal archive availability and transitive packages can change. Run the legacy software offline with trusted inputs. Keep the modern image separate.

## Reproduction

Run these commands in order on the modernization branch with rootless Podman. The build command creates the detached worktree if absent. Use a fresh checkout for a clean rebuild. Run each command independently so a failing suite does not prevent the probe.

```bash
scripts/historical-baseline build
scripts/historical-baseline test
scripts/historical-baseline isolated
scripts/historical-baseline probe
scripts/historical-baseline advection
```

The optional `scripts/historical-baseline all` requests every CMake target including examples and analysis. The script checks for disk headroom, uses two build jobs at most, limits each container to 20 GiB and uses separate SELinux-labeled mounts. Run sequentially. The solvers run with one MPI rank and thread environment variables set to one. The script keeps build files and case logs in ignored bin/historical-9.3.0. Do not mix output from different runs.

* Inspect `run.*/unit.log` for the Boost.Test module report, assertion failures and incomplete cases. Check `run.*/integration.log` and natrium.html together. The original integration runner returns zero even if a test reports errors.
* The separate probe compiles a private copy of IntegrationTestCases.cpp with calls to solver.run() wrapped in a mass observation. It links the original static library. The wrapper calls the original run once and measures the volume integral of density using PhysicalProperties::mass on both sides. Each selected case runs in a fresh process. Neither test executable uses this instrumentation.
* In `probe.*/ID.log`, MASS rows contain case ID, final iteration, actual final time, initial mass, final mass and signed relative change. VALUE rows contain ID, quantity, expected value, original absolute threshold and measured value. Quantities for cases 12 and 13 are log10 errors, even where the upstream label omits the logarithm.

The commands test, isolated and probe return nonzero for the historical failures below. Run advection independently to obtain the supplementary SL rows on standard output. The original cases remain in both the isolated run and the probe selection. The all build and the advection command completed successfully.

## Build and observed historical failures

All 27 targets reported by the default build, including the library, tests, configured examples and analysis programs, built successfully without historical source or CMake changes. The incremental all build peaked at 4,360,327,168 bytes. Peak cgroup usage for the combined test build was 4,315,279,360 bytes (about 4.02 GiB). Release flags retained C assertions. GCC also warned about a missing return path in D2Q777.h.

### Unit suite

Boost.Test ran 157 cases and reported **149 passed, 8 failed**, including 5 aborted cases in the failure count. It recorded 7,711 of 7,738 assertions passing. A segmentation fault followed the detailed report. The cause of the final fault is unresolved. Boost.Test flagged 29 cases without assertions. A second full run reproduced the same eight failed cases, assertion totals, post-report segmentation fault (exit 139) and integration MPI abort (exit 1).

| Test | Observation |
| --- | --- |
| CollisionSelection2D_test, CollisionSelection3D_test | Unexpected exceptions in 6 of 9 and 14 of 21 assertions respectively |
| VmultLimiter_apply_test | SIGABRT, empty system matrix assertion in SemiLagrangian.cpp:81 |
| Checkpoint_ResumeOtherMa | Two squared differences near 758964.94 against 0.0001 at Checkpoint_test.cpp:312 and 315. Treat changed-Mach restart as unvalidated. |
| CFDSolverConfiguration_ReadFromFile_test | ParameterHandler rejected undeclared entry “Time step size” |
| DealIIWrapper_Convergence_test, DealIIWrapper_MultiBlock_test, DealIIWrapper_MPI_test | Epetra_BlockMap::NumGlobalElements reported “GlobalIndices not int” |

### Integration suite

The original runner wrote five successful SL Couette quantities to natrium.html, then MPI aborted in case 14. The HTML ends at p=10 and contains no remaining cases. There is no complete suite pass.

Run `scripts/historical-baseline isolated` after building. It links a separate dispatcher against the **unchanged IntegrationTestCases.cpp object** from NATriuM_Test. Each of the 15 case invocations runs in a separate process, in original order. Check `isolated.*/status.txt` and the individual logs. This distinguishes an individual failure from cases unreachable in the original runner. It does not test inter-case state.

| IDs | Isolated outcome |
| --- | --- |
| 1, 2 | SEDG smooth and nonsmooth advection passed |
| 3, 5, 11 | Periodic Taylor–Green, exponential and stabilized SL cases passed |
| 7, 8, 15 | 3D flow and both 2D Couette cases passed |
| 9 | 2D Poiseuille passed for shifting velocity. The other two schemes are already commented out upstream. |
| 4, 6 | Abort, deal.II time_stepping.templates.h:551 reports an unimplemented implicit Runge–Kutta method |
| 10 | Abort, SEDG rejects a boundary without DG support in the 3D forcing case |
| 12, 13 | Abort, empty system matrix assertion in SemiLagrangian::reassemble |
| 14 | MPI abort, collision model reported as unimplemented |

All failures above predate any 9.8 source migration in this reconstruction. Dependency versions, index widths and compiler flags can affect them. Their presence under the documented 9.3.3 stack is unknown. Preserve the full suite and compare individual outcomes and measured quantities, including previously failed cases. Any new failure or changed diagnostic warrants investigation.

## Numerical references

These are single-rank observations on the reconstructed stack. The mass probe and unmodified integration object returned identical printed values at 17 significant digits for all 15 quantities from cases 3, 8, 9, 11 and 15. Tables below round some results. Relative mass change is (final − initial) / initial. These observations do not set new tolerances.

### 2D Taylor–Green vortex

Cases 3 and 11 use viscosity 1, Mach 0.05, scaling √3 / Mach, refinement 3 (8×8), p=4, CFL 0.4 and standard BGK. Both ran 1,248 steps to 0.500194433763118 for a requested 0.5. Initial mass was 39.47841760435727. The energy reference is exp(−2) = 0.1353352832366127 at the requested time. The SL case also enables the pseudo-entropic stabilizer, so this comparison cannot isolate the effect of streaming.

| Case | Final / initial kinetic energy | Relative L2 velocity error | Relative mass change |
| --- | ---: | ---: | ---: |
| 3, SEDG | 0.13590123960677225 | 0.000990412250574739 | −5.75944e−15 |
| 11, stabilized SL | 0.13536903540645945 | 0.00112674480867757 | +2.65343e−10 |

### 2D unsteady Couette

Cases 8 and 15 use Re 2000, Mach 0.05, scaling 1, wall speed 0.05/√3, L=1, initial time offset 40, refinement 2 (4×4), CFL 0.4, target duration 1 and initial mass approximately 1. The configuration selects five-stage RK for SEDG. The sup velocity errors decreased monotonically with p for both methods. This is a fixed-mesh order sweep.

| p | Steps | Actual duration | SEDG error | SL error | SEDG mass change | SL mass change |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 57 | 1.00762716 | 1.816685512e−4 | 4.585622855e−3 | −6.66e−15 | −6.00e−15 |
| 4 | 227 | 1.00320775 | 4.464501147e−5 | 5.759900818e−4 | −2.04e−14 | −2.13e−14 |
| 6 | 510 | 1.00173461 | 1.648854963e−5 | 1.332871615e−4 | −4.33e−14 | −6.75e−14 |
| 8 | 906 | 1.00099804 | 2.623514824e−6 | 1.765518779e−5 | −8.26e−14 | −1.47e−13 |
| 10 | 1415 | 1.00055610 | 1.042080802e−6 | 7.377888705e−6 | −1.15e−13 | +6.84e−14 |

### 2D periodic Poiseuille

Case 9 uses shifting velocity, Re 10, Mach 0.1, bulk velocity 0.0001/1.5, height 3, length 2, viscosity 2e−5, refinement 1, p=2, CFL 0.8 and convergence threshold 1e−8. After 4,300 steps (solver time 351093.5297989007), the peak speed was 9.972556304741709e−5 against 1e−4, about 0.27444% low. Mass changed from 6.000000000000004 to 5.999999999998254, a relative change of −2.91619e−13.

### Supplementary SL advection diagnostic

The original AdvectionBenchmark::oneTest calls setupDoFs then reassemble directly. The SL operator initializes the sparsity pattern in setDeltaT. The [separate driver](../scripts/historical-probe/advection.cpp) follows the CFDSolver setup sequence by calling setDeltaT with the same step after setupDoFs. It uses the original periodic domain, D2Q9 operator, matrix block (0,0), multiplication and analytic solution. This is a supplementary experiment. **Original integration cases 12 and 13 remain aborted.**

For refinement N, h = 2^(−N) and Δt = 0.4h/(p+1)². Advance until t ≥ 0.1 and compare with the analytical profile at the actual time. Steps for (N,p) = (2,4), (2,8), (3,4), (3,8) were 25, 82, 50 and 162. The coarse p=8 run ended at 0.10123456790123442, the others within roundoff of 0.1. The observed two-level slope is log2(coarse error / fine error).

| Profile | p | Sup error N=2 | Sup error N=3 | Observed slope |
| --- | ---: | ---: | ---: | ---: |
| Sine | 4 | 1.201630902e−3 | 5.759345278e−5 | 4.383 |
| Sine | 8 | 1.550779716e−8 | 3.267164317e−11 | 8.891 |
| Signed squared sine | 4 | 2.092948606e−2 | 1.025577304e−2 | 1.029 |
| Signed squared sine | 8 | 7.253909539e−3 | 1.500132615e−3 | 2.274 |

Two levels cannot establish asymptotic convergence. In particular the nonsmooth p=4 slope is near one. The scalar profiles have near-zero mean, so no relative mass claim is made for this diagnostic. The flow probes measure mass only. They do not establish momentum or energy conservation, multi-rank equivalence or checkpoint fidelity.
