# What changed since the original NATriuM solver?

The reference is [the original source at f07fbfca](https://github.com/lettucecfd/NATriuM/tree/f07fbfcababe38810c353594c7c521cb21f68179).
The most important change for existing simulations is how NATriuM resumes a simulation. For runs
that start from the initial conditions, the aim was to preserve the
existing collision and streaming methods while updating deal.II.

## Restarting a simulation

A checkpoint represents the state **after collision**. The old solver
loaded that state and collided it again before the next streaming step.
It also recovered momentum without dividing by the local density.
A restart could therefore depart from an uninterrupted run even when
the population files were intact.

The solver now reconstructs velocity as momentum divided by density,
updates the ghost values and resumes with the next streaming step.
It writes time with 17 significant digits so that a double survives
a round trip through the text status file. Reading an older file cannot
recover digits lost when it was written.

For compressible flow the old writer saved both distributions, but the
reader estimated the thermal distribution `g` from `f`. In the SDP case
with γ = 1.4, the largest error in `g` immediately after loading was
**4.97 × 10⁻³**. Reading the stored `g` reduced that error to **zero**.
An ordinary restart now checks that the two archives belong together
and rejects missing or inconsistent thermal data. The old estimate
remains available explicitly through `ThermalRestartMode::initialize_from_f`.

### What the restart tests establish

We wrote checkpoints at step 4 and resumed through step 8 for Taylor–Green,
Couette, SDP at γ = 1.4 and 2.0, and Sod. Each case used all nine
combinations of 1, 2 and 4 MPI ranks for writing and reading.

* All 45 loads restored `f` exactly. All 27 thermal loads restored `g` exactly.
* With the same rank count, the measured fields and integrals at steps
  5–8 matched the uninterrupted runs exactly.
* Changing the partition can change the subsequent arithmetic. For
  example, the largest difference in Sod's `g` over steps 5–8 was
  7.11 × 10⁻¹⁵. Even uninterrupted Sod runs on different partitions
  differed by up to 6.22 × 10⁻¹⁵ at step 4.

These results apply to native deal.II 9.8 checkpoints on the same
discretization. For a change in Mach number, the D2Q9 reader again
transfers moments between stencil scalings. The test verifies density
and velocity recovery only. We have no validated converter for
deal.II 9.3 checkpoints.

See the [MPI and restart experiments](docs/MPI_CHECKPOINT_VALIDATION.md)
and [thermal checkpoint data](docs/THERMAL_CHECKPOINT_RECOVERY.md).

## Comparing uninterrupted simulations

The old installation notes specify deal.II 9.3.3. The closest available
official image was 9.3.0, so we built the unmodified source against that
version. The new build uses deal.II 9.8.0, GCC 13.3 and C++20. The
compiler, Boost and other libraries changed as well.

Of 138 single-rank observations, 77 matched exactly and 61 differed.
For example, the Poiseuille peak velocity was unchanged. In the smooth
semi-Lagrangian advection case on the fine mesh at polynomial order 8,
the maximum error changed from 3.26716 × 10⁻¹¹ to 3.26295 × 10⁻¹¹.
Both current build modes reproduce the same 138-row comparison file.

The [historical build](docs/HISTORICAL_BASELINE.md) describes the
reference cases. The [migration analysis](docs/MIGRATION_9_8.md) explains
the differences, with [absolute and relative differences for every
measurement](docs/MIGRATION_9_8.csv).

## Building, running and diagnosing failures

| Legacy behavior | Current behavior |
|---|---|
| Building depended on a locally configured deal.II installation. The default unity build could hide missing includes. | A rootless Podman build pins the deal.II image. All 28 targets build both together in unity mode and as separate translation units. |
| The unit executable could print its report and then segfault during MPI finalization. | Solver objects now go out of scope before deal.II releases its vector pools and finalizes MPI. A separate test checks shutdown. |
| The XML constructor parsed input before declaring the parameters. | It declares the schema first. Tests verify the values actually applied and check diagnostics for invalid input. |
| The integration driver could return success after a numerical failure. An MPI abort in one case prevented later cases from running. | Failed checks return a nonzero status. CTest runs each case and each collision variant in its own process. |
| The boundary-hit comparator used a distance tolerance to order points. | Ordering and geometric coincidence are separate operations. Tests check ordering, permutations and preservation of hit destinations. |

One boundary issue remains. For three nearly coincident points, the
order of insertion can determine whether they form one group or two.
All three hits survive, but the choice of evaluation point can affect
spatially varying wall data. See the [six insertion orders](docs/MPI_CHECKPOINT_VALIDATION.md).

For commands and implementation details, see [building and testing](docs/BUILD.md),
[solver architecture](docs/ARCHITECTURE.md) and [runtime correctness](docs/RUNTIME_CORRECTNESS.md).

## Interpreting the test results

| Test suite | Original source on 9.3.0 | Current source on 9.8.0 |
|---|---:|---:|
| Unit cases | 149 of 157 | 159 of 163 |
| Integration cases by original ID | 9 of 15 | 12 of 15 |

All previously passing cases still pass. The counts include new tests
and repairs to test setup. For example, the 3D forcing fixture now uses
the existing isothermal wall conditions. The advection benchmark now
initializes its sparsity pattern after distributing degrees of freedom.

Two collision-selection tests now check that unsupported requests are
rejected. **Steady-state and incompressible equilibria are retired.**
Old inputs using these equilibria or `--collision ss` or `--collision inc`
need an explicit choice of model. This does not remove ordinary
incompressible flow simulations. The two corresponding integration
entries check XML rejection and provide no evidence of flow accuracy.

The full suite still fails. Splitting case 14 into five entries gives
16 passes out of 19 and makes the regularized BGK failure visible.

* **VmultLimiter** has no effect. Its unit test produces 1.14638 for
  an upper bound of 1.
* **DealIIWrapper** lacks an implemented time step. Three unit tests
  and integration cases 4 and 6 fail.
* **Regularized BGK with forcing** underpredicts the case 14 Poiseuille
  peak velocity by 42.59%. Standard BGK and MRT pass this test.

The [test recovery report](docs/TEST_RECOVERY.md) gives the individual
results and remaining scientific questions. D2Q777 remains outside the
validated set. CI and a tagged release are still pending. No performance
improvement is claimed.

The [initial repository assessment](docs/INITIAL_ASSESSMENT.md) records
the build failures and priorities before the port.
