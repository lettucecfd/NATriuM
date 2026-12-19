# NATriuM modernization

## Mission 3 closeout

Mission 3 closes at the validated development baseline documented in
[test recovery](docs/TEST_RECOVERY.md). The last source change was
ee230abb. This branch is suitable for continued development with the
limitations below. A tagged release and automated CI remain deferred.

* Both unity and separate builds compiled 28 targets. Both retained all
  138 reference measurements and passed 159/163 unit cases and 16/19
  integration entries. The full test commands still return failure.
* The limiter is inactive. The deal.II time-stepping wrapper lacks a
  working step implementation. Regularized BGK fails the forced
  Poiseuille test. Avoid relying on these paths for scientific results.
* Steady-state and incompressible equilibrium selections are retired.
  Their tests now verify input rejection. Ordinary incompressible flow
  remains supported with the validated configurations.
* MPI shutdown passed and each build passed 395 checkpoint comparisons.
  The MPI diagnostic checks can be sensitive to interleaved output.
  Cross-rank differences and restart limitations are documented below.

See [build and test commands](docs/BUILD.md),
[runtime correctness](docs/RUNTIME_CORRECTNESS.md),
[MPI and checkpoint validation](docs/MPI_CHECKPOINT_VALIDATION.md)
and [thermal recovery](docs/THERMAL_CHECKPOINT_RECOVERY.md).
D2Q777 remains excluded. Performance work is deferred.

# Mission 1 technical report

## Scope and history

Assessed modernization at f07fbfca, 1,510 reachable commits, no local tags. History starts at 40a6a80e (September 2013). HEAD follows the April 2023 compressible snapshot b94b5050 with four README edits. No tracked GitHub Actions or Travis pipeline was found at HEAD.

| Evidence | Interpretation |
| --- | --- |
| 18df2a4e, October 2013, root CMakeLists.txt | Requested deal.II 8.0. Earliest identified target, exact original compiler environment unknown. |
| 25c0b043 and src/analysis/valgrind-analysis/refinement_5/sed0ptRs0 | Compatibility work for pre-8.1 and a recorded 8.1.0 shared library run |
| 77c0c4ee and a867d4d6 | 8.3.0 port and later 8.4.2 migration discussion. The latter documents a mapping-sensitive Taylor–Green error on non-integer domain lengths. Include this case when validating geometry. |
| cf1da70a, July 2021 | 9.2.0 and 9.3 migration, including test fixes |
| src/doc/INSTALL.txt at 48c3e31e, February 2022 | Last explicitly documented working stack is deal.II 9.3.3, Boost 1.76, Trilinos 13.0.1 and p4est 2.2. |
| b94b5050, April 2023 | Includes checkpoint testing history. No exact dependency lock or complete passing test log for HEAD was identified. |

## Build and test assessment

See [build instructions](docs/BUILD.md) and [architecture](docs/ARCHITECTURE.md). The project still requests deal.II 8.0 and Boost 1.54 minimum, with system, filesystem, unit_test_framework and program_options. Actual requirements include MPI and Trilinos through BasicNames.h and distributed mesh support. CMake requests C++17. Verify effective compiler flags from compile_commands.json before changing language mode.

The host rejected CMake 2.8.8 compatibility. Raising the policy minimum to 3.16 cleared this error and exposed missing host deal.II. The container isolates dependencies. Legacy unity concatenates the library and unit cases into one translation unit each, masking include dependencies and making incremental rebuilds expensive. Mission 1 preserves this default and adds a diagnostic split mode.

Inventory at HEAD includes 96 library and 58 test .cpp files. A line-based scan found 169 lines beginning with BOOST_AUTO_TEST_CASE after whitespace, including possible block comments. Only a built test binary can confirm registration. The integration driver invokes 15 cases, including smooth and nonsmooth transport, moving walls, periodicity, forcing and collision convergence. The old tests target pointed to ./bin/test from the build directory and lacked dependencies. CTest now registers both executables serially, checks the integration failure summary and builds both through the tests target. Future work should make the runner return a meaningful exit status and verify its summary against the HTML outcomes.

## Observed results on Fedora 45

Rootless Podman pulled the official 9.8.0 Noble amd64 manifest pinned in Containerfile. The installed configuration confirms MPI, p4est, Trilinos and Epetra enabled, Tpetra disabled. The base image failed Boost filesystem discovery. Adding the missing development packages in a derivative yielded CMake 3.28.3, GCC 13.3.0 and Boost 1.83.0. Generated Release flags include -std=gnu++20 and -O2. The derived image ID on this machine begins 57acdbbc2be9. Archive it for byte-level replay because Ubuntu package repositories evolve.

| Command | Result | Peak cgroup bytes |
| --- | --- | ---: |
| scripts/podman-build -- -k | Configured, 96-source library unity compilation failed with 57 errors and 527 warnings | 2,146,975,744 |
| UNITY=OFF scripts/podman-build --target tests | Configured, AdvectionOperator.cpp and AdvectionTools.cpp failed with 10 errors across two jobs | 2,864,128,000 |

Counts include repeated template instantiations and parser cascades. Both builds stopped before linking. These peaks cover failed builds only. CTest discovery listed unit and integration. Neither ran, so numerical equivalence, runtime MPI behavior, downstream compilation and test success remain unknown. Local evidence is under ignored bin/mission1 in environment.log, packages.tsv, base.log, unity.log and split.log.

### Compiler triage

Paths are relative to src/library/natrium. Recompile after each group to distinguish primary and secondary errors.

| Group | Evidence and validation needed |
| --- | --- |
| Template signature | utilities/DealiiExtensions.h:99 and .cpp:386,727,734 cannot resolve identity. Repair template deduction first. Reassess missing face orientation, map and subscript diagnostics afterward. |
| Function namespace | problemdescription/ProblemDescription.h:235–237, Benchmark.h:44–45 and CompressibleBenchmark.h:43 use dealii::ConstantFunction. Check Functions namespace and preserve component counts. |
| Mesh traversal | utilities/DealiiExtensions.cpp:175,338 and advection/SemiLagrangian.cpp:818,871 use number_of_children or active. Compare refined and periodic face traversal before accepting replacements. |
| Distributed ownership | solver/CFDSolver.cpp:561 calls missing n_locally_owned_dofs_per_processor. Validate per-rank counts and collective participation. |
| Tensor layout | boundaries/BoundaryTools.h:111 passes a Vector to Tensor::unroll. Verify component ordering in both dimensions. |
| hp and finite elements | utilities/ContinuousBoundaryGradient.h:124 names hp::DoFHandler despite the fallback macro. The old hp header is absent but its include is inactive. The .cpp:245 finite element subscript also fails. Check active element selection. |

Warnings include deprecated SolutionTransfer, DoFTools support point and locally relevant DoF calls, std::binary_function and Boost filesystem extension. Separately investigate D2Q777.h:2405 where GCC reports a non-void path without return. Validate opposite-direction coverage before changing any stencil behavior.

## Prioritized roadmap

1. **P0 — Mission 2, compatibility and reference results.** Reconstruct the documented 9.3.3 stack in isolation and record exact revisions, dependency versions and test outcomes. If HEAD fails there, also check the documented revision and label the difference. With separate authorization for C++ changes, port the API groups above in small commits without changing algorithms. Build library, tests, examples and analysis. Run both suites, preserve all failures and compare single-rank and two-rank results, restart, conservation and convergence against the same source baseline. Stop for scientific review on discrepancies.
2. **P1 — Regression infrastructure.** Make integration exit status reliable. Add CI using the pinned environment, publish logs and HTML, run quick checks per change and full convergence and MPI checks on schedule. Track historical failures explicitly. Record mesh, order, time step, rank count and compiler options.
3. **P1 — Build graph.** Replace global include/link paths with target usage requirements and imported Boost targets. Declare effective C++ standard and dependency features explicitly. Replace recursive globs with audited source lists, remove duplicate build references to compressible solver files after checking target parity, then evaluate bounded native unity batches against non-unity CI.
4. **P2 — Ownership and maintenance.** Audit lifetimes through solver, processors and MPI teardown. A textual scan found 383 library lines referencing boost::shared_ptr. Prefer values and unique ownership where possible, references for borrowed data and standard shared pointers for proven shared lifetimes. Migrate Boost.Filesystem and Assign separately. Keep Program_options and Boost.Test until substitutes have parity. Compare commented streaming code, dormant CMake trees and collision paths with scientific owners before classifying anything as dead.
5. **P3 — Performance.** Establish repeatable SL and SEDG periodic benchmarks at fixed order and problem size. Measure setup, streaming, collision, communication, output, memory per rank and steps per second. Repeat at one, two and four physical cores with controlled thread counts. Profile ghost exchange, sparse matrix traffic and population layout before proposing vectorization or parallel changes. Require unchanged scientific checks for every optimization.
