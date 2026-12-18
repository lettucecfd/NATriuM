# NATriuM architecture

## From case definition to simulation

Start with a driver under src/examples. The top-level NATriuM_exe has mostly commented demonstration code. The scientific implementation is the natrium library in src/library/natrium. Paths below are relative to that directory.

| Area | Responsibility and connections |
| --- | --- |
| problemdescription, benchmarks | Geometry, mesh, physical inputs, initial and boundary data, analytical references for benchmark solvers |
| solver | SolverConfiguration supplies parameters. CFDSolver orchestrates evolution. CompressibleCFDSolver derives from it. DistributionFunctions stores populations. Checkpoint, ErrorStats and SolverStats handle persistence and diagnostics. |
| stencils, collision, collision_advanced | Discrete velocities and weights, collision models and template selection including equilibria and MRT helpers. Audit both collision paths before assuming overlap. |
| advection, timeintegration | AdvectionOperator exposes transport. SEDGMinLee and SemiLagrangian implement distinct paths. Time integrators include low-storage RK, theta, exponential and deal.II wrappers. |
| boundaries | Boundary data and operators including periodic and thermal conditions. SemiLagrangianBoundaryHandler handles characteristic boundary interactions. |
| smoothing, dataprocessors | Filtering and step-specific processing |
| utilities | MPI lifetime, distributed type aliases, command line, logging and timing |

In solver/CFDSolver.cpp, run() initializes the iteration from the start index and calls collide() before checking termination. Each continuing iteration outputs at the current index, increments it, streams, filters, collides and applies processors in order. Final output and timing follow. Preserve this ordering and inspect derived implementations separately.

utilities/BasicNames.h defines WITH_TRILINOS_MPI and aliases sparse matrices and distributed vectors to Trilinos wrappers. MPIGuard manages MPI setup. Treat communicator lifetime, locally owned and ghost indices, constraints and synchronization as part of the scientific contract. Checkpoint compatibility depends on mesh and field layout.

## Build and verification boundaries

src/CMakeLists.txt descends into library, test, examples and analysis. The active library definition is src/library/CMakeLists.txt. The nested natrium/CMakeLists.txt is a separate, inactive definition. Only selected example and analysis subdirectories participate. Preprocessing, postprocessing, historical profiling data and generated Doxygen pages sit outside this graph. Check the source before relying on old generated documentation.

src/test/MainTest.cpp installs a global MPI fixture for Boost.Test. The separate integrationtest/start-test.cpp runs convergence checks and writes an HTML report through HtmlTrace. The analysis tree includes periodic SL and SEDG parallel benchmarks, Taylor–Green and Couette convergence drivers. Use these for controlled measurements after validating the test harness.
