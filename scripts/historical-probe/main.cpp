// Additional observations on the historical integration cases, separate from the test suite.
#include <iomanip>
#if __has_include("natrium/utilities/MPIScope.h")
#include "natrium/utilities/MPIScope.h"
#else
#include "natrium/utilities/MPIGuard.h"
#endif
#ifdef MEASURE_MASS
#include "natrium/solver/BenchmarkCFDSolver.h"
#include "natrium/solver/PhysicalProperties.h"

template <size_t dim>
void observe(natrium::CFDSolver<dim> &solver, size_t id) {
    auto mass = [&]() {
        return natrium::PhysicalProperties<dim>::mass(solver.getDensity(),
                                                      solver.getAdvectionOperator());
    };
    const double initial = mass();
    solver.run();
    const double final = mass();
    std::cout << std::setprecision(17) << "MASS\t" << id << '\t' << solver.getIteration()
              << '\t' << solver.getTime() << '\t' << initial << '\t' << final
              << '\t' << (final - initial) / initial << std::endl;
}

#include "observed.cpp"
#else
#include "IntegrationTestCases.h"
#endif

int main(int argc, char **argv) {
    using namespace IntegrationTestCases;
#if __has_include("natrium/utilities/MPIScope.h")
    natrium::MPIScope mpi_scope(argc, argv);
#else
    natrium::MPIGuard::getInstance(argc, argv);
#endif
    if (argc != 2) return 2;
    TestResult result;
    switch (std::stoi(argv[1])) {
        case 1: result = ConvergenceSEDGLinearAdvectionSmooth(); break;
        case 2: result = ConvergenceSEDGLinearAdvectionNonsmooth(); break;
        case 3: result = ConvergenceTestPeriodic(); break;
        case 4: result = ConvergenceTestImplicitLBM(); break;
        case 5: result = ConvergenceTestExponentialLBM(); break;
        case 6: result = ConvergenceTestDealIIWrapper(); break;
        case 7: result = ConvergenceTest3D(); break;
        case 8: result = ConvergenceTestMovingWall(SEDG); break;
        case 9: result = ConvergenceTestForcingSchemes2D(); break;
        case 10: result = ConvergenceTestForcingSchemes3D(); break;
        case 11: result = ConvergenceTestSemiLagrangianPeriodic(); break;
        case 12: result = ConvergenceTestSemiLagrangianAdvectionSmooth(); break;
        case 13: result = ConvergenceTestSemiLagrangianAdvectionNonsmooth(); break;
        case 14: result = ConvergenceTestCollisionSchemes(); break;
        case 15: result = ConvergenceTestMovingWall(SEMI_LAGRANGIAN); break;
        default: return 2;
    }
    for (size_t i = 0; i < result.quantity.size(); ++i)
        std::cout << std::setprecision(17) << "VALUE\t" << result.id << '\t'
                  << result.quantity.at(i) << '\t' << result.expected.at(i) << '\t'
                  << result.threshold.at(i) << '\t' << result.outcome.at(i) << std::endl;
    return result.success ? 0 : 1;
}
