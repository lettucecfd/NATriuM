// Supplementary driver only. The original cases 12 and 13 are still run unchanged.
#include <iomanip>
#if __has_include("natrium/utilities/MPIScope.h")
#include "natrium/utilities/MPIScope.h"
#else
#include "natrium/utilities/MPIGuard.h"
#endif
#include "natrium/benchmarks/AdvectionBenchmark.h"
#include "natrium/benchmarks/PeriodicTestDomain2D.h"
#include "natrium/advection/SemiLagrangian.h"
#include "natrium/stencils/D2Q9.h"

using namespace natrium;

void measure(bool smooth, unsigned level, unsigned p) {
    const double dt = 0.4 * std::pow(0.5, level) / ((p + 1) * (p + 1));
    PeriodicTestDomain2D domain(level);
    domain.refineAndTransform();
    SemiLagrangian<2> op(domain, p, boost::make_shared<D2Q9>(), dt);
    op.setupDoFs();
    // Use the same initialization sequence as CFDSolver, including sparsity setup.
    op.setDeltaT(dt);
    op.reassemble();
    distributed_sparse_matrix matrix;
    matrix.reinit(op.getSystemMatrix().block(0, 0));
    matrix.copy_from(op.getSystemMatrix().block(0, 0));
    distributed_vector f(op.getLocallyOwnedDofs(), MPI_COMM_WORLD);
    distributed_vector old(op.getLocallyOwnedDofs(), MPI_COMM_WORLD);
    distributed_vector exact(op.getLocallyOwnedDofs(), MPI_COMM_WORLD);
    std::map<dealii::types::global_dof_index, dealii::Point<2>> points;
    op.mapDoFsToSupportPoints(points);
    AdvectionBenchmark::getAnalyticSolution(0, f, points, op, smooth);
    double time = 0;
    unsigned steps = 0;
    while (time < 0.1) {
        old = f;
        time += dt;
        matrix.vmult(f, old);
        ++steps;
    }
    AdvectionBenchmark::getAnalyticSolution(time, exact, points, op, smooth);
    exact.add(-1, f);
    std::cout << std::setprecision(17) << "SL\t" << (smooth ? "smooth" : "nonsmooth")
              << '\t' << level << '\t' << p << '\t' << dt << '\t' << steps
              << '\t' << time << '\t' << exact.linfty_norm() << std::endl;
}

int main(int argc, char **argv) {
#if __has_include("natrium/utilities/MPIScope.h")
    natrium::MPIScope mpi_scope(argc, argv);
#else
    MPIGuard::getInstance(argc, argv);
#endif
    for (bool smooth : {true, false})
        for (unsigned level : {2, 3})
            for (unsigned p : {4, 8})
                measure(smooth, level, p);
}
