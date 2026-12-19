// Diagnostic for case 14. Measure the first moment after one local collision
// from rest with no streaming or wall interaction. This reports ratios without
// defining another numerical tolerance.
#include "natrium/utilities/MPIScope.h"
#include "natrium/solver/CFDSolver.h"
#include "natrium/benchmarks/PoiseuilleFlow2D.h"
#include "natrium/collision_advanced/CollisionSelection.h"
#include <cmath>
#include <iomanip>
#include <iostream>
#include <vector>

using namespace natrium;

int main(int argc, char **argv) {
    MPIScope session(argc, argv);
    if (dealii::Utilities::MPI::n_mpi_processes(MPI_COMM_WORLD) != 1)
        return 2;
    const double u = 0.0001 / 1.5;
    const double nu = 3 * u / 10;
    auto problem = boost::make_shared<PoiseuilleFlow2D>(nu, 1, u, 3., 2., true);
    auto cfg = boost::make_shared<SolverConfiguration>();
    cfg->setSwitchOutputOff(true);
    cfg->setUserInteraction(false);
    cfg->setSedgOrderOfFiniteElement(2);
    cfg->setAdvectionScheme(SEMI_LAGRANGIAN);
    cfg->setStencilScaling(std::sqrt(3.) * 1.5 * u / 0.1);
    cfg->setCFL(3.);
    cfg->setForcingScheme(SHIFTING_VELOCITY);
    CFDSolver<2> solver(cfg, problem);
    const auto stencil = solver.getStencil();
    const auto &owned = solver.getAdvectionOperator()->getLocallyOwnedDofs();
    const double dt = solver.getTimeStepSize();
    const double impulse = problem->getExternalForce()->getForce()[0] * dt;
    const double tau = calculateTauFromNu(nu, stencil->getSpeedOfSoundSquare(), dt);
    std::cout << std::setprecision(17) << "dt " << dt << " tau " << tau << '\n';
    for (auto method : {BGK_STANDARD, MRT_STANDARD, BGK_REGULARIZED}) {
        cfg->setCollisionScheme(method);
        DistributionFunctions f(solver.getF());
        std::vector<distributed_vector> v;
        distributed_vector rho;
        CFDSolverUtilities::getWriteableVelocity(v, solver.getVelocity(), owned);
        CFDSolverUtilities::getWriteableDensity(rho, solver.getDensity(), owned);
        for (size_t q = 0; q < 9; ++q)
            f.at(q) = stencil->getWeight(q);
        selectCollision<2>(*cfg, *problem, f, rho, v, owned, nu, dt, *stencil, false);
        double momentum = 0;
        for (size_t q = 0; q < 9; ++q)
            momentum += stencil->getDirection(q)(0) * f.at(q)(*owned.begin());
        const char *name = method == BGK_STANDARD ? "BGK" :
                           method == MRT_STANDARD ? "MRT" : "regularized";
        std::cout << "IMPULSE " << name << " expected " << impulse << " observed "
                  << momentum << " ratio " << momentum / impulse << '\n';
        if (!std::isfinite(momentum / impulse))
            return 1;
    }
}
