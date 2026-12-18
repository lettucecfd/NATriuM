// External observer. Link against the unmodified solver archive under test.
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>

#if __has_include("natrium/utilities/MPIScope.h")
#include "natrium/utilities/MPIScope.h"
#else
#include "natrium/utilities/MPIGuard.h"
#endif
#include "natrium/advection/SemiLagrangian.h"
#include "natrium/benchmarks/CouetteFlow2D.h"
#include "natrium/benchmarks/TaylorGreenVortex2D.h"
#include "natrium/boundaries/SemiLagrangianBoundaryHandler.h"
#include "natrium/boundaries/VelocityNeqBounceBack.h"
#include "natrium/solver/BenchmarkCFDSolver.h"
#include "natrium/solver/ErrorStats.h"
#include "natrium/solver/PhysicalProperties.h"
#include "natrium/stencils/D2Q9.h"

using namespace natrium;

namespace {
using Solver = BenchmarkCFDSolver<2>;

struct LinearWall : dealii::Function<2> {
    LinearWall() : dealii::Function<2>(2) {}
    double value(const dealii::Point<2> &p, unsigned int c) const override {
        return c == 0 ? p[0] : 0.;
    }
};

void permutations(Solver &solver) {
    const double eps = 1e-10;
    D2Q9 stencil;
    const auto adv = solver.getAdvectionOperator();
    const auto cell = adv->getDoFHandler()->begin_active();
    VelocityNeqBounceBack<2> wall(2, boost::make_shared<LinearWall>());
    auto flags = wall.getUpdateFlags();
    constexpr size_t direction = 5;
    DistributionFunctions scratch(solver.getF());
    GlobalBoundaryData data(solver.getF(), scratch, stencil, 0.1, 0.001);
    std::array<int, 3> order{{0, 1, 2}};
    std::ofstream out("groups.csv");
    out << "order,groups,hits,x0,x1,x2,max_dx,f0,f1,f2\n" << std::setprecision(17);
    do {
        HitListAtCell<2> hits;
        for (auto i : order) {
            dealii::Point<2> x(0.75 * i * eps, 0);
            LagrangianPathTracker<2> tracker(i, direction, direction, x, x, cell);
            hits.addHit(BoundaryHit<2>(tracker, stencil, 2, 0.001));
        }
        std::array<double, 3> sample{};
        std::array<int, 3> count{};
        double error = 0;
        std::vector<dealii::Point<2>> points;
        for (const auto &group : hits) points.push_back(group.first);
        FEBoundaryValues<2> values(cell, points, *adv->getFe(), adv->getMapping(), flags, data);
        scratch.at(direction) = 0.;
        size_t q = 0;
        for (const auto &group : hits) {
            values.reinit(q);
            for (const auto &hit : group.second) {
                auto i = hit.getDestination().index;
                ++count.at(i);
                wall.calculateBoundaryValues(values, q, hit.getDestination(), hit.getDtHit(), 0.001);
                sample.at(i) = group.first[0];
                error = std::max(error, std::abs(group.first[0] - hit.getCurrentPoint()[0]));
            }
            ++q;
        }
        for (int n : count)
            if (n != 1) throw std::runtime_error("lost or duplicated hit");
        out << order[0] << order[1] << order[2] << ',' << hits.size() << ',' << hits.n_hits();
        for (double x : sample) out << ',' << x;
        out << ',' << error;
        for (auto i : {0, 1, 2}) out << ',' << scratch.at(direction)(i);
        out << '\n';
    } while (std::next_permutation(order.begin(), order.end()));
}

void observe(Solver &s, const std::string &phase) {
    const auto adv = s.getAdvectionOperator();
    const auto &rho = s.getDensity();
    const auto &u = s.getVelocity();
    const auto rank = dealii::Utilities::MPI::this_mpi_process(MPI_COMM_WORLD);
    const auto &sl = dynamic_cast<const SemiLagrangian<2>&>(*adv);
    const auto hits = dealii::Utilities::MPI::sum(sl.getBoundaryHandler().n_hits(), MPI_COMM_WORLD);
    const double mass = PhysicalProperties<2>::mass(rho, adv);
    const double energy = PhysicalProperties<2>::kineticEnergy(u, rho, adv);
    const auto analytic = s.getBenchmark()->getAnalyticUFunction(s.getTime());
    std::ofstream field(phase + "." + std::to_string(rank));
    field.exceptions(std::ios::badbit | std::ios::failbit);
    field << std::setprecision(17);
    double max_u = 0, max_speed = 0, moment_error = 0;
    const auto stencil = adv->getStencil();
    for (auto i : adv->getLocallyOwnedDofs()) {
        const auto &p = s.getSupportPoints().at(i);
        field << p[0] << ' ' << p[1] << ' ' << rho(i) << ' ' << u[0](i) << ' ' << u[1](i);
        double sum = 0, mx = 0, my = 0;
        for (size_t j = 0; j < s.getF().getQ(); ++j) {
            const double f = s.getF().at(j)(i);
            field << ' ' << f;
            sum += f;
            mx += stencil->getDirection(j)(0) * f;
            my += stencil->getDirection(j)(1) * f;
        }
        field << '\n';
        max_speed = std::max(max_speed, std::hypot(u[0](i), u[1](i)));
        moment_error = std::max(moment_error, std::hypot(mx / sum - u[0](i), my / sum - u[1](i)));
        max_u = std::max(max_u, std::hypot(u[0](i) - analytic->value(p, 0),
                                           u[1](i) - analytic->value(p, 1)));
    }
    field.close();
    max_u = dealii::Utilities::MPI::max(max_u, MPI_COMM_WORLD);
    max_speed = dealii::Utilities::MPI::max(max_speed, MPI_COMM_WORLD);
    moment_error = dealii::Utilities::MPI::max(moment_error, MPI_COMM_WORLD);
    const auto err = s.getErrorStats();
    if (phase == "end") err->update();
    if (rank == 0) {
        std::ofstream stats(phase + ".csv");
        stats << "steps,time,dt,dofs,hits,mass,energy,max_u,speed,moment_error";
        if (phase == "end") stats << ",L2_rho,L2_u,max_rho,max_ux";
        stats << '\n' << std::setprecision(17) << s.getIteration() << ',' << s.getTime()
              << ',' << s.getTimeStepSize() << ',' << s.getNumberOfDoFs() << ',' << hits
              << ',' << mass << ',' << energy << ',' << max_u << ',' << max_speed << ',' << moment_error;
        if (phase == "end")
            stats << ',' << err->getL2DensityError() << ',' << err->getL2VelocityError()
                  << ',' << err->getMaxDensityError() << ',' << err->getMaxVelocityError();
        stats << '\n';
    }
}

void simulate(const std::string &flow, const std::string &mode, const std::string &directory) {
    auto cfg = boost::make_shared<SolverConfiguration>();
    boost::shared_ptr<Benchmark<2>> problem;
    const double ma = 0.05;
    if (flow == "tgv") {
        problem = boost::make_shared<TaylorGreenVortex2D>(1., 3, 1. / ma);
        cfg->setStencilScaling(std::sqrt(3.) / ma);
    } else if (flow == "couette") {
        const double speed = ma / std::sqrt(3.);
        problem = boost::make_shared<CouetteFlow2D>(speed / 2000, speed, 2, 1., 40.);
        cfg->setStencilScaling(1.);
    } else throw std::invalid_argument(flow);
    cfg->setSedgOrderOfFiniteElement(2);
    cfg->setCFL(0.4);
    cfg->setTimeIntegrator(RUNGE_KUTTA_5STAGE);
    cfg->setAdvectionScheme(SEMI_LAGRANGIAN);
    cfg->setCollisionScheme(BGK_STANDARD);
    cfg->setUserInteraction(false);
    cfg->setOutputDirectory(directory);
    cfg->setSwitchOutputOff(mode != "write");
    cfg->setOutputCheckpointInterval(4);
    cfg->setNumberOfTimeSteps(mode == "write" ? 4 : 8);
    if (mode == "restart" || mode == "control") cfg->setRestartAtIteration(4);
    else if (mode != "write" && mode != "full") throw std::invalid_argument(mode);
    Solver s(cfg, problem);
    if (flow == "couette" && mode == "full" &&
        dealii::Utilities::MPI::n_mpi_processes(MPI_COMM_WORLD) == 1) permutations(s);
    observe(s, "start");
    if (mode == "control") {
        // Diagnostic only. Checkpoint populations have already undergone collision.
        // Replay the loop body for this fixed-step case without extra initialization.
        while (!s.stopConditionMet()) {
            s.setIteration(s.getIteration() + 1);
            s.stream();
            s.filter();
            s.collide();
        }
    } else s.run();
    observe(s, "end");
}
}

int main(int argc, char **argv) {
    {
#if __has_include("natrium/utilities/MPIScope.h")
        MPIScope session(argc, argv);
#else
        MPIGuard::getInstance(argc, argv);
#endif
        if (argc != 4) return 2;
        simulate(argv[1], argv[2], argv[3]);
    }
#if __has_include("natrium/utilities/MPIScope.h")
    int done = 0;
    if (MPI_Finalized(&done) != MPI_SUCCESS || !done) return 3;
    std::cout << "FINALIZED" << std::endl;
#endif
}
