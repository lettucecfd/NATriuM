// Record the actual post-collision state at every step and the freshly loaded
// state before run(). No copied solver loop or manual collision.
#include "natrium/utilities/MPIScope.h"
#include "natrium/dataprocessors/DataProcessor.h"
#include "natrium/benchmarks/TaylorGreenVortex2D.h"
#include "natrium/benchmarks/CouetteFlow2D.h"
#include "natrium/solver/CompressibleCFDSolver.h"
#include "natrium/solver/PhysicalProperties.h"
#include "SmoothDensityPropagation.h"
#include "SodShockTube.h"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <stdexcept>

using namespace natrium;

namespace {
class Snapshots : public DataProcessor<2> {
public:
    using DataProcessor<2>::DataProcessor;

    void apply() override {
        const auto &s = m_solver;
        const auto *thermal = dynamic_cast<const CompressibleCFDSolver<2> *>(&s);
        const auto rank = dealii::Utilities::MPI::this_mpi_process(MPI_COMM_WORLD);
        const auto adv = s.getAdvectionOperator();
        const auto &rho = s.getDensity();
        const auto &u = s.getVelocity();
        const auto mass = PhysicalProperties<2>::mass(rho, adv);
        const auto energy = PhysicalProperties<2>::kineticEnergy(u, rho, adv);
        double total = energy;
        if (thermal) {
            const auto &owned = adv->getLocallyOwnedDofs();
            distributed_vector internal(owned, MPI_COMM_WORLD);
            for (auto i : owned) internal(i) = rho(i) * thermal->getTemperature()(i);
            distributed_vector ghosted(owned, adv->getLocallyRelevantDofs(), MPI_COMM_WORLD);
            ghosted = internal;
            total += PhysicalProperties<2>::mass(ghosted, adv) * s.getStencil()->getSpeedOfSoundSquare()
                     / (s.getConfiguration()->getHeatCapacityRatioGamma() - 1.);
        }
        std::ofstream out(std::to_string(s.getIteration()) + "." + std::to_string(rank));
        out.exceptions(std::ios::badbit | std::ios::failbit);
        out << std::setprecision(std::numeric_limits<double>::max_digits10);
        out << s.getIteration() << ' ' << s.getTime() << ' ' << s.getTimeStepSize()
            << ' ' << s.getNumberOfDoFs() << ' ' << mass << ' ' << energy << ' ' << total << '\n';
        for (auto i : adv->getLocallyOwnedDofs()) {
            const auto &p = s.getSupportPoints().at(i);
            out << p[0] << ' ' << p[1] << ' ' << rho(i) << ' ' << u[0](i) << ' ' << u[1](i);
            for (size_t q = 0; q < s.getF().getQ(); ++q) out << ' ' << s.getF().at(q)(i);
            if (thermal) {
                out << ' ' << thermal->getTemperature()(i);
                for (size_t q = 0; q < thermal->getG().getQ(); ++q)
                    out << ' ' << thermal->getG().at(q)(i);
            }
            out << '\n';
        }
        out.close();
    }
};

template<class Solver>
void run(Solver &solver, bool restart) {
    auto output = boost::make_shared<Snapshots>(solver);
    if (restart) output->apply();
    solver.appendDataProcessor(output);
    solver.run();
}

void simulate(const std::string &flow, const std::string &mode, const std::string &directory) {
    const bool restart = mode == "restart" || mode == "latest" || mode == "convert";
    const bool write = mode == "write";
    if (!restart && !write && mode != "full") throw std::invalid_argument(mode);
    auto cfg = boost::make_shared<SolverConfiguration>();
    cfg->setUserInteraction(false);
    cfg->setSedgOrderOfFiniteElement(2);
    cfg->setCFL(0.4);
    cfg->setTimeIntegrator(RUNGE_KUTTA_5STAGE);
    cfg->setAdvectionScheme(SEMI_LAGRANGIAN);
    cfg->setCollisionScheme(BGK_STANDARD);
    cfg->setOutputDirectory(directory);
    cfg->setSwitchOutputOff(!write);
    cfg->setOutputCheckpointInterval(write ? 4 : 1000000000);
    cfg->setNumberOfTimeSteps(write ? 4 : 8);
    if (restart) cfg->setRestartAtIteration(mode == "latest" ? 1 : 4);
    cfg->setStencilScaling(1.);
    if (flow == "sdp" || flow == "sdp2" || flow == "sod") {
        boost::shared_ptr<ProblemDescription<2>> problem;
        if (flow == "sod") {
            cfg->setCFL(0.05);
            problem = boost::make_shared<SodShockTube>(2, 0.002, 2, 0., 1.4);
        } else {
            constexpr double horizontal = 0.1;
            const double cs = std::sqrt(1.4) / std::sqrt(3.);
            auto sdp = boost::make_shared<SmoothDensityPropagation>(1e-6, 2, cs, true, 1., horizontal);
            sdp->setHorizontalVelocity(horizontal * cs);
            problem = sdp;
        }
        cfg->setStencil(Stencil_D2Q25H);
        cfg->setEquilibriumScheme(QUARTIC_EQUILIBRIUM);
        if (flow == "sdp2") cfg->setHeatCapacityRatioGamma(2.);
        CompressibleCFDSolver<2> solver(cfg, problem, mode == "convert"
            ? ThermalRestartMode::initialize_from_f : ThermalRestartMode::restore);
        run(solver, restart);
    } else {
        boost::shared_ptr<ProblemDescription<2>> problem;
        if (flow == "tgv") {
            cfg->setStencilScaling(std::sqrt(3.) / 0.05);
            problem = boost::make_shared<TaylorGreenVortex2D>(1., 3, 20.);
        } else if (flow == "couette") {
            const double speed = 0.05 / std::sqrt(3.);
            problem = boost::make_shared<CouetteFlow2D>(speed / 2000, speed, 2, 1., 40.);
        } else throw std::invalid_argument(flow);
        CFDSolver<2> solver(cfg, problem);
        run(solver, restart);
    }
}
}

int main(int argc, char **argv) {
    int result = 0;
    {
        MPIScope session(argc, argv);
        if (argc != 4) return 2;
        try {
            simulate(argv[1], argv[2], argv[3]);
        } catch (const CheckpointException &error) {
            std::cerr << "REJECTED " << error.what() << std::endl;
            result = 5;
        }
    }
    int done = 0;
    if (MPI_Finalized(&done) != MPI_SUCCESS || !done) return 3;
    std::cout << "FINALIZED" << std::endl;
    return result;
}
