#include "ThermalCheckpoint.h"

#include <deal.II/distributed/solution_transfer.h>
#include <deal.II/dofs/dof_tools.h>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>

namespace natrium {
namespace {

CheckpointStatus readThermalStatus(const boost::filesystem::path &file,
                                   const std::string &prefix) {
    std::ifstream in(file.string());
    CheckpointStatus status{};
    if (!(in >> status.iterationNumber >> status.time >> status.stencilScaling >> status.feOrder)
        || !std::isfinite(status.time) || !std::isfinite(status.stencilScaling)
        || status.iterationNumber == 0
        || file.filename().string() != prefix + std::to_string(status.iterationNumber) + ".stat")
        throw CheckpointException("Missing or invalid checkpoint status or iteration in " + file.string());
    in >> std::ws;
    if (!in.eof()) {
        std::getline(in, status.thermalMetadata);
        in >> std::ws;
        if (!in.eof()) throw CheckpointException("Unexpected checkpoint metadata in " + file.string());
    }
    return status;
}

bool sameMeshFile(const std::string &a, const std::string &b) {
    std::ifstream left(a, std::ios::binary), right(b, std::ios::binary);
    char x[16384], y[16384];
    while (left && right) {
        left.read(x, sizeof(x));
        right.read(y, sizeof(y));
        if (left.gcount() != right.gcount() || !std::equal(x, x + left.gcount(), y))
            return false;
    }
    return left.eof() && right.eof() && !left.bad() && !right.bad();
}

void checkPairFiles(const std::string &f, const std::string &g) {
    for (const std::string suffix : {"", ".info", "_fixed.data"}) {
        for (const auto &path : {f + suffix, g + suffix})
            if (!boost::filesystem::is_regular_file(path) || !boost::filesystem::file_size(path))
                throw CheckpointException("Missing or empty checkpoint file " + path);
        if (boost::filesystem::file_size(f + suffix) != boost::filesystem::file_size(g + suffix))
            throw CheckpointException("Checkpoint mesh or payload length mismatch in " + g + suffix);
        if (suffix != "_fixed.data" && !sameMeshFile(f + suffix, g + suffix))
            throw CheckpointException("Checkpoint mesh mismatch in " + g + suffix);
    }
}

} // namespace

template<size_t dim>
std::string ThermalCheckpoint<dim>::metadata(SolverConfiguration &cfg) {
    std::ostringstream line;
    line << "thermal-v1 " << dim << ' ' << cfg.getStencil() << ' '
         << cfg.getAdvectionScheme() << ' ' << cfg.getSupportPoints() << ' '
         << std::setprecision(std::numeric_limits<double>::max_digits10)
         << cfg.getStencilScaling() << ' ' << cfg.getHeatCapacityRatioGamma();
    return line.str();
}

template<size_t dim>
ThermalCheckpoint<dim>::ThermalCheckpoint(SolverConfiguration &cfg, const Mesh<dim> &coarse,
                                          ThermalRestartMode mode) {
    const auto step = cfg.getRestartAtIteration();
    if (!step || mode == ThermalRestartMode::initialize_from_f) return;
    const auto dir = boost::filesystem::path(cfg.getOutputDirectory()) / "checkpoint";
    Checkpoint<dim> primary(step, dir);
    thermal = std::make_unique<Checkpoint<dim>>(step, dir, true);
    std::string error;
    if (is_MPI_rank_0()) {
        try {
            saved = readThermalStatus(primary.getStatusFile(), "checkpoint_");
            const auto other = readThermalStatus(thermal->getStatusFile(), "checkpointG_");
            if (saved.iterationNumber != other.iterationNumber || saved.time != other.time)
                throw CheckpointException("Checkpoint f/g iteration or timestamp mismatch");
            if (saved.feOrder != other.feOrder || saved.feOrder != cfg.getSedgOrderOfFiniteElement()
                || saved.stencilScaling != other.stencilScaling)
                throw CheckpointException("Checkpoint f/g order or scaling mismatch");
            if (saved.thermalMetadata != other.thermalMetadata)
                throw CheckpointException("Checkpoint f/g thermal metadata mismatch");
            // Four-line legacy files recorded scaling at default stream precision.
            std::stringstream scaling;
            scaling << cfg.getStencilScaling();
            double rounded;
            scaling >> rounded;
            if (saved.stencilScaling != rounded && saved.stencilScaling != cfg.getStencilScaling())
                throw CheckpointException("Checkpoint stencil scaling differs from the configuration");
            if (saved.thermalMetadata.empty()) {
                LOG(BASIC) << "Legacy thermal checkpoint: gamma and stencil identity are unrecorded." << endl;
            } else if (saved.thermalMetadata != metadata(cfg))
                throw CheckpointException("Checkpoint discretization or heat capacity ratio mismatch");
            checkPairFiles(primary.getDataFile().string(), thermal->getDataFile().string());
        } catch (const std::exception &e) {
            error = e.what();
        }
    }
    error = dealii::Utilities::MPI::broadcast(MPI_COMM_WORLD, error, 0);
    if (!error.empty()) throw CheckpointException("Thermal restart: " + error);
    scratch = std::make_unique<Mesh<dim>>(MPI_COMM_WORLD);
    scratch->copy_triangulation(coarse);
}

template<size_t dim>
void ThermalCheckpoint<dim>::restore(DistributionFunctions &g, AdvectionOperator<dim> &adv,
                                      size_t iteration, double time) const {
    // Never call load or distribute_dofs on the solver's live mesh/handler.
    scratch->load(thermal->getDataFile().string());
    dealii::DoFHandler<dim> dofs(*scratch);
    dofs.distribute_dofs(*adv.getFe());
    const auto &live = *adv.getDoFHandler();
    const auto relevant = dealii::DoFTools::extract_locally_relevant_dofs(dofs);
    bool match = (!is_MPI_rank_0() || (iteration == saved.iterationNumber && time == saved.time))
                 && dofs.locally_owned_dofs() == adv.getLocallyOwnedDofs()
                 && relevant == adv.getLocallyRelevantDofs()
                 && dofs.n_dofs() == live.n_dofs()
                 && scratch->n_global_active_cells() == adv.getMesh()->n_global_active_cells();
    auto a = dofs.begin_active();
    auto b = live.begin_active();
    std::vector<dealii::types::global_dof_index> x(adv.getFe()->n_dofs_per_cell()), y(x);
    for (; match && a != dofs.end() && b != live.end(); ++a, ++b) {
        match = a->id() == b->id() && a->subdomain_id() == b->subdomain_id();
        if (match && a->is_locally_owned()) {
            a->get_dof_indices(x);
            b->get_dof_indices(y);
            match = x == y;
        }
    }
    match = match && a == dofs.end() && b == live.end();
    if (!dealii::Utilities::MPI::min(static_cast<unsigned>(match), MPI_COMM_WORLD))
        throw CheckpointException("Thermal checkpoint requires matching mesh, DoFs and ownership");
    g.reinit(adv.getStencil()->getQ(), dofs.locally_owned_dofs(), relevant, MPI_COMM_WORLD, adv.isDG());
    dealii::SolutionTransfer<dim, distributed_vector> transfer(dofs);
    std::vector<distributed_vector *> vectors;
    for (size_t i = 0; i < g.getQ(); ++i) vectors.push_back(&g.at(i));
    transfer.deserialize(vectors);
    g.compress(dealii::VectorOperation::insert);
    g.updateGhosted();
}

template class ThermalCheckpoint<2>;
template class ThermalCheckpoint<3>;
}
