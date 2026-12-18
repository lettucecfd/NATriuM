#ifndef NATRIUM_THERMAL_CHECKPOINT_H
#define NATRIUM_THERMAL_CHECKPOINT_H

#include "Checkpoint.h"
#include "SolverConfiguration.h"
#include <memory>

namespace natrium {

enum class ThermalRestartMode { restore, initialize_from_f };

// Construct before the base solver loads f, while the coarse mesh is available.
template<size_t dim>
class ThermalCheckpoint {
    std::unique_ptr<Mesh<dim>> scratch;
    std::unique_ptr<Checkpoint<dim>> thermal;
    CheckpointStatus saved{};

public:
    ThermalCheckpoint(SolverConfiguration &cfg, const Mesh<dim> &coarse,
                      ThermalRestartMode mode);
    static std::string metadata(SolverConfiguration &cfg);
    void restore(DistributionFunctions &g, AdvectionOperator<dim> &advection,
                 size_t iteration, double time) const;
};

}
#endif
