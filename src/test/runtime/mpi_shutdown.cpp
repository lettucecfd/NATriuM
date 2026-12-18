// Exercise shutdown in its own process. MPI cannot be restarted within a suite.
#include "natrium/utilities/MPIScope.h"
#include "natrium/utilities/Timing.h"
#include <deal.II/lac/la_parallel_vector.h>
#include <deal.II/lac/vector_memory.h>

int main(int argc, char **argv) {
    {
        natrium::MPIScope session(argc, argv);
        natrium::Timing::getTimer();
        using Vector = dealii::LinearAlgebra::distributed::Vector<double>;
        dealii::GrowingVectorMemory<Vector> memory;
        dealii::VectorMemory<Vector>::Pointer vector(memory);
        vector->reinit(4);
    }

    int finalized = 0;
    return MPI_Finalized(&finalized) == MPI_SUCCESS && finalized ? 0 : 1;
}
