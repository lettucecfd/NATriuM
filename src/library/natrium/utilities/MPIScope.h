#ifndef NATRIUM_MPI_SCOPE_H
#define NATRIUM_MPI_SCOPE_H

#include "MPIGuard.h"

namespace natrium {

// Construct at entry, before solver objects. The outer scope owns shutdown
// only if it created the singleton. Nested scopes borrow the same runtime.
class MPIScope {
	const bool owner;

public:
	MPIScope();
	MPIScope(int& argc, char**& argv);
	~MPIScope();
	MPIScope(const MPIScope&) = delete;
	MPIScope& operator=(const MPIScope&) = delete;
};

} // namespace natrium

#endif
