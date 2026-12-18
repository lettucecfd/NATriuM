# Working on NATriuM

Read docs/ARCHITECTURE.md, docs/BUILD.md and MODERNIZATION.md first.
Mission 1 is infrastructure and documentation only. Leave existing C++ files untouched.
Keep compatibility work, numerical changes and performance experiments in separate reviews.

* Preserve collision, streaming, boundary conditions, discretizations, scientific features and tolerances. Never disable a failing test. Record failures and uncertainty.
* Check the working tree before editing. Preserve existing files and local changes. Do not push, use privileged containers or install host packages without authorization.
* Use rootless scripts/podman-build with at most two compile jobs initially. Record revision, image digest, build mode, peak memory, compiler diagnostics and test outcomes. Keep generated files under ignored bin/.
* Build both unity and separate translation units when investigating include dependencies. Run the tests target and inspect natrium.html. Record blocked tests separately from failures.
* For subsequent scientific validation, compare identical inputs, meshes, polynomial orders, time steps, rank counts and compiler settings. Capture conservation, convergence, restart and parallel results before optimizing. Explain any discrepancies.
