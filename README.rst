.. image:: .NATriuM_logo.png
   :align: center

NATriuM
========

NATriuM is a high-order finite element lattice Boltzmann solver for
weakly compressible and fully compressible viscous flows on unstructured
meshes in two and three dimensions. It implements spectral-element
discontinuous Galerkin (SEDG) streaming following Min and Lee and
semi-Lagrangian streaming following Krämer et al.

Examples include the Taylor–Green vortex, shock tubes, two-dimensional
Riemann problems, shock–vortex interaction and supersonic channel flow.

Changes since the original solver
---------------------------------

This branch builds with deal.II 9.8.0, MPI and Trilinos. The main changes
for simulations concern checkpoint recovery. Restarting a saved step
used to apply collision twice. Compressible runs also discarded the
saved thermal populations. The solver now resumes from the saved
post-collision state and restores both distribution functions.

The `comparison with the legacy code <MODERNIZATION.md>`_ describes
which results changed, how the two versions were compared and which
features still have known problems. If you use an old input file,
check the retired equilibrium options before running it.

Building and testing
--------------------

On Linux x86-64 with rootless Podman, follow the
`build instructions <docs/BUILD.md>`_ to fetch the pinned deal.II image.
Then run these commands from the repository root::

    scripts/podman-build
    scripts/podman-build --target tests

The full test command currently exits with a failure. The
`test results <docs/TEST_RECOVERY.md>`_ identify the four failing
unit tests and three failing integration entries.

NATriuM grew out of two consecutive PhD projects. The original authors
have since left academia and may be unable to respond to questions.
