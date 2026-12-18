# Port to deal.II 9.8.0

The compatibility reference is Mission 2a, including its known failures. The [full-precision comparison](MIGRATION_9_8.csv) records every observation in the reference, with absolute and relative differences. The original C++ test cases and thresholds were preserved.

**Verified on both final builds.** All 27 configured targets linked. All 157 unit case statuses matched the historical report. All 15 isolated integration exits matched, including nine passes. Both aggregate runners still fail. The two comparison CSVs were byte-identical across all 138 rows, including the repeated measurements. Both validators exited 1 as expected for these failures. Both baseline comparisons exited 0. No new failure or out-of-tolerance regression was observed.

## Scope and reproducibility

Compare the modernization branch to the [historical reconstruction](HISTORICAL_BASELINE.md) at f07fbfca. The reference is deal.II 9.3.0 with GCC 9.3 and Boost 1.71. The port uses the [pinned Noble amd64 base](../Containerfile), GCC 13.3, GNU C++20 as selected by deal.II, Boost 1.83, MPI, p4est and Trilinos Epetra. This is a whole-environment comparison. An observed change cannot automatically be attributed to deal.II alone.

Run these commands from the repository root, sequentially. The validation script deliberately returns failure if a suite or individual invocation fails. Continue with the comparison using the printed result directory. Use Python 3.10 or later.

```bash
JOBS=4 scripts/podman-build
scripts/validate-9.8
python3 scripts/compare-baseline.py bin/dealii-9.8.0-ON/validation.XXXXXXXX > bin/comparison.csv
UNITY=OFF JOBS=4 scripts/podman-build -- -k
UNITY=OFF scripts/validate-9.8
python3 scripts/compare-baseline.py bin/dealii-9.8.0-OFF/validation.XXXXXXXX > bin/comparison-split.csv
cmp bin/comparison.csv bin/comparison-split.csv
```

The [reference data](baseline-9.3.json) use full precision from Mission 2a, including original case names, exit codes, probes, time steps and mass integrals. To regenerate from saved historical logs, supply the detailed unit log, isolated and probe result directories, then the redirected output from the advection command to `scripts/compare-baseline.py --snapshot` via Python. Keep each run separate. Compare all named cases, not just totals. The CSV contains absolute differences and absolute differences divided by the magnitude of the reference. For case 1 and 2 advection values the test metric itself is log10 of the sup error. The supplementary SL rows contain raw sup errors. Relative differences in near-zero drift are ill-conditioned. Inspect absolute differences and initial and final mass together. No new numerical acceptance threshold is implied.

The validation command returns 1 for the recorded failures. The comparison command checks preservation of former passes, process exit statuses, completed advection and finite baseline values. Its zero exit status still requires reviewing numerical differences. The validator uses a single rank with OMP_NUM_THREADS, OPENBLAS_NUM_THREADS and DEAL_II_NUM_THREADS set to one. Both probes and original executables use the same release assertion policy.

## Final build verification

Both builds used source revision a55e3b42 on modernization and linked exactly the same 27 named targets as Mission 2a. The build logs reported successful completion. The generated compilation database contained 45 commands in unity mode and 194 with separate compilation. Every command had -UNDEBUG after the last -DNDEBUG, verified for both libraries and test drivers as well as examples and analysis.

| Build | Jobs in final invocation | Cgroup peak bytes | Original targets built |
| --- | ---: | ---: | ---: |
| Unity | 2 | 3,690,758,144 | 27/27 |
| Separate | 3 | 4,783,243,264 | 27/27 |

These peaks are from the final incremental invocations, including page cache. An earlier four-job unity invocation peaked at 7,368,716,288 bytes. The container memory cap was 20 GiB. Keep the two build trees separate. These checks cover compilation of the configured examples and analysis tools, not running every example.

## Compatibility decisions

* The periodic template's nested iterator type is already a non-deduced context. Use it directly in declarations, definitions and explicit instantiations. Use is_active and n_children for cell state and refinement.
* The old periodic face bitset stored orientation, flip, rotation. deal.II 9.8 packs orientation with reversed polarity and orders the flags as orientation, rotation, flip. Use its split/combine helpers, treating line reversal as the old 2D flip. The helpers live in dealii::internal, so verify them on subsequent upgrades. Existing vertex permutations and offset calculations are unchanged.
* Use Functions::ConstantFunction with the existing arguments. Copy rank-one tensor components in index order. Gather the locally owned DoF count on MPI_COMM_WORLD for the existing per-rank diagnostic. No distributed field or checkpoint format changes were made.
* Use the selected DoFHandler iterator and query the face evaluator's finite element for the local buffer size. Keep the existing NO_SUPPORT_HP_PARALLEL selection. The dormant hp branch and the commented projection in ContinuousBoundaryGradient are not validated.
* Preserve historical C assertions with -UNDEBUG on GCC and Clang. A plain 9.8 Release build supplied -DNDEBUG, which would hide known assertions. Generate the same unity include lists without touching unchanged files during configuration.

Separate compilation exposed missing declarations and transitive include dependencies in boundaries, collision, diagnostics, solvers, stencils, utilities and tests. In particular D2Q777.cpp included D2Q25H.h instead of its own header. Commit a55e3b42 supplies the required declarations. The tests received include changes only. The build script accepts JOBS from 1 to 4, with a default of 2.

## Existing defects investigated separately

**D2Q777.** The 777 explicit switch entries cover indices 0 through 776. A source scan checked that applying the index mapping twice returns the original index and both components of each opposite pair sum to zero. The warning concerns invalid indices falling off the end of a non-void function. No default direction or new failure policy was added.

**Historical shutdown crash.** GDB on the saved Mission 2a core with the matching 9.3.0 image libraries placed SIGSEGV in GrowingVectorMemory of distributed host vectors, in release_unused_memory called by MPI_InitFinalize destruction. The stack continues through boost::shared_ptr disposal and MPIGuard destruction. The fault followed the detailed report. Static destruction order is a hypothesis, not a proven cause. No MPI lifetime change was made.

## Future matrix-free streaming and GPU research

SemiLagrangian::fillSparseObject traces characteristics, first for sparsity and again for entries. CFDSolver::stream multiplies the resulting Trilinos block operator and may also stream multistep history. At fixed mesh, stencil and time step the source cell and interpolation location can be reused. A research prototype should separately measure path construction, interpolation, ghost exchange and boundary processing before comparing stored weights with on-demand tensor-product evaluation. Measure memory per DoF and bytes per streamed population including metadata.

Current trackers use cell iterators, queues and maps. FE evaluation, periodic transformations, hit times, boundary dispatch and MPI ownership are coupled to host data. Long paths can leave the available ghost layer. A device experiment needs explicit ownership and halo plans, stable integer cell and DoF indices, compact point and hit data, and a policy for time-step or mesh invalidation. The current Epetra build lacks Tpetra. Validate a CPU implementation against the assembled operator with identical boundary and restart data before considering a GPU backend. No matrix-free or GPU code was added.

## Failure analysis

**New SL failures, resolved.** With only the API port, the two boundary hit counts were 92 instead of 102 and 162 instead of 204. VelocityNeqBounceBack2D_SL reported mass error −0.00130759 and velocity errors 0.00649395 and 0.00124124. Diagnostic tracing in a disposable build recorded all 102 expected departures and all 102 calls to addHit. The missing entries arose after tracing. PointComp used proximity as a map ordering, making a point less than itself. This violates strict weak ordering. Use lexicographic keys and a separate distance search with the existing 1e−10 cutoff. This keeps the original hit calculation and wall formulas. All four regressions disappeared. Coincidence searches can be linear in points per cell. Validate spatially varying walls separately before drawing conclusions beyond the covered cases.

**Unimplemented time step.** The original DealIIWrapper::step body was entirely commented out in 2020. A non-void function with no return exhibits undefined behavior. On 9.3 the three wrapper tests stopped with an Epetra global-index diagnostic. The first 9.8 run stalled at integrator 0 with rapidly increasing memory, and was stopped before the 20 GiB cap. The port explicitly throws std::logic_error at this unsupported entry point. This changes the diagnostic and preserves the three failing tests. No stepper was substituted or re-enabled. The constructors also cast integer scheme IDs into deal.II enums whose ordering has diverged. Restoring this path requires separate validation of the intended named methods.

**Original unit suite.** The detailed reports match for all 157 names and statuses, with 149 passes, 8 failures including 5 aborts, and 7,711 of 7,738 assertions passing. The 9.8 unit process still exits 139 after reporting. The 9.8 core offset resolved to the same GrowingVectorMemory::release_unused_memory function as 9.3.

| Historical unit case | 9.8 result |
| --- | --- |
| CollisionSelection2D_test | 6 unexpected exceptions |
| CollisionSelection3D_test | 14 unexpected exceptions |
| VmultLimiter_apply_test | Aborted on the empty SL matrix assertion |
| Checkpoint_ResumeOtherMa | Same two squared differences near 758964.94 against 0.0001 |
| CFDSolverConfiguration_ReadFromFile_test | Undeclared Time step size entry |
| DealIIWrapper_Convergence_test | Aborted with explicit unsupported step diagnostic |
| DealIIWrapper_MultiBlock_test | Same unsupported step diagnostic |
| DealIIWrapper_MPI_test | Same unsupported step diagnostic |

**Original integration suite.** The aggregate executable still passes case 15 then exits 1 via MPI abort in 14. Separate processes run the original compiled case object without editing its functions. Cases 1, 2, 3, 5, 7, 8, 9, 11 and 15 retain their passes. Cases 4 and 6 report an unimplemented implicit RK method, 10 rejects a non-DG boundary, 12 and 13 assert on an empty SL matrix, and 14 reports an unimplemented collision model. The extra advection driver explicitly sets the same time step after DoF setup, as in Mission 2a. Its measurements do not count as original passes.

## Numerical comparison

No changed time, step count or time step was observed among the measured runs. No new limit was applied. All passing historical case quantities still meet their original tests. The tables give absolute differences and dimensionless relative differences. Where the statistic is an error, a smaller statistic is an improvement.

### Original integration metrics

| Metric | 9.3 | 9.8 | Absolute Δ | Relative Δ |
| --- | ---: | ---: | ---: | ---: |
| case 1 log10 \|f-f_ref\|_sup; N=2; p=4 | -2.96958023729 | -2.96958023729 | 4.53e-14 | 1.525e-14 |
| case 1 log10 \|f-f_ref\|_sup; N=2; p=8 | -7.91878860292 | -7.91878860292 | 0 | 0 |
| case 1 log10 \|f-f_ref\|_sup; N=3; p=4 | -4.2925702463 | -4.2925702463 | 1.892e-12 | 4.407e-13 |
| case 1 log10 \|f-f_ref\|_sup; N=3; p=8 | -10.5625333019 | -10.5625280193 | 5.283e-06 | 5.001e-07 |
| case 2 log10(\|f-f_ref\|_sup); N=2; p=4 | -1.72190150277 | -1.72190150277 | 0 | 0 |
| case 2 log10(\|f-f_ref\|_sup); N=2; p=8 | -2.41926524212 | -2.41926524212 | 5.196e-14 | 2.148e-14 |
| case 2 log10(\|f-f_ref\|_sup); N=3; p=4 | -2.26069360211 | -2.26069360211 | 0 | 0 |
| case 2 log10(\|f-f_ref\|_sup); N=3; p=8 | -2.82963179456 | -2.82963179456 | 6.661e-15 | 2.354e-15 |
| case 3 E_kin(t=1/(2 nu))/E_kin(t=0) | 0.135901239607 | 0.135901239607 | 2.22e-16 | 1.634e-15 |
| case 3 \|u-u_ref\|_2/\|u_ref\|_2 | 0.000990412250575 | 0.000990412250575 | 5.213e-16 | 5.263e-13 |
| case 5 E_kin(t=1/(2 nu))/E_kin(t=0) | 0.134112451325 | 0.134112451421 | 9.65e-11 | 7.196e-10 |
| case 5 \|u-u_ref\|_2/\|u_ref\|_2 | 0.000971797169305 | 0.000971797511355 | 3.421e-10 | 3.52e-07 |
| case 7 \|u-u_ref\|_2/\|u_ref\|_2 | 3.77859733419e-06 | 3.77859733419e-06 | 0 | 0 |
| case 8 \|u-u_ref\|_sup; p=2 | 0.000181668551224 | 0.000181668551224 | 0 | 0 |
| case 8 \|u-u_ref\|_sup; p=4 | 4.46450114745e-05 | 4.46450114745e-05 | 8.336e-17 | 1.867e-12 |
| case 8 \|u-u_ref\|_sup; p=6 | 1.64885496333e-05 | 1.64885496318e-05 | 1.478e-15 | 8.964e-11 |
| case 8 \|u-u_ref\|_sup; p=8 | 2.62351482395e-06 | 2.62351482325e-06 | 7.008e-16 | 2.671e-10 |
| case 8 \|u-u_ref\|_sup; p=10 | 1.04208080223e-06 | 1.04208079907e-06 | 3.164e-15 | 3.036e-09 |
| case 9 Shifting Velocity | 9.97255630474e-05 | 9.97255630474e-05 | 0 | 0 |
| case 11 E_kin(t=1/(2 nu))/E_kin(t=0) | 0.135369035406 | 0.135369035406 | 6.883e-15 | 5.085e-14 |
| case 11 \|u-u_ref\|_2/\|u_ref\|_2 | 0.00112674480868 | 0.00112674480868 | 1.468e-15 | 1.303e-12 |
| case 15 \|u-u_ref\|_sup; p=2 | 0.00458562285505 | 0.00458562285505 | 0 | 0 |
| case 15 \|u-u_ref\|_sup; p=4 | 0.000575990081839 | 0.000575990081843 | 4.175e-15 | 7.249e-12 |
| case 15 \|u-u_ref\|_sup; p=6 | 0.000133287161525 | 0.000133287161523 | 2.138e-15 | 1.604e-11 |
| case 15 \|u-u_ref\|_sup; p=8 | 1.76551877888e-05 | 1.76551877817e-05 | 7.071e-15 | 4.005e-10 |
| case 15 \|u-u_ref\|_sup; p=10 | 7.37788870486e-06 | 7.37788872333e-06 | 1.847e-14 | 2.503e-09 |

### Supplementary advection errors

| Metric | 9.3 | 9.8 | Absolute Δ | Relative Δ |
| --- | ---: | ---: | ---: | ---: |
| SL nonsmooth N=2 p=4 sup | 0.0209294860642 | 0.0209294860642 | 6.384e-16 | 3.05e-14 |
| SL nonsmooth N=2 p=8 sup | 0.00725390953864 | 0.00725390953865 | 5.607e-15 | 7.729e-13 |
| SL nonsmooth N=3 p=4 sup | 0.0102557730388 | 0.0102557730388 | 1.527e-15 | 1.488e-13 |
| SL nonsmooth N=3 p=8 sup | 0.00150013261486 | 0.00150013261486 | 3.608e-16 | 2.405e-13 |
| SL smooth N=2 p=4 sup | 0.00120163090152 | 0.00120163090152 | 1.11e-16 | 9.239e-14 |
| SL smooth N=2 p=8 sup | 1.55077971575e-08 | 1.550780937e-08 | 1.221e-14 | 7.875e-07 |
| SL smooth N=3 p=4 sup | 5.75934527814e-05 | 5.7593452781e-05 | 4.441e-16 | 7.711e-12 |
| SL smooth N=3 p=8 sup | 3.26716431687e-11 | 3.26294546937e-11 | 4.219e-14 | 0.001291 |

### Relative mass changes

| Metric | 9.3 | 9.8 | Absolute Δ | Relative Δ |
| --- | ---: | ---: | ---: | ---: |
| mass 3 drift | -5.75944248125e-15 | -5.75944248125e-15 | 0 | 0 |
| mass 8 p=2 drift | -6.66133814775e-15 | -6.66133814775e-15 | 0 | 0 |
| mass 8 p=4 drift | -2.04281036531e-14 | -2.04281036531e-14 | 3.155e-30 | 1.545e-16 |
| mass 8 p=6 drift | -4.32986979604e-14 | -4.36317648678e-14 | 3.331e-16 | 0.007692 |
| mass 8 p=8 drift | -8.26005930321e-14 | -8.3044682242e-14 | 4.441e-16 | 0.005376 |
| mass 8 p=10 drift | -1.15241149956e-13 | -1.14019904629e-13 | 1.221e-15 | 0.0106 |
| mass 9 drift | -2.91618581135e-13 | -2.91618581135e-13 | 0 | 0 |
| mass 11 drift | 2.65342554624e-10 | 2.65337875077e-10 | 4.68e-15 | 1.764e-05 |
| mass 15 p=2 drift | -5.99520433298e-15 | -5.99520433298e-15 | 0 | 0 |
| mass 15 p=4 drift | -2.13162820728e-14 | -1.36557432029e-14 | 7.661e-15 | 0.3594 |
| mass 15 p=6 drift | -6.75015598972e-14 | -5.37347943919e-14 | 1.377e-14 | 0.2039 |
| mass 15 p=8 drift | -1.47215573065e-13 | -1.1857181903e-13 | 2.864e-14 | 0.1946 |
| mass 15 p=10 drift | 6.83897383169e-14 | 1.60538249361e-13 | 9.215e-14 | 1.347 |

### Interpretation and limits

Of 138 recorded quantities, 77 matched exactly and 61 differed. This count includes both the isolated driver and the mass-instrumented repetitions of 15 flow metrics. The 15 repeated observations agreed with their uninstrumented counterparts. Arguments, input cases, physical thresholds, mass calculation and step counts are unchanged. No failed historical comparison was reclassified as a pass.

* **Taylor–Green.** Standard SEDG and stabilized SL energy ratios and relative L2 errors changed by at most 6.89e−15 in absolute terms. SL mass drift remains about +2.65e−10. The extra exponential-integrator case 5 has larger changes of 9.65e−11 in energy ratio and 3.42e−10 in relative velocity error. Its CFL is 5, and it uses Arnoldi orthogonalization, matrix inversion and a Padé approximation. This path is sensitive to small changes in linear algebra operations. The velocity error is still about 0.000972 against the original 0.05 bound. No change was made to the exponential integrator. The precise contribution of compiler, deal.II and linear algebra library changes is unresolved.
* **Couette and Poiseuille.** The sup errors decrease monotonically with p for both Couette discretizations. The largest change is 1.85e−14 at SL p=10. Here the relative change in the drift statistic exceeds one because the old drift was only 6.84e−14. The new signed drift is +1.61e−13. Across all flow probes the largest absolute differences in initial mass, final mass and signed relative change are 2.23e−16, 1.85e−13 and 9.22e−14 respectively. Poiseuille peak velocity, step count, time and mass observations are unchanged.
* **Advection.** The largest original log10 difference, 5.283e−6 in case 1 at N=3 and p=8, corresponds to a raw sup-error change of only 3.33e−16 after exponentiation. In the supplementary SL calculation, the smooth fine p=8 sup error decreased from 3.26716e−11 to 3.26295e−11. This explains the 0.129% relative difference. The two-level smooth slopes are 4.383 and 8.893 compared with 4.383 and 8.891. The nonsmooth slopes remain 1.029 and 2.274. Stepping still overshoots the coarse p=8 target to 0.10123456790123442 as before. Two levels do not establish an asymptotic rate.

The results support compatibility for the exercised single-rank cases. They do not establish bitwise equivalence to 9.3, multi-rank behavior, a 9.3.3 result, cross-version checkpoint portability or correctness of the previously failing paths. No test establishes behavior for every rotated, flipped or refined periodic geometry.
