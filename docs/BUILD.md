# Rootless Fedora build

Run from the checkout root on Linux amd64. Use rootless Podman (tested with 6.2.1), SELinux and a cgroup v2 memory controller. The first run needs registry and Ubuntu archive access and space for the compressed image (about 2.7 GB), unpacked layers and build trees. No host compiler or deal.II installation is required.

The selected upstream Docker Hub image is dealii/dealii:v9.8.0-noble-amd64. Its tag index digest at selection was sha256:d3c9342cdf4b1645fe731e08f58f225f087379dc059319ffd650e7c40fbb9977. Containerfile pins the platform manifest. The script builds a cached local derivative with Boost.Filesystem, System and Test development packages. Root inside the rootless build namespace installs packages only in the image. The metapackages are pinned. Transitive Ubuntu updates can vary on a clean rebuild. Preserve the derived image for exact replay.

```bash
podman info --format '{{.Host.Security.Rootless}}'
podman pull docker.io/dealii/dealii@sha256:cddf9443748f1da02be258e62d3f73e72ba2e92c2b4eee9a899f691755ed7d12
scripts/podman-build
scripts/podman-build --target tests
```

The tests target builds the unit and integration programs and the MPI shutdown test. CTest runs integration cases in separate processes, including each of the five collision variants. Check `Testing/Temporary/LastTest.log` and `test/integration-<id>/natrium.html` in the build tree. An abort may leave a partial report. Use the process output for diagnostics. See [test recovery](TEST_RECOVERY.md) for known failures and commands for a single case.

For a diagnostic run, keep going across independent failures using GNU Make. Pipefail preserves build status when saving logs.

```bash
set -o pipefail
mkdir -p bin
scripts/podman-build -- -k 2>&1 | tee bin/unity.log
UNITY=OFF scripts/podman-build --target natrium -- -k 2>&1 | tee bin/split.log
```

The script mounts src read-only at /work/src with shared SELinux relabeling (:ro,z). This changes labels on that subtree. Each ignored bin/dealii-9.8.0-ON or -OFF directory gets a private label (:Z) and is mounted at /build. Avoid concurrent runs sharing that directory. The repository metadata and host home are outside the mounts. NATRIUM_DIR points to /work for input files. HOME and NATRIUM_HOME point to /build/home for output. Use a fresh checkout for a clean reproduction.

Builds use Release with assertions retained and default to two jobs. Set JOBS to a value from 1 to 4 to override this default. See the [migration report](MIGRATION_9_8.md) for running isolated cases and comparing with the historical reference. The container runs with keep-id, no runtime network and a 20 GiB memory limit to leave headroom on a 32 GB workstation. Peak_bytes reports cgroup memory.peak when available, including page cache and child processes. In another terminal, use podman stats for live monitoring. An OOM kill can prevent the exit trap from running. Inspect the first compiler error before interpreting cascading Make failures.

To archive the exact local dependency environment after the build, run the following commands. The archive can be large.

```bash
podman image inspect localhost/natrium:9.8.0-noble --format '{{.Id}}'
podman run --rm --network none localhost/natrium:9.8.0-noble dpkg-query -W > bin/packages.tsv
podman save --format oci-archive -o bin/natrium.oci localhost/natrium:9.8.0-noble
sha256sum bin/natrium.oci > bin/natrium.oci.sha256
```

For offline replay verify with `sha256sum -c bin/natrium.oci.sha256`, run `podman load -i bin/natrium.oci`, then run `OFFLINE=1 scripts/podman-build`.
