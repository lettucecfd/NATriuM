#!/usr/bin/env python3
"""Compare rank-independent snapshots without an acceptance tolerance."""
import csv
import math
import sys
from pathlib import Path

RANKS = (1, 2, 4)
FIELDS = ["rho", "ux", "uy"] + [f"f{i}" for i in range(9)]
METRICS = "steps time dt dofs hits mass energy max_u speed moment_error L2_rho L2_u max_rho max_ux".split()


def read_snapshot(path, phase, ranks):
    with (path / (phase + ".csv")).open() as f:
        row, = csv.DictReader(f)
    stats = {k: float(v) for k, v in row.items()}
    keys = METRICS if phase == "end" else METRICS[:10]
    if list(stats) != keys or not all(map(math.isfinite, stats.values())):
        raise ValueError(f"invalid metrics in {path}/{phase}")
    values = {}
    for rank in range(ranks):
        for line in (path / f"{phase}.{rank}").read_text().splitlines():
            x, y, *data = map(float, line.split())
            if (x, y) in values or len(data) != len(FIELDS) or not all(map(math.isfinite, [x, y, *data])):
                raise ValueError(f"duplicate point or invalid field in {path}/{phase}")
            values[x, y] = data
    if len(values) != stats["dofs"] or not values:
        raise ValueError(f"missing DoFs in {path}/{phase}")
    return stats, values


def compare(out, other=None):
    snapshots = {}
    failures = []
    summaries = []
    groups = out / "couette-full-1/groups.csv"
    if not groups.exists() or (other and groups.read_bytes() != (other / "couette-full-1/groups.csv").read_bytes()):
        failures.append("missing or inconsistent permutation output")
    with (out / "metrics.csv").open("w") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["case", "phase", *METRICS, "mass_change"])
        for line in (out / "status.txt").read_text().splitlines():
            name, ranks, rc, finalized = line.split()
            n = int(ranks)
            if int(rc) or (not name.startswith("old-") and int(finalized) != n):
                failures.append(line)
            for phase in ("start", "end"):
                try:
                    snap = read_snapshot(out / name, phase, n)
                except (OSError, ValueError) as e:
                    failures.append(str(e))
                    continue
                stats = snap[0]
                snapshots[name, phase] = snap
                expected = (4 if "write" in name else 8) if phase == "end" else (
                    0 if "full" in name or "write" in name else 4)
                if stats["steps"] != expected:
                    failures.append(f"{name} {phase} expected step {expected}")
                initial = snapshots.get((name, "start"))
                drift = stats["mass"] - initial[0]["mass"] if initial else ""
                writer.writerow([name, phase, *(stats.get(k, "") for k in METRICS), drift])

    with (out / "field-deltas.csv").open("w") as f:
        details = csv.writer(f, lineterminator="\n")
        details.writerow(["pair", "x", "y", "field", "reference", "observed", "delta", "relative_abs"])

        def pair(label, a, b, first="end", last="end", external=None):
            try:
                s, u = (read_snapshot(external / a, first, int(a[-1])) if external
                        else snapshots[a, first])
                t, v = snapshots[b, last]
            except (KeyError, OSError, ValueError) as e:
                failures.append(f"{label} missing data {e}")
                return
            if u.keys() != v.keys():
                failures.append(f"{label} different support points")
                return
            delta = {k: t[k] - s[k] for k in t if k in s}
            rho, vel, pop = [], [], []
            for p in sorted(u):
                diffs = [y - x for x, y in zip(u[p], v[p], strict=True)]
                rho.append(abs(diffs[0]))
                vel.append(math.hypot(*diffs[1:3]))
                pop.extend(map(abs, diffs[3:]))
                for k, d in enumerate(diffs):
                    if d:
                        ref = u[p][k]
                        details.writerow([label, *p, FIELDS[k], ref, v[p][k], d,
                                          abs(d / ref) if ref else "undefined"])
            summaries.append([label, *(delta.get(k, "") for k in METRICS),
                              max(rho), max(vel), max(pop), math.hypot(*rho), math.hypot(*vel)])

        for flow in ("tgv", "couette"):
            for n in RANKS:
                for kind in ("full", "write"):
                    case = f"{flow}-{kind}-{n}"
                    if n != 1:
                        for phase in ("start", "end"):
                            pair(f"rank:{case}:{phase}", f"{flow}-{kind}-1", case, phase, phase)
                for src in RANKS:
                    case = f"{flow}-restart-{src}-{n}"
                    pair("load:" + case, f"{flow}-write-{src}", case, last="start")
                    pair("resume:" + case, f"{flow}-full-{n}", case)
                pair(f"control:{flow}-{n}", f"{flow}-full-{n}", f"{flow}-control-1-{n}")
            pair("precise:" + flow, f"{flow}-full-1", f"{flow}-precise-1-1")
        if (out / "old-write").exists():
            pair("old:load", "old-write", "old-restart", last="start")
            pair("old:resume", "old-full", "old-restart")
            pair("old:control", "old-full", "old-control")
            pair("version:full", "old-full", "tgv-full-1")
            for n in (2, 4):
                pair(f"old:rank-{n}", "old-full", f"old-full-{n}")
                pair(f"version:full-{n}", f"old-full-{n}", f"tgv-full-{n}")
            pair("legacy:load", "old-write", "tgv-legacy-1", last="start")
            pair("legacy:resume", "tgv-full-1", "tgv-legacy-1")
            pair("legacy:native", "tgv-restart-1-1", "tgv-legacy-1")
        if other:
            for case, phase in snapshots:
                if not case.startswith("old-") and "legacy" not in case:
                    pair(f"build:{case}:{phase}", case, case, phase, phase, external=other)
    with (out / "comparisons.csv").open("w") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["pair", *METRICS, "linf_drho", "linf_du", "linf_df", "l2_drho", "l2_du"])
        writer.writerows(summaries)
    for problem in failures:
        print(problem, file=sys.stderr)
    changed = sum(any(x for x in row[1:]) for row in summaries)
    print(f"{changed}/{len(summaries)} pairs differ. Review comparisons.csv and field-deltas.csv.")
    return 2 if failures else int(changed > 0)


if __name__ == "__main__":
    sys.exit(compare(*map(Path, sys.argv[1:])))
