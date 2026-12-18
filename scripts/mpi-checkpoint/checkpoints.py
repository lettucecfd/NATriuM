#!/usr/bin/env python3
"""Compare every checkpoint observation by coordinate. No numerical tolerances."""
import csv
import argparse
import math
import sys
from pathlib import Path

RANKS = (1, 2, 4)
FLOWS = ("tgv", "couette", "sdp", "sdp2", "sod")
COLUMNS = ("time", "dt", "mass", "energy", "rho", "velocity", "f", "temperature", "g", "total_energy")


def read(directory, step, ranks, q):
    data = {}
    meta = None
    for rank in range(ranks):
        with (directory / f"{step}.{rank}").open() as source:
            header = tuple(map(float, next(source).split()))
            if len(header) != 7 or not all(map(math.isfinite, header)) or header[0] != step:
                raise ValueError(f"{directory} invalid step header {header}")
            if meta is not None and meta != header:
                raise ValueError(f"{directory} inconsistent rank totals at {step}")
            meta = header
            for line in source:
                x, y, *values = map(float, line.split())
                if (x, y) in data or len(values) != (12 if q == 9 else 54):
                    raise ValueError(f"{directory} duplicate point or invalid fields")
                if not all(map(math.isfinite, (x, y, *values))):
                    raise ValueError(f"{directory} nonfinite data")
                data[x, y] = values
    if not data or len(data) != meta[3]:
        raise ValueError(f"{directory} incomplete field at {step}")
    return meta, data


def differences(a, b, q):
    (ma, left), (mb, right) = a, b
    if left.keys() != right.keys():
        raise ValueError("different support points")
    delta = [mb[i] - ma[i] for i in (1, 2, 4, 5)]
    rho = speed = f = temp = g = 0.
    for p, values in left.items():
        d = [abs(x - y) for x, y in zip(values, right[p], strict=True)]
        rho = max(rho, d[0])
        speed = max(speed, math.hypot(*d[1:3]))
        f = max(f, *d[3:3+q])
        if q == 25:
            temp = max(temp, d[3+q])
            g = max(g, *d[4+q:])
    return delta + [rho, speed, f, temp, g, mb[6] - ma[6]]


def check_moments(flow, data):
    """Independent D2Q25H moments at scaling 1, in stencil order."""
    m, n = [math.sqrt(5 + sign * math.sqrt(10)) / math.sqrt(3) for sign in (-1, 1)]
    directions = [(0., 0.)]
    for c in (m, n):
        directions.extend(((c, 0.), (0., c), (-c, 0.), (0., -c),
                           (c, c), (-c, c), (-c, -c), (c, -c)))
    for a, b in ((m, n), (n, m)):
        directions.extend(((a, b), (a, -b), (-a, -b), (-a, b)))
    cv = 1. / ((2. if flow == "sdp2" else 1.4) - 1.)
    for point, values in data.items():
        rho, ux, uy = values[:3]
        density = mx = my = thermal = 0.
        for (a, b), f, g in zip(directions, values[3:28], values[29:], strict=True):
            density += f
            mx += a * f
            my += b * f
            thermal += ((a-ux)*(a-ux) + (b-uy)*(b-uy)) * f / (1./3.) + g
        expected = density, mx * (1./density), my * (1./density), thermal * 0.5 / (rho * cv)
        if expected != (rho, ux, uy, values[28]):
            raise ValueError(f"inconsistent loaded moments at {point}, expected {expected}")


def check(out, reference=None, previous=None):
    problems = []
    statuses = {}
    failures = {
        "missing": "Missing or empty", "status": "invalid checkpoint status",
        "info": "Missing or empty", "truncated": "payload length mismatch",
        "time": "timestamp mismatch", "iteration": "invalid checkpoint status",
        "order": "order or scaling", "scaling": "order or scaling",
        "mesh": "mesh mismatch", "metadata": "thermal metadata mismatch",
        "gamma": "heat capacity ratio mismatch",
    }
    for line in (out / "status.txt").read_text().splitlines():
        name, ranks, rc, finalized = line.split()
        expected = 0
        if name.startswith("reject-"):
            expected = 5
            log = (out / name / "log").read_text()
            if failures.get(name[7:]) not in log or log.count("REJECTED Thermal restart") != int(ranks):
                problems.append(f"{name} missing diagnostic")
        if int(rc) != expected or int(finalized) != int(ranks) or name in statuses:
            problems.append(line)
        statuses[name] = int(ranks)

    for case in ["latest", "convert", *("reject-" + key for key in failures)]:
        if statuses.get(case) != 2:
            problems.append(f"missing two-rank {case}")

    try:
        single = read(out / "sdp2-write-1", 4, 1, 25)
        converted = read(out / "convert", 4, 2, 25)
        changes = differences(single, converted, 25)
        if changes[6] or not changes[8]:
            problems.append("explicit initialization must retain f and generate nonzero g")
        check_moments("sdp", converted[1])
    except (ValueError, OSError, StopIteration) as error:
        problems.append(f"single-distribution initialization: {error}")

    with (out / "differences.csv").open("w") as file:
        rows = csv.writer(file, lineterminator="\n")
        rows.writerow(["flow", "comparison", "writer", "reader", "step", *COLUMNS])
        for flow in FLOWS:
            q = 25 if flow in ("sdp", "sdp2", "sod") else 9

            def pair(kind, a, b, step, name1, name2, source=out):
                # Restart trajectories are compared at the reader's partition.
                ref_ranks = b if kind == "resume" else a
                try:
                    if statuses.get(name2) != b or (source == out and statuses.get(name1) != ref_ranks):
                        raise ValueError("missing launch or incorrect number of ranks")
                    ref = read(source / name1, step, ref_ranks, q)
                    got = read(out / name2, step, b, q)
                    if q == 25 and step == 4 and kind in ("load", "previous"):
                        check_moments(flow, got[1])
                    diff = differences(ref, got, q)
                except (ValueError, OSError, StopIteration) as error:
                    problems.append(f"{name1} vs {name2}, step {step}: {error}")
                    return
                rows.writerow([flow, kind, a, b, step, *diff])
                if diff[1] or (diff[0] and kind != "previous"):
                    problems.append(f"{name2} time mismatch at {step}")
                if kind == "previous" and step == 4:
                    status = previous / name1 / "output/checkpoint/checkpoint_4.stat"
                    if got[0][1] != float(status.read_text().splitlines()[1]):
                        problems.append(f"{name2} did not read stored time")
                if (kind == "load" or (kind == "previous" and step == 4)) and (diff[6] or diff[8]):
                    problems.append(f"{name2} changed loaded populations")
                if kind in ("write", "reference", "latest") or (kind == "resume" and a == b):
                    if any(diff):
                        problems.append(f"{name2} differs from {name1} at {step}")

            if flow == "sdp":
                for step in range(4, 9):
                    pair("latest", 2, 2, step, "sdp-restart-1-2", "latest")
            for n in RANKS:
                full = f"{flow}-full-{n}"
                writer = f"{flow}-write-{n}"
                if previous and (previous / writer / "output/checkpoint").is_dir():
                    # The older text file may already have lost time digits.
                    # Report differences against today's identical writer configuration.
                    for step in range(4, 9):
                        pair("previous", n, n, step, writer if step == 4 else full,
                             f"{flow}-previous-{n}")
                for step in range(1, 9):
                    if reference:
                        pair("reference", n, n, step, full, full, reference)
                    if step <= 4:
                        pair("write", n, n, step, full, writer)
                for src in RANKS:
                    case = f"{flow}-restart-{src}-{n}"
                    pair("load", src, n, 4, f"{flow}-write-{src}", case)
                    if src != n:
                        pair("partition", src, n, 4, f"{flow}-full-{src}", full)
                    for step in range(5, 9):
                        pair("resume", src, n, step, full, case)
    print(f"{len(problems)} failed checks. See differences.csv and status.txt.")
    for issue in problems:
        print(issue)
    return int(bool(problems))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--reference", type=Path, help="another per-step run for uninterrupted comparisons")
    parser.add_argument("--previous", type=Path, help="source directory of older checkpoint files")
    sys.exit(check(**vars(parser.parse_args())))
