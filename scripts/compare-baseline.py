#!/usr/bin/env python3
"""Compare 9.8 validation logs with the single-rank Mission 2a observations."""
import argparse
import csv
import json
import math
import re
import sys
from pathlib import Path

reference = Path(__file__).resolve().parents[1] / "docs" / "baseline-9.3.json"


def cases(path):
    report = path.read_text(errors="replace")
    matches = re.findall(r'Test case "([^"]+)" (?:has |was )(passed|failed|aborted)', report)
    if len(matches) != len(dict(matches)):
        raise ValueError(f"duplicate unit case name in {path}")
    return dict(matches)


def measurements(files):
    values = {}
    for path in files:
        count = 0
        for line in path.read_text(errors="replace").splitlines():
            fields = line.split("\t")
            if fields[0] == "VALUE":
                _, case, label, expected, threshold, value = fields
                key = f"case {case} {label}"
                if key in values:
                    raise ValueError(f"duplicate observation {key}")
                values[key] = float(value)
            elif fields[0] == "MASS":
                _, case, *row = fields
                count += 1
                key = f"mass {case}" + (f" p={2*count}" if case in ("8", "15") else "")
                for label, value in zip(("steps", "time", "initial", "final", "drift"), row, strict=True):
                    values[f"{key} {label}"] = float(value)
            elif fields[0] == "SL":
                _, profile, level, order, *row = fields
                for label, value in zip(("dt", "steps", "time", "sup"), row, strict=True):
                    values[f"SL {profile} N={level} p={order} {label}"] = float(value)
    return values


def statuses(path):
    return {key: int(status) for key, status in
            (line.split() for line in path.read_text().splitlines())}


def snapshot(unit, isolated, probe, advection):
    data = {"aggregate": statuses(unit.parent / "status.txt"),
            "unit": cases(unit), "isolated": statuses(isolated / "status.txt"),
            "probe": statuses(probe / "status.txt"),
            "values": measurements([*isolated.glob("*.log"), advection]),
            "observed": measurements(probe.glob("*.log"))}
    if (len(data["unit"]) != 157 or len(data["isolated"]) != 15
            or len(data["values"]) != 58 or len(data["observed"]) != 80):
        raise ValueError("Incomplete Mission 2a logs")
    print(json.dumps(data, sort_keys=True, indent=2))


def compare(run):
    old = json.loads(reference.read_text())
    status = statuses(run / "status.txt")
    units = cases(run / "unit.log")
    regression = False
    for name, historical in old["aggregate"].items():
        current = status.get(name)
        print(f"{name} process exit {historical} -> {current}", file=sys.stderr)
        if name == "unit":
            # Boost.Test returns 201 for test failures. A signal after the
            # report is now a regression, even with all prior passes intact.
            expected = 201 if any(v != "passed" for v in units.values()) else 0
            regression |= current != expected
        elif current not in (historical, 0):
            regression = True
    for group in ("unit", "isolated", "probe"):
        current = units if group == "unit" else {
            k.removeprefix(group + "-"): v for k, v in status.items() if k.startswith(group + "-")}
        passed = "passed" if group == "unit" else 0
        previous = old[group]
        retained = sum(v == passed and current.get(k) == passed for k, v in previous.items())
        print(f"{group}: {retained}/{list(previous.values()).count(passed)} prior passes retained",
              file=sys.stderr)
        for key in sorted(previous.keys() | current.keys()):
            if previous.get(key) != current.get(key):
                print(group, key, previous.get(key), "->", current.get(key), file=sys.stderr)
                regression |= key not in current or previous.get(key) == passed or (
                    key not in previous and current.get(key) != passed)

    changed = total = 0
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("source", "metric", "historical", "modern", "absolute", "relative"))
    for source, files in [("values", [*run.glob("isolated-*.log"), run / "advection.log"]),
                          ("observed", run.glob("probe-*.log"))]:
        current = measurements(files)
        for key in current.keys() - old[source].keys():
            print("Additional measurement", source, key, file=sys.stderr)
        for key, before in old[source].items():
            after = current.get(key, math.nan)
            diff = abs(after - before)
            relative = diff / abs(before) if before else ("undefined" if diff else 0)
            total += 1
            changed += diff != 0
            writer.writerow((source, key, before, after, diff, relative))
            if not math.isfinite(after):
                print("Missing or nonfinite", source, key, file=sys.stderr)
                regression = True
    print(f"{changed} of {total} measurements differ. Review the CSV.", file=sys.stderr)
    # Deliberately no new numerical tolerance. Review every nonzero delta.
    return int(regression or status.get("advection") != 0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", nargs="?", type=Path)
    parser.add_argument("--snapshot", nargs=4, type=Path,
                        metavar=("UNIT_LOG", "ISOLATED_DIR", "PROBE_DIR", "ADVECTION_LOG"))
    args = parser.parse_args()
    if args.snapshot:
        snapshot(*args.snapshot)
    elif args.run:
        sys.exit(compare(args.run))
    else:
        parser.error("Provide a validation directory or --snapshot")
