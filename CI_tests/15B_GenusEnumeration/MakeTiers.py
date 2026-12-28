#!/usr/bin/env python3
"""
The tiers of the test cases (CI_TierCases of ../common.g), from
the times of a run under the SANITY_CHECK build.

Input: logs of runs, their lines "CI_CASE_TIME FAMILY seconds name" (printed
by CI_CaseStart and CI_CaseEnd of ../common.g; a line may carry a prefix, such as a time
stamp, before CI_CASE_TIME). The run is that of the correctness build, all
the cases (CI_TIER=all), one process, on an otherwise quiet machine.

Output: tiers/FAMILY.txt for every family of the logs, the lines
"name<TAB>tier<TAB>sel<TAB>seconds", tier
  10sec  at most 10 s
  30sec  10 s to 30 s
  5min   30 s to 5 min
  long   beyond 5 min
and sel "a" for the selection of the tier, one case per kind (the fastest,
the first in the order of the run at equal time), "-" otherwise. The kind
of a case is the case itself (every case is selected), except for the
tables of charpoly_tables.g (case "LAT sig"):
  - a characteristic polynomial prod_d Phi_d^{b_d} (sig d1pb1_d2pb2...):
    the lattice, the set of the d, and whether one b_d is larger than 1;
  - a group (gG_m1_..._mk, kM1_M2_M3_M4): the lattice, the group, the set of
    the representations of nonzero multiplicity, and whether one
    multiplicity is larger than 1.
The cases of tiers/FAMILY.txt that the logs do not time keep their line, so
that a family can be timed again in part. A case of the logs timed several
times takes its last time.

Usage (from CI_tests/15B_GenusEnumeration, for both 15B and 19B):
  python3 MakeTiers.py LOG... [--dir DIR] [--only FAMILY,...]
DIR (default tiers) is the directory of the tier files; --only restricts
the files written to those families (a log of RunSuite.sh holds the
families of both directories).
"""
import os
import re
import sys

TIERS = [("10sec", 10), ("30sec", 30), ("5min", 300), ("long", None)]
CHARPOLY_FAMILIES = {"charpoly", "group", "homcount", "sanity"}


def tier_of(seconds):
    for name, bound in TIERS:
        if bound is None or seconds <= bound:
            return name
    return TIERS[-1][0]


def kind_of(family, name):
    if family not in CHARPOLY_FAMILIES:
        return name
    lat, sig = name.split()
    if sig.startswith("g"):
        parts = sig.split("_")
        mult = [int(x) for x in parts[1:]]
        return (lat, parts[0], tuple(m > 0 for m in mult), max(mult) > 1)
    if sig.startswith("k"):
        mult = [int(x) for x in sig[1:].split("_")]
        return (lat, "k", tuple(m > 0 for m in mult), max(mult) > 1)
    factors = [f.split("p") for f in sig.split("_")]
    return (lat, frozenset(int(d) for d, _ in factors),
            any(int(b) > 1 for _, b in factors))


def read_tier_file(path):
    rows = {}
    if os.path.exists(path):
        with open(path) as f:
            for line in f:
                if line.startswith("#") or not line.strip():
                    continue
                name, _, _, sec = line.rstrip("\n").split("\t")
                rows[name] = float(sec)
    return rows


def main():
    args = sys.argv[1:]
    out_dir = "tiers"
    if "--dir" in args:
        i = args.index("--dir")
        out_dir = args[i + 1]
        del args[i:i + 2]
    only = None
    if "--only" in args:
        i = args.index("--only")
        only = set(args[i + 1].split(","))
        del args[i:i + 2]
    pattern = re.compile(r"CI_CASE_TIME (\S+) ([0-9.]+) (.*)$")
    timed = {}
    for log in args:
        with open(log, errors="replace") as f:
            for line in f:
                m = pattern.search(line.rstrip("\n"))
                if m:
                    family, sec, name = m.group(1), float(m.group(2)), m.group(3).strip()
                    timed.setdefault(family, {})
                    timed[family].pop(name, None)
                    timed[family][name] = sec
    os.makedirs(out_dir, exist_ok=True)
    for family, new in sorted(timed.items()):
        if only is not None and family not in only:
            continue
        path = os.path.join(out_dir, family + ".txt")
        rows = read_tier_file(path)
        for name, sec in new.items():
            rows[name] = sec
        best = {}
        for name, sec in rows.items():
            k = (tier_of(sec), kind_of(family, name))
            if k not in best or sec < rows[best[k]]:
                best[k] = name
        chosen = set(best.values())
        summary = {}
        with open(path, "w") as f:
            f.write(f"# name\ttier\tsel\tseconds: the cases of {family} by their time"
                    " under the SANITY_CHECK build (MakeTiers.py)\n")
            for name, sec in rows.items():
                tier = tier_of(sec)
                sel = "a" if name in chosen else "-"
                f.write(f"{name}\t{tier}\t{sel}\t{sec:.1f}\n")
                for key in (tier, tier + "_a" if sel == "a" else None):
                    if key:
                        n, t = summary.get(key, (0, 0.0))
                        summary[key] = (n + 1, t + sec)
        text = ", ".join(f"{k} {n} cases {t / 60:.1f} min"
                         for k, (n, t) in sorted(summary.items(),
                                                 key=lambda x: [t for t, _ in TIERS].index(x[0].split("_")[0]) * 2 + x[0].endswith("_a")))
        print(f"{path}: {text}")


main()
