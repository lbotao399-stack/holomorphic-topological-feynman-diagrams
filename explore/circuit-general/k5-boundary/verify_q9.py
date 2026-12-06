"""Rebuild the complete q=9 scalar table from prism deletions and vertex IBP."""

import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache
import gzip
from hashlib import sha256
from itertools import permutations
import json
from math import lcm
from operator import itemgetter
from pathlib import Path
import subprocess
import sys
from tempfile import NamedTemporaryFile, TemporaryDirectory, TemporaryFile

from guarded import (E5, E6, FRAMES, HERE, dim, frame_value, scalar_from_completed)
from verify_guarded import INTERIOR, TABLE, encode
from odd_auxiliary import auxiliary

sys.path.insert(0, str(HERE.parent / "k5"))
from k6 import kind, x_relation

CHANNELS = ("1", "z3", "z5")
HISTORICAL = "215fef2d1fb14a58ac0b7b6f7beac518f407642170bc4341f42aebe244d0d64c"
CLASSES = HERE / "q9_classes.txt.gz"
WITNESSES = HERE / "q9_witnesses.txt.gz"


def permuted_rows():
    # The first coordinate of a minimum must be a lightest edge. Retain
    # every permutation with that first coordinate, including all ties.
    by_edge = [[] for _ in E6]
    for perm in permutations(range(6)):
        image = [dim.I6[tuple(sorted((perm[i], perm[j])))] for i, j in E6]
        by_edge[image[0]].append(itemgetter(*image))
    return by_edge


BY_EDGE = permuted_rows()


@lru_cache(maxsize=32768)
def canonical(weights):
    lightest = min(weights)
    return min(p(weights) for e, value in enumerate(weights) if value == lightest
               for p in BY_EDGE[e])


def seeds():
    classes, ids, values = [], {}, []
    totals = Counter()
    with gzip.open(CLASSES, "rt", encoding="ascii") as stream:
        for line in stream:
            *weights, flag = map(int, line.split())
            beta = tuple(weights)
            if not dim.completed_convergent(beta, 9) or canonical(beta) != beta or beta in ids:
                raise ArithmeticError(f"Invalid or repeated completed orbit {beta}")
            ids[beta] = len(classes)
            classes.append(beta)
            value = None
            for frame in FRAMES:
                finite = frame(beta)
                if min(finite) == 0 and finite.count(0) == 1:
                    check = frame_value(finite, 9)
                    if value is not None and value != check:
                        raise ArithmeticError(f"Prism frames disagree for {beta}")
                    value = check
                    totals["prism_frames"] += 1
            if flag != int(value is not None):
                raise ArithmeticError(f"Wrong deletion flag for {beta}")
            totals["prism_seeds"] += flag
            values.append(value)
    print(f"{len(classes)} completed classes, {totals['prism_seeds']} direct prism seeds", flush=True)
    return classes, ids, values, totals


def solve(classes, ids, values, totals):
    with gzip.open(WITNESSES, "rt", encoding="ascii") as stream:
        for line in stream:
            target, center, x, y, c = map(int, line.split())
            if not (0 <= center < len(classes) and 0 <= target < len(classes)) or values[target] is not None:
                raise ArithmeticError(f"Invalid witness indices {target}, {center}")
            items = x_relation(classes[center], 9, x, y, c)
            if items is None:
                raise ArithmeticError(f"Divergent witness at {center}, {(x,y,c)}")
            equation = Counter()
            for coefficient, weights in items:
                if coefficient:
                    equation[ids[canonical(weights)]] += coefficient
                    totals["nonzero_terms_before_collection"] += 1
            pivot = equation.pop(target, 0)
            if not pivot:
                raise ArithmeticError(f"Zero pivot at {target}")
            residual = [Fraction(0)] * 3
            for row, coefficient in equation.items():
                if not coefficient:
                    continue
                if values[row] is None:
                    raise ArithmeticError(f"Unproved dependency {row} in witness for {target}")
                for j, value in enumerate(values[row]):
                    residual[j] += coefficient * value
            values[target] = tuple(-v / pivot for v in residual)
            totals["vertex_relations"] += 1
            totals["off_center_pivots"] += center != target
    print(f"{totals['vertex_relations']} exact vertex relations", flush=True)


def json_table(table):
    return json.dumps(table, separators=(",", ":")) + "\n"


def scalar_rows(executable, enumerator):
    classes, ids, values, totals = seeds()
    if enumerator is not None:
        with subprocess.Popen([enumerator, "9", "--orbits"], text=True, stdout=subprocess.PIPE) as proc:
            seen = {tuple(map(int, line.split())) for line in proc.stdout}
            if proc.wait() or seen != ids.keys():
                raise ArithmeticError("Completed class enumeration differs from the witness domain")
        del seen
    solve(classes, ids, values, totals)
    totals["completed_classes"] = len(classes)
    unresolved = [b for b, v in zip(classes, values) if v is None]
    odd, integral = auxiliary(9)
    if unresolved != [odd] or any(min(frame(odd)) > 0 for frame in FRAMES):
        raise ArithmeticError("Wrong isolated auxiliary class")
    values[ids[odd]] = (integral, Fraction(0), Fraction(0))

    # Independent enumeration of positive scalar powers, with a separate
    # fixed-point count for each of the seven conjugacy classes of S5.
    domain = subprocess.check_output([executable, "9"], text=True)
    rows, old_rows, counts = [], [], {}
    interior = {tuple(r["alpha"]) for r in json.loads(INTERIOR.read_bytes())["complete_values"]}
    orbit_count = None
    for line in domain.splitlines():
        tag, *fields = line.split()
        if tag == "F":
            typ, size, fixed = fields
            counts[typ] = [int(size), int(fixed)]
        elif tag == "T":
            orbit_count, = map(int, fields)
        elif tag == "A":
            alpha = tuple(map(int, fields))
            beta = dim.complete_momentum(alpha, 9)
            value = values[ids[canonical(beta)]]
            scalar = scalar_from_completed(tuple(9-a for a in alpha), 9, value)
            row = [alpha, kind(beta, 9), encode(scalar)]
            if not row[2] or (rows and rows[-1][0] >= alpha):
                raise ArithmeticError(f"Zero scalar or unsorted domain at {alpha}")
            rows.append(row)
            if alpha in interior or (min(beta) >= 2 and max(beta) <= 7
                    and all(beta[i]+beta[j]+beta[k] <= 15 for i,j,k in dim.TRIANGLES6)):
                old_rows.append(row)
        else:
            raise ValueError(f"Unknown domain record {tag}")
    if len(rows) != orbit_count or 120*len(rows) != sum(n*f for n,f in counts.values()):
        raise ArithmeticError("Scalar domain and Burnside count disagree")
    previous = dict(core="K5", edges=E5, q=9, coverage="partial",
                    region="guarded completed weights >=2, union the 73 k5-uniform scalar orbits",
                    values=old_rows)
    if sha256(json_table(previous).encode()).hexdigest() != HISTORICAL:
        raise ArithmeticError("Historical partial table differs")
    table = dict(core="K5", edges=E5, q=9, coverage="complete",
                 region="all strictly convergent positive integer scalar powers", values=rows)
    totals.update(scalar_orbits=len(rows), historical_orbits=len(old_rows))
    report = dict(level=9, counts=dict(totals), fixed_assignments=counts,
                  isolated_auxiliary=dict(beta=odd, value=str(integral)), historical_table_sha256=HISTORICAL)
    print(f"{len(rows)} scalar orbits, {len(old_rows)} historical rows reproduced", flush=True)
    return table, report


def packed(powers):
    code = 0
    for power in powers:
        code = 16*code + power
    return code


def dimension_check(executable, rows):
    low = json.loads(TABLE.with_name("K5_q8.json").read_bytes())["values"]
    denominator = 1
    tables = []
    for level in (low, rows):
        table = {}
        for powers, _, coefficients in level:
            value = tuple(Fraction(coefficients.get(ch, 0)) for ch in CHANNELS)
            denominator = lcm(denominator, *(c.denominator for c in value))
            table[packed(powers)] = value
        tables.append(table)
    for table in tables:
        for key, value in table.items():
            table[key] = tuple(v.numerator*(denominator//v.denominator) for v in value)
    lower, upper = tables
    checked = set()
    with TemporaryFile(mode="w+") as inputs:
        for powers, _, _ in low:
            print(*powers, file=inputs)
        inputs.seek(0)
        with subprocess.Popen([executable, "--shifts"], stdin=inputs, stdout=subprocess.PIPE,
                              text=True) as shifts:
            for line in shifts.stdout:
                base, *terms = map(int, line.split())
                if len(terms) != 125 or base in checked:
                    raise ArithmeticError("Duplicate or malformed dimension equation")
                a = b = c = 0
                for key in terms:
                    x, y, z = upper[key]
                    a, b, c = a+x, b+y, c+z
                if (a,b,c) != lower[base]:
                    raise ArithmeticError(f"Nonzero dimension residual at {base:x}")
                checked.add(base)
            if shifts.wait() or checked != lower.keys():
                raise ArithmeticError("Dimension equations incomplete")
    print(f"{len(checked)} dimension equations, {125*len(checked)} exact shifted terms", flush=True)
    return dict(equations=len(checked), terms=125*len(checked))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Write the verified full table and report")
    parser.add_argument("--enumerate", action="store_true", help="Independently regenerate the six-vertex classes")
    args = parser.parse_args()
    with TemporaryDirectory() as directory:
        executable = Path(directory) / "q9_domain"
        subprocess.run(["c++", "-O3", "-std=c++17", str(HERE/"q9_domain.cpp"), "-o", executable], check=True)
        enumerator = None
        if args.enumerate:
            enumerator = Path(directory) / "enum6"
            subprocess.run(["cc", "-O3", str(HERE.parent/"k5/enum6.c"), "-o", enumerator], check=True)
        table, report = scalar_rows(executable, enumerator)
        report["dimension_check"] = dimension_check(executable, table["values"])
    data = json_table(table)
    report["table_sha256"] = sha256(data.encode()).hexdigest()
    report["input_sha256"] = {p.name: sha256(p.read_bytes()).hexdigest() for p in
        (CLASSES, WITNESSES, HERE.parent/"assembly/tables/prism_q9.json", TABLE.with_name("K5_q8.json"))}
    for path, content in ((TABLE, data), (HERE/"q9_checks.json", json.dumps(report, indent=2)+"\n")):
        if path.is_file() and path.read_text() == content:
            continue
        if not args.write:
            raise ArithmeticError(f"Replay differs from {path.name}")
        with NamedTemporaryFile(mode="w", dir=path.parent, delete=False) as out:
            out.write(content)
        Path(out.name).replace(path)
    print(report["table_sha256"])


if __name__ == "__main__":
    main()
