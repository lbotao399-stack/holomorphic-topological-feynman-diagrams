"""Nonvanishing of all support-compatible square minors in a physical table."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json
from math import comb, prod
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import table
from separation import zeta

MOD = 2**61 - 1
WEIGHTS = (0, 3, 5, 7)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def residue(x):
    return x.numerator * pow(x.denominator, -1, MOD) % MOD


def count_legal(widths, k):
    sizes = Counter(widths.values())
    legal = 0
    for w in combinations_with_replacement(range(1, k+1), k):
        if all(x >= pos for pos, x in enumerate(w, 1)):
            legal += prod(comb(sizes[d], n) for d, n in Counter(w).items())
    return legal


def slopes(pairs):
    # A nonzero second coordinate normalizes each admissible partner to (x,1).
    # Width-one rows lie on the first axis, so any two of them are excluded.
    normalized = {}
    for i, a, b, w in pairs:
        if w == 1:
            require(a and not b, ('First axis', i))
            continue
        require(b, ('Unexpected zero after elimination', i))
        x = a * pow(b, -1, MOD) % MOD
        require(x not in normalized, ('Coincident slopes', i, normalized.get(x)))
        normalized[x] = i
    return len(normalized)


def certify(matrix, cols):
    k = len(cols)
    rows = {i: tuple(row[j] for j in cols) for i, row in matrix.items() if row[cols[0]]}
    width = {i: sum(bool(v) for v in row) for i, row in rows.items()}
    full = [i for i in rows if width[i] == k]
    for i, row in rows.items():
        require(all(row[:width[i]]) and not any(row[width[i]:]), ('Support', i))
    tests = 0
    if k == 2:
        tests = slopes((i, a, b, width[i]) for i, (a,b) in rows.items())
    if k == 3:
        for u in full:
            a,b,c = rows[u]
            tests += slopes((i, (c*x-a*z) % MOD, (c*y-b*z) % MOD, width[i])
                            for i,(x,y,z) in rows.items() if i != u)
    if k == 4:
        # With only one row of width four, expand in the last column.
        # Otherwise use two rows of width four to eliminate the last two columns.
        for u,v in combinations(full, 2):
            a,b,c,d = rows[u]
            e,f,g,h = rows[v]
            det = (c*h-d*g) % MOD
            require(det, ('Last two columns',u,v))
            x1,x2 = (a*h-d*e) % MOD, (c*e-a*g) % MOD
            y1,y2 = (b*h-d*f) % MOD, (c*f-b*g) % MOD
            tests += slopes((i, (det*x-x1*z-x2*w) % MOD, (det*y-y1*z-y2*w) % MOD, width[i])
                            for i,(x,y,z,w) in rows.items() if i != u and i != v)
    return dict(weights=[WEIGHTS[j] for j in cols], nonvanishing=count_legal(width,k),
                normalized_slopes=tests)


def run(records):
    lifted = {row["index"]: row for family in ("SP","K4","W4","W5")
              for row in map(json.loads, (HERE/f"{family}.jsonl").read_text().splitlines())}
    routes = json.loads((HERE.parent/"routes.json").read_text())["routes"]
    require(len(lifted)==22, "Shifted source set")
    values, signs, matrix, vertices = [], Counter(), {}, {}
    bounds = {s: zeta(s) for s in WEIGHTS[1:]}
    for row in records:
        i = row["index"]
        require(i not in matrix and i==routes[i]["index"], "Index mismatch")
        c = row["channels"]
        src = [v.copy() for v in row["full_balanced_sources"]]
        avoid = None
        require((i in lifted) == (not any(map(Fraction,c.values()))), ("Historical zero",i))
        if i in lifted:
            record = lifted[i]
            avoid = record["changed_vertex"]
            src[avoid][0] += 1
            src[11][0] -= 1
            require(src == record["full_sources"], ("Shift", i))
            c = {"0":record["K"]} if "K" in record else record["channels"]
        require(set(map(int,c)) <= set(WEIGHTS), ("Coefficient index", i))
        co = [Fraction(c.get(str(w),0)) for w in WEIGHTS]
        matrix[i] = tuple(map(residue,co))
        expected = tuple(j<=routes[i]["minimum"] for j in range(4))
        require(tuple(map(bool,co)) == tuple(map(bool,matrix[i])) == expected, ("Support",i))
        low = high = co[0]
        for s,x in zip(WEIGHTS[1:],co[1:]):
            a,b = bounds[s]
            low += min(x*a,x*b)
            high += max(x*a,x*b)
        require(low*high > 0, ("Integral sign",i))
        signs["positive" if low > 0 else "negative"] += 1
        values.append((min(abs(low),abs(high)),max(abs(low),abs(high)),i))
        degree = Counter(j for edge in row["original_edges"] for j in edge)
        allowed = [j for j in range(11) if j!=avoid and degree[j]==2]
        vertices[i] = next(chosen for n in (1,2) for chosen in combinations(allowed,n)
                           if all(any(src[j][a] for j in chosen) for a in range(3)))
    values.sort()
    require(all(a[1]<b[0] for a,b in zip(values,values[1:])), "Overlapping magnitudes")
    minors = [certify(matrix, cols) for k in range(1,5) for cols in combinations(range(4),k)]
    return dict(modulus=MOD, rows=len(matrix), signs=dict(signs), distinct_magnitudes=len(values),
                nonvanishing=sum(r["nonvanishing"] for r in minors), minors=minors,
                retained_bivalent_vertices=[vertices[i] for i in sorted(vertices)])


if __name__ == "__main__":
    records = table.build()
    require([r["index"] for r in records]==list(range(555)), "Incomplete historical table")
    path = HERE.parent/"kernels.json"
    require(records == json.loads(path.read_text()), "Historical input changed")
    result = run(records)
    result["input_sha256"] = {p.name: sha256(p.read_bytes()).hexdigest()
                              for p in [path,HERE.parent/"routes.json"]+sorted(HERE.glob("*.jsonl"))}
    print(json.dumps(result, indent=2))
