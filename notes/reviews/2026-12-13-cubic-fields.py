"""Independent cubic splitting fields on three fixed currents."""

import argparse, json
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import gcd, lcm
from pathlib import Path
from flint import fmpz_mat, fmpz_poly, nmod_mat, nmod_poly
from sympy import primerange

base = (
    Path(__file__).resolve().parents[2] / "explore/circuit-general/twistor-completion"
)


def independent(polys):
    discs = []
    for coeff in polys:
        P = fmpz_poly(list(coeff))
        n = P.degree()
        value, rem = divmod(int(P.resultant(P.derivative())), coeff[-1])
        assert not rem and value
        discs.append((-1) ** (n * (n - 1) // 2) * value)
    primes = []
    rows = []
    for p in primerange(2003, 50000):
        if any(d % p == 0 for d in discs):
            continue
        s = [int(pow(d, (p - 1) // 2, p) != 1) for d in discs]
        if nmod_mat([*rows, s], 2).rank() > len(rows):
            primes.append(int(p))
            rows.append(s)
            if len(rows) == len(polys):
                break
    assert len(rows) == len(polys) and nmod_mat(rows, 2).det()
    return dict(
        rank=len(primes),
        primes=primes,
        positive=sum(d > 0 for d in discs),
        signs_sha256=sha256(json.dumps(rows).encode()).hexdigest(),
    )


def pencil(rec, labels):
    edges = []
    for e in labels:
        c = [Fraction(x) for row in rec["all_currents"][e] for x in row]
        assert len(c) == 6
        D = lcm(*(x.denominator for x in c))
        edges.append([int(D * x) for x in c])
    v = [0] * 4
    for choice in product((0, 1), repeat=3):
        v[sum(choice)] += int(
            fmpz_mat([row[k::2] for row, k in zip(edges, choice)]).det()
        )
    d = gcd(*v)
    assert v[0] and v[3] and d
    if v[3] < 0:
        d = -d
    f = [a // d for a in v]
    for p in primerange(2, 5000):
        mod = nmod_poly([a % p for a in f], p)
        if (
            mod.degree() == 3
            and len(mod.factor()[1]) == 1
            and mod.factor()[1][0][1] == 1
        ):
            return f, int(p)
    raise ValueError(("No irreducible reduction", rec["index"]))


def evaluate(rows, edges, joint):
    rows = sorted(rows, key=lambda x: x["index"])
    polys = []
    indices = []
    checks = []
    for rec in rows:
        i = rec["index"]
        f, p = pencil(rec, edges[i])
        polys.append(f)
        indices.append(i)
        checks.append(p)
    joint.extend(polys)
    return dict(
        indices=indices,
        labels=[edges[i] for i in indices],
        coefficients_sha256=sha256(
            json.dumps([list(map(str, f)) for f in polys]).encode()
        ).hexdigest(),
        irreducible_primes=checks,
        **independent(polys)
    )


def main():
    p = argparse.ArgumentParser()
    p.add_argument("input", type=Path, nargs="?", default=base / "first/first.json")
    p.add_argument("--nested", type=Path)
    p.add_argument("--partial", action="store_true")
    args = p.parse_args()
    if args.input.is_file():
        rows = json.loads(args.input.read_bytes())
    else:
        rows = [
            json.loads(path.read_bytes()) for path in args.input.glob("*/channels.json")
        ]
    keys = [
        r["index"]
        for r in json.loads((base / "kernels.json").read_bytes())
        if r["core"] == "K4"
        and r["classification"] == "R1"
        and any(int(c.split("/")[0]) for c in r["channels"].values())
    ]
    ids = sorted(r["index"] for r in rows)
    assert len(keys) == 121 and ids == (keys[: len(ids)] if args.partial else keys)
    joint = []
    data = dict(fixed=evaluate(rows, {i: (0, 4, 7) for i in ids}, joint))
    if args.nested:
        obj = json.loads(args.nested.read_bytes())
        assert sorted(r["index"] for r in obj) == ids
        data["nested"] = evaluate(rows, {r["index"]: r["triple"] for r in obj}, joint)
        data["joint"] = independent(joint)
    print(json.dumps(data, indent=1))


if __name__ == "__main__":
    main()
