"""Exact sign on all lengths of the two sixth-power placements on marked core one."""

import json
import subprocess
from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from math import lcm, prod
from pathlib import Path
from tempfile import TemporaryDirectory

import networkx as nx
import numpy as np
import sympy as sy
import periods5 as p
import lift
import fold

here = Path(__file__).resolve().parent
ps = [281474976710597, 281474976710591, 281474976710563]
den = 1596672000


def tables(r, rep, h, edge, l, br, section=1, pair_count=288, normalized=False):
    """Put the section last and factor each minor before generating C++."""
    rep = list(rep)
    rep[section], rep[11] = rep[11], rep[section]
    pairs, C, L, F, sg = p.combos(r, rep, h)
    assert len(pairs) == pair_count and sum(abs(z) for z, g, a in pairs) == pair_count
    assert 11 not in L
    factor = Q(-sg * br, 16 * r["terms"][0]["signed_denominator"])
    if normalized:
        factor = Q(-sg, 32)
    assert abs(factor) <= Q(3, 16) and 32 % factor.denominator == 0
    v = sy.symbols("j:22")
    sites = sorted(set(q[1] for q in pairs))
    if normalized:
        assert len(sites) <= 330
    else:
        assert len(sites) == {288: 36, 512: 60}[pair_count]
    pre = []
    tmp = {}
    values = []
    expressions = {f"I[{i}]": x for i, x in enumerate(v)}
    H = sy.symbols(f"h:{len(sites)}")
    expressions.update({f"H[{i}]": x for i, x in enumerate(H)})

    def emit(op, a, b):
        expr = f"{op}({a},{b})"
        if expr in tmp:
            return tmp[expr]
        z = "s" + str(len(tmp))
        pre.append(f"V {z}={expr};")
        x, y = expressions[a], expressions[b]
        expressions[z] = {
            "add": lambda: x + y,
            "sub": lambda: x - y,
            "mul": lambda: x * y,
        }[op]()
        tmp[expr] = z
        return z

    def combine(fn, terms):
        while len(terms) > 1:
            acc = []
            for a, b in zip(terms[::2], terms[1::2]):
                if a.startswith("-") or b.startswith("-"):
                    assert fn == "add" and a.startswith("-") != b.startswith("-")
                    if a.startswith("-"):
                        a, b = b, a
                    acc.append(emit("sub", a, b[1:]))
                else:
                    acc.append(emit(fn, a, b))
            terms = acc + ([terms[-1]] if len(terms) % 2 else [])
        return terms[0]

    def convert(x):
        if isinstance(x, sy.Symbol):
            return f"I[{v.index(x)}]"
        if x.is_Mul and x.args[0] == -1:
            return "-" + convert(-x)
        assert x.is_Add or x.is_Mul
        terms = [convert(a) for a in x.args]
        if x.is_Mul:
            return combine("mul", terms)
        plus = [t for t in terms if not t.startswith("-")]
        minus = [t[1:] for t in terms if t.startswith("-")]
        if not minus:
            return combine("add", plus)
        return emit("sub", combine("add", plus), combine("add", minus))

    original = 0
    for idx, f in enumerate(sites):
        coeff = sum(z * prod(v[e] for e in E) for z, g, E in pairs if g == f)
        original += H[idx] * coeff
        n, u = sy.factor_list(sy.factor(coeff))
        assert n in (-1, 1) and all(a == 1 for z, a in u)
        term = combine("mul", sorted(convert(q) for q, d in u))
        values.append(("-" if n < 0 else "") + emit("mul", f"H[{idx}]", term))
    s = combine("add", [z for z in values if not z.startswith("-")])
    t = combine("add", [z[1:] for z in values if z.startswith("-")])
    assert sy.expand(expressions[s] - expressions[t] - original) == 0
    frag = "\n".join(pre) + f"\nreturn sub({s},{t});\n"
    out = [
        " ".join(map(str, [len(sites), int(factor * den), *sorted(L, key=L.get), l]))
    ]
    out += [" ".join(map(str, [*F[i], *C[i]])) for i in range(12)]
    out += [" ".join(map(str, v)) for v in p.soft.mom]
    out += [" ".join(map(str, q)) for q in sites]
    for P in ps:

        def red(z):
            return z.numerator * pow(z.denominator, -1, P) % P

        a, b = (int(sy.sqrt_mod(red(q), P)) for q in [Q(3, 20), Q(151, 1188)])
        half = red(Q(1, 2))
        weights = []
        for flag, z, x in [(0, a, Q(5, 18)), (1, b, Q(3, 140) / 2 / Q(151, 1188))]:
            w, y = red(x), red(Q(1, 3 if flag else 1) - 2 * x)
            for j in range(5):
                v = red(Q(str(lift.moment(j, flag))))
                assert (
                    w * ((half + z) ** j + (half - z) ** j) + y * half**j - v
                ) % P == 0
            weights.extend([w, y])
        out.append(" ".join(map(str, [P, a, b, *weights])))
    return frag, ("\n".join(out) + "\n").encode(), rep, L, l


def beta(a):
    # a = twice the first argument. Both arguments sum to 15/2.
    i = a if a % 2 == 0 else 15 - a
    z = i // 2
    return Q(prod(range(1, z)), 1) / prod(Q(15, 2) - j for j in range(1, z + 1))


def group(offset, width, marks, l):
    # At each monomial, the beta mass and all conditional Bernoulli weights.
    n = 5**width
    masks = np.arange(1 << width)
    counts = np.zeros(n, dtype=np.int64)
    mass = [1] * n
    scale = 1
    B = np.ones((n, 1 << width), dtype=np.int64)
    for i in range(width):
        x = i + offset
        k = 2 + 2 * (x in marks) + int(marks.get(x) == l)
        vals = [beta(k + 2 * j) for j in range(5)]
        d = lcm(*(v.denominator for v in vals))
        scale *= d
        weights = [int(d * v) for v in vals]
        mass = [v * weights[(j // (5**i)) % 5] for j, v in enumerate(mass)]
        ex = np.arange(n) // (5**i) % 5
        counts += ex
        a = (k + 2 * ex)[:, None]
        B *= np.where(masks & (1 << i), a, 15 - a)
    return mass, scale, B, counts


def certificate(filename, rep, marks, l, sign=-1, trees=384):
    data = np.fromfile(filename, dtype=[("idx", "<i4"), ("coef", "<i8")])
    code, coef = data["idx"], data["coef"]
    assert np.all(code[1:] > code[:-1]) and 0 <= code[0] and code[-1] < 5**11
    assert (
        sign in (-1, 1)
        and np.all(sign * coef > 0)
        and int((sign * coef).max()) < (1 << 47)
    )
    # A cotree containing edge 11 and one omitting it have different mask sizes.
    S = np.zeros((32, 64), dtype=np.int64)
    for cut in combinations(range(12), 5):
        if nx.is_tree(nx.Graph([e for j, e in enumerate(rep) if j not in cut])):
            m = sum(1 << j for j in cut if j != 11)
            S[m % 32, m // 32] += 1
    assert S.max() == 1 and S.sum() == trees
    a, d, X, h = group(0, 5, marks, l)
    b, e, Y, k = group(5, 6, marks, l)
    # All nonnegative contractions are bounded by 15^11.
    assert 15**11 < 2**63
    Z = Y @ S.T
    W = B = 0
    for i in range(0, len(code), 16384):
        ii = code[i : i + 16384]
        left, right = ii % 3125, ii // 3125
        last = 22 - h[left] - k[right]
        assert last.min() >= 0 and last.max() <= 4
        vals = (X[left] * Z[right]).sum(axis=1)
        assert vals.min() > 0 and vals.max() < 15**11
        for x, y, v, c in zip(
            left.tolist(),
            right.tolist(),
            vals.tolist(),
            coef[i : i + 16384].tolist(),
            strict=True,
        ):
            weight = sign * c * a[x] * b[y]
            W += weight
            B += weight * v
    mass = Q(W, d * e * den)
    mean = Q(B, W * 15**11)
    # Tangent bound with one positive radical. Store also an integer floor.
    squared = mass**2 / mean**15
    from math import isqrt

    lower = isqrt(int(10**60 * squared))
    assert Q(lower, 10**30) ** 2 <= squared < Q(lower + 1, 10**30) ** 2
    return dict(
        digest=sha256(filename.read_bytes()).hexdigest(),
        terms=len(code),
        min_coefficient=int(coef.min()),
        max_coefficient=int(coef.max()),
        at_unit=sum(map(int, coef)),
        mass=str(mass),
        mean=str(mean),
        magnitude_over_pi_floor30=lower,
    )


def main(path, folder, cached):
    assert all(sy.isprime(q) and q < 1 << 48 for q in ps)
    assert den == 32 * prod(
        lcm(*(int(lift.moment(i, f).q) for i in range(5))) for f in (0, 0, 1)
    )
    bound = den * 3 * 288 * 3 * (384 * 5**5) ** 5 // 16
    candidate = (1 << 47) * 5**33
    assert bound + candidate < prod(ps)
    rows = list(p.rows(path))
    assert [r["terms"][0]["j"] for r, *_ in rows] == [97, 106]
    answer = []
    for k, row in enumerate(rows):
        gen, payload, rep, marks, l = tables(*row)
        dest = folder / f"cube-sign-{k}.bin"
        if cached:
            ref = json.loads((here / "cube_sign.json").read_text())["placements"][k]
            assert sha256(dest.read_bytes()).hexdigest() == ref["digest"]
        else:
            (folder / "generated.h").write_text(gen)
            exe = folder / "cube-sign"
            subprocess.run(
                [
                    "g++",
                    "-O3",
                    "-std=c++17",
                    "-march=native",
                    "-fopenmp",
                    "-I",
                    str(folder),
                    str(here / "cube_sign.cpp"),
                    "-o",
                    str(exe),
                ],
                check=True,
            )
            for j, q in enumerate(ps):
                output = folder / "trial.bin"
                raw = subprocess.check_output(
                    [str(exe), str(j), "11", str(output)], input=payload
                )
                p0, n, positive, lo, hi = map(int, raw.split())
                assert (
                    p0 == q
                    and not positive
                    and lo < hi == 0
                    and output.stat().st_size == 12 * n
                )
                if j == 0:
                    output.replace(dest)
                else:
                    assert output.read_bytes() == dest.read_bytes()
                    output.unlink()
        report = certificate(dest, rep, marks, l)
        vals, U = fold.point(*row[:3], [p.Q(1)] * 12)
        assert U == 384 and vals[2] * U**7 * den == report["at_unit"]
        report.update(placement=row[0]["terms"][0]["j"], distinguished=row[3])
        answer.append(report)
    return dict(
        primes=ps,
        denominator=den,
        sample_bound=bound,
        candidate_bound=candidate,
        placements=answer,
    )


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("path")
    parser.add_argument("--cache", type=Path)
    parser.add_argument("--verify-cache", action="store_true")
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        folder = args.cache or Path(tmp)
        folder.mkdir(parents=True, exist_ok=True)
        print(
            json.dumps(main(args.path, folder.resolve(), args.verify_cache), indent=2)
        )
