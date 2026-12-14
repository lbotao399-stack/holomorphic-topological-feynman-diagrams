"""All three signed five-length coefficients on marked core one."""

from argparse import ArgumentParser
from functools import cache
from hashlib import sha256
from itertools import product
from math import prod
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
import json, subprocess
from flint import arb, ctx, fmpq as Q
import networkx as nx
from networkx.algorithms.isomorphism import GraphMatcher
import fold, lift, periods5 as p5, signed5, soft

here = Path(__file__).resolve().parent
pencils = signed5.pencils
old = json.loads((here / "lift.json").read_text())


def placements(path):
    raw = Path(path).read_bytes()
    assert (
        sha256(raw).hexdigest()
        == json.loads((here / "fold.json").read_text())["outputs_sha256"]
    )
    five = [r for line in raw.splitlines() if isinstance((r := json.loads(line)), dict)]
    reps, groups = fold.marked_groups(five)
    rep = reps[1]
    assert p5.pencils(rep) == pencils
    g = nx.Graph(rep)
    syms = sorted(
        (
            tuple(rep.index(tuple(sorted((w[a], w[b])))) for a, b in rep),
            tuple(w[j] for j in range(8)),
        )
        for w in GraphMatcher(g, g).isomorphisms_iter()
    )
    out = []
    for r, _, mapping, _, e, _ in groups[1]:
        perm, w = next((p, w) for p, w in syms if p[e] not in (0, 1, 2, 7, 10))
        h = {v: w[u] for v, u in mapping.items()}
        edge = perm[e]
        (term,) = r["terms"]
        pairs, C, labels, begin, sign = p5.combos(r, rep, h)
        l = labels[edge]
        p = soft.mom[l]
        br = [
            soft.bracket([3 * s + t for s, t in zip(x, z)], p)
            for x, y, z in term["vectors"]
        ]
        assert all(
            soft.bracket(x, p) == soft.bracket(y, p) for x, y, z in term["vectors"]
        )
        weights = [Q(-sign * b, 16 * term["signed_denominator"]) for b in br]
        out.append(
            (term["j"], edge, weights, (r, rep, h), (pairs, C, labels, begin, l))
        )
    assert [a for a, e, w, *_ in out if w[2]] == [97, 106] and len(out) == 17
    assert max(sum(abs(t[0]) for t in d[0]) for *_, d in out) == 1632
    return out


def dump(d, prime):
    pairs, C, labels, begin, l = d
    out = [1, len(pairs)]
    for v, f, m in pairs:
        out.extend([v % prime, *f, *m])
    out.extend(sorted(labels, key=labels.get))
    out.extend(z % prime for row in C for z in row)
    for nodes in product(*(lift.nodes(prime, i == l) for i in range(3))):
        out.append(prod(w for z, w in nodes) % prime)
        for j, row in enumerate(begin):
            q = labels.get(j)
            out.extend(
                (row[i] - (0 if q is None else soft.mom[q][i] * nodes[q][0])) % prime
                for i in (0, 1)
            )
    return " ".join(map(str, out))


def controls(rows):
    entries = []
    for h in (0, 1):
        T = [Q(1 + (e + h) % 4) ** 2 for e in range(11)] + [Q(16)]
        vals = []
        for j, e, w, data, d in rows:
            col, det = fold.point(*data, T)
            i = next(i for i, v in enumerate(w) if v)
            x = col[i] * det**7 / (w[i] * T[e].sqrt())
            assert col == [x * v * T[e].sqrt() / det**7 for v in w]
            if vals:
                assert det == U
            else:
                U = det
            vals.append(x)
        entries.append(([int(U), *map(int, T)], vals))
    return entries


def stream(rows, p, target, table=pencils, all_rows=False):
    if not all_rows:
        rows = [row for row in rows if not row[2][2]]
    checks = controls(rows)
    count = len(rows)
    source = (
        "#include <vector>\n"
        + (here.parent / "color-spans/values.cpp")
        .read_text()
        .split("using Row")[0]
        .replace("1000000007", str(p))
        + (here / "periods5.cpp").read_text().split("int main()")[0]
        + """
int main() {
  std::vector<Network> nets(COUNT);
  for(auto& net : nets) net.read();
  F T[12],U;
  while(std::cin >> U.v) {
    for(auto& t : T) std::cin >> t.v;
    assert(std::cin);
    for(size_t k=0; k<nets.size(); ++k)
      std::cout << nets[k].polynomial(T,U).v << (k+1==nets.size() ? '\\n':' ');
  }
}
"""
    )
    source = source.replace("nets(COUNT)", f"nets({count})")
    with patch.object(p5, "pmod", p):
        payload = [dump(d, p) for j, e, w, _, d in rows]
        payload.extend(" ".join(map(str, m)) for m, z in checks)
        payload.extend(" ".join(map(str, m)) for m in p5.data(table))
        with TemporaryDirectory() as tmp:
            exe = Path(tmp) / "eval"
            subprocess.run(
                ["g++", "-O3", "-std=c++17", "-o", str(exe), "-x", "c++", "-"],
                input=source.encode(),
                check=True,
            )
            raw = subprocess.check_output(
                [str(exe)], input=("\n".join(payload) + "\n").encode()
            )
        lines = raw.splitlines(keepends=True)
        assert len(lines) == 12693
        for (_, z), line in zip(checks, lines[:2], strict=True):
            assert [p5.field(t) for t in z] == list(map(int, line.split()))
        raw = b"".join(lines[2:])
        target.write_bytes(raw)
        return sha256(raw).hexdigest()


@cache
def size():
    d, _, U = lift.modulus_data(pencils)
    den = d // 32
    B = den * U**5 * 1632 * 3 * 16**2
    assert 2 * B < prod(lift.PRIMES)
    return den, B


def load_data(path, rows, folder):
    digests = {}
    streams = []
    pair = []
    for p in lift.PRIMES:
        target = folder / f"full5-{p}"
        if not target.exists():
            stream(rows, p, target)
        raw = target.read_bytes()
        digests[p] = sha256(raw).hexdigest()
        streams.append([tuple(map(int, line.split())) for line in raw.splitlines()])
        assert len(streams[-1]) == 12691 and all(
            len(line) == 15 for line in streams[-1]
        )
        target = folder / f"lift-{p}"
        if not target.exists():
            lift.stream(path, p, target)
        raw = target.read_bytes()
        assert sha256(raw).hexdigest() == old["streams"][str(p)]
        pair.append([tuple(map(int, line.split())) for line in raw.splitlines()])
    res = {}
    j = k = 0
    for a, edge, w, _, _ in rows:
        d, c = {16: (1, 4), 9: (1, 3), 5: (5, 1), 10: (10, 1)}[p5.T0[edge]]
        if w[2]:
            zz = lift.crt(
                [[z[k] for z in seq] for seq in pair], old["denominator"], old["bound"]
            )
            k += 1
            assert (d, w[2]) == (1, [-Q(3, 16), -Q(3, 32)][k - 1])
            v = [z / w[2] for z in zz]
        else:
            v = lift.crt([[z[j] for z in seq] for seq in streams], *size())
            j += 1
            v = [z * c for z in v]
        for i in range(2):
            key = (i, d)
            scale = w[i]
            if d == 10:
                if i == 1:
                    continue
                scale = Q(1)
            prev = res.get(key, [Q(0)] * len(v))
            res[key] = [u + z * scale for u, z in zip(prev, v, strict=True)]
    assert (j, k) == (15, 2)
    return digests, res


def reductions(values):
    source = lift.exact_grid(values)
    rows = [signed5.poly(source, i) for i in range(4)]
    signed5.check(source, rows)
    return rows


def pack(rows):
    return [
        [d, sorted((int(i), int(j), str(c)) for (i, j), c in f.to_dict().items())]
        for d, f in rows
    ]


def unpack(raw):
    return [
        (d, signed5.ctx.from_dict({(i, j): Q(c) for i, j, c in coeff}))
        for d, coeff in raw
    ]


def compact_system(rows, e, keys, bound, quotient=6):
    ps = [signed5.compact(z, e) for z in signed5.pens]
    lo, hi = [], []
    for j, (f, *_) in enumerate(ps):
        if min(f.to_dict().values()) < 0:
            # Only the first B pencil on core zero can decrease.
            a = f(0, 0)
            b = a - f(1, 1)
            assert j == 2 and b > 0 and f == a - b * signed5.x**2 * signed5.y
            relative = (
                b
                * max(
                    (1 + signed5.radius) ** 4 - 1,
                    signed5.circle**4 * (1 + signed5.radius) ** 2,
                )
                / (a - b)
            )
            assert relative < Q(3, 10)
            lo.append(Q(7, 10) * (a - b))
            hi.append(Q(13, 10) * a)
        else:
            assert signed5.rate(f) < Q(3, 10)
            lo.append(Q(7, 10) * f(0, 0))
            hi.append(Q(13, 10) * f(1, 1))
    assert min(lo) > 0 and lo[1] > 1 and hi[0] < 120**2
    assert hi[0] * hi[1] < quotient**2 * lo[2] ** 2
    assert max(hi[3], hi[4]) ** 2 < quotient**2 * lo[0] * lo[1]
    assert 1 - 2 * Q(3, 10) ** 2 - quotient * signed5.radius > Q(1, 16)
    grid = [f for f, *_ in ps[:5]]
    out = []
    bounds = [Q(0) for _ in keys]
    for i in range(4):
        den = [max(v[i][0][j] for v in rows.values()) for j in range(8)]
        denT = sum(d * t for d, (_, t, v) in zip(den, ps))
        denV = sum(d * v for d, (_, t, v) in zip(den, ps))
        data = {}
        for key, col in rows.items():
            d, num = col[i]
            n = num * prod(p ** (u - v) for u, v, p in zip(den, d, signed5.pens))
            f, T, V = signed5.compact(n, e)
            a = 2 * (denT - T) - 5 + (2 if not i else -1)
            b = 2 * (denV - V) - 3 + (1 if not i else -1)
            data[key] = f, a, b
        r = min(v[1] for v in data.values())
        q = min(v[2] for v in data.values())
        assert q >= 0
        padded = {
            k: f * signed5.x ** ((a - r) // 2) * signed5.y ** ((b - q) // 2)
            for k, (f, a, b) in data.items()
        }
        coeff = 4 * signed5.scale_u * signed5.scale_v * (1 + signed5.radius) ** q
        coeff *= signed5.circle**r if r < 0 else (1 + signed5.radius) ** r
        coeff *= (120 * 9 if i else 1) / prod(l**d for l, d in zip(lo, den))
        for j, key in enumerate(keys):
            bounds[j] += coeff * signed5.norm(padded[key])
        out.append([den, r, q])
        grid.append(padded)
    assert max(bounds) < bound
    return grid, out, [str(v.ceil()) for v in bounds]


def integrate(grid, params, pts, keys):
    from flint import arb_poly

    polynomials = [signed5.horner(f) for f in grid[:5]] + [
        signed5.horner(z[j]) for j in keys for z in grid[5:]
    ]
    pi2 = arb.pi() / 2
    results = [arb(0) for _ in keys]
    for r, w in pts:
        r2 = r * r
        scale = [w * r**i for den, i, k in params]
        tmp = [arb_poly([f(r2) for f in col]) for col in polynomials]
        for q, dq in pts:
            q2 = q * q
            A, C, B, E, F, *u = [f(q2) for f in tmp]
            ac = A.sqrt()
            cc = C.sqrt()
            L = ac * cc
            pencils = [A, C, B, E, F, E + F, B + r2 * F, B + r2 * E]
            bases = [
                1 / cc,
                ac * (pi2 - (r * L / B).atan()),
                ac * (r * E / L).atan(),
                ac * (r * F / L).atan(),
            ]
            s = [
                z * t * q**k / prod(v**exp for v, exp in zip(pencils, den) if exp)
                for z, t, (den, i, k) in zip(scale, bases, params)
            ]
            for j in range(len(keys)):
                results[j] += dq * sum(z * v for z, v in zip(s, u[4 * j : 4 * j + 4]))
    return [v * 4 * signed5.scale_u * signed5.scale_v for v in results]


ten = [-Q(32, 3), -Q(17, 12)]
keys = [(0, 1), (1, 1), (0, 5), (1, 5), (0, 10)]
bound = 10**40
parts = 12
order = 92


def main(path, folder):
    rows = placements(path)
    assert [(j, w[:2]) for j, e, w, *_ in rows if e == 9] == [(93, ten)]
    rep = rows[0][3][1]
    tree = [rep[j] for j in (0, 1, 2, 7, 10, 4, 9)]
    assert nx.is_tree(nx.Graph(tree)) and len(nx.Graph(tree)) == 8
    digests, raw = load_data(path, rows, folder)
    sums = {}
    receipt = {}
    for key, val in raw.items():
        i, d = key
        k = f"{i}-{d}"
        checkpoint = folder / f"full5-{k}.json"
        base = reductions(val)
        packed = pack(base)
        checkpoint.write_text(json.dumps(packed))
        receipt[k] = dict(
            digest=sha256(json.dumps(packed).encode()).hexdigest(),
            monomials=[len(n) for s, n in base],
        )
        sums[key] = base
    a = 1 / (2 * parts * signed5.radius)
    error = 8 * bound * a ** (2 * order) / (1 - a)
    assert error < Q(1, 10**43)
    ctx.prec = 384
    pts = signed5.nodes(parts, order)
    assert all(w > 0 for _, w in pts)
    sectors = []
    proof = []
    for e in (0, 1):
        grid, params, mag = compact_system(sums, e, keys, bound)
        proof.append(dict(powers=params, upper_bounds=mag))
        vals = integrate(grid, params, pts, keys)
        sectors.append([v + arb(0, arb(error / 2)) for v in vals])
    moments = [sum(row) * arb.pi() for row in zip(*sectors)]
    estimates = [
        moments[j]
        + arb(5).sqrt() * moments[2 + j]
        + ten[j] * arb(10).sqrt() * moments[4]
        for j in (0, 1)
    ]
    cross = ten[1] * moments[2] - ten[0] * moments[3]
    assert not cross.contains(0) and not moments[4].contains(0)
    prior = json.loads((here / "signed5.json").read_text())["with_pi"]
    assert prior[1] < 0
    return dict(
        tree=tree,
        streams=digests,
        denominator=size()[0],
        height=size()[1],
        weights=[[j, e, *map(str, w)] for j, e, w, *_ in rows],
        moments=receipt,
        proof=proof,
        parts=parts,
        order=order,
        error=str(error),
        scale=10**40,
        sectors=[[signed5.enclosure(v) for v in pair] for pair in sectors],
        moment_keys=[f"{i}-{d}" for i, d in keys],
        branch_values=[signed5.enclosure(v) for v in moments],
        cross=signed5.enclosure(cross),
        with_pi=[signed5.enclosure(v) for v in estimates] + [prior],
    )


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("path")
    parser.add_argument("--cache", type=Path)
    parser.add_argument("--prime", type=int, choices=lift.PRIMES)
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        folder = args.cache or Path(tmp)
        folder.mkdir(parents=True, exist_ok=True)
        if args.prime:
            print(
                stream(
                    placements(args.path),
                    args.prime,
                    folder / f"full5-{args.prime}",
                )
            )
        else:
            print(json.dumps(main(args.path, folder), indent=2))
