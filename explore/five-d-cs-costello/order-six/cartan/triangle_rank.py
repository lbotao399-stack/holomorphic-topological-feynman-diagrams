"""Five-length rank on the marked triangular core using three separate exterior edges."""

from hashlib import sha256
from itertools import combinations, product
from math import prod
from pathlib import Path
from unittest.mock import patch
import json
import networkx as nx
from networkx.algorithms.isomorphism import GraphMatcher
from flint import fmpq as Q
import fold, full5, lift, periods5 as p5, signed5, soft

here = Path(__file__).resolve().parent
pick = (6, 8, 9)
order = [4, 3, 5, 0, 2, 6, 7, 11, 8, 9, 1, 10]
T0 = [1, 1, 1, 2, 3, 1, 1, 1, 1, 1, 1, 2]


def groups(path):
    raw = Path(path).read_bytes()
    assert (
        sha256(raw).hexdigest()
        == json.loads((here / "fold.json").read_text())["outputs_sha256"]
    )
    five = [r for line in raw.splitlines() if isinstance((r := json.loads(line)), dict)]
    reps, gr = fold.marked_groups(five)
    original = reps[3]
    integrated = [4, 3, 5, 11, 1]
    chosen = nx.Graph([original[j] for j in integrated])
    chosen.add_nodes_from(range(8))
    assert all(not nx.has_path(chosen, *original[j]) for j in pick)
    g = nx.Graph(original)
    syms = sorted(
        (
            tuple(original.index(tuple(sorted((w[a], w[b])))) for a, b in original),
            tuple(w[j] for j in range(8)),
        )
        for w in GraphMatcher(g, g).isomorphisms_iter()
    )
    assert [order[i] for i in (0, 1, 2, 7, 10)] == integrated
    rep = [original[j] for j in order]
    out = []
    for r, _, mapping, _, e, _ in gr[3]:
        perm, w = next((p, w) for p, w in syms if p[e] not in integrated)
        if perm[e] not in pick:
            continue
        h = {v: w[u] for v, u in mapping.items()}
        edge = order.index(perm[e])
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
    return rep, out


def table(rep, T):
    slots = (0, 1, 2, 7, 10)
    coeff = [0] * 32
    for cut in combinations(range(12), 5):
        g = nx.Graph([edge for i, edge in enumerate(rep) if i not in cut])
        if nx.is_tree(g):
            coeff[sum(1 << j for j, e in enumerate(slots) if e in cut)] += prod(
                T[e] for e in cut if e not in slots
            )
    out = []
    for v in (0, 16, 8, 24):
        c, d1, d2, a, d3, a1, a2, z = coeff[v : v + 8]
        assert a == a1 == a2 and not z and (d1 + d2 + d3) % 2 == 0
        half = (d1 + d2 + d3) // 2
        out.append((a, c, half - d1, half - d2, half - d3))
    return [list(row) for row in zip(*out)]


primes = lift.PRIMES[:5]


def sample(path, folder, subprimes=primes):
    rep, rows = groups(path)
    P = table(rep, T0)
    assert len(rows) == 22 and all(any(w) for j, e, w, *_ in rows)
    for p in subprimes:
        target = folder / f"tri5-{p}"
        if not target.exists():
            with patch.object(p5, "T0", T0):
                full5.stream(rows, p, target, P, all_rows=True)
    return rows, P


u, v = Q(2), Q(10, 9)


def compact(Z, e):
    X, Y = signed5.x, signed5.y
    data = [
        (int(i), int(j), c * u ** int(i) * v ** int(j))
        for (i, j), c in Z.to_dict().items()
    ]
    if e == 0:
        h = -min(i for i, j, c in data)
        l = max(j for i, j, c in data)
        g = sum(c * X ** (h + i) * Y ** (l - j) * (1 - Y) ** j for i, j, c in data)
    else:
        h = max(i + j for i, j, c in data)
        l = max(i if e == 1 else j for i, j, c in data)
        t = X if e == 1 else X * Y
        g = sum(
            c * X ** (h - i - j) * Y ** (l - (i if e == 1 else j)) * (1 - t) ** j
            for i, j, c in data
        )
    return g, h, l


def pencils(P):
    X, Y = signed5.x, signed5.y
    ps = [a + b * Y + c * X + d * X * Y for a, b, c, d in P]
    return ps + [sum(ps[2:]) - z for z in ps[2:]]


def geometry(P, e):
    ps = [compact(z, e) for z in pencils(P)]
    assert all(min(f.to_dict().values()) >= 0 for f, *_ in ps)
    lo = [Q(7, 10) * f(0, 0) for f, *_ in ps]
    hi = [Q(13, 10) * f(1, 1) for f, *_ in ps]
    assert min(lo) > 0 and lo[1] > 1 and hi[0] < 16**2
    for j in (2, 3, 4):
        a, b = [ps[0][i] + ps[1][i] - 2 * ps[j][i] for i in (1, 2)]
        assert abs(a) == 1 and b * (1 if a > 0 else -1) in (0, 2)
        if a < 0:
            assert hi[0] * hi[1] < 36 * lo[j] ** 2
        else:
            assert hi[j] ** 2 < 36 * lo[0] * lo[1]
    # Extra disk around the second zero coordinate when r varies.
    rates = [signed5.rate(f) for f, *_ in ps]
    h = Q(1, 64)
    for f, *_ in ps:
        for j in range(64):
            a = (j + 1) * h
            rates.append(
                (f((a + signed5.radius) ** 2, signed5.circle**2) - f(a**2, 0))
                / f((j * h) ** 2, 0)
            )
    assert max(rates) < Q(3, 10)
    return ps, lo, max(rates)


def prepare(path, folder):
    rows, P = sample(path, folder)
    A, C, *B = [sum(a * b for a, b in zip(q, [1, 7, 7, 49])) for q in P]
    U = C + 14 * sum(B) + 147 * A
    den = full5.size()[0]
    height = (
        den * U**5 * 7**3 * 3 * max(sum(abs(z) for z, *_ in d[0]) for *_, d in rows)
    )
    assert 2 * height < prod(primes)
    data = []
    digests = []
    for p in primes:
        raw = (folder / f"tri5-{p}").read_bytes()
        data.append([tuple(map(int, line.split())) for line in raw.splitlines()])
        digests.append(sha256(raw).hexdigest())
        assert len(data[-1]) == 12691 and all(len(line) == 22 for line in data[-1])
    with patch.object(lift, "PRIMES", primes):
        values = [
            lift.crt([[z[i] for z in col] for col in data], den, height)
            for i in range(len(rows))
        ]
    keys = list(product(pick, range(3)))
    weights = [[j, order[e], *map(str, w)] for j, e, w, *_ in rows]
    assert all(T0[e] == 1 for j, e, *_ in rows)
    info = dict(
        order=order,
        lengths=T0,
        pencils=P,
        U=U,
        denominator=den,
        height=height,
        primes=primes,
        digests=digests,
        weights=weights,
        keys=keys,
    )
    sums = {}
    info["moments"] = []
    with patch.multiple(signed5, pencils=P, pens=pencils(P)):
        for s, i in keys:
            vals = [
                sum(
                    z * wt[i]
                    for z, (j, e, wt, *_) in zip(column, rows)
                    if order[e] == s
                )
                for column in zip(*values)
            ]
            assert any(vals)
            result = full5.reductions(vals)
            raw = json.dumps(full5.pack(result))
            (folder / f"tri5-{s}-{i}.json").write_text(raw)
            sums[s, i] = result
            info["moments"].append(
                dict(
                    sha256=sha256(raw.encode()).hexdigest(),
                    terms=[len(p) for d, p in result],
                )
            )
    return info, sums


def padded(P, sums, e):
    ps, lo, rate = geometry(P, e)
    assert 1 - 2 * Q(3, 10) ** 2 - 6 * signed5.radius > Q(1, 16)
    assert Q(106**2) < Q(9, 4) ** 2 * lo[0] * lo[1]
    assert ((1 + signed5.radius) ** 2 - 1) * Q(9, 4) < Q(3, 4)
    assert signed5.circle * (1 + signed5.radius) ** 2 * Q(9, 4) < Q(3, 4)
    assert signed5.circle**2 * (1 + signed5.radius) * Q(9, 4) < Q(3, 4)
    grid = [z for z, *_ in ps[:5]]
    powers = []
    bounds = {key: Q(0) for key in sums}
    for i in range(4):
        den = [max(v[i][0][j] for v in sums.values()) for j in range(8)]
        dz = [sum(d * f[j] for d, f in zip(den, ps)) for j in (1, 2)]
        data = {}
        for key, col in sums.items():
            d, num = col[i]
            n = num * prod(p ** (a - b) for a, b, p in zip(den, d, pencils(P)))
            f, h, l = compact(n, e)
            a = (
                2 * (dz[0] - h)
                + (1 if e == 0 else -5)
                + (ps[1][1] if i == 0 else -ps[0][1])
            )
            b = 2 * (dz[1] - l) - 3 + (ps[1][2] if i == 0 else -ps[0][2])
            data[key] = f, a, b
        r = min(a for f, a, b in data.values())
        q = min(b for f, a, b in data.values())
        padded = {
            k: f * signed5.x ** ((a - r) // 2) * signed5.y ** ((b - q) // 2)
            for k, (f, a, b) in data.items()
        }
        coeff = 4 * u * v * (signed5.circle**q if q < 0 else (1 + signed5.radius) ** q)
        coeff *= signed5.circle**r if r < 0 else (1 + signed5.radius) ** r
        coeff *= (16 * 9 if i else 1) / prod(l**d for l, d in zip(lo, den))
        for key in sums:
            bounds[key] += coeff * signed5.norm(padded[key])
        powers.append([den, r, q])
        grid.append(padded)
    return grid, powers, max(bounds.values()), rate


def integrate(grid, params, pts, keys, e):
    from flint import arb, arb_poly

    polynomials = [signed5.horner(f) for f in grid[:5]] + [
        signed5.horner(z[j]) for j in keys for z in grid[5:]
    ]
    pi2 = arb.pi() / 2
    results = [arb(0) for _ in keys]
    for r, w in pts:
        r2 = r * r
        scale = [w * r**a for den, a, b in params]
        tmp = [arb_poly([f(r2) for f in col]) for col in polynomials]
        for q, dq in pts:
            q2 = q * q
            A, C, B, E, F, *nu = [f(q2) for f in tmp]
            ac = A.sqrt()
            cc = C.sqrt()
            L = ac * cc
            H = E if e == 1 else q2 * E
            if e == 0:
                ds = [F + r2 * H, F + r2 * B, B + H]
                a1 = (r * B / L).atan()
                a3 = pi2 - (r * L / F).atan()
            else:
                ds = [F + H, B + r2 * F, B + r2 * H]
                a1 = pi2 - (r * L / B).atan()
                a3 = (r * F / L).atan()
            ps = [A, C, B, E, F, *ds]
            bases = [1 / cc, ac * a1, ac * (r * H / L).atan(), ac * a3]
            ds = [
                z * t * q**b / prod(g**d for g, d in zip(ps, den) if d)
                for z, t, (den, a, b) in zip(scale, bases, params)
            ]
            for j in range(len(keys)):
                results[j] += dq * sum(z * v for z, v in zip(ds, nu[4 * j : 4 * j + 4]))
    return [z * 4 * u * v for z in results]


def enclosure(values):
    from flint import arb, arb_mat
    from branch5 import interval

    scale = 10**24
    M = arb_mat(3, 3, values)
    assert not M.det().contains(0)
    entries = [interval(z, scale) for z in values]
    # Check independence even after rounding every entry to adjacent integers.
    box = arb_mat(3, 3, [arb(Q(a + b, 2), Q(1, 2)) for a, b in entries])
    sign = 1 if M.det() > 0 else -1
    assert sign * box.det() > 0
    return dict(scale=scale, values=entries, determinant_sign=sign)


def spot(P, sums, e, grid, params):
    # Direct uncompactified evaluations at four nodes per sector.
    from flint import arb

    points = [Q(1, 2), Q(2, 3)]
    expected = [arb(0) for _ in sums]
    for r, q in product(points, repeat=2):
        if e == 0:
            x, y, jac = u * r**2, v * (q ** (-2) - 1), 4 * u * v * r / q**3
        else:
            s, t = (r * q, r) if e == 1 else (r, r * q)
            x, y, jac = u / s**2, v * (t ** (-2) - 1), 4 * u * v / (r**5 * q**3)
        p = [f(x, y) for f in pencils(P)]
        A, C = map(arb, p[:2])
        funcs = [1 / C.sqrt()] + [
            A.sqrt() * (arb(d) / (A * C).sqrt()).atan() for d in p[2:5]
        ]
        for j, col in enumerate(sums.values()):
            expected[j] += sum(
                f * (jac * num(x, y) / prod(d**a for d, a in zip(p, den)))
                for f, (den, num) in zip(funcs, col)
            )
    actual = integrate(grid, params, [(arb(t), arb(1)) for t in points], list(sums), e)
    assert all(a.overlaps(b) for a, b in zip(expected, actual))


def evaluate(info, sums):
    from flint import arb, ctx

    ctx.prec = 512
    P = info["pencils"]
    keys = list(sums)
    totals = [arb(0) for _ in keys]
    info["sectors"] = []
    R = Q(5, 4)
    assert (R - 1 / R) / 4 < signed5.radius
    for e in range(3):
        grid, pars, mag, rate = padded(P, sums, e)
        spot(P, sums, e, grid, pars)
        bound = int(mag.ceil())
        n = 1
        error = 8 * bound / (1 - 1 / R) / R**2
        while error >= Q(1, 10**33):
            n += 1
            error /= R**2
        pts = signed5.nodes(1, n)
        assert all(w > 0 for _, w in pts)
        vals = integrate(grid, pars, pts, keys, e)
        totals = [s + t + arb(0, arb(error)) for s, t in zip(totals, vals)]
        info["sectors"].append(
            dict(powers=pars, rate=str(rate), bound=bound, nodes=n, error=str(error))
        )
    info.update(enclosure([z * arb.pi() for z in totals]))
    return info


def main(path, folder):
    info, sums = prepare(path, folder)
    (folder / "tri5-base.json").write_text(json.dumps(info))
    return evaluate(info, sums)


if __name__ == "__main__":
    from argparse import ArgumentParser
    from tempfile import TemporaryDirectory

    p = ArgumentParser()
    p.add_argument("path")
    p.add_argument("--cache", type=Path)
    p.add_argument("--prime", type=int, choices=primes)
    args = p.parse_args()
    with TemporaryDirectory() as tmp:
        folder = args.cache or Path(tmp)
        folder.mkdir(parents=True, exist_ok=True)
        if args.prime:
            sample(args.path, folder, [args.prime])
        else:
            print(json.dumps(main(args.path, folder), indent=2))
