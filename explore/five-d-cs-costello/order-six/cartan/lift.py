"""Characteristic-zero reconstruction of the two marked-core angle coefficients."""

from argparse import ArgumentParser
from tempfile import TemporaryDirectory
from pathlib import Path
from functools import cache
from hashlib import sha256
from itertools import product
from math import comb, lcm, prod
from unittest.mock import patch
import json
from flint import fmpq as Q, fmpq_mat, fmpq_poly, nmod_poly, nmod_mat, fmpz
import periods5 as p5
from tripod import odd

PRIMES = [1000001633, 1000004539, 1000005103, 1000006349, 1000008343, 1000010773]


def moment(k, flag):
    if not flag:
        return Q(1, k + 1)
    return (
        Q(2, 2 * k + 3)
        + Q(2, 3) * prod(Q(2 * i, 2 * i + 3) for i in range(1, k + 1))
        - Q(1, k + 1)
    )


@cache
def nodes(p, flag):
    coefficients = [
        [Q(1, 70), Q(-2, 7), Q(9, 7), Q(-2), Q(1)],
        [Q(823, 43098), Q(-2634, 8489), Q(11123, 8489), Q(-2), Q(1)],
    ]
    roots = sorted(
        int(r)
        for r, n in nmod_poly([p5.field(q) for q in coefficients[flag]], p).roots()
        if n == 1
    )
    assert len(roots) == 4
    M = nmod_mat([[pow(x, i, p) for x in roots] for i in range(8)], p)
    R = nmod_mat([[p5.field(moment(k, flag))] for k in range(8)], p)
    w = nmod_mat(M.tolist()[:4], p).solve(nmod_mat(R.tolist()[:4], p))
    assert M * w == R
    return list(zip(roots, map(int, w.entries())))


def stream(path, p, target):
    with patch.object(p5, "pmod", p), patch.object(
        p5, "rule", lambda flag: nodes(p, flag)
    ):
        pencils, cols, h = p5.evaluate(path, target)
    assert sha256(target.read_bytes()).hexdigest() == h
    return h


def modulus_data(pencils):
    # Uniform denominators for the three independent position moments.
    base = lcm(*(int(moment(k, 0).q) for k in range(8)))
    special = lcm(*(int(moment(k, 1).q) for k in range(8)))
    denominator = 32 * base**2 * special
    settings = list(p5.data(pencils))
    Umax = max(s[0] for s in settings)
    # Positive coefficients and monotonicity put Umax at t_i=x=y=7 if needed.
    # Compute the true unmodded bound by setting all five to seven.
    A, C, *B = [u + 7 * (v + w) + 49 * z for u, v, w, z in pencils]
    boundU = C + 14 * sum(B) + 147 * A
    assert Umax <= boundU < min(PRIMES)
    bound = denominator * boundU**5 * 1152 * 3 * 4 * 3 * 16**3 // (16 * 16)
    assert prod(PRIMES) > 2 * bound
    return denominator, bound, boundU


def crt(cols, denominator, bound):
    mod = prod(PRIMES)
    basis = [(mod // p) * pow(mod // p, -1, p) for p in PRIMES]
    out = []
    for entries in zip(*cols, strict=True):
        t = sum(a * b for a, b in zip(entries, basis)) * denominator % mod
        if 2 * t > mod:
            t -= mod
        assert abs(t) <= bound
        out.append(Q(t, denominator))
    return out


def exact_grid(vals):
    grid = p5.GRID
    M = fmpq_mat(
        [[prod((1 + i) ** j for i, j in zip(m, k)) for k in grid] for m in grid]
    )
    N = fmpq_mat([[i**j for j in range(7)] for i in range(1, 8)])
    inv = N.inv()
    samples = M.solve(fmpq_mat(49, 259, vals).transpose()).tolist()
    return [
        [fmpq_poly(row) for row in (inv * fmpq_mat(7, 7, v) * inv.transpose()).tolist()]
        for v in samples
    ]


@cache
def beta(k):
    u = 6 - k[1]
    v = 6 - k[2]
    return (
        4
        * odd(2 * u - 1)
        * odd(2 * v - 1)
        * odd(11 - 2 * u - 2 * v)
        / ((12 - sum(k)) * odd(13))
    )


def conv(f, g):
    h = [fmpq_poly() for n in range(min(12, len(f) + len(g) - 1))]
    for i, v in enumerate(f):
        for j, w in enumerate(g):
            if i + j < len(h):
                h[i + j] += v * w
    return h


def exact_function(poly, pencils, shifts):
    y = fmpq_poly([0, 1])
    a, b, c = shifts
    V = pencils[0][2]
    W = (y + a) * (y + b)
    lam = y + c
    x0 = -fmpq_poly(pencils[2][:2]) / V

    def at(row):
        u, v, w, z = row
        return [(lam * (u + y * v) + x0 * (w + z * y)) / V, (w + z * y) / V]

    def powers(f):
        table = [[fmpq_poly([1])]]
        for n in range(6):
            table.append(conv(table[-1], f))
        return table

    B2, B3 = [powers(at(row)) for row in pencils[3:]]
    factors = {(r, s): conv(B2[r], B3[s]) for r, s in product(range(7), repeat=2)}
    basis = [
        [comb(n, j) * x0 ** (n - j) * lam ** (6 - n) for j in range(n + 1)]
        for n in range(7)
    ]
    out = fmpq_poly()
    for m, f in zip(p5.GRID, poly, strict=True):
        n = sum(m)
        shifted = [sum(f[i] * basis[i][j] for i in range(j, 7)) for j in range(7)]
        if not any(shifted):
            continue
        power = [Q(1)]
        for i in range(1, 12):
            power.append(power[-1] * Q(11 - 2 * n - 2 * i, 2 * i))
        for r, s in product(range(m[1] + 1), range(m[2] + 1)):
            d = 11 - n + r + s
            coeff = (
                comb(m[1], r)
                * comb(m[2], s)
                * sum(
                    (-1) ** (r + s + m[0] - j)
                    * comb(m[0], j)
                    * beta((j, m[1] - r, m[2] - s))
                    for j in range(m[0] + 1)
                )
            )
            if not coeff:
                continue
            b = conv(shifted, factors[r, s])
            val = sum(
                t * power[d - i] * W ** (22 - n - d + i)
                for i, t in enumerate(b[: d + 1])
            )
            out += val * coeff * lam ** (11 + n - r - s)
    assert out.degree() <= 67
    return out


def exact_rows(shifts, functions):
    y = fmpq_poly([0, 1])
    L = [y + s for s in shifts]
    orders = [17, 17, 22]
    D = prod(u**m for u, m in zip(L, orders))
    P = prod(L)
    basis = []
    for u, n in zip(L, orders):
        for j in range(1, n + 1):
            basis.append((D // (u**j)) * (P.derivative() / 2 - j * (P // u)))
    for j in range(10):
        g = y**j
        basis.append(D * (P * g.derivative() + P.derivative() * g / 2))
    basis.extend([D, D // L[0]])

    def matrix(x):
        return fmpq_mat([[v[i] for v in x] for i in range(68)])

    M, b = matrix(basis), matrix(functions)
    res = M.solve(b)
    assert M * res == b
    return [[res[i, j] for i in (66, 67)] for j in range(len(functions))]


def lifted(path, temp):
    here = Path(__file__).resolve().parent
    control = json.loads((here / "periods5.json").read_bytes())
    p = control["pencils"]
    shifts = p5.params(p)
    den, b, maximum = modulus_data(p)
    expected = json.loads((here / "lift.json").read_bytes())["streams"]
    networks = list(p5.rows(path))
    assert [r["terms"][0]["j"] for r, *_ in networks] == [97, 106]
    assert p5.pencils(networks[0][1]) == p
    for r, rep, h, edge, _, br in networks:
        pairs, *_ = p5.combos(r, rep, h)
        assert sum(abs(v) for v, _, _ in pairs) <= 1152
        coeff = Q(br, 16 * r["terms"][0]["signed_denominator"])
        assert 32 % int(coeff.q) == 0 and abs(coeff) <= Q(3, 16)
        assert p5.T0[edge] in (9, 16) and p5.T0[-1] == 16
    streams = []
    digests = {}
    for prime in PRIMES:
        target = temp / ("lift-" + str(prime))
        assert fmpz(prime).is_prime()
        if not target.exists():
            stream(path, prime, target)
        raw = target.read_bytes()
        digests[prime] = sha256(raw).hexdigest()
        assert digests[prime] == expected[str(prime)]
        streams.append([tuple(map(int, line.split())) for line in raw.splitlines()])
    assert digests[PRIMES[0]] == control["stream"]
    vals = [crt([[t[i] for t in s] for s in streams], den, b) for i in (0, 1)]
    functions = [exact_function(exact_grid(row), p, shifts) for row in vals]
    functions.append(sum(functions))
    rows = exact_rows(shifts, functions)
    assert [[p5.field(q) for q in row] for row in rows] == control["coefficients"]
    assert [z.degree() for z in functions] == control["degrees"]
    cert = json.loads((here / "positive.json").read_bytes())
    intervals = cert["enclosures"]
    lo = (
        sum(min(x * i for i in box) for x, box in zip(rows[-1], intervals))
        / cert["denominator"]
    )
    hi = (
        sum(max(x * i for i in box) for x, box in zip(rows[-1], intervals))
        / cert["denominator"]
    )
    assert all(v < 0 and u + v / shifts[0] > 0 for u, v in rows)
    lower = 16117171190016588647695700754212
    assert lower < 10**21 * lo < 10**21 * hi < lower + 1
    return dict(
        streams=digests,
        U=maximum,
        denominator=den,
        bound=b,
        coefficients=[[str(q) for q in row] for row in rows],
        enclosure=list(map(str, (lo, hi))),
    )


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("path")
    parser.add_argument("--cache", type=Path)
    args = parser.parse_args()
    with TemporaryDirectory() as work:
        temp = args.cache or Path(work)
        temp.mkdir(parents=True, exist_ok=True)
        print(json.dumps(lifted(args.path, temp), indent=2))
