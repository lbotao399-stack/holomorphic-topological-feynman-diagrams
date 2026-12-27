"""Once-marked four-loop soft integral. Both pairs on their original core edges."""

import sys
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import islice, pairwise, permutations, product
from math import lcm, prod
from pathlib import Path
from tempfile import TemporaryDirectory

from flint import fmpq, fmpz_mpoly_ctx

sys.path.insert(0, str(Path(__file__).resolve().parent))
import angular
import soft_double as sd
import soft_pairs as sp
from soft_core import Soft, exact, graphs, multiply, period, sign
from soft_prism import triangle


def hard(paired, u):
    """Coefficients of P,R,T for hard squares, then for the six core squares."""
    if paired:
        A, Ft, B, C, D, E, U, a, b, c, d = sp.L.gens()
        x = a - b
    else:
        Ag, Dg, Bg, Ae, _, B, Ft, E, C, U, Le, Lf, b, c, d = sd.ring.gens()
        x = 1
    y = c - d
    h = [-y * B, -Ft + b * E - d * C, Ft - b * E + c * C - U]
    M = prod(h)
    H = sum(z * z for z in h)
    out = [0] * 6
    for q, r in sp.q0:
        chi = d * r + y * q
        if paired:
            S = -r * (A - b * D + u * U) - chi * B
            dz = [
                r * (A - b * D + (1 - u) * U - x * D) + chi * B,
                x * E * q,
                x * E * (r - q),
            ]
        else:
            S = -r * (Ag - b * Dg) - chi * Bg
            dz = [
                r * (2 * Ae + Le) + 2 * chi * B,
                -q * (Lf + 2 * b * E),
                (q - r) * (Lf + 2 * b * E),
            ]
        shift = (14 if paired else 28) * exact(2 * q - r, 3)
        dM = sum(t * prod(h[:i] + h[i + 1 :]) for i, t in enumerate(dz))
        dH = 2 * sum(z * t for z, t in zip(h, dz))
        base = r * S * y**7
        for j, term in enumerate((y * (dM + shift * M), x * r * M, x * chi * M)):
            out[j] += base * term * H
            out[j + 3] += base * term * y**2
        out[0] += base * y * M * dH
    return out


@cache
def moments(paired):
    """Three tail integrals. Leave b as the last fraction."""
    ring = sp.L if paired else sd.ring
    ctx = fmpz_mpoly_ctx.get(ring.names()[: 7 if paired else 12])
    rows = [defaultdict(F) for _ in range(6)]
    for u in range(2 if paired else 1):
        for row, poly in zip(rows, hard(paired, u)):
            for raw, v in poly.terms():
                *key, i, j, k = map(int, raw)
                coeff = F(int(v), (k + 1) * (j + k + 2))
                if paired:
                    power = key.pop() + 1
                    coeff /= power
                    if not u:
                        row[tuple(key), i] += coeff
                        coeff = -coeff
                    i += power
                row[tuple(key), i] += coeff
    den = lcm(*(v.denominator for row in rows for v in row.values()))
    result = []
    for row in rows:
        by = defaultdict(dict)
        for (key, i), v in row.items():
            if v:
                by[i][key] = int(v * den)
        result.append([ctx.from_dict(by[j]) for j in range(max(by) + 1)])
    return result, den


def geometry(i, T, b, g=None, pred=None, twice_a=1):
    if g is None:
        U, _, _, roots, Z, V = sp.align(i, T, b)
        Ae, Af, Be, Bf, De, Df = V
        # Restore the two intercepts before using the polynomial tail formulas.
        return roots, Z, (Ae + b * De, Af + b * Df, Be, Bf, De, Df, U)
    if pred is None:
        pred = sd.core(i, T, b)
    (G, s, H, J, t), Z, V = pred(g, twice_a)
    assert not s and not t
    return (G, H, J), Z, V


def prepare(i, g=None, pred=None):
    """Separate the b and T_f powers and the seven remaining length variables."""
    paired = g is None
    _e, f, *_, order = (sp if paired else sd).edges(i)
    T = sp.ctx.gens()
    (P, R, J), Z, V = geometry(i, T[:9], T[9], g, pred)
    for y, x, z in Z:
        P, R, J = P * y, R * y + P * x, J * y + P * z
    squares = [
        sum(y * y for y, x, z in Z),
        2 * sum(y * x for y, x, z in Z),
        2 * sum(y * z for y, x, z in Z),
    ]
    # The first four length factors are common to all soft positions.
    if paired:
        shared = V[1], V[3], V[5], V[6] - V[3]
        V = (*V[:6], shared[3])
        uid = 6
    else:
        shared = V[6], V[8], V[7], V[9] - V[8]
        # Ae occurs only in 2 Ae + Le.
        V = (*V[:3], sp.ctx.constant(0), *V[4:9], shared[3], 2 * V[3] + V[10], V[11])
        uid = 9
    coords = [
        sp.CTX.gens()[order.index(j)] if j in order else sp.CTX.constant(1)
        for j in range(10)
    ]
    factors = []

    def reduce(p):
        assert p.degrees()[f] <= 0 and p.degrees()[9] <= 0
        return p.compose(*coords)

    def split(p):
        out = []
        for k, term in enumerate(sp.split(p, f)):
            if term:
                v = reduce(term)
                if v not in factors:
                    factors.append(v)
                out.append((k, factors.index(v)))
        return out

    pref = list(map(split, shared))
    assert pref == [[(0, 0)], [(1, 1)], [(0, 2)], [(0, 3)]]
    letters = list(map(split, V))
    letters[uid] += pref[1]
    blocks = [[split(v) for v in sp.split(h, 9)] for h in squares]
    core = []
    groups = []
    for n, row in enumerate((P, R, J)):
        for j, v in enumerate(sp.split(row, f)):
            if v:
                assert j == 8 or (n == 1 and j == 7)
                items = list(map(reduce, sp.split(v, 9)))
                groups.append((j, n, len(core), len(items)))
                core.extend(items)
    weights, den = moments(paired)
    scale = lcm(*range(1, 16))
    records = defaultdict(lambda: [0] * len(core))
    for j, n, start, size in groups:
        rows = [(n, [[(0, None)]]), (3 + n, blocks[0])]
        if n == 0:
            rows += [(4, blocks[1]), (5, blocks[2])]
        for row, series in rows:
            for b, polynomial in enumerate(weights[row]):
                for key, w in polynomial.terms():
                    choices = [
                        letters[idx] for idx, v in enumerate(key) for _ in range(int(v))
                    ]
                    for power, block in enumerate(series):
                        for word in product(*choices, block):
                            slot = j + sum(h for h, t in word)
                            code = tuple(
                                sorted(
                                    (t for h, t in word if t is not None),
                                    key=lambda a: (a >= 4, len(factors[a]), a),
                                )
                            )
                            vec = records[slot, code]
                            for m in range(size):
                                vec[start + m] += int(w) * exact(
                                    scale, 1 + m + b + power
                                )
    return factors, core, records, den * scale


def plan(i, paired):
    """Accumulate placements with their orbit weights before scalar integration."""
    factors = []
    tree = defaultdict(dict)
    T = sp.ctx.gens()
    pred = None if paired else sd.core(i, T[:9], T[9])
    for g, reps in [(None, 1)] if paired else sd.gs[i].items():
        v, p, r, d = prepare(i, g, pred)
        if not paired:
            order = sd.edges(i)[-1]
            p = [h * reps * sp.CTX.gens()[order.index(g)] for h in p]
        if not factors:
            factors = v[:4]
        assert factors[:4] == v[:4]
        for (slot, key), weights in r.items():
            if not any(weights):
                continue
            node = tree[slot]
            for j in key:
                node = node.setdefault(j if j < 4 else j + len(factors) - 4, {})
            node.setdefault(None, []).extend(
                (c, a) for c, a in zip(weights, p) if c and a
            )
        factors.extend(v[4:])
    assert set(tree) == set(range(8, 15))
    assert d == (1038874636800 if paired else 519437318400)
    return factors, tree, d


def evaluate(factors, tree):
    out = sp.CTX.constant(0)
    for i, branch in tree.items():
        if i is None:
            for c, t in branch:
                out.iadd(c * t)
        else:
            term = evaluate(factors, branch)
            if term:
                out.iadd(term * factors[i])
            del term
    return out


def direct_sum(obj, slot):
    """Use the original thirteen-edge formula and cube one factor at a time."""
    lhs = 0
    for perm in permutations(range(4)):
        if perm[slot]:
            continue
        vals = []
        for t in (0, 1, -1, 2, -2):
            p = [(-2 * t, -t), (1, 0), (0, 1), (2 * t - 1, t - 1)]
            vals.append(obj.factors(obj.flow([p[j] for j in perm])))
        (b0, z0), (b1, z1), (bm, _), (b2, _), (bn, _) = vals
        assert b0 == z0[6 + slot] == 0
        pol = [
            0,
            exact(8 * (b1 - bm) - b2 + bn, 12),
            exact(16 * (b1 + bm) - b2 - bn, 24),
            0,
        ]
        for x, y in zip(z0, z1):
            pol = multiply(pol, [x, y - x], 3)
        for x, y in zip(z0, z1):
            term = multiply(pol, [x, y - x], 3)
            lhs += sign(perm) * multiply(term, [x, y - x], 3)[3]
    return lhs


def fixed(i, g, T, a, b, c, d, u=0):
    """Full fraction polynomial at fixed lengths with the product rule on nine areas."""
    paired = g is None
    (G, H, J), Z, V = geometry(
        i, T, b, g, twice_a=1 if g is not None and a == F(1, 2) else 2 * a
    )
    if paired:
        A, Ft, B, C, D, E, U = V
        x = a - b
        Ag = A - b * D + u * U
        Bg = B
    else:
        Ag, Dg, Bg, Ae, _, B, Ft, E, C, U, Le, Lf = V
        Ag -= b * Dg
        x = 1
    y = c - d
    total = 0
    for q, r in sp.q0:
        chi = d * r + y * q
        h = [-y * B, -Ft + b * E - d * C, Ft - b * E + c * C - U]
        if paired:
            dh = [r * (A - a * D + (1 - u) * U) + chi * B, x * E * q, x * E * (r - q)]
        else:
            dh = [
                r * (2 * Ae + Le) + 2 * chi * B,
                -q * (Lf + 2 * b * E),
                (q - r) * (Lf + 2 * b * E),
            ]
        p = y * y * G
        dp = x * y * (r * H + chi * J)
        sq = dsq = 0
        for w, dw in list(zip(h, dh)) + [
            (y * v, x * (r * e + chi * f)) for v, e, f in Z
        ]:
            p, dp = p * w, dp * w + p * dw
            sq += w * w
            dsq += 2 * w * dw
        shift = (14 if paired else 28) * exact(2 * q - r, 3)
        total += r * (-r * Ag - chi * Bg) * ((dp + shift * p) * sq + p * dsq)
    return total


def direct(i, g=None):
    paired = g is None
    e, f, *_ = (sp if paired else sd).edges(i)
    T = list(map(F, [2, 3, 5, 7, 11, 13, 17, 19, 23]))
    T[e], T[f] = F(7), F(9)
    if not paired:
        T[g] = F(14)
    c, d = F(7, 9), F(2, 9)
    for a, b in (
        [(F(5, 7), F(2, 7)), (F(2, 7), F(5, 7))] if paired else [(F(3, 7), F(2, 7))]
    ):
        u = int(paired and a < b)
        t = []
        for j, m in enumerate(T):
            tail = (
                {e: [max(a, b), min(a, b)], f: [c, d]}
                if paired
                else {e: [b], f: [c, d], g: [a]}
            )
            row = [1] + tail.get(j, []) + [0]
            t.extend(
                exact((x - y).numerator * m.numerator, (x - y).denominator)
                for x, y in pairwise(row)
            )
        rhs = fixed(i, g, T, a, b, c, d, u)
        if paired:
            assert direct_sum(Soft(i, t), u) == 2 * rhs
        else:
            with sd.temp(i, g, t) as obj:
                assert direct_sum(obj, 0) == -rhs


def reference(i, g, T):
    paired = g is None
    ctx = fmpz_mpoly_ctx.get([f"x{i}" for i in range(8)] + list("abcd"))
    a, b, c, d = ctx.gens()[-4:]
    times = list(map(ctx.constant, T))
    val = F()
    for u in range(2 if paired else 1):
        z = fixed(i, g, times, a if paired else F(1, 2), b, c, d, u)
        for key, w in z.terms():
            h, j, k, l = map(int, key[-4:])
            part = sp.moment(h, j, u) if paired else F(1, j + 1)
            assert paired or h == 0
            val += int(w) * part / ((l + 1) * (k + l + 2))
    return val


def scalar(i, paired):
    k33 = i == 42 if paired else i >= 29
    e, f, *_, order = (sp if paired else sd).edges(i)
    alpha = (17, 6, 7, 7, 6, 5, 7, 7, 8) if k33 else (6, 17, 9, 7, 6, 11, 3, 3, 8)
    one = sp.CTX.from_dict({tuple(alpha[j] - 1 for j in order): 1})
    off = [1] * 9
    off[f] = alpha[f]
    with angular.Collector(k33, total=70) as obj:
        assert obj.add(one, order, off, e) == 1
        result = obj.integral()
    sample = period(42 if k33 else 32, alpha, F(35, 2))
    assert result == tuple(fmpq(v.numerator, v.denominator) for v in sample)
    print("scalar control", i, *alpha, flush=True)


def report(label, values):
    def atan(n, m):
        return sum(F((-1) ** j, (2 * j + 1) * n ** (2 * j + 1)) for j in range(m))

    lo = 16 * atan(5, 32) - 4 * atan(239, 11)
    hi = 16 * atan(5, 33) - 4 * atan(239, 12)
    a, b = (F(str(v)) for v in values)
    small, large = sorted((a + b * lo**2, a + b * hi**2))
    assert small * large > 0 or a == b == 0
    print(label, a, b, "sign", 1 if small > 0 else -1 if large < 0 else 0, flush=True)


def run(i, paired, divisor, readback=None):
    e, f, *_, order = (sp if paired else sd).edges(i)
    T = [2, 3, 5, 7, 11, 13, 17, 19, 23]
    T[e] = 1
    target = (
        reference(i, None, T)
        if paired
        else sum(n * T[g] * reference(i, g, T) for g, n in sd.gs[i].items())
    )
    angular.row.cache_clear()
    sp.star.cache_clear()
    sp.ot.star.cache_clear()
    triangle.cache_clear()
    factors, tree, den = plan(i, paired)
    count = check = 0
    with TemporaryDirectory() as directory:
        path = Path(directory) / "powers.bin"
        with path.open("wb") as stream:
            for slot in sorted(tree):
                z = evaluate(factors, tree.pop(slot))
                assert z and z.total_degree() + slot <= (57 if paired else 58)
                if readback is None:
                    check += int(z(*(T[k] for k in order))) * T[f] ** slot
                count += len(z)
                terms = iter(z.terms())
                while buf := b"".join(
                    bytes((slot, *key)) + int(w).to_bytes(16, "little", signed=True)
                    for key, w in islice(terms, 65536)
                ):
                    stream.write(buf)
                print("bin", i, slot, len(z), flush=True)
                del z, terms
        assert path.stat().st_size == 24 * count
        if readback is not None:
            check = readback(path, [T[f], *(T[k] for k in order)])
        assert F(check, den) == target
        off = [1] * 9
        off[f] = 3
        with angular.Collector(
            i == 42 if paired else i >= 29, batch_limit=4_000_000, total=70
        ) as obj:
            assert obj.add_file(path, [f, *order], off, e) == count
            values = obj.integral()
    flag = sp.shuffle[i] if paired else -sd.shuffle[i]
    factor = 1 if paired else 4
    result = tuple(v * flag / (den * factor * divisor) for v in values)
    report(f"row {i} aut {divisor} monomials {count}", result)
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    for i in sp.shuffle:
        sp.direct(i)
        direct(i)
        scalar(i, True)
    print("original and marked alternating controls", 2 * len(sp.shuffle), flush=True)
    rows = [run(i, True, graphs[i]["aut"]) for i in sp.shuffle]
    report("paired subtotal", tuple(map(sum, zip(*rows))))
