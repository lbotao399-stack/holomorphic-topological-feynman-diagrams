"""Direct chamber and segment checks on the core 32 planar four-wheel."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product, permutations
from math import factorial, prod, comb
import json
import runpy
from pathlib import Path
from hashlib import sha256
from flint import fmpq_poly as poly, fmpq as Q

HERE = Path(__file__).resolve().parent
DIR = HERE.parents[1] / "explore/five-d-cs-costello/order-six/paired-extra"
X = poly([0, 1])
ONE = poly([1])
ORBIT = list(permutations(range(4)))
TABLE = [(j, k, l) for j, k, l in product(range(2), repeat=3) if j + k + l == 2]
PARAMS = [(1, 6, 1), (2, 5, 1), (1, 5, 2), (2, 6, 1), (1, 6, 2)]


def trial():
    preferred = (11, 12, 10, 9, 7, 6, 5, 13, 1, 2, 0, 4, 3, 14, 8)
    data = runpy.run_path(str(HERE / "2026-12-14-chain-leading.py"))["evaluate"](
        250, [0, 2, 3, 1], (preferred, 11)
    )
    assert data[1] == "-1/480"
    return data


def angular(h):
    # Multiply the zonal kernel by the chord h times using
    # its unnormalised degree recurrence. The factors are
    # recorded before cancelling common roots in the rational sum.
    entries = [(0, 0, ONE, ())]
    for _ in range(h):
        tmp = []
        for delta, r, num, roots in entries:
            for e in (-1, 1):
                tmp.append((delta, r + e, num, roots))
                tmp.append(
                    (
                        delta + e,
                        r,
                        -num * (X + 2 * delta + 13 * e),
                        roots + (-2 * delta,),
                    )
                )
        entries = tmp
    return entries


def gamma(doubled):
    d = int(doubled)
    assert d == doubled and d > 0
    n = d // 2
    return Q(factorial(2 * n), 4**n * factorial(n)) if d % 2 else Q(factorial(n - 1))


def quotient(a, b, ex):
    assert sum(v % 2 for v in a) - sum(v % 2 for v in b) == ex
    return prod(map(gamma, a)) / prod(map(gamma, b))


def normalization(f, g, h, j, k, l):
    # Leave 02 at the intermediate fused value, split off the beta for
    # the doubled edge and the series gamma multiplier at the very end.
    S = f + g + h
    d = 27 - 2 * S
    assert d in (9, 11)
    single = [2, 2 * f, 2 * g, 2 * h, 8, d]
    # Network on vertices 0..4 with the complement transformation
    # folded in. Cancel the first three merges directly.
    arg = [2, 2, 2, 5 + 2 * j, 5 + 2 * k, 3 + 2 * l] + single
    incoming = [2 * f, 2 * g, 2 * h, 30 - 2 * S]
    dual = [15 - x for x in incoming]
    rim = (7 + 2 * j, 5 + 2 * l, 15 - 2 * h, 15 - 2 * f)
    hub = (12 - 2 * h, 8, 2 * g + 2 * h - 13, 15 - 2 * g)
    a = 4 - k - f - h
    return rim, hub, a, 8 * quotient(arg + dual, incoming + list(rim), 4)


def radial(rim, hub, h):
    D = [(13 - b) // 2 for b in rim]
    terms = defaultdict(lambda: poly([]))
    maxpole = Counter()
    count = 0
    mincut = 10**6
    # X=2n+13. Every factor in the finite radial expansion is
    # exp(-c |v|) divided by a product of affine factors in X.
    for delta, r, num, roots in angular(h):
        grow = [
            30
            - 2 * hub[i]
            - rim[i]
            - rim[i - 1]
            + (2 * h + 2 * r if i == 0 else 2 * h - 2 * r if i == 2 else 0)
            for i in range(4)
        ]
        assert sum(grow) == 0
        moves = [0, 0, delta, delta]
        for indices in product(*(range(z + 1) for z in D)):
            constant = Q(1)
            poles = list(map(Q, roots))
            decay = []
            for i, (d, u) in enumerate(zip(D, indices)):
                constant *= (-1) ** u * comb(d, u) * 2 ** (d + 1)
                poles.extend(Q(-2 * (moves[i] + u - d + l)) for l in range(d + 1))
                decay.append(2 * (moves[i] + 2 * u - d))
            for order in ORBIT:
                step = constant
                factors = poles.copy()
                for m in (1, 2, 3):
                    S = order[:m]
                    crossing = [i for i in range(4) if (i in S) != ((i + 1) % 4 in S)]
                    k = len(crossing)
                    z = sum(grow[i] for i in S) - sum(decay[i] for i in crossing)
                    mincut = min(mincut, 13 * k - z)
                    step *= Q(2, k)
                    factors.append(Q(z, k))
                key = tuple(sorted(factors))
                terms[key] += num * step
                maxpole |= Counter(key)
                count += 1
    assert mincut > 0
    den = prod((X - z) ** m for z, m in maxpole.items())
    num = poly([])
    for key, f in terms.items():
        if not f:
            continue
        t, r = divmod(den, prod(X - z for z in key))
        assert not r
        num += t * f
    num *= X * prod(X * X - i * i for i in range(1, 13, 2)) / Q(factorial(13) * 4**6)
    gcd = num.gcd(den)
    num, den = num // gcd, den // gcd
    assert num.degree() + 2 <= den.degree()
    assert num(-X) * den == num * den(-X)
    return num, den, count, mincut


def evaluate(num, den):
    poles = den.roots()
    assert sum(k for p, k in poles) == den.degree()
    # Remove one pole at a time, using exact polynomial division.
    v = Counter()
    tail = Counter()
    for p, m in poles:
        i = int(p)
        assert p == i and abs(i) < 13
        rest = den // ((X - p) ** m)
        for k in range(m, 0, -1):
            z = num(p) / rest(p)
            num, r = divmod(num - rest * z, X - p)
            assert not r
            h = 13 - i
            tail[k, h % 2] += z
            v[0] -= z * sum(Q(1, t**k) for t in range(1 if h % 2 else 2, h, 2))
        den = rest
    assert not num
    for (k, odd), y in tail.items():
        if not y:
            continue
        zeta = {2: Q(1, 6), 4: Q(1, 90), 6: Q(1, 945)}[k]
        v[k] += zeta * y * Q(2**k - 1 if odd else 1, 2**k)
    return v


def sums():
    output = {}
    for f, g, h in PARAMS:
        sub = Counter()
        counts = []
        for j, k, l in TABLE:
            rim, hub, a, w = normalization(f, g, h, j, k, l)
            num, den, n, m = radial(rim, hub, a)
            y = evaluate(num, den)
            sub.update({k: v * w for k, v in y.items()})
            counts.append([j, k, l, n, m])
        output[f, g, h] = (sub, counts)
    return output


def assemble():
    trial_data = trial()
    table = sums()
    spectral = [
        dict(profile=key, strips=n, scalar=[str(v[k]) for k in (0, 2, 4, 6)])
        for key, (v, n) in table.items()
    ]
    control = runpy.run_path(str(HERE / "2026-12-14-stars.py"))
    weights = (3, 0, 0, 0, 0, 0, 3, 3, -1, -4, -3, 3, -4, 3, 0)
    targets = {}
    seen = set()
    hashes = []
    for i, word, z in map(json.loads, (DIR / "smaller.jsonl").read_text().splitlines()):
        if control["G"][i]["core"] != 32:
            continue
        r = control["evaluate"](i, word, (weights, -51))
        items = r.get("face", [])
        selected = 0
        for nu, c in items:
            seen.add(tuple(nu))
            a = tuple(int(v + 1) for v in nu)
            if a[3] + a[14] > 3:
                continue
            selected += 1
            assert (a[6], a[7], a[8], a[9], a[10], a[11], a[12], a[13]) == (
                1,
                1,
                4,
                6,
                5,
                1,
                5,
                1,
            )
            T = targets.setdefault(a, Counter())
            for j, rho in z:
                T[j] += Q(c) * Q(rho)
        digest = sha256(json.dumps(items).encode()).hexdigest()
        hashes.append([i, word, r["bound"], len(items), selected, digest])
    totals = defaultdict(Counter)
    values = []
    for a, v in sorted(targets.items()):
        h = 2 * a[1] + 2 * a[2] - 15
        fused = h + 2 * a[0] + 2 * a[5]
        assert fused == 27 - 2 * (a[3] + a[4] + a[14])
        multiplier = quotient(
            [15 - 2 * a[1], 15 - 2 * a[2], h, 2 * a[0], 2 * a[5]], [15 - h, fused], 2
        )
        y = table[a[3], a[4], a[14]][0]
        vals = [y[k] * multiplier for k in (0, 2, 4, 6)]
        if list(t - 1 for t in a) == trial_data[0]:
            assert vals == [
                Q(11, 146966400000),
                Q(483479537, 918211579084800000),
                -Q(108383, 2010044694528000),
                0,
            ]
        values.append([a, list(map(str, vals))])
        for k, b in zip((0, 2, 4, 6), vals):
            for j, d in v.items():
                totals[j][k] += b * d
    assert len(hashes) == 18 and len(seen) == 886 and len(targets) == 66
    return dict(
        control=trial_data,
        harmonics=spectral,
        coframes=hashes,
        terms=len(seen),
        selected=len(targets),
        values=sha256(json.dumps(values).encode()).hexdigest(),
        physical={p: [str(v[t]) for t in (0, 2, 4, 6)] for p, v in totals.items()},
    )


if __name__ == "__main__":
    print(json.dumps(assemble(), indent=2, default=int))
