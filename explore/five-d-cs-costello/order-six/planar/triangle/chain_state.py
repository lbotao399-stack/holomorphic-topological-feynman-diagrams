"""All marked chains through six, Schur tests and two-sided aggregate bounds."""

from functools import cache
from itertools import product
from collections import Counter
from flint import fmpq_mat as matrix
import json
import hashlib
from pathlib import Path
import side_change as sc
from math import comb, factorial
from fractions import Fraction as Q
from fixed_marked import terminal, bare
from turn_terminal import rep
from turn_marked import PI2


def one_turn(n, p, J=6, N=8):
    G = sc.G
    w0 = G(2 * n + p + 5) * G(p + n) / (G(2 * (p + n) + 5) * G(n))
    f, clear = sc.table(n)
    lo, hi = sc.pi_bounds()
    u = v = sc.Q(0)
    w = w0
    total = sc.Q(0)
    prev = 1
    for j in range(J):
        m = p + 2 * j
        k = (m + 1) // 2
        pts = sc.nodes([f(m // 2, i + k, 0) for i in range(2 * N)], N)
        pol, err = sc.interp(m, N, pts)
        y = sum(x * f(m, i, m) for i, x in enumerate(pol))
        e = sum(x * f(m // 2, i, 0) for i, x in enumerate(err))
        pl, ph = (lo, hi) if p % 2 and n % 2 == 0 else (1, 1)
        L = max(y / ph, f(k, 0, 2 * k))
        U = min(y / pl + e, f(m // 2, 0, 0), prev)
        assert y > 0 and L <= U
        prev = U
        total += w
        u += w * L
        v += w * U
        w *= sc.Q(
            (p + 2 * j) * (p + n + 5 + 2 * j), 2 * (j + 1) * (2 * p + 2 * n + 5 + 2 * j)
        )
    pl, ph = (lo, hi) if p % 2 and n % 2 else (1, 1)
    factor = sc.Q(str(terminal(p, n) * bare(n)))
    clear()
    return sc.bracket(u / ph * factor, (v / pl + (1 - total / ph) * prev) * factor, 24)


def pair(n, M, upper):
    G = sc.G
    P = sc.P
    lo, _ = sc.pi_bounds()
    w = G(2 * n + 6) * G(n + 1) / (G(2 * n + 7) * G(n))
    # Round early weights up and charge the remaining mass at order M.
    w /= lo if n % 2 else 1
    remain = 1
    t = P([0, 1])
    z = 1 + t * t
    R = 0
    for j in range(M):
        R += w * (1 + t ** (2 * j + 1)) * z ** (M - j)
        remain -= w
        w *= sc.Q((1 + 2 * j) * (n + 6 + 2 * j), 2 * (j + 1) * (2 * n + 7 + 2 * j))
    assert remain > 0
    R += remain * (1 + t ** (2 * M + 1))
    S = upper**2 * z ** (2 * M + 1) - R**2
    return S


def verify(P, level=0):
    y = sc.P([0, 1])
    M = P.degree()
    q = sum(x * y**i * (1 + y) ** (M - i) for i, x in enumerate(P.numer()))
    if min(q) >= 0:
        return 1
    assert level < 8
    return sum(verify(P((y + i) / 2), level + 1) for i in (0, 1))


@cache
def coefficient(n, r, k):
    # Lower bound for w_n E[(1-t)^k (4t/(1+4t))^(r/2)]
    assert 2236068**2 > 5 * 10**12
    G = sc.G
    a = 1 + r
    b = 2 * (n + 3 + k)
    rat = G(a) * G(b) * G(n + 1) / (G(a + b) * G(1) * G(n))
    x = y = sc.Q(1)
    for j in range(32):
        x *= sc.Q((r + 2 * j) * (b + 2 * j) * 2, (a + b + 2 * j) * 5 * (j + 1))
        y += x
    z = rat * y * 2**r / 5 ** (r // 2)
    if r % 2:
        z /= sc.Q(2236068, 1000000)
    if n % 2:
        z /= sc.pi_bounds()[1]
    return Q(str(z))


@cache
def root(n, a, b, c):
    return Q(
        factorial(n + a) * factorial(b) * factorial(c) * factorial(n + 2),
        factorial(n) * factorial(n + a + b + c + 2),
    )


@cache
def polynomial(h, row):
    if not row:
        return {(0, 0, 0): Q(1)}
    n = h - len(row)
    r = len(row) - 1
    a, b, c = [(row[-1] + i) % 3 for i in range(3)]
    out = Counter()
    for xyz, W in polynomial(h, row[:-1]).items():
        x, y, z = [xyz[i] for i in [a, b, c]]
        for j in range(y + 1):
            for k in range(z + 1):
                K = [0] * 3
                K[a] = 1 + x + j + k
                K[b] = y - j
                K[c] = z - k
                out[tuple(K)] += (
                    W
                    * comb(y, j)
                    * comb(z, k)
                    * root(n, x, j, k)
                    * coefficient(n, r, x + j + k)
                )
    return out


def lower(h, row):
    return sum(root(0, *k) * w / 2 for k, w in polynomial(h, row).items())


def check_network(row):
    # Slot 3 is the mark. Keep the three updated corners in slots 0,1,2.
    f = sc.Q
    s = [f(2, 10), f(3, 10), f(5, 10)]
    h = [f(0)] * 3  # opposite each corner
    chords = [(3, i, x) for i, x in enumerate(s)]
    digest = hashlib.sha256()
    for n, a in enumerate(reversed(row), 1):
        b = (a + 1) % 3
        c = (a + 2) % 3
        t = f(n + 4, n + 11)
        X = [f(j + 2 + n, 9 + 3 * n) for j in range(3)]
        d = s[a] + h[b] + h[c]
        rho = s[a] ** 2 / d
        m = 1 - rho * t
        alpha = [(1 - t) * x for x in X]
        alpha[b] += t * h[c] / d
        alpha[c] += t * h[b] / d
        shares = [x / m for x in alpha]
        shares[b] += t * s[a] * s[b] / (d * m)
        shares[c] += t * s[a] * s[c] / (d * m)
        assert sum(shares) == 1 and min(shares) > 0
        q = rho * t
        J = (1 - t) ** 2 / m**2
        assert (shares[a] / X[a]) ** (2 * n) * J**2 * (t / q) * rho**2 * (
            m / (1 - t)
        ) ** (n - 2) == rho * ((1 - t) / m) ** (n + 6)
        v = n + 3
        chords = [(v if i == a else i, v if j == a else j, x / m) for i, j, x in chords]
        chords.extend((v, j, d * (1 - t) * x / (t * m)) for j, x in enumerate(X))
        # Retain all old conductances and add just the uncompensated spokes.
        s1 = [(s[a] * x + (s[j] if j != a else 0)) / m for j, x in enumerate(alpha)]
        h1 = [
            (d * alpha[(j + 1) % 3] * alpha[(j + 2) % 3] / t + (h[a] if j == a else 0))
            / m
            for j in range(3)
        ]
        N = n + 4
        L = matrix(N, N)
        for i, j, x in chords:
            L[i, i] += x
            L[j, j] += x
            L[i, j] -= x
            L[j, i] -= x

        def sub(left, right):
            return matrix([[L[i, j] for j in right] for i in left])

        top = range(4)
        bot = range(4, N)
        R = sub(top, top) - sub(top, bot) * sub(bot, bot).inv() * sub(bot, top)
        assert sum(s1) == 1 and min(s1) > 0 and min(h1) > 0 and R[3, 3] == 1
        assert all(
            s1[i] == -R[3, i] and h1[i] == -R[(i + 1) % 3, (i + 2) % 3]
            for i in range(3)
        )
        D = max(s[i] + h[(i + 1) % 3] + h[(i + 2) % 3] for i in range(3))
        assert all(
            s1[i] + h1[(i + 1) % 3] + h1[(i + 2) % 3] <= D * (1 + 1 / (4 * t)) / m
            for i in range(3)
        )
        digest.update(f"{s1} {h1} {q}\n".encode())
        h, s = h1, s1
    return digest.hexdigest()


def networks():
    z = hashlib.sha256()
    for r in product(range(3), repeat=5):
        z.update(check_network(r).encode())
    return z.hexdigest()


def enclose(v):
    return [v[0] * 10**24 // 1, -((-v[1] * 10**24) // 1)]


def mass(h):
    x, y = rep(h - 2, 0)
    t = sorted(x + p * y for p in PI2)
    rows = {}
    for n in range(3, h):
        b = one_turn(n, h - n)
        rows[n] = b
        t = [v + Q(m, 10**24) for v, m in zip(t, b)]
    return [6 * v for v in t], rows


def run():
    menus = {3: (1016, 36), 4: (1027, 24), 5: (1037, 24)}
    coeff = {n: Q(c, 1000) for n, (c, M) in menus.items()}
    cert = {n: verify(pair(n, M, sc.Q(c, 1000))) for n, (c, M) in menus.items()}
    assert all(x > 0 for x in cert.values())
    out = dict(networks=networks(), pair_boxes=cert, chains=[])
    b6 = json.loads((Path(__file__).with_name("side_change.json")).read_text())
    v = {}
    t = {}
    h2 = Q(8, 15) * Q(3, 8)
    assert h2 == Q(1, 5)
    for h in range(3, 7):
        if h < 6:
            t[h], rows = mass(h)
        else:
            t[h] = [Q(i, 10**20) - 3 * bare(h) for i in b6["absolute_27_1e20"]]
            rows = {}
        # Every additional turn leaves a suffix with at least one turn.
        u = sum(
            terminal(h - n, n) * (coeff[n] if h - n == 1 else 1) * (t[n][1] + v[n])
            for n in range(3, h)
        )
        q = []
        for x in product(range(3), repeat=h - 1):
            if sum(i != j for i, j in zip(x, x[1:])) >= 2:
                q.append(lower(h, x))
        assert len(q) == 3 ** (h - 1) - 3 - 6 * (h - 2)
        z = sum(q, Q()) * 2 / (factorial(h) * factorial(h + 1))
        assert (0 < z < u) if q else z == u == 0
        v[h] = u
        A = [3 * bare(h) + t[h][0] + z, 3 * bare(h) + t[h][1] + u]
        out["chains"].append(
            dict(
                size=h,
                side_changes=rows,
                one_turn=enclose(t[h]),
                multiple_count=len(q),
                multiple=enclose((z, u)),
                all_positive=enclose(A),
            )
        )
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
