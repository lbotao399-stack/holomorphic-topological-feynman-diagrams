"""Direct two-axis triangle moments, color kernel and fermionic coefficient tests."""

from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import product, combinations, permutations
from math import factorial as fac, comb
import json
from flint import fmpz_mat


def indices(d, n):
    if d == 1:
        yield (n,)
        return
    for i in range(n + 1):
        for v in indices(d - 1, n - i):
            yield (i,) + v


@cache
def moment(A, B, C, D):
    # Integral over r,s>=0 and r+s<=1 of (1-r)^A s^B r^C (1-s)^D.
    return sum(
        Q(
            (-1) ** (u + v) * comb(A, u) * comb(D, v) * fac(u + C) * fac(v + B),
            fac(u + v + B + C + 2),
        )
        for u in range(A + 1)
        for v in range(D + 1)
    )


def direct(alpha):
    out = defaultdict(Q)
    a, b, c, d = alpha
    for i, j, k, l in product(*(range(x + 1) for x in alpha)):
        key = (i + k, j + l, a + c - i - k, b + d - j - l)
        out[key] += (
            comb(a, i)
            * comb(b, j)
            * comb(c, k)
            * comb(d, l)
            * moment(i + j, a + b - i - j, k + l, c + d - k - l)
        )
    return {k: v for k, v in out.items() if v}


def euler(v, s):
    # E_p or E_{-q}, with the total momentum kept fixed, and shift 1 or 2.
    out = defaultdict(Q)
    for k, x in v.items():
        out[k] += x * (s + 1 + sum(k[2 * s : 2 * s + 2]))
        for i in range(2):
            source = i + 2 * (1 - s)
            if k[source]:
                t = list(k)
                t[source] -= 1
                t[i + 2 * s] += 1
                out[tuple(t)] -= k[source] * x
    return {k: v for k, v in out.items() if v}


def spin(v):
    out = defaultdict(Q)
    for (i, j, k, l), x in v.items():
        out[i + 1, j, k, l + 1] += x
        out[i, j + 1, k + 1, l] -= x
    return {k: v for k, v in out.items() if v}


def unspin(v):
    out = {}
    while v:
        i, j, k, l = max(v)
        assert i and l
        x = v.pop((i, j, k, l))
        out[i - 1, j, k, l - 1] = x
        t = (i - 1, j + 1, k + 1, l - 1)
        v[t] = v.get(t, 0) + x
        if not v[t]:
            del v[t]
    return out


def triangle(n):
    total = 0
    for key in indices(4, n):
        m = direct(key)
        assert euler(euler(unspin(spin(m)), 0), 1) == {key: 1}
        total += len(m)
    return [n, comb(n + 3, 3), total]


def colors(N):
    # Linear map on traceless color matrices. Column labels are ordered.
    basis = [{(i, j): 1} for i, j in permutations(range(N), 2)]
    basis += [{(i, i): 1, (N - 1, N - 1): -1} for i in range(N - 1)]

    def adj(X):
        t = fmpz_mat(N * N, N * N)
        for (i, j), x in X.items():
            for k in range(N):
                t[i * N + k, j * N + k] += x
                t[k * N + j, k * N + i] -= x
        return t

    d = N * N - 1
    A = list(map(adj, basis))
    f = fmpz_mat([(a * b).entries() for a in A for b in A]).rank()
    assert d * d - f == d * (d - 3) // 2
    return [N, d * d, f, d * d - f]


def eps(i, j, k):
    return (j - i) * (k - i) * (k - j) // 2


def bilocal(L):
    # A(x)=cos(x)t1 + sin(x)t2, c=(x xi + y eta)t3.
    # Each derivative falls on one of the two identical G factors or on H.
    # A differentiated hit forces extra endpoint derivatives, killing both-ghost output.
    def A(j):
        return [(1, 0, 0), (0, 1, 0), (-1, 0, 0), (0, -1, 0)][j % 4]

    result = []
    for m, n in product(range(L + 1), repeat=2):
        x = Q()
        for h in range(m + 1):
            for j in range(n + 1):
                if h + j:
                    continue
                for a, b, r in product(range(3), repeat=3):
                    color = eps(a, r, 2) * eps(b, r, 2) * A(m - h)[a] * A(n - j)[b]
                    # two G hits, two spoke orders, two spin orders, area 1/2, tau^2
                    x += 2 * 2 * 2 * Q(1, 8) * comb(m, h) * comb(n, j) * color
        assert x == (-1) ** n * A(m + n)[0]
        result.append(int(x))
    return dict(
        maximum_jet=L,
        checks=len(result),
        nonzero=sum(bool(x) for x in result),
        mixed_first=result[L + 2],
    )


def triple():
    # Z=ad(t3)/i on the embedded two-level block.
    z = fmpz_mat([[eps(2, i, j) for j in range(3)] for i in range(3)])
    f = z**3
    value = -Q(6 * (int(f[0, 1]) - int(f[1, 0])), 8 * 48 * 32**2)
    assert value == Q(1, 32768)
    return str(value)


def ext(*args):
    w = sum(args, ())
    if len(set(w)) < len(w):
        return 0, ()
    return (-1) ** sum(x > y for x, y in combinations(w, 2)), tuple(sorted(w))


def exterior():
    # Hessian labels 6..14 in three groups xx,xy,yy. Pauli bracket divided by
    # the common constant for each spin group. Dual selected by a single pivot.
    top = tuple(range(6))
    q = {}
    for k in range(3):
        i, j = (k + 1) % 3, (k + 2) % 3
        q[6 + k] = [(1, (i, j))]
        q[9 + k] = [(1, (i, j + 3)), (-1, (j, i + 3))]
        q[12 + k] = [(1, (i + 3, j + 3))]
    W = []
    for k, qs in q.items():
        pair = qs[0][1]
        hole = tuple(x for x in top if x not in pair)
        sign, _ = ext(pair, hole)
        W.append((sign, (k,) + hole))
    count = 0
    for r in range(10):
        for T in combinations(sorted(q), r):
            obs = defaultdict(int)
            for a, w in W:
                for j, k in enumerate(w + T):
                    if k not in q:
                        continue
                    for c, p in q[k]:
                        s, key = ext((w + T)[:j], p, (w + T)[j + 1 :])
                        obs[key] += (-1) ** j * a * c * s
            assert {k: x for k, x in obs.items() if x} == (
                {top + T: 9 - r} if r != 9 else {}
            )
            count += 1
    return count


def frame():
    # Exterior variables 0,1 are theta_1,theta_2. Then xi,eta,zeta.
    # phi is the formal angle, dphi/dx and dphi/dy are independent.
    from sympy import Matrix, eye, symbols, sin, cos, trigsimp

    phi, a, b = symbols("phi a b")
    E, F, B = map(Matrix, eye(3).columnspace())
    A = cos(phi) * E + sin(phi) * F
    D = A.diff(phi)
    operators = [{(): A, (1, 4): -D}, {(0, 4): D}]
    for i, t in enumerate((a, b)):
        operators.append(
            {(i + 2,): B, (0,): t * A.diff(phi), (0, 1, 4): -t * D.diff(phi)}
        )
    for i, j in product(range(4), repeat=2):
        w = defaultdict(int)
        for k, P in operators[i].items():
            for m, Q in operators[j].items():
                sign, s = ext(k, m)
                w[s] += sign * P.dot(Q)
        w = {k: trigsimp(x) for k, x in w.items() if trigsimp(x) != 0}
        v = {(0, 0): {(): 1}, (2, 3): {(2, 3): 1}, (3, 2): {(2, 3): -1}}
        assert w == v.get((i, j), {})
    # All two gamma choices, both spoke orders, both spin orders.
    # Normalize ig to 1 on the endpoints then restore the sign from the kernel.
    o = 0
    for i, j, r in product(range(3), repeat=3):
        for h in range(2):
            for k in ((2, 3), (3, 2)):
                sign, w = ext(k, (4,))
                sign *= 1 if k == (2, 3) else -1
                for g in range(2):
                    o += sign * E[i] * D[j] * eps(i, r, 2) * eps(j, r, 2) / 8
    assert o == -sin(phi)
    return dict(ordered_pairs=16, GH=str(o))


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                two_axis=[triangle(n) for n in range(10)],
                ordered_colors=[colors(i) for i in range(2, 6)],
                bilocal=bilocal(20),
                saturated_hessian=triple(),
                exterior_identities=exterior(),
                frame=frame(),
            ),
            indent=1,
        )
    )
