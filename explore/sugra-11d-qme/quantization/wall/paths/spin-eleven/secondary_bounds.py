"""The last-label complex at determinant eleven. Reuse the two-colour operations."""

import importlib.util
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations_with_replacement, permutations

import first

spec = importlib.util.spec_from_file_location("degree25", first.prior / "secondary.py")
s = importlib.util.module_from_spec(spec)
spec.loader.exec_module(s)
rect = s.rect
marks = s.marks
pieri = first.pieri


@cache
def paired(N, H, d0):
    """Paired Kostant weights, restoring the determinant cube. Keep signed rows."""
    out = []
    assert 0 <= H <= 9
    for chosen in rect.sh(H):
        J = tuple(i for i in range(8) if i not in chosen)
        assert chosen[0] <= 1
        for zz in combinations_with_replacement(range(N - 1), 4):
            z = zz[::-1]
            a = tuple(z[i // 2] + r - i + 3 for r, i in enumerate(chosen))
            if a[0] > N or sum(a) - 15 + H - sum(z) != d0:
                continue
            g = tuple(z[i // 2] + r + 5 - i for r, i in enumerate(J))
            out.append((z, chosen, g, a))
    return out


def paths(q, m, full):
    # full means that the ZZ singleton is still present.
    for ell in range(17, 21):
        for j in range(8):
            for s in range(4):
                for r in range(2):
                    budget = q - 19 - j - 2 * (ell - 17) - 2 * s - 4 * r
                    if budget < 0:
                        continue
                    for k in range(3):
                        zcount = 2 * m + 2 + j - k
                        for H in range(budget + 1):
                            # A ZZ singleton has no head and costs one unit.
                            for zz in range(min(5, budget - H) + 1 if full else 1):
                                for ws in marks(budget - H - zz):
                                    d0 = (
                                        q
                                        - ell
                                        - j
                                        - m
                                        + k
                                        - 2 * s
                                        - 4 * r
                                        - sum(t[0] - 1 for t in ws)
                                    )
                                    y = zcount - sum(t[2] for t in ws) - 2 * zz
                                    if 0 <= y <= 10:
                                        yield ell, j, s, r, k, H, ws, d0, zz, y


def room(w, N, t, strip):
    """A fixed strip of length strip and t free strips must reach (N^5)."""
    if w[0] > N or sum(w) + strip > 5 * N or strip > N - w[-1]:
        return False
    if t >= 5:
        return True
    if t < 4 and w[3 - t] != N:
        return False
    return w[4 - t] >= N - strip


def support(q, m, h, ls, full):
    N = 11 + h
    out = set()
    for ell, j, s, r, k, H, ws, d0, zz, y in paths(q, m, full):
        cols = tuple(sorted(tuple(v[0] for v in ws) + (zz,) + (1,) * s + (3,) * r))
        t = 1 + h + s + r
        for _, _, _, a in paired(N, H, d0):
            for b in range((y + 1) // 2, min(5, y) + 1):
                for w in pieri(a, cols + (b, y - b)):
                    if any(
                        room(u, N, t, strip) for u in pieri(w, (3,) * h) for strip in ls
                    ):
                        out.add((s, r, w))
    return sorted(out)


def low():
    for h in range(6):
        N = 11 + h
        for ell in range(17, 21):
            for y in [ell, ell + 1]:
                for d in (1, 2, 3):
                    for z in (0, 1):
                        A = 2 * d + z
                        for s in range(3):
                            for r in range(2):
                                e = 26 - h - ell - 2 * s - 4 * r - d - z
                                if e < y + d - 15:
                                    continue
                                for ks, w, i1, i2 in first.paths(e):
                                    n = y + d + (w - i1 - i2) // 2
                                    for a in range(6):
                                        for b in range(6):
                                            c = n - a - b
                                            if not 0 <= c <= 5:
                                                continue
                                            for t in (
                                                range(A - 1, 2 * N + w + 1)
                                                if z
                                                else range(A - 1)
                                            ):
                                                u, v = (
                                                    (y + t, y + 2 * d)
                                                    if z
                                                    else (y + 2 * d - 1, y + 1 + t)
                                                )
                                                l1 = u - 2 * a - b - i1
                                                l2 = v - b - 2 * c - i2
                                                assert l1 + l2 + w == t
                                                if not (0 <= l1 <= N and 0 <= l2 <= N):
                                                    continue
                                                cols = (
                                                    ks
                                                    + (a, b, c)
                                                    + (2,) * s
                                                    + (4,) * (r + h)
                                                )
                                                if not first.allowed(
                                                    N, cols, (l1, l2), 1 + h + s + r
                                                ):
                                                    continue
                                                yield (
                                                    h,
                                                    "artificial",
                                                    -d,
                                                    s,
                                                    r,
                                                    tuple(sorted(ks + (a, b, c))),
                                                    tuple(sorted((l1, l2))),
                                                    None,
                                                )


@cache
def bare(h, n):
    # The potential columns are present in support(). Strip the momentum
    # factors of the currents before matching the intermediate coefficient.
    V = first.targets(h, 0, 0)
    for _ in range(n):
        V = {u for w in V for u in first.tr.horizontalstrip(w) if u != w}
    return V


def preliminary(q, m, h, ls, full):
    C = defaultdict(set)
    for x, r, w in support(q, m, h, ls, full):
        n = 11 + h
        V = {
            z
            for strip_length in ls
            for t in first.grow(w, strip_length, n)
            for z in first.grow(t, None, n)
        }
        if h < 6:
            V &= bare(h, x + r)
        else:
            assert not x + r
            V = first.test(h, 0, 0, V)
        if V:
            C[x, r].add(w)
    return C


def boundaries():
    # In these checks the order of the relative symbol may be kept as an extra
    # free strip. At m=7,8 only the single physical cutoff order is required.
    print("negative", len(set(low())))
    assert not first.check(low)
    seen = set()
    for h in range(8):
        for m in range(7, 12):
            ls = range((m - 7) % 2, 12 + h, 2) if m >= 9 else (0,) if m == 7 else (1,)
            assert not preliminary(26 - h, m, h, ls, True)
        for m in (1, 3, 5, 7):
            D = preliminary(25 - h, m, h, (0,), False)
            for (two, four), types in sorted(D.items()):
                assert not four
                seen.add((h, m, two))
                print("support", h, m, two, len(types))
            first.tr.horizontalstrip.cache_clear()
    assert seen == {
        (0, 1, 0),
        (0, 3, 0),
        (0, 5, 0),
        (0, 1, 1),
        (0, 1, 2),
        (0, 1, 3),
        (0, 3, 1),
        (1, 3, 1),
        (2, 1, 1),
        (1, 1, 0),
        (1, 3, 0),
        (1, 1, 1),
        (2, 1, 0),
        (2, 3, 0),
        (3, 1, 0),
    }
    return sorted(seen)


@cache
def counts(w, x):
    if not w:
        return {0: 1} if not any(x) else {}
    if min(x) < 0:
        return {}
    j = w[-1]
    cnt = w.count(j)
    Z = Counter()
    for (a, b), d in s.su_segment(j, cnt).items():
        q = tuple(i - k for i, k in zip(x, a))
        if min(q) < 0:
            continue
        for r, t in counts(w[:-cnt], tuple(sorted(q, reverse=True))).items():
            Z[r + b] += t * d
    return +Z


@cache
def mult(w, mu, tau):
    z = Counter()
    for p in permutations(range(5)):
        v = tuple(x - i + j - tau[j] for i, (x, j) in enumerate(zip(mu, p)))
        if min(v) < 0:
            continue
        for r, c in counts(w, tuple(sorted(v, reverse=True))).items():
            z[r] += c * s.rect.parity(p)
    assert not any(d for r, d in z.items() if r % 2)
    n = Counter({r // 2: d - z[r + 2] for r, d in z.items() if r >= 0})
    assert not -n
    return +n


@cache
def fits(w, mu, tau):
    if len(w) < 1:
        return mu == tau
    n = sum(v[0] > 0 for v in w)
    if any(i < j or i - j > n for i, j in zip(mu, tau)):
        return False
    for i in range(2, 5):
        if sum(mu[:i]) - sum(tau[:i]) > sum(min(i, v[0]) for v in w):
            return False
    return True


def terms(q, m, N, spectator):
    for ell, j, s2, r, k, H, ws, d0, zz, y in paths(q, m, False):
        if s2 or r:
            continue
        w = tuple(sorted(ws + ((1, 1, 1),) * y + ((0, 0, 1),) * k + ((0, 0, 2),) * j))
        num = sum(v[0] for v in w)
        for z, selected_rows, g, a in paired(N, H, d0):
            mu = tuple(N - i for i in reversed(a))
            for tau in spectator(sum(mu) - num):
                if not fits(w, mu, tau):
                    continue
                V = mult(w, mu, tau)
                L = s.rect.spin(g)
                v = sum(V[i] * L[i] for i in V)
                if v:
                    yield (
                        tau,
                        (
                            ell,
                            0,
                            w,
                            H,
                            d0,
                            tuple(i - 3 for i in a),
                            z,
                            selected_rows,
                            g,
                            V,
                            L,
                            v,
                        ),
                    )


def build(m, q, N, sp):
    A = defaultdict(list)
    for tau, x in terms(q, m, N, sp):
        cost = tuple(sorted((p - n, z) for p, n, z in x[2]))
        A[(tau, x[0], x[6], cost)].append(x)
    return A


def dim(xs):
    return sum(x[-1] for x in xs)


def spect(N, W):
    @cache
    def result(k):
        out = set()
        for w in W:
            tau = tuple(N - v for v in reversed(w))
            if 0 <= k - sum(tau) <= N:
                out.update(first.grow(tau, k - sum(tau), N))
        return tuple(sorted(out))

    return result


def get(h, m, current=0, incoming=0):
    W = first.targets(h, current, 0)
    if h == 0 and current:
        W = {
            first.complementary((current - i, current - i, i, i, 0))
            for i in range(1 + current // 2)
        }
    return build(m, 25 - h - 2 * current - incoming, 11 + h, spect(11 + h, W))
