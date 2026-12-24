"""Three or more centers and the lower-position quotient tests."""

import subprocess
from itertools import combinations, product
from math import comb
from pathlib import Path
from runpy import run_path

src = Path(__file__).resolve().parents[1]
base = run_path(str(src / "plane-thirteen-74" / "layers.py"))
lib = base["lib"]
eleven = base["eleven"]
Profile = base["Profile"]
clip = base["clip"]
strip = base["strip"]
comp = base["comp"]


def facts(m, s, j, h=0):
    Q = j - m - s - h - 2
    groups = [(m,), (m - 1, 1), (m - 2, 2)]
    if m == 6:
        groups.append((3, 3))
    for n in groups:
        b = len(n)
        if b > Q + 1:
            continue
        k = sum(i > 1 for i in n)
        for U in comp(37 + s - h, k):
            v = U + (0,) * (b - k)
            for d in product(*(range(comb(i - 1, 2) + 1) for i in n)):
                if any(z == 2 and (x % 2 or x == 0) for z, x in zip(n, v, strict=True)):
                    continue
                if any(
                    z == 3 and (x < 3 + 2 * t or x == 4 + 2 * t)
                    for z, x, t in zip(n, v, d, strict=True)
                ):
                    continue
                if b == 2 and n[0] == n[1] and v[0] + d[0] < v[1] + d[1]:
                    continue
                p = prof(n, v, d, s, j, h)
                if p.D < comb(s, 2) + p.q * (3 * p.q - 1) // 2:
                    continue
                yield (n, v, d), p


def prof(n, v, d, s, j, h):
    b = len(n)
    m = sum(n)
    a = (
        tuple(2 * i - comb(i, 2) + x + t for i, x, t in zip(n, v, d, strict=True))
        + (3,) * h
        + (0,) * s
    )
    c = tuple(
        n[i] * n[k] if k < b else n[i] if i < b and k >= b + h else 0
        for i, k in combinations(range(len(a)), 2)
    )
    return Profile(m, b, s, j, h, a, c)


def type0(m, b):
    return {
        (6, 3): [(4, 1, 1), (3, 2, 1), (2, 2, 2)],
        (5, 3): [(3, 1, 1), (2, 2, 1)],
        (6, 4): [(3, 1, 1, 1), (2, 2, 1, 1)],
        (6, 5): [(2, 1, 1, 1, 1)],
        (5, 4): [(2, 1, 1, 1)],
    }.get((m, b), [])


def free(m, j, s, h, b, even=True):
    t = s + h
    for n in type0(m, b):
        k = sum(i > 1 for i in n)
        for V in comp(37 + s, k):
            v = V + (0,) * (b - k)
            if even and any(w == 2 and x % 2 for w, x in zip(n, v, strict=True)):
                continue
            for d in product(*(range(comb(i - 1, 2) + 1) for i in n)):
                p = prof(n, v, d, t, j, h)
                if p.q < 0 or p.D < comb(p.s, 2) + p.q * (3 * p.q - 1) // 2:
                    continue
                yield p


def lower(p):
    b = p.b
    assert b == 3
    c = dict(zip(combinations(range(len(p.a)), 2), p.c, strict=True))
    # Start with edges (0,1) etc. Each successive piece identifies two centers.
    for x, y in [(0, 1), (0, 2), (1, 2)]:
        r = 3 - x - y
        for _ in range(c[x, y]):
            a = (p.a[x] + p.a[y] - c[x, y], p.a[r], *p.a[3:])
            ids = [(x, y), (r,), *((i,) for i in range(3, len(p.a)))]
            C = tuple(
                sum(c[min(i, k), max(i, k)] for i in A for k in B)
                for A, B in combinations(ids, 2)
            )
            z = p._replace(b=p.b - 1, j=p.j - 1, a=a, c=C)
            assert z.q == p.q and z.D >= p.D + 1
            yield z
            c[x, y] -= 1


def K0(q, n):
    return {
        (3, 2): 100,
        (2, 2): 23,
        (2, 3): 26,
        (1, 2): 12,
        (1, 3): 16,
        (1, 4): 17,
        (0, 3): 7,
        (0, 4): 10,
        (0, 5): 11,
    }.get((q, n), 100)


def exact(P, rank):
    if not P:
        return
    p0 = next(iter(P))
    q, n = p0.q, len(p0.a) - 1
    K = min(min(p.D for p in P), K0(q, n))
    assert all(p.q == q and p.b >= 2 and len(p.a) == n + 1 for p in P)
    C = {clip(p, K) for p in P}
    assert all(d == i + o for d, i, o in rank(C).values())
    B = {strip(p, d) for p in P for d in range(K + 1, p.D + 1)}
    A = {p for p in B if p.b == 1 or len(p.a) <= 3 and p.q <= 1}
    assert all(d == i + o for d, i, o in rank(A).values())
    print("  clip", q, n, K, len(P), len(C), len(A), flush=True)
    exact(B - A, rank)


def higher(rank):
    for j, h in ((13, 0), (12, 0), (13, 1)):
        for s in range(4):
            for b in range(3, 6):
                # Taking all assignments in the two comparison rows also
                # covers a split with the two parent blocks distinguished.
                P = set(free(6, j, s, h, b, even=(j == 13 and h == 0)))
                if not P:
                    continue
                print("positions", j, h, s, b, flush=True)
                exact(P, rank)
                if b == 3:
                    Q = {z for p in free(6, j, s, h, b, even=False) for z in lower(p)}
                    print("  resultant factors", flush=True)
                    exact(Q, rank)


def fixed():
    F = run_path(str(eleven / "fixed.py"))
    # Distinguished variable is a tail, or the mark when present.
    for q, h, t, K, D in [
        (1, 0, 2, 8, 14),
        (1, 0, 3, 13, 15),
        (2, 0, 2, 20, 22),
        (2, 1, 1, 20, 29),
        (1, 1, 2, 14, 23),
        (0, 1, 3, 8, 17),
    ]:
        a = (-2,) * h + (1,) * t
        b = (0,) * h + (6,) * t
        T = F["Fast"](a, b, (0,) * (len(a) - 1))
        n = len(T.basis(q, K))
        out = F["analyze"](T, q, K, D) if q else (0, 0, 0, D)
        inc = F["analyze"](T, q + 1, K, D)
        assert out[0] + inc[0] == n and out[-1] == inc[-1] == D
        print("pure", q, h, t, K, D, n, out, inc)


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    cap = run_path(str(src / "plane-ten" / "cap.py"))
    prefix = cap["matrix_rows"]()
    with lib["build"](eleven / "ranks.cpp") as exe:

        def rank(P):
            assert all(p.q <= 3 and p.D < 51 for p in P)
            # The center coefficient is unused after translation, and can
            # become negative on a clipped quotient. Pass zero and explicit D.
            P = sorted(P)
            data = prefix + "".join(
                " ".join(map(str, (len(p.a), p.s, p.q, p.D, 0, *p.a[1:], *p.c))) + "\n"
                for p in P
            )
            rows = subprocess.check_output([exe], input=data, text=True).splitlines()
            return {
                p: tuple(map(int, row.split())) for p, row in zip(P, rows, strict=True)
            }

        higher(rank)
    fixed()


if __name__ == "__main__":
    main()
