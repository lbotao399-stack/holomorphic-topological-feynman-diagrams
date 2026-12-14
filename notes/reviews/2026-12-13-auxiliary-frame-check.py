"""Absolute raw Taylor boundaries, with constant ghosts and all color entries."""

from functools import cache
from itertools import product
from hashlib import sha256
import json
from flint import fmpz_mat as Z


# Keys (tangent multi-index, Grassmann subset, matrix row and column).
def letter(s, i, j, x=0, y=0):
    return (x, y, s, i, j)


def parity(x):
    return (1 + x[2].bit_count()) % 2


def sign(s, t):
    return (-1) ** sum((s >> j & 1) * (t >> k & 1) for j in range(3) for k in range(j))


def term(a, key, t):
    t *= (-1) ** sum(
        parity(x) * parity(y) for j, x in enumerate(key) for y in key[j + 1 :] if y < x
    )
    if any(x == y and parity(x) for j, x in enumerate(key) for y in key[j + 1 :]):
        return
    key = tuple(sorted(key))
    a[key] = a.get(key, 0) + t
    if not a[key]:
        del a[key]


def add(a, b, t=1):
    for mon, x in b.items():
        term(a, mon, x * t)
    return a


def verify(n):
    I = range(n)
    pairs = list(product(I, I))

    @cache
    def q0(z):
        p, q, s, i, j = z
        out = {}
        for x, y, t, k in product(range(p + 1), range(q + 1), range(8), I):
            if t | s != s:
                continue
            a, b = letter(t, i, k, x, y), letter(s ^ t, k, j, p - x, q - y)
            h = (-1) ** (s.bit_count() + parity(a) * (s ^ t).bit_count()) * sign(
                t, s ^ t
            )
            term(out, (a, b), h)
        return out

    def bracket(U, V):
        i, j = U
        a, b = V
        if j == a:
            yield 1, (i, b)
        if i == b:
            yield -1, (a, j)

    @cache
    def fan(u, v):
        # Trace-dual inputs. Keep both orders and both signed jet assignments.
        out = {}
        for s, t in ((u, v), (v, u)):
            for x in pairs:
                for a, y in bracket(s, x):
                    for b, z in bracket(t, y):
                        for eps in (1, -1):
                            term(
                                out,
                                (
                                    letter(0, *x, int(eps > 0), int(eps < 0)),
                                    letter(0, *z[::-1], int(eps < 0), int(eps > 0)),
                                ),
                                -eps * a * b,
                            )
        assert all(x % 2 == 0 for x in out.values())
        return {k: v // 2 for k, v in out.items()}

    def evaluate(s, split):
        out = {}
        # s=0 constant ghost paired with the top Taylor letter.
        for i, j in pairs:
            a, b = (
                (letter(s, i, i), letter(7 ^ s, j, j))
                if split
                else (letter(s, i, j), letter(7 ^ s, j, i))
            )
            assert parity(a) and not parity(b)
            for key, t in q0(a).items():
                term(out, key + (b,), t)
            for key, t in q0(b).items():
                term(out, (a,) + key, -t)
            # Raw beta_2 uses reversed orientation of subset 13.
            outsign = sign(s, 7 ^ s)
            add(out, fan(a[-2:][::-1], b[-2:][::-1]), outsign)
        return {k: v * sign(s, 7 ^ s) for k, v in out.items()}

    def rank(rows):
        keys = sorted(set().union(*(set(a) for a in rows)))
        return Z([[v.get(k, 0) for k in keys] for v in rows]).rank()

    W, J = {}, {}
    for i, j in pairs:
        term(W, (letter(0, i, j, 1, 0), letter(0, j, i, 0, 1)), n)
        term(W, (letter(0, i, i, 1, 0), letter(0, j, j, 0, 1)), -1)
        for k in I:
            term(J, (letter(1, i, j), letter(2, j, k), letter(4, k, i)), 1)
            term(J, (letter(1, i, j), letter(4, j, k), letter(2, k, i)), -1)
    rows = [evaluate(s, b) for s in (6, 5, 3, 0) for b in (False, True)]
    hessian = {}
    for i in I:
        add(hessian, q0(letter(0, i, i, 1, 1)))
    rows.append(hessian)
    target = add(J.copy(), W, -4)
    assert all(rows[j] == target for j in (0, 2, 4))
    assert all(not rows[j] for j in (1, 3, 5, 7, 8))
    assert (
        rows[6][tuple(sorted((letter(0, 0, 1), letter(0, 1, 0), letter(7, 0, 0))))]
        == -1
    )
    ranks = [rank(rows), rank(rows + [W]), rank(rows + [J]), rank(rows + [W, J])]
    assert ranks == [2, 3, 3, 3]
    digest = sha256(
        json.dumps([sorted(a.items()) for a in rows], separators=(",", ":")).encode()
    ).hexdigest()
    return dict(
        n=n, primitive_supports=list(map(len, rows)), ranks=ranks, sha256=digest
    )


if __name__ == "__main__":
    print(json.dumps([verify(n) for n in range(2, 8)], indent=1))
