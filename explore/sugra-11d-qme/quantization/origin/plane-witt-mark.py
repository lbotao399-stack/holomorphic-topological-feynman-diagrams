"""A marked q^2 input in the first transverse differential, degree eleven."""

import os
import shlex
import subprocess
import tempfile
from functools import cache
from itertools import combinations
from pathlib import Path
from runpy import run_path

script = Path(__file__).with_name("plane-witt.py")
base = run_path(str(script))
chars = run_path(str(script.with_name("plane-witt-blocks.py")))
bracket = base["bracket"]
gon = base["gon"]
hom = base["hom"]
retract = base["retract"]
insert = base["insert"]
sub = base["sub"]
p = base["p"]
slots = 4


@cache
def poly(t, m, d, lo=0):
    # m number markers 0,1, t number tails
    if d < 0:
        return ()
    if m:
        return tuple((i,) + u for i in range(d + 1) for u in poly(t, 0, d - i))
    if not t:
        return ((),) if not d else ()
    return tuple(
        (i,) + u for i in range(lo, 1 + d // t) for u in poly(t - 1, 0, d - i, i + 1)
    )


def ins(a, w):
    if a in w:
        return None, 0
    i = sum(d < a for d in w)
    return w[:i] + (a,) + w[i:], (-1) ** i


@cache
def action(m, u, j):
    out = {}
    if m:
        insert(out, (u[0] + j,) + u[1:], u[0] - 2 * (j + 1))
    for i in range(m, len(u)):
        x, sg = ins(u[i] + j, u[m:i] + u[i + 1 :])
        if sg:
            insert(out, u[:m] + x, sg * (-1) ** (i - m) * (u[i] + j + 1 + slots))
    return out


def A(row, m):
    out = {}
    for (w, x), z in row.items():
        for i, j in enumerate(w):
            for y, c in action(m, x, j).items():
                insert(out, (w[:i] + w[i + 1 :], y), z * c * (-1) ** i)
    return out


def H(row):
    out = {}
    pr = {}
    for (w, x), z in row.items():
        for u, c in retract(w).items():
            if u is None:
                insert(pr, (sum(w), x), z * c)
            else:
                insert(out, (u, x), -z * c)
    return out, pr


def lift(row, q, m):
    n = {}
    for (k, x), c in row.items():
        for w, d in hom(q, k)[0].items():
            insert(n, (w, x), c * d)
    result = {}
    bd = {}
    while n:
        sub(result, n, 1)
        n, b = H(A(n, m))
        sub(bd, b, 1)
    return result, bd


def project(row, m):
    out = {}
    while row:
        n, b = H(row)
        sub(out, b, 1)
        row = A(n, m)
    return out


def mark(row):
    out = {}
    for (w, u), z in row.items():
        for i in range(1, len(u)):
            x, sg = ins(u[0] + u[i] + slots - 1, w)
            if sg:
                insert(out, (x, u[1:i] + u[i + 1 :]), sg * z * (-1) ** (i - 1))
    return out


def terms(q, D, t, m):
    for k in gon(q):
        for x in poly(t, m, D - k):
            yield k, x


def ech(rows):
    piv = {}
    for row in rows:
        while row:
            k = min(row)
            f = row[k]
            if k not in piv:
                z = pow(f, -1, p)
                piv[k] = {a: b * z % p for a, b in row.items()}
                break
            sub(row, piv[k], -f)
        yield not row, piv


def rank(rows):
    return sum(not z for z, _ in ech(rows))


def test(t, ell):
    D = 31 + slots - slots * t - ell
    q = 9 - slots - t
    marked_D = D - (slots - 1)

    def boundary(word, m, qd):
        return lift({word: 1}, qd, m)[1]

    src = list(terms(q, D, t, 0))
    src_out = [boundary(w, 0, q) for w in src] if t else [{} for w in src]
    src_in = [boundary(w, 0, q + 1) for w in terms(q + 1, D, t, 0)]
    outgoing = rank(src_out)
    incoming = rank([x.copy() for x in src_in])
    marked = list(terms(q - 1, marked_D, t + 1, 1))
    target = list(terms(q - 2, marked_D, t + 1, 1)) if q > 1 else []
    low = rank(boundary(w, 1, q - 2) for w in target) if q > 1 else 0
    piv = {}
    im = []
    for w in marked:
        y = boundary(w, 1, q - 1)
        h = {w: 1}
        while y:
            k = min(y)
            f = y[k]
            if k not in piv:
                z = pow(f, -1, p)
                piv[k] = (
                    {a: b * z % p for a, b in y.items()},
                    {a: b * z % p for a, b in h.items()},
                )
                break
            sub(y, piv[k][0], -f)
            sub(h, piv[k][1], -f)
        if not y:
            n, b = lift(h, q - 1, 1)
            assert not b
            check_cycle(n, 1)
            y = mark(n)
            check_cycle(y, 0)
            v = project(y, 0)
            im.append(v)
    image = rank(src_in + im) - incoming
    assert len(target) == low + len(piv)
    assert outgoing + incoming + image == len(src)
    d = (slots - 1) * (slots - 2) // 2 - ell
    count = chars["one"](slots, d, 30 + t)
    print(slots, t, ell, D, q, len(src), outgoing, incoming, image, count)
    return image * count


def check_cycle(row, m):
    br = A(row, m)
    for (v, u), c in row.items():
        for word, j in bracket(v).items():
            insert(br, (word, u), j * c)
    assert not br


def marked_profiles(m, b, t):
    # The independent mark has weight three and no divided differences.
    e = 29 + t

    def emit(n, deg, d):
        a = (
            [
                2 * k - k * (k - 1) // 2 + j + s
                for k, j, s in zip(n, deg, d, strict=True)
            ]
            + [3]
            + [0] * t
        )
        c = []
        for i, j in combinations(range(len(a)), 2):
            if j < b:
                c.append(n[i] * n[j])
            elif i < b and j > b:
                c.append(n[i])
            else:
                c.append(0)
        return sum(a) - sum(c), a, c

    if b == 1:
        for d in range((m - 1) * (m - 2) // 2 + 1):
            if chars["one"](m, d, e):
                yield emit([m], [e], [d])
    elif b == 2 and m == 3:
        if e % 2 == 0:
            yield emit([2, 1], [e, 0], [0, 0])
    elif b == 2 and m == 4:
        for i in range(2):
            yield emit([3, 1], [e, 0], [i, 0])
        if e % 2 == 0:
            for j in range(2, e // 2 + 1, 2):
                yield emit([2, 2], [e - j, j], [0, 0])
    elif b == 3 and m == 4:
        if e % 2 == 0:
            yield emit([2, 1, 1], [e, 0, 0], [0, 0, 0])
    else:
        raise AssertionError()


def preceding():
    ops = []
    for q in range(1, 5):
        for k in gon(q):
            for a, poly in base["operators"](q, k).items():
                for w, c in poly.items():
                    ops.append((k, a, c, len(w), *w))
    with tempfile.TemporaryDirectory() as td:
        exe = Path(td) / "ranks"
        subprocess.run(
            [
                *shlex.split(os.environ.get("CXX", "c++")),
                "-O2",
                "-std=c++20",
                str(script.with_suffix(".cpp")),
                "-o",
                str(exe),
            ],
            check=True,
        )
        expected = []
        with tempfile.TemporaryFile(mode="w+") as tt:
            print(len(ops), file=tt)
            for x in ops:
                print(*x, file=tt)
            for m, first in ((3, 4), (4, 1)):
                for s in range(first, 9 - m):
                    for b in range(1, min(m - 1, 9 - m - s) + 1):
                        rows = list(marked_profiles(m, b, s))
                        if not rows:
                            continue
                        # r and b gain the marked position, leaving s unchanged.
                        item = (m, b + s + 1, b + 1, len(rows))
                        expected.append(item)
                        print(*item, file=tt)
                        for L, a, c in rows:
                            print(1, L, *a, *c, file=tt)
            tt.seek(0)
            log = subprocess.run(
                [str(exe)], stdin=tt, capture_output=True, text=True, check=True
            ).stdout
    print("Preceding marked degree: m b s systems variables rank_in rank_out")
    for row, item in zip(log.splitlines(), expected, strict=True):
        m, r, b, num, _peak, dim, ri, ro, res = map(int, row.split())
        assert (m, r, b, num) == item and dim == ri + ro and res == 0
        print(m, b - 1, r - b, num, dim, ri, ro)


def run():
    global slots
    if not __debug__:
        raise RuntimeError("Assertions required")
    preceding()
    print("m s ell D q variables outgoing incoming marked_image multiplicity")
    for slots, first, upper in ((3, 3, 61), (4, 0, 481)):
        action.cache_clear()
        total = 0
        for ell in range(1 + (slots - 1) * (slots - 2) // 2):
            for t in range(first, 9 - slots):
                if slots == 4 and (
                    (t == 0 and ell) or (t == 4 and ell < 3) or (t == 3 and not ell)
                ):
                    continue
                total += test(t, ell)
        print("Removed", total, "remaining upper", upper - total)
        assert total == {3: 43, 4: 438}[slots]


if __name__ == "__main__":
    run()
