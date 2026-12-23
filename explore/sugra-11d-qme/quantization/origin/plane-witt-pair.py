"""Detection at two positions, weight sixty, degree eleven."""

import os
import shlex
import subprocess
import tempfile
from functools import cache
from itertools import combinations
from math import comb
from pathlib import Path
from runpy import run_path

src = Path(__file__).resolve()
prior = run_path(str(src.with_name("plane-witt-mark.py")))
base = prior["base"]
chars = prior["chars"]
bracket = base["bracket"]
gon = base["gon"]
hom = base["hom"]
insert = base["insert"]
sub = base["sub"]
p = base["p"]
ins = prior["ins"]
rank = prior["rank"]
H = prior["H"]
slots = 4
block = 1
Ax = 2


@cache
def poly(t, m, d, lo=0):
    # m independent exponents, t alternating exponents
    if d < 0:
        return ()
    if m:
        return tuple((i,) + u for i in range(d + 1) for u in poly(t, m - 1, d - i))
    if not t:
        return ((),) if not d else ()
    return tuple(
        (i,) + u for i in range(lo, 1 + d // t) for u in poly(t - 1, 0, d - i, i + 1)
    )


@cache
def action(mark, u, j):
    out = {}
    lead = 1 + mark
    t = len(u) - lead
    insert(
        out,
        (u[0] + j,) + u[1:],
        u[0] + (1 - Ax) * (j + 1) + block * (slots - block + t),
    )
    if mark:
        insert(out, (u[0], u[1] + j) + u[2:], u[1] - 2 * (j + 1))
    for i in range(lead, len(u)):
        for shift in range(j):
            x, sg = ins(u[i] + j - shift, u[lead:i] + u[i + 1 :])
            if sg:
                insert(
                    out,
                    (u[0] + shift,) + u[1:lead] + x,
                    sg
                    * (-1) ** (i - lead)
                    * (u[i] + j + 1 + slots if shift == 0 else block),
                )
    return out


def A(row, m):
    out = {}
    for (w, x), z in row.items():
        for i, j in enumerate(w):
            for y, c in action(m, x, j).items():
                insert(out, (w[:i] + w[i + 1 :], y), z * c * (-1) ** i)
    return out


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


@cache
def marked_word(v):
    out = {}
    x, y, *b = v
    for i, a in enumerate(b):
        rest = tuple(b[:i] + b[i + 1 :])
        s = (-1) ** i
        for k in range(block + 1):
            insert(
                out,
                (slots - 1 - k + y + a, (x + k,) + rest),
                s * (-1) ** k * comb(block, k),
            )
        if block != 1:
            continue
        tmp = {(y + a, x, ()): -s}
        for z in rest:
            t = {}
            for (xp, up, w), f in tmp.items():

                def put(ex, eu, e, c, w=w, t=t, xp=xp, up=up, f=f):
                    yb, sg = ins(e, w)
                    if sg:
                        insert(t, (xp + ex, up + eu, yb), f * c * sg * (-1) ** len(w))

                put(0, 0, z, 1)
                for d in range(z):
                    put(d + 1, 0, z - 1 - d, 1)
                    put(d, 1, z - 1 - d, -1)
            tmp = t
        for (xp, up, w), f in tmp.items():
            for k in [0, 1]:
                insert(out, (slots - 1 - k + up, (xp + k,) + w), (-1) ** k * f)
    return out


def mark(row):
    out = {}
    for (w, u), c in row.items():
        for (j, v), f in marked_word(u).items():
            x, sg = ins(j, w)
            if sg:
                insert(out, (x, v), c * f * sg)
    return out


def terms(q, D, t, m):
    for k in gon(q):
        for x in poly(t, m + 1, D - k):
            yield k, x


def check_cycle(row, m):
    br = A(row, m)
    for (v, u), c in row.items():
        for word, j in bracket(v).items():
            insert(br, (word, u), j * c)
    assert not br


def init(m, n, ax):
    global slots, block, Ax
    slots = m
    block = n
    Ax = ax
    marked_word.cache_clear()
    action.cache_clear()


def operations():
    words = []
    for q in range(1, 5):
        for k in gon(q):
            for a, pol in base["operators"](q, k).items():
                for w, c in pol.items():
                    words.append((k, a, c, len(w), *w))
    return (
        str(len(words))
        + "\n"
        + "".join(" ".join(map(str, row)) + "\n" for row in words)
    )


def test(exe, prefix, m, n, a, t, d, count, need):
    # m transverse inputs, second block size n and weight a, t tails.
    init(m, n, a)
    D = 29 + 2 * m - m * (m - 1) // 2 - m * t + d
    q = 8 - m - t
    source = list(terms(q, D, t, 0))
    out = rank(lift({w: 1}, q, 0)[1] for w in source)
    incoming = [lift({w: 1}, q + 1, 0)[1] for w in terms(q + 1, D, t, 0)]
    rank_in = rank([row.copy() for row in incoming])
    x = D - m + 1
    marked = list(terms(q - 1, x, t + 1, 1))
    r = t + 4
    cv = [
        (
            (m - n) * n
            if i == 0 and j == 1
            else m - n
            if i == 0 and j > 2
            else n
            if i == 1 and j > 2
            else 0
        )
        for i, j in combinations(range(r), 2)
    ]
    # The independent mark is at index two. The center has disappeared.
    nums = [r - 1, t + 1, q - 1, need, x, 0, a, 3] + [0] * (t + 1) + cv
    ac = subprocess.run(
        [str(exe)],
        input=prefix + " ".join(map(str, nums)) + "\n",
        text=True,
        capture_output=True,
        check=True,
    ).stdout.splitlines()
    assert len(ac) == need + 1 and int(ac[0].split()[0]) == len(marked)
    images = []
    for line in ac[1:]:
        h = {w: c for w, c in zip(marked, map(int, line.split()), strict=True) if c}
        n0, b = lift(h, q - 1, 1)
        assert not b
        check_cycle(n0, 1)
        y = mark(n0)
        check_cycle(y, 0)
        images.append(project(y, 0))
    gain = rank(incoming + images) - rank_in
    assert gain == need and rank_in + out + gain <= len(source)
    print(m, n, a, t, d, count, len(source), out, rank_in, len(marked), gain)
    return gain * count


def run():
    if not __debug__:
        raise RuntimeError("Assertions required")
    with tempfile.TemporaryDirectory() as td:
        common = src.with_name("plane-witt.cpp").read_text().split("int main()")[0]
        cpp = Path(td) / "pair.cpp"
        cpp.write_text(common + src.with_suffix(".cpp").read_text())
        exe = Path(td) / "pair"
        subprocess.run(
            [
                *shlex.split(os.environ.get("CXX", "c++")),
                "-std=c++20",
                "-O2",
                str(cpp),
                "-o",
                str(exe),
            ],
            check=True,
        )
        prefix = operations()
        extra = prior["marked_profiles"](3, 2, 3)
        L, aa, cc = next(extra)
        assert next(extra, None) is None
        rankexe = Path(td) / "ranks"
        subprocess.run(
            [
                *shlex.split(os.environ.get("CXX", "c++")),
                "-std=c++20",
                "-O2",
                str(src.with_name("plane-witt.cpp")),
                "-o",
                str(rankexe),
            ],
            check=True,
        )
        row = subprocess.run(
            [str(rankexe)],
            input=prefix + "3 6 3 1\n" + " ".join(map(str, [1, L, *aa, *cc])) + "\n",
            text=True,
            capture_output=True,
            check=True,
        ).stdout.strip()
        assert list(map(int, row.split())) == [3, 6, 3, 1, 4186, 4186, 1508, 2678, 0]
        print("Preceding marked degree m=3 b=2 s=3: 4186 = 1508 + 2678")
        print(
            "m n a s d multiplicity variables outgoing incoming marked_variables detected"
        )
        removed = {3: 0, 4: 0}
        for t, n in [(2, 8), (4, 1)]:
            removed[3] += test(exe, prefix, 3, 1, 2, t, 0, 1, n)
        for t, d in [(0, 0), (0, 1), (1, 0)]:
            count = chars["forms"](27 + t - 2 * d)
            removed[4] += test(exe, prefix, 4, 1, 2, t, d, count, 1)
        for a in range(5, 18, 2):
            removed[4] += test(exe, prefix, 4, 2, a, 0, 0, 1, 1)
        removed[4] += test(exe, prefix, 4, 2, 19, 2, 0, 1, 1)
        assert removed == {3: 9, 4: 22}
        print(
            "Removed",
            removed[3],
            removed[4],
            "remaining upper",
            18 - removed[3],
            43 - removed[4],
        )


if __name__ == "__main__":
    run()
