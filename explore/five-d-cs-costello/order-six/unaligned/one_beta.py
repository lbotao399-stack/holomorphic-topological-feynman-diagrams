"""Fourth-root shuffle and series product certificate for the last angular constant."""

from itertools import product
from collections import Counter
from flint import fmpz_mat


def words(n):
    # z denotes dy/y, digit j denotes i^j dy/(1-i^j y).
    for w in product("z0123", repeat=n):
        if w[0] != "0" and w[-1] != "z":
            yield "".join(w)


def stuff(w):
    a = 0
    b = 0
    z = []
    for k in w:
        a += 1
        if k != "z":
            z.append((a, (int(k) - b) % 4))
            a = 0
            b = int(k)
    return tuple(z)


def uns(w):
    a = 0
    v = ""
    for k, j in w:
        a = (a + j) % 4
        v += "z" * (k - 1) + str(a)
    return v


def sh(a, b, st):
    if not a or not b:
        yield a + b
        return
    for c in sh(a[1:], b, st):
        yield a[:1] + c
    for c in sh(a, b[1:], st):
        yield b[:1] + c
    if st:
        x, y = a[0]
        u, v = b[0]
        for c in sh(a[1:], b[1:], st):
            yield ((x + u, (y + v) % 4),) + c


def shuffle(a, b):
    return Counter(sh(a, b, False))


def quasi(a, b):
    return Counter(uns(c) for c in sh(stuff(a), stuff(b), True))


L = {
    "s": {"z": 1},
    "x": {"1": 1, "3": -1},
    "c": {"0": 1, "2": -1},
    "t": {"0": 1, "2": 1, "1": -1, "3": -1},
}


def expand(w, letters):
    if not w:
        return {"": 1}
    return {
        k + r: a * b
        for k, a in letters[w[0]].items()
        for r, b in expand(w[1:], letters).items()
    }


def sub(d, e, c=1):
    for k, v in e.items():
        d[k] -= v * c


def rows(n):
    for i in range(1, n // 2 + 1):
        for a in words(i):
            for b in words(n - i):
                if i * 2 == n and a > b:
                    continue
                r = shuffle(a, b)
                sub(r, quasi(a, b))
                yield r
    # Shuffle with one logarithmic factor. The two divergent words cancel.
    for w in words(n - 1):
        r = shuffle("0", w)
        sub(r, quasi("0", w))
        yield r


def conj(w):
    return w.translate(str.maketrans("13", "31"))


basis = {w: i for i, w in enumerate(w for w in words(4) if w < conj(w))}


def vec(r):
    a = [0] * len(basis)
    for w, v in r.items():
        if not v:
            continue
        if w < conj(w):
            a[basis[w]] += v
        elif w > conj(w):
            a[basis[conj(w)]] -= v
    return a


def target():
    # Expand 3K - 6 J(sssx) - 2 J(xx) J(sx) after removing a common -i.
    t = Counter()
    for w, k in [("sxtc", 3), ("sctx", 3), ("stcx", 6), ("stxc", 6), ("sssx", -6)]:
        sub(t, expand(w, L), -k)
    for w, n in shuffle("xx", "sx").items():
        sub(t, expand(w, L), -2 * n)
    return vec(t)


if __name__ == "__main__":
    m = list(map(vec, rows(4)))
    assert len(m) == 456 and len(m[0]) == 182
    assert fmpz_mat(m).rank() == fmpz_mat(m + [target()]).rank() == 162
    print(
        "456 identities on 182 conjugate pairs. Rational rank before and after adjoining the identity is 162."
    )
