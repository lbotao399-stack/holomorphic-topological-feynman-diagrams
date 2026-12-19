"""Exterior-algebra checks of the wall sign. Ordinary derivative factors omitted."""

from functools import cache
from itertools import product

# Letters 0,1,2 are independent odd coefficients. Then come dy, the five
# tangential differentials and the four polyvector generators.
Y = 3
X = tuple(range(4, 9))
ETA = tuple(range(9, 13))
WALL = X + ETA
BULK = (Y,) + WALL
OTHER = 16


def sign(w):
    return (-1) ** sum(x > y for i, x in enumerate(w) for y in w[i + 1 :])


def term(*factors):
    w = ()
    s = 1
    for f in factors:
        if isinstance(f, tuple) and len(f) == 2 and isinstance(f[1], tuple):
            s *= f[0]
            w += f[1]
        else:
            w += f
    assert len(set(w)) == len(w)
    return s * sign(w), tuple(sorted(w))


def contract(i, monomial):
    s, w = monomial
    return s * (-1) ** w.index(i), tuple(x for x in w if x != i)


def extract(top, monomial):
    s, w = monomial
    rest = tuple(x for x in w if x not in top)
    assert set(w) == set(rest + top)
    return s * sign(rest + top), rest


def shifted(w):
    return tuple(j + OTHER if j >= Y else j for j in w)


@cache
def diagonal(src, axis, heat):
    # Expand the unique term of the ten differences which can pair with src.
    occupied = set(src[1]) & set(BULK)
    kernel = term(tuple(i if i in occupied else OTHER + i for i in BULK))
    kernel = kernel[0] * (-1) ** (len(BULK) - len(occupied)), kernel[1]
    if not heat:
        # The coefficient of -k'(y) in divergence times normal gauge fixing.
        kernel = contract(Y, kernel)
    if axis is not None:
        kernel = contract(axis, kernel)
    return extract(shifted(BULK), term(kernel, (src[0], shifted(src[1]))))


def odd(j, w):
    return term((j,) + w if len(w) % 2 == 0 else w)


def split(letters, n):
    for p in product(range(n), repeat=len(letters)):
        yield tuple(
            tuple(x for x, k in zip(letters, p, strict=True) if k == i)
            for i in range(n)
        )


def bulk():
    # Test the identity kernel and each of the two contractions.
    count = 0
    for w, _ in split(BULK, 2):
        for extra in [(), (0,)]:
            src = term(extra, w)
            assert diagonal(src, None, True) == src
            count += 1
    print("closed diagonal", count)
    total = 0
    for eta in split(ETA, 3):
        if any(len(e) == 4 for e in eta):
            continue
        for x in split(X, 3):
            currents = []
            marked = []
            unmarked = []
            for i in range(3):
                axis = next(h for h in ETA if h not in eta[i])
                j = odd(i, x[i] + eta[i] + (axis,))
                src = term((Y,), j)
                phi = contract(axis, j)
                p = diagonal(src, axis, False)
                k = diagonal(src, axis, True)
                assert p == phi
                assert k == term((-1, (Y,)), phi)
                currents.append(phi)
                marked.append(k)
                unmarked.append(p)
            target = extract(WALL, term(*currents))
            for i in range(3):
                factors = unmarked.copy()
                factors[i] = marked[i]
                assert extract(BULK, term(*factors)) == target
                total += 1
    print("one marked edge and two normal propagators", total)


def open_tree():
    # The propagator for the open bracket is the ordered product
    # of differences. Test all terms with the required five-form degree.
    size = 0
    for a, b in split(X, 2):
        u = (0,) + a if len(a) % 2 else a
        v = (1,) + b if len(b) % 2 else b
        coeff, rest = extract(X, term(u, v))
        kernel = term(tuple(i + OTHER if i in a else i for i in X))
        kernel = kernel[0] * (-1) ** len(a), kernel[1]
        assert extract(X + shifted(X), term(kernel, u, shifted(v))) == (-coeff, rest)
        size += 1
    print("open contractions with relative sign minus", size)


def rank():
    for x, u in split(X, 2):
        factors = term((0,), x, u, ETA)
        # The rank jump and the two closed ends put -dy first.
        assert extract(BULK, term((-1, (Y,)), factors)) == extract(WALL, factors)
    print("rank jump orientations", 2 ** len(X))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("checks require assertions")
    bulk()
    open_tree()
    rank()
