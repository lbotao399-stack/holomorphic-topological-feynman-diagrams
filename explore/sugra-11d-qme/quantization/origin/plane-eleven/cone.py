"""Three ordered pairs when the smallest coefficient is at least 22."""

from itertools import product
from pathlib import Path
from runpy import run_path

from flint import fmpq_mat

lib = run_path(
    str(Path(__file__).with_name("variable.py")), init_globals={"trivariate": True}
)
A, G, C = lib["ctx"].gens()
Transfer, minor, zero = (lib[k] for k in ("Transfer", "minor", "zero"))


def matrix(f, q, K):
    r, c = f.basis(q - 1, K), f.basis(q, K)
    return [[f.column(q, t).get(w, zero) for t in c] for w in r]


def check(p, y, s):
    # Nonnegative arguments are the excess over 22 and the successive gaps.
    h = p.compose(-21 - A - G, 21 + A + C - y - 5 * s, -21 - A)
    v = h(0, 0, 0)
    assert v and all(k * v > 0 for k in h.coeffs())
    return h.total_degree(), len(h)


def main():
    print(
        "F y then (degree, number of terms) in the two degree-one minors and the degree-zero minor"
    )
    for F, y in product((2, 3), repeat=2):
        f = Transfer((A, C), (0, F + y), (F,))
        m = matrix(f, 2, 8)
        d = matrix(f, 1, 8)
        keys = f.basis(1, 8)
        r = [i for i, (k, v) in enumerate(keys) if k == 2 and sum(v) < 6]
        assert (len(keys), len(d), len(m[0]), len(r)) == (15, 9, 6, 6)
        out = minor(d, list(range(9)), [i for i in range(15) if i not in r])
        inc = minor(m, r, list(range(6)))
        f = Transfer((A, C, 1), (0, F + y + 2, 6), (F, 2), True, ((0, 1, 2),))
        d = matrix(f, 1, 7)
        cols = lib["pivs"](fmpq_mat([[h(-43, 21, -19) for h in r] for r in d]))
        assert len(d) == len(cols) == 36
        tail = minor(d, list(range(36)), cols)
        print(F, y, check(out, y, 0), check(inc, y, 0), check(tail, y, 1))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    main()
