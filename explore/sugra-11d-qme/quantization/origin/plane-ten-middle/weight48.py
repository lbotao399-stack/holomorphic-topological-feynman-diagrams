"""The full marked boundary at weight 48 restricted to high tail counts."""

from math import comb
from pathlib import Path
from runpy import run_path

nine = run_path(str(Path(__file__).resolve().parents[1] / "plane-nine" / "weight34.py"))
sg, emit, powers, solve, add, shift, S, inv = (
    nine[k] for k in ("sg", "emit", "powers", "solve", "add", "shift", "S", "inv")
)


def d(row, mark):
    out = {}
    for (pos, a, z), val in row.items():
        assert sum(map(abs, pos)) + a + z == 27 + mark
        c = 23 + sum(i < 0 for i in pos) - mark
        for i, h in enumerate(pos):
            left = pos[:i] + pos[i + 1 :]
            if h < 0:
                emit(out, left, a - h, z, val * sg(i) * c)
            else:
                emit(out, left, a + h, z, val * sg(i) * (a - (h + 1) * (c + 2)))
                if mark:
                    emit(out, left, a, z + h, val * sg(i) * (z - 2 * (h + 1)))
                for j in range(i + 1, len(pos)):
                    w = pos[j]
                    k = w + h if w > 0 else w - h
                    f = w - h if w > 0 else h - w + 1
                    emit(
                        out,
                        (k,) + pos[:i] + pos[i + 1 : j] + pos[j + 1 :],
                        a,
                        z,
                        val * sg(i + j + 1) * f,
                    )
    return out


def swap(row, mark=1):
    out = {}
    for (pos, a, z), v in row.items():
        c = 23 - mark + sum(i < 0 for i in pos)
        for (w, h, r), k in shift(pos).items():
            for i in range(z + 1):
                emit(out, w, h + a + z - i, i, k * v * sg(c + a + z - i) * comb(z, i))
    return out


def J(row):
    # Input has already been alternated in the two unmarked slots.
    out = {}
    for (pos, a, z), v in row.items():
        c = 22 + sum(i < 0 for i in pos)
        U = len(pos)
        # A against the mark, then slot one against the mark.
        for i, h in enumerate(pos):
            if h < 0 and z - h >= 2:
                emit(out, (z - h - 1,) + pos[:i] + pos[i + 1 :], a, 0, v * sg(i + U))
        mult = (c + 3) * inv(c + 1) * (a - (c + 2) * z * inv(2))
        emit(out, pos, a + z - 1, 0, sg(U + 1) * v * mult)
        # Mark as anchor. A against slot one, then slots zero and one fused.
        for (w, k, b), f in shift(pos).items():
            for i, h in enumerate(w):
                if h < 0:
                    for j in range(a + 1):
                        if j - h >= 2:
                            emit(
                                out,
                                (j - h - 1,) + w[:i] + w[i + 1 :],
                                k + z + a - j,
                                0,
                                v * f * sg(c + z + i + U + a - j) * comb(a, j),
                            )
            if a <= 1:
                mult = (k + z) * S(c, b) if not a else -(S(c, b) + S(c, b, 1))
                emit(out, w, k + z + a - 1, 0, v * f * sg(z + U + 1) * inv(2) * mult)
    return out


def basis(j, m):
    for s in range(j - 4 - m, 3 + m, -1):
        n = j - 4 - m - s
        for k in [1, 0] if n else [0]:
            for fields in powers(n - k, 27 + m - k):
                p = fields + ((-1,) if k else ())
                r = 27 + m - k - sum(fields)
                for tail in powers(s, r, 2):
                    b = r - sum(tail)
                    for a in range(b + 1) if m else (b,):
                        row = {}
                        for mask in range(1 << s):
                            h = tuple(
                                -t + ((mask >> i) & 1) for i, t in enumerate(tail)
                            )
                            emit(
                                row,
                                p + h,
                                a + mask.bit_count(),
                                b - a,
                                sg(mask.bit_count()),
                            )
                        yield row


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    for j in (12, 11):
        piv = {}
        n = 0
        for r in basis(j, 0):
            n += 1
            solve(d(r, 0), piv, {})
        print("Unmarked degree, columns, rank", j, n, len(piv))
        assert (n, len(piv)) == {12: (161, 152), 11: (689, 537)}[j]
    preceding = len(list(basis(10, 1)))
    mat = {}
    gains = 0
    for i, r in enumerate(basis(11, 1)):
        if not solve(d(r, 1), mat, r):
            continue
        if i not in (295, 305):
            continue
        assert not d(r, 1)
        add(r, swap(r), -1)
        assert not d(r, 1)
        y = J(r)
        assert not d(y, 0)
        add(y, swap(y, 0), -1)
        assert not d(y, 0)
        assert not solve(y, piv, {})
        gains += 1
        print("Witness, marked support, gain", i, len(r), gains)
    assert len(mat) == preceding == 176 and gains == 2 and len(piv) == 539
    print("Full preceding rank and combined rank", len(mat), len(piv))


if __name__ == "__main__":
    main()
