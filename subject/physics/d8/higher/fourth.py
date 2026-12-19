"""Fixed witnesses for the fourth-order D8 equation. See fourth.md."""

from fractions import Fraction
from functools import cache
from itertools import chain, combinations_with_replacement
from math import comb, prod
from pathlib import Path
import subprocess
import sys

import numpy as np
from scipy.sparse import csr_matrix

from dimensions import dimension, sl2, sl3, types, denom
from words import check, diff, line, matrix

P = 19
LANES = 8


def unpack(word):
    traces = word.split("|")
    sizes = tuple(map(len, traces))
    digits = tuple(int(q, 16) for t in traces for q in t)
    assert min(sizes) >= 2 and min(digits) > 0
    assert all(sum(bool(x & (1 << j)) for x in digits) == 4 for j in range(4))
    return sizes, digits


def waves(lines, n):
    colours = [divmod(int(i), 3) for i in next(lines).split()]
    assert len(colours) == n
    directions = []
    for _ in range(LANES):
        v = list(map(int, next(lines).split()))
        assert len(v) == 4 * (n - 4) and max(map(abs, v)) <= 9
        base = [tuple(v[i : i + 4]) for i in range(0, len(v), 4)]
        base += [tuple(int(i == j) for j in range(4)) for i in range(4)]
        directions.append(base)
    return colours, directions


def cases():
    lines = iter(Path(__file__).with_name("words4.txt").read_text().splitlines())
    for header in lines:
        n, sign, rank, residue = map(int, header.split())
        assert 7 <= n <= 13 and sign in (1, -1)
        colours, directions = waves(lines, n)
        rows, words = [], []
        for _ in range(rank):
            i, w = next(lines).split()
            rows.append(int(i))
            words.append(unpack(w))
        assert all(len(w) == n - 1 for _, w in words)
        assert len(set(rows)) == rank and min(rows) >= 0 and 0 < residue < P
        yield n, sign, residue, colours, directions, rows, words


@cache
def monomials(n, degree):
    return sorted(
        combinations_with_replacement(range(n), degree), key=lambda t: t[::-1]
    )


@cache
def times_variable(n, degree):
    """Row indices for multiplying a degree-(degree-1) monomial by x_j."""
    old = monomials(n, degree - 1)
    idx = {t: i for i, t in enumerate(monomials(n, degree))}
    return np.array([[idx[tuple(sorted((*u, j)))] for u in old] for j in range(n)])


def conservation(v):
    """Substitute the last four scales, one largest variable at a time."""
    n = len(v)
    m = n - 4
    directions = np.array(v[:m], dtype="i4")
    mat = np.ones((1, 1), dtype="i4")
    for k in range(1, 17 - n):
        new = np.zeros((comb(m + k - 1, k), comb(n + k - 1, k)), dtype="i4")
        np.fill_diagonal(new, 1)
        for j in range(m, n):
            # Columns having largest variable j. Remove it, substitute
            # its linear expression and multiply the remaining monomial.
            start, end = comb(j + k - 1, k), comb(j + k, k)
            for a, rows in enumerate(times_variable(m, k)):
                new[rows, start:end] -= directions[a, j - m] * mat[:, : end - start]
        mat = new % P
    return csr_matrix(mat)


def coefficients(binary, data, colours, directions, sign, derive):
    n = len(colours)
    terms = []
    for index, w in enumerate(data):
        for scale, (sizes, digits) in diff(w) if derive else [(1, w)]:
            table = [
                [i for i, x in enumerate(digits) if x & (1 << j)] for j in range(4)
            ]
            assert all(len(x) == 4 for x in table)
            terms.append(line([index, scale, len(sizes), *sizes, *chain(*table)]))
    header = line([n, 4, sign, len(data), LANES, len(terms)])
    text = (
        "\n".join(
            [
                header,
                *terms,
                line(chain(*colours)),
                *(line(chain(*v)) for v in directions),
            ]
        )
        + "\n"
    )
    out = subprocess.check_output([binary], input=text.encode())
    return np.frombuffer(out, dtype="u1").reshape(len(data), comb(15, 16 - n), LANES)


def direct(binary, data, colours, directions, sign, mat):
    """Independently evaluate two conserving waves with the scalar program."""
    n = len(colours)
    points, values = [], []
    for v, q in zip(directions, mat.reshape(LANES, -1, len(data)), strict=True):
        x = [1 + (i + 1) ** 2 % 18 for i in range(n - 4)]
        x += [-sum(v[j][i] * x[j] for j in range(n - 4)) % P for i in range(4)]
        if not all(x):
            continue
        # Use small congruent representatives, then conserve exactly.
        p = [tuple((t * a + 9) % P - 9 for a in y) for t, y in zip(x, v, strict=True)]
        for i in range(4):
            p[n - 4 + i] = tuple(
                -sum(y[j] for y in p[: n - 4]) if j == i else 0 for j in range(4)
            )
        points.append(tuple((*c, *y) for c, y in zip(colours, p, strict=True)))
        f = [prod(x[j] for j in z) * prod(x) % P for z in monomials(n - 4, 16 - n)]
        values.append((np.array(f) @ q) % P)
        if len(points) == 2:
            break
    assert len(points) == 2
    got = matrix(binary, 4, data[:4], points, charge=sign)
    assert np.array_equal(got, np.array(values)[:, :4]) and np.any(got)


def tests(binary, colours, directions, sign, words, derive=True):
    n = len(colours)
    maps = [conservation(v) for v in directions]
    step = 1600000 // comb(15, 16 - n)
    blocks = []
    for j in range(0, len(words), step):
        raw = coefficients(
            binary, words[j : j + step], colours, directions, sign, derive
        )
        images = []
        for i, s in enumerate(maps):
            a = s @ np.ascontiguousarray(raw[:, :, i].T, dtype="i4")
            images.append((a % P).astype("u1"))
        blocks.append(np.concatenate(images))
    return np.concatenate(blocks, axis=1)


def determinant(mat):
    # Lazy reduction. An entry awaiting its turn receives at most one
    # addition of size (P-1)^2 per earlier pivot.
    a = np.array(mat, dtype="i4", copy=True)
    n = a.shape[0]
    assert a.shape == (n, n) and n <= 4000 and a.min() >= 0 and a.max() < P
    out = 1
    temp = np.empty((128, n), dtype="i4")
    for i in range(n):
        if not a[i, i] % P:
            swap = i + 1 + int(np.flatnonzero(a[i + 1 :, i] % P)[0])
            a[[i, swap]] = a[[swap, i]]
            out = -out
        pivot = int(a[i, i]) % P
        out = out * pivot % P
        row = (a[i, i + 1 :] % P) * pow(pivot, -1, P) % P
        for j in range(i + 1, n, 128):
            target = a[j : j + 128, i + 1 :]
            buf = temp[: len(target), : len(row)]
            np.multiply(a[j : j + 128, i : i + 1] % P, row, out=buf)
            target -= buf
    return out


def certify(binary, scalar, n, sign, residue, colours, directions, rows, words):
    check(words)
    mat = tests(binary, colours, directions, sign, words)
    direct(scalar, words, colours, directions, sign, mat)
    square = mat[rows, :]
    got = determinant(square)
    assert got == residue
    return len(rows), got, mat


def rank_two(binary):
    assert dimension(12, 4, colour=sl2) == 2
    words = [unpack(w) for w in ["89|6c59|22142", "6824|685181b"]]
    check(words)
    points = [
        [
            (0, 1, 1, 6, -2, -2),
            (1, 0, -4, 2, -3, -2),
            (0, 0, 4, -2, 3, -5),
            (1, 0, 3, 4, -3, -3),
            (0, 1, -3, 5, 4, 6),
            (1, 0, 3, 2, -6, -4),
            (1, 0, -6, 6, -3, 0),
            (0, 1, 6, 3, 5, -2),
            (0, 1, 4, 4, -1, -2),
            (0, 0, -2, -4, -2, -3),
            (0, 1, 1, -4, 3, 3),
            (1, 0, -7, -22, 5, 14),
        ],
        [
            (1, 0, -1, -6, 0, 3),
            (0, 1, 6, 4, -6, -5),
            (0, 1, -3, 5, 1, -2),
            (1, 0, -5, -3, 2, -6),
            (0, 1, 0, -6, -6, 1),
            (1, 0, -1, 4, -1, -5),
            (0, 1, 6, 3, -2, -4),
            (0, 1, -5, -5, 1, 1),
            (1, 0, 4, -2, 2, 3),
            (0, 0, 4, 3, -4, 1),
            (1, 0, -4, -1, 1, -5),
            (0, 0, -1, 4, 12, 18),
        ],
    ]
    got = matrix(binary, 4, words, points, charge=0, sl2=True)
    assert got == [[4, 3], [7, 18]]
    assert determinant(got) == 13
    print("sl2 at 12: dimension 2, incoming test", got, "det 13")


def freedom(binary, base, images):
    lines = iter(Path(__file__).with_name("freedom.txt").read_text().splitlines())
    for n in (8, 11):
        k, det, *extra = next(lines).split()
        assert int(k) == n
        second = waves(lines, n)
        rows = []
        for pair in next(lines).split():
            i, j = map(int, pair.split("-"))
            rows.extend(range(i, j + 1))
        _, _, _, col, vs, _, incoming = base[n, 1]
        words = base[n + 1, 1][-1] + [unpack(w) for w in extra]
        assert all(len(w) == n for _, w in words)
        blocks = []
        for j, sample in enumerate(((col, vs), second)):
            left = tests(binary, *sample, 1, incoming) if j else images.pop(n)
            right = tests(binary, *sample, 1, words, derive=False)
            blocks.append(np.concatenate([left, right], axis=1))
        mat = np.concatenate(blocks)[rows]
        assert determinant(mat) == int(det)
        print("complement at", n, "rank", len(rows), "det", det, *extra, flush=True)
    assert not list(lines)


def constant_cohomology():
    dims = []
    for n in range(9):
        d = sum(Fraction((-1) ** (n - len(t)) * sl3(t), denom(t)) for t in types(n))
        assert d.denominator == 1
        dims.append(int(d))
    assert dims == [1, 0, 0, 1, 0, 1, 0, 0, 1]
    print("constant sl3 cohomology", *dims)


def main(binary, scalar):
    assert all(P % i for i in range(2, 5))
    rank_two(scalar)
    constant_cohomology()
    w = unpack("f6dfb")
    check([w])
    point = [
        (2, 2, 5, -5, -4, 1),
        (1, 0, 4, -2, -5, 5),
        (2, 0, -2, 3, -3, -1),
        (1, 1, 1, -2, -3, 2),
        (0, 1, -5, -4, 3, -5),
        (0, 2, -3, 10, 12, -2),
    ]
    assert matrix(scalar, 4, [w], [point], charge=-1) == [[4]]
    ranks = {(6, -1): 1, (6, 1): 0}
    base, images = {}, {}
    print("sl3 source target sign rank determinant(mod 19)")
    print(5, 6, -1, 1, 4)
    for case in cases():
        n, sign = case[:2]
        assert (n, sign) not in ranks
        base[n, sign] = case
        rank, det, mat = certify(binary, scalar, *case)
        if sign == 1 and n in (8, 11):
            images[n] = mat
        ranks[n, sign] = rank
        print(n - 1, n, sign, rank, det, flush=True)
    for n in range(5, 13):
        incoming = ranks.get((n, 1), 0) + ranks.get((n, -1), 0)
        outgoing = ranks[n + 1, 1] + ranks[n + 1, -1]
        h = dimension(n, 4) - incoming - outgoing
        assert h == {8: 1, 11: 2}.get(n, 0)
        print(
            "sl3 positive arity, cochains, incoming, outgoing, cohomology",
            n,
            dimension(n, 4),
            incoming,
            outgoing,
            h,
            flush=True,
        )
    freedom(binary, base, images)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("replay requires assertions")
    main(*sys.argv[1:])
