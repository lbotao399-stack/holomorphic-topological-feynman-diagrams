"""Open paths at determinant orders nine through eleven. See kostant.md."""

from collections import Counter
from functools import cache
from itertools import combinations, combinations_with_replacement, product


def partitions(cost, start=2):
    """Path lengths have cost length minus one."""
    if cost == 0:
        yield ()
    for i in range(start, min(cost + 1, 5) + 1):
        for tail in partitions(cost - i + 1, i):
            yield (i,) + tail


def paths(q, N, marks):
    n = N - 3
    for ell in range(17, (q + 15) // 2 + 1):
        for lengths in partitions(q - ell):
            if len(lengths) + len(marks) + 1 < n:
                continue
            for d in range(lengths.count(2) + 1):
                extra = lengths[d:]
                sets = [
                    list(
                        combinations_with_replacement(
                            (-1, 0, 1) if k > 2 else (-1, 0), extra.count(k)
                        )
                    )
                    for k in range(2, 6)
                ]
                for b in range(6):
                    L = tuple(sorted(extra + ((b,) if b else ()) + marks))
                    if d + len(L) < n:
                        continue
                    for assignment in product(*sets):
                        charges = sum(assignment, ())
                        m = 15 + d + sum(charges) - b - ell
                        if m < 0 or 5 * n - 2 * d + m < sum(L):
                            continue
                        assert m <= q - 19
                        yield (
                            (n, m, d, L),
                            ell,
                            b,
                            tuple(zip(extra, charges, strict=True)),
                        )


@cache
def strips(shape, L):
    if not L:
        return {shape}
    result = set()
    for rows in combinations(range(5), L[0]):
        mu = tuple(x + (i in rows) for i, x in enumerate(shape))
        if tuple(sorted(mu, reverse=True)) == mu:
            result.update(strips(mu, L[1:]))
    return result


@cache
def possible(h, alpha, degree):
    """Kostant shuffles, using only the odd-row sum in the coefficient module."""
    for I in combinations(range(8), 5):
        if sum(I) - 10 != h:
            continue
        fixed = {i: alpha[r] + i - r for r, i in enumerate(I)}

        def check(i, cap, need, fixed=fixed):
            if i == 8:
                return need == 0
            choices = (fixed[i],) if i in fixed else range(cap + 1)
            return any(
                0 <= x <= cap and check(i + 1, x, need - (x if i % 2 == 0 else 0))
                for x in choices
                if need >= 0
            )

        if check(0, degree, degree):
            return True
    return False


@cache
def types(n, m, d, L):
    degree = 5 * n - sum(L) + m - d
    return {
        alpha
        for mu in strips((0,) * 5, L)
        for alpha in [tuple(n - x for x in reversed(mu))]
        if any(possible(m - j, alpha, degree - j) for j in range(min(3, m) + 1))
    }


def cases(N):
    yield 2 * N + 5, N, ()
    yield 2 * N + 4, N + 1, (3,)
    yield 2 * N + 3, N, (2,)
    for j in range(3):
        yield 2 * N + 3, N + 2, (3, 4) + (1,) * j
    yield 2 * N + 2, N + 1, (2, 3)
    yield 2 * N + 1, N, (2, 2)


def check(N):
    print("determinant", N)
    print("q N marks profiles m0 m1 minimum-margin Kostant-survivors-m2-to-m6")
    all_types = set()
    for q, n, marks in cases(N):
        data = list(paths(q, n, marks))
        seen = {row[0] for row in data}
        count = Counter(m for _, m, _, _ in seen)
        gaps = []
        for k, m, d, L in seen:
            if m <= 1:
                lower = (4 * k - 2 * d - sum(L) + 1) // 2
                upper = 0 if m == 0 else (d + 2) // 3
                assert lower > upper
                gaps.append(lower - upper)
        survivors = {row for row in seen if 2 <= row[1] <= 6 and types(*row)}
        print(
            q,
            n,
            marks,
            len(seen),
            count[0],
            count[1],
            min(gaps, default="-"),
            len(survivors),
        )
        if N == 10:
            for row, ell, b, words in data:
                if row not in survivors:
                    continue
                for alpha in types(*row):
                    token = (q, n, marks, ell, b, words, row[1], row[2], alpha)
                    all_types.add(token)
    if N == 10:
        print("q N marks ell theta other-paths m d spatial-type")
        for key in sorted(all_types):
            print(*key)
        assert {row for row in all_types if row[0] < 25} == {
            (23, 10, (2,), 17, 2, (), 2, 6, (7, 6, 6, 6, 6)),
            (24, 11, (3,), 17, 0, (), 5, 7, (8, 8, 7, 7, 7)),
            (24, 11, (3,), 17, 2, (), 3, 7, (7, 7, 7, 7, 7)),
            (24, 11, (3,), 17, 2, (), 3, 7, (8, 7, 7, 7, 6)),
            (24, 11, (3,), 17, 3, (), 2, 7, (7, 7, 7, 7, 6)),
            (24, 11, (3,), 17, 3, (), 2, 7, (8, 7, 7, 6, 6)),
        }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    for N in [9, 10, 11]:
        check(N)
