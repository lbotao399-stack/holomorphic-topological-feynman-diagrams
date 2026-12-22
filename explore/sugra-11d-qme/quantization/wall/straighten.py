"""Necessary colour shapes for an integrated natural scalar operation in dimension five."""


def partitions(size, bound=None):
    if size == 0:
        yield ()
        return
    for row in range(min(size, bound or size), 0, -1):
        for tail in partitions(size - row, row):
            yield (row,) + tail


def transpose(shape):
    return tuple(sum(row > col for row in shape) for col in range(max(shape)))


def corners(shape):
    for i, row in enumerate(shape):
        if i + 1 == len(shape) or row > shape[i + 1]:
            yield shape[:i] + ((row - 1,) if row > 1 else ()) + shape[i + 1 :]


def shear(colour, n):
    for nu in corners(transpose(colour)):
        a = (nu + (0,) * 4)[:4]
        m = sum(nu) - sum(a)
        sigma = tuple(n - i for i in a[::-1])
        if min(sigma) < 0 or sum(min(2, i) for i in sigma) > m - 1:
            return False
    return True


def area(colour, n):
    for alpha in corners(colour):
        if len(alpha) > n or sum(min(4, i) for i in alpha[: n - 2]) > sum(alpha) - 9:
            return False
    return True


if __name__ == "__main__":
    for n, q in ((6, 16), (6, 17), (6, 18), (7, 18), (7, 19)):
        shapes = list(partitions(q))
        possible = [s for s in shapes if shear(s, n)]
        assert possible == [s for s in shapes if area(s, n)]
        print("n =", n, "q =", q, "permitted shapes", len(possible), "of", len(shapes))
        print(*possible)
    assert not shear((8, 4, 4), 6)
    assert not shear((7, 5, 5), 6)
