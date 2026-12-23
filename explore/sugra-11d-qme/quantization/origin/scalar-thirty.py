"""The scalar normal character and the three conserving-wave ranks at weight 30."""

from collections import Counter, defaultdict
from itertools import combinations, permutations
from pathlib import Path
from subprocess import check_output
from tempfile import TemporaryDirectory


def monomials(j):
    for x in range(j + 1):
        for y in range(j - x + 1):
            yield x, y, j - x - y


def character():
    table = [[defaultdict(int) for _ in range(34)] for _ in range(7)]
    table[0][0][0, 0, 0] = 1
    for w in range(1, 34):
        coeff = Counter()
        for v in monomials(w + 1):
            for i in range(3):
                q = list(v)
                q[i] -= 1
                coeff[tuple(q)] += 1
        coeff.subtract(monomials(w))
        assert min(coeff.values()) >= 0 and sum(coeff.values()) == (w + 2) * (w + 4)
        for (x, y, z), count in coeff.items():
            if max(x, y, z) > 18:
                continue
            for _ in range(count):
                for h in range(6, 0, -1):
                    for prior in range(h - 1, 34 - w):
                        old = table[h - 1][prior]
                        if not old:
                            continue
                        dest = table[h][prior + w]
                        for (i, j, k), mult in old.items():
                            a, b, c = x + i, y + j, z + k
                            if a <= 19 - h and b <= 19 - h and c <= 19 - h:
                                dest[a, b, c] += mult

    def invariant(h, j):
        ans = 0
        for subset in combinations(range(3), j):
            for perm in permutations(range(3)):
                weight = tuple(10 + int(i in subset) + perm[i] - i for i in range(3))
                sign = (-1) ** sum(
                    perm[i] > perm[k] for i, k in combinations(range(3), 2)
                )
                ans += sign * table[h][30 + j][weight]
        return ans

    for h in range(7):
        group = [invariant(h, j) for j in range(4)]
        total = group[3] - group[2] + group[1] - group[0]
        print("length", h, "translations", *group, "integrated", total, flush=True)
        assert total == (0, 0, 0, 0, 1, 148, 9244)[h]
        if h < 3:
            assert not any(group)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    character()
    with TemporaryDirectory() as d:
        binary = Path(d) / "thirty"
        source = Path(__file__).resolve().parent / "scalar-eighteen.cpp"
        check_output(
            [
                "c++",
                "-std=c++20",
                "-O3",
                "-DSCALAR_THIRTY",
                str(source),
                "-o",
                str(binary),
            ]
        )
        print(check_output([str(binary)], text=True), end="")
