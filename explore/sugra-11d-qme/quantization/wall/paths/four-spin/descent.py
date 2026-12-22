"""Independent permutation character and anchored momentum checks for descent.md."""

from collections import Counter
from itertools import permutations, product
from math import prod

from sympy import Matrix


def sign(p):
    return (-1) ** sum(a > b for i, a in enumerate(p) for b in p[i + 1 :])


def cycle_type(p):
    seen = set()
    parts = []
    for j in p:
        if j not in seen:
            k = j
            n = 0
            while k not in seen:
                seen.add(k)
                k = p[k]
                n += 1
            parts.append(n)
    return tuple(sorted(parts, reverse=True))


def skew_character(cycles):
    # Jacobi-Trudi on the permutation representation, evaluated on a conjugacy class.
    rho = (10, 9, 9, 9, 7)
    inner = (7, 3, 3, 3, 1)
    h = [1] + [0] * 14
    for d in cycles:
        for j in range(d, len(h)):
            h[j] += h[j - d]
    result = 0
    for p in permutations(range(5)):
        result += sign(p) * prod(
            h[k] if (k := rho[j] - inner[i] - j + i) >= 0 else 0
            for j, i in enumerate(p)
        )
    assert result == h[1] * h[2]
    return result


def signed_axes():
    # Columns of each matrix are the images of the three oriented complementary
    # coordinate pairs under the two rotations.
    axes = ((-1, -1, 1, 1), (-1, 1, -1, 1), (-1, 1, 1, -1))
    anchored = Matrix([[x - row[3] for x in row[:3]] for row in axes])
    assert abs(anchored.det()) == 16
    for row in axes:
        c = -2 * row[3]
        for d in range(1, 46):
            assert [(x - row[3]) ** d for x in row] == [
                c ** (d - 1) * (x - row[3]) for x in row
            ]
    count = 0
    for p in permutations(range(4)):
        for flips in product((-1, 1), repeat=4):
            if prod(flips) != sign(p):
                continue
            count += 1
            images = []
            for chirality in (-1, 1):
                image = []
                for i in range(1, 4):
                    j, k = p[0], p[i]
                    s = flips[0] * flips[i]
                    if j > k:
                        s *= -1
                        j, k = k, j
                    if j:
                        missing = 6 - j - k
                        s *= chirality * sign((0, missing, j, k))
                        k = missing
                    image.append((k - 1, s))
                assert sign([j for j, _ in image]) * prod(s for _, s in image) == 1
                images.append(image)
            for t, ((i, u), (j, v)) in enumerate(zip(*images)):
                assert i == j
                # The axis signs are characters of complementary pairs. Ordering
                # the pairs by their second entry 1,2,3 matches the rows above.
                assert all(axes[t][k] == u * v * axes[i][p[k]] for k in range(4))
    print("oriented signed permutations", count, "anchored shifts through 45")


def main():
    signed_axes()
    counts = Counter(cycle_type(p) for p in permutations(range(4)))
    total = 0
    for cycles, n in sorted(counts.items()):
        value = skew_character(cycles)
        total += (-1) ** (4 - len(cycles)) * n * value
        print("cycles", cycles, "size", n, "skew character", value)
    assert total == 0
    print("alternating multiplicity", total // 24)


if __name__ == "__main__":
    main()
