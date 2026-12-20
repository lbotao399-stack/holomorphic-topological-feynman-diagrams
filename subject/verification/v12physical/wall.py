"""Ordered wall and tangential heat rows, independent of the graph evaluator."""

from itertools import product
from math import comb, prod

from flint import fmpq as Q
from flint import fmpq_mat as Matrix


def rows(h, times, omit, sigmas=()):
    # Root h for the complex variables. All real coordinates are integrated.
    m = h + 1
    wall = m if sigmas else 0
    width = h * m + wall
    matrix = Matrix(width, width)
    for e in range(m):
        i, j = e, (e + 1) % m
        block = e * (h + bool(wall))
        if e != omit:
            dt = wall + h * h + e - int(e > omit)
        if wall:
            matrix[block, i] = 1
            matrix[block, j] = -sigmas[e]
            if e != omit:
                # At u_j=j+1. The full determinant must discard every such term.
                matrix[block, dt] = Q(-(i + 1) + sigmas[e] * (j + 1), 2 * times[e])
            block += 1
        for mu in range(h):
            for v in range(h):
                matrix[block + mu, wall + v * h + mu] = int(v == i) - int(v == j)
            if e != omit:
                # Identity external source matrix. Centered edge means at exponent -|z|²/(4t).
                matrix[block + mu, dt] = -4 * (
                    int(mu <= e < h) - Q(sum(times[mu:h]), sum(times))
                )
    return matrix.det()


def sector(time, eta):
    # Exact angular measure in the two one-reflection images.
    # The transformed quadrant occupies angle acos(A_01/sqrt(A_00 A_11)).
    total = 0
    for s, t in product((-1, 1), repeat=2):
        b = Matrix([[1, -s], [-t, 1]])
        if not b.det():
            continue
        a = b.transpose() * Matrix([[Q(1, time[0]), 0], [0, Q(1, time[1])]]) * b
        assert a[0, 0] == a[1, 1] and b.det() > 0
        cosine = a[0, 1] / a[0, 0]
        angle = {Q(-1, 2): Q(2, 3), Q(0): Q(1, 2), Q(1, 2): Q(1, 3)}[cosine]
        total += (eta[0] if s == -1 else eta[1]) * angle / 2
    return total


def main():
    wall_cases = projection_cases = facet_cases = 0
    for h in range(1, 7):
        m = h + 1
        times = [j * j + 2 for j in range(m)]
        sign = (-1) ** (h * comb(m, 2))
        for eta in product((-1, 1), repeat=m):
            projected = prod((1 + eta[j] * eta[j - 1]) // 2 for j in range(m))
            assert projected == int(len(set(eta)) == 1)
            projection_cases += 1
        for omit in range(m):
            bare = rows(h, times, omit)
            assert bare
            # Convert each -dt wedge P to P, insert the Leibniz sign, and
            # interleave vertex volumes. The i^H and pi^H are factored out.
            facet = (-1) ** (h * h + (h - 1) * comb(h, 2) + omit) * bare
            oriented = (-1) ** (h * h * comb(h, 2)) * facet
            volume = (-1) ** comb(h, 2) * (-2) ** h
            assert oriented / (volume * 4**h) == Q(times[omit], sum(times) * 2**h)
            facet_cases += 1
            for sigmas in product((-1, 1), repeat=m):
                observed = rows(h, times, omit, sigmas)
                assert observed == sign * (1 - prod(sigmas)) * bare
                wall_cases += 1
        print(
            "H",
            h,
            "ordered wall sign",
            sign,
            "ordered heat 1/H! in units (2 pi i)^(-H)",
        )
    print(
        "Physical wall determinants",
        wall_cases,
        "thermal facets",
        facet_cases,
        "projections",
        projection_cases,
    )
    halfline = sector((3, 1), (1, -1))
    assert halfline == Q(1, 6) and sector((1, 3), (1, -1)) == -halfline
    assert sector((1, 1), (1, -1)) == 0
    assert all(sector((3, 1), (eta, eta)) == Q(eta, 2) for eta in [-1, 1])
    print("Mixed C2 plain value", halfline, "projected value 0")


if __name__ == "__main__":
    main()
