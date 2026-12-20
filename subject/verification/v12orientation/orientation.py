"""Direct signed permutations and two radial Jacobians. See orientation.md."""

from fractions import Fraction as Q
from itertools import combinations, product
from math import comb

from exact import block_sign, det, order, sign


def schwinger():
    checked = stokes_disagreements = 0
    for d, real, vertices, m in product(range(5), range(4), range(2, 6), range(1, 9)):
        D = d + real
        if not D:
            continue
        dim = 2 * d + real
        space = dim * vertices
        if space < m * (D - 1):
            continue
        times = [("t", j) for j in range(m)]
        positive = [[(j, i) for i in range(D - 1)] for j in range(m)]
        trial = [("phi", i) for i in range(space - m * (D - 1))]
        original = [a for j in range(m) for a in [times[j], *positive[j]]] + trial
        target = times + [a for edge in positive for a in edge] + trial
        assert sign(m) * order(original, target) == sign(m + (D - 1) * comb(m, 2))
        root_swap = block_sign(
            "TRZ", "TZR", {"T": m, "R": dim * (vertices - 1), "Z": dim}
        )
        assert root_swap == sign(real**2 * (vertices - 1))
        # Move Q through F, dt through the spatial top, X through time top.
        q_past_f = order(list(range(D * m + 1)), [D * m, *range(D * m)])
        dt_past_x = order(list(range(space + 1)), [space, *range(space)])
        swap = block_sign("XT", "TX", {"X": space, "T": m})
        transfer = q_past_f * dt_past_x
        assert transfer == sign(D * m + space)
        total = sign(D * m + real * vertices) * swap * transfer
        assert total == sign(m * space)
        stokes_disagreements += total != sign(m)
        checked += 1
    assert stokes_disagreements
    print(f"WW10 (38)/(40) sign and (50) root swap: {checked} admissible degree tests")
    print(
        f"WW10 (69) printed vs proof's current convention: {stokes_disagreements} parity differences"
    )


def one_edge():
    # Heat scalar and dt coefficient after stripping exp(-z zbar/2t)/pi.
    # Compare dbar(-Q*H) to d_t H from the two product rules separately.
    checked = 0
    for z, t in product((Q(1, 8), Q(1, 2), Q(3, 4), Q(3, 2)), (Q(1, 3), Q(1), Q(5))):
        zbar = z
        base = 1 / (2 * t)
        dt_edge = -zbar / (2 * t**2)
        dbar_dt_edge = -1 / (2 * t**2) + dt_edge * (-z / (2 * t))
        dt_heat = -1 / (2 * t**2) + base * z * zbar / (2 * t**2)
        assert dbar_dt_edge == dt_heat
        assert dt_heat != 0 and dbar_dt_edge != -dt_heat
        # I(dbar Phi) integrates by parts and changes the sign.
        if t == 1 and z < 1:
            assert -dbar_dt_edge > 0 > dt_heat
        # One holomorphic head derivative with the z^2 test.
        actual = z**2 * dt_edge * (-zbar / (2 * t))
        printed = z**2 * dt_edge * (zbar / (2 * t))
        assert actual == -printed == z**4 / (4 * t**3) > 0
        checked += 1
    print(
        f"W21/29, WW10 direct heat derivatives and odd decorations: {checked} exact points"
    )
    print("W21/29, WW10 one edge d=1 d'=0: dbar W = H_L - H_0, printed H_0 - H_L")
    print("W21 Lemma 6 one edge: I(dbar Phi) = -dt I(Phi), printed +dt I(Phi)")
    print("WW10 (50) odd decoration: d_z exp(-z u) = -u exp(-z u), printed +u")


def heat():
    count = 0
    for d, real in product(range(6), range(6)):
        if not d + real:
            continue
        # 1/(2 t) from Q*; 4^a Gamma(a) from the radial integral.
        actual = Q(2 ** (2 * d + real), 2 ** (d + real + 1))
        printed = 2**d
        assert printed == 2 * actual
        # Compare dbar z, dx, dz against interleaved (dbar z, dz), dx.
        pairs = [(letter, i) for i in range(d) for letter in ("bar", "z")]
        dx = [("x", j) for j in range(real)]
        ordinary = [(name, i) for name in ("bar", "z") for i in range(d)]
        wedge = order(ordinary[:d] + dx + ordinary[d:], pairs + dx)
        assert wedge == sign(d * real + comb(d, 2))
        count += 1
    print(f"WW8 heat integration and extracted delta order: {count} dimensions")
    print("WW8 printed kernel / heat integral = 2; d=0 d'=1: sign(x) vs sign(x)/2")


def faces():
    cubes = projective = compositions = cube_bad = projective_bad = 0
    for m in range(1, 10):
        edges = tuple(range(m))
        for r in range(1, m + 1):
            for A in combinations(edges, r):
                B = tuple(i for i in edges if i not in A)
                s = len(B)
                sigma = order(B + A, edges)
                eps = order(A + B, edges)
                assert eps == sigma * sign(r * s)
                first = [int(i in A) for i in edges]

                # Total r or s in its own simplex, all coordinates 1.
                def tangent(block, edges=edges):
                    return [
                        [int(i == j) - int(i == block[0]) for i in edges]
                        for j in block[1:]
                    ]

                # Radial variable first, then A simplex and remaining times.
                cube = det(
                    [first, *tangent(A), *[[int(i == j) for i in edges] for j in B]]
                )
                assert cube == r * eps
                cube_koszul = cube / r * sign((r - 1) * s)
                assert cube_koszul == sigma * sign(s)
                cubes += 1
                cube_bad += cube_koszul != sigma
                if not s:
                    continue
                # Total scale R, ratio u, then A and B simplices. Outward is -du.
                jac = det([[1] * m, first, *tangent(A), *tangent(B)])
                assert jac == r * s * eps * sign(r)
                outward = -jac / (r * s)
                as_product = outward * sign((r - 1) * (s - 1))
                assert as_product == sigma * sign(s)
                projective += 1
                projective_bad += as_product != sigma * sign(r - 1)
                for d in range(1, 7):
                    labels = [(e, i) for e in edges for i in range(d)]
                    ab = [(e, i) for e in A + B for i in range(d)]
                    raw = outward * order(labels, ab) * sign((r - 1) * s)
                    assert raw == sigma ** (d + 1) * sign(d * r * s + m + 1)
                    compositions += 1
    print(
        f"W29 positive cube Jacobians: {cubes}, printed product sign differs in {cube_bad}"
    )
    print(
        f"W30 outward projective Jacobians: {projective}, printed product sign differs in {projective_bad}"
    )
    print(f"W30 edge exterior reorders and signed compositions: {compositions}")


def bridge():
    tested = 0
    for d, a, b, sigma in product(range(1, 8), range(6), range(6), (-1, 1)):
        n = a + b
        r, s = d * a + 1, d * b + 1
        ka, kb = d * (r - a), d * (s - b)
        k = ka + kb
        eps = sign(r * s) * sigma

        # Vertex parity and the two tree characters occur on both sides.
        def conversion(j, l, d=d):
            return sign(j + j * d * l + comb(j, 2) + comb(d, 2) * comb(l, 2))

        # Compare raw F_A F_B du dv with two independent pushforwards.
        separate = block_sign(
            "ABuv", "AuBv", {"A": d * r, "B": d * s, "u": ka, "v": kb}
        )
        raw = (
            sigma ** (d + 1)
            * sign(d * r * s + (r - 1) * s)
            * separate
            * conversion(ka, a)
            * conversion(kb, b)
        )
        common = sign(1 + d * n + comb(k, 2) + comb(d, 2) * comb(n, 2))
        canon = eps ** (d + 1) * sign(comb(d, 2) * a * b)
        assert raw == common * canon
        tested += 1
    print(
        f"W30 corrected composition vs canonical T=0 parity: {tested} loop splits and permutations"
    )


if __name__ == "__main__":
    heat()
    schwinger()
    one_edge()
    faces()
    bridge()
