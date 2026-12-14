"""Raw triangle and direct Q1 Q0 tests for quantum-class.md."""

from fractions import Fraction as F
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb, factorial
import json


def eps(colors):
    if len(set(colors)) != 3:
        return 0
    return (-1) ** sum(i > j for i, j in combinations(colors, 2))


def scalar_triangle(d):
    # Two path orders, two ghost placements. The x derivative acts first.
    # For p<q the simplex integral of p^r q^s is 1/((r+1)(r+s+2)).
    v = F()
    for reverse, swap in product(range(2), repeat=2):
        for j in range(d + 2):
            if j == 0:
                continue
            a, b = j - 1, d + 1 - j
            if reverse != swap:
                a, b = b, a
            value = (-1) ** j * comb(d + 1, j) * j
            # Spin and exterior minus signs cancel on exchanging ghosts.
            v += F(value, (a + 1) * (a + b + 2))
    # Fan factor 1/2 and ghost coefficient -g^2. The two hits and trace
    # normalization are divided out, with color still included.
    color = sum(eps((3, 1, k)) * eps((3, k, 1)) for k in range(1, 4))
    v *= -F(color, 2)
    assert v == (F(-2, d + 2) if d % 2 == 0 else F())
    return v


def trace_factor(r, s):
    # Differentiate the two fundamental traces on gamma1=gamma2=t3.
    # beta1 hit leaves (gamma2)^(2s+1), with just one permitted position.
    def test(exponent):
        return sum(v ** (exponent + 1) for v in (F(1, 2), F(-1, 2)))

    a = sum(test(2 * r - 1) for _ in range(2 * r)) / (2 * r)
    b = test(2 * s + 1)
    assert a * b == F(1, 4 ** (r + s))
    return a * b


def odd(s):
    return 1 - (s.bit_count() & 1)


def wedge(a, b):
    return (-1) ** sum((a >> i & 1) * (b >> j & 1) for i in range(3) for j in range(i))


def primitives(d):
    # Bit masks are the supports in Z_S = [theta^S] C.  Three ordered
    # adjoint letters are contracted with epsilon_{ABC}.
    for slots in combinations_with_replacement(product(range(8), range(d + 1)), 3):
        if sum(x for _, x in slots) != d:
            continue
        if any(sum(s >> i & 1 for s, _ in slots) != n for i, n in enumerate((2, 2, 1))):
            continue
        if any(not odd(s) and slots.count((s, x)) > 1 for s, x in slots):
            continue
        yield tuple(zip(*slots))


@cache
def split_and_hit(s):
    # Direct Q1 Q0, with common factors removed.  Q0 first expands
    # one primitive letter into the product C^2. Q1 then hits two
    # letters, leaving two scalar spectators and two ghost endpoints.
    result = []
    for slot, target in enumerate(s):
        for a in range(8):
            if a & target != a:
                continue
            b = target - a
            # Odd derivation at 'slot', crossing theta^target to read
            # Z_target, then moving Z_a through theta^b.
            sig = (-1) ** (
                sum(map(odd, s[:slot])) + target.bit_count() + odd(a) * b.bit_count()
            ) * wedge(a, b)
            u = s[:slot] + (a, b) + s[slot + 1 :]
            for i, j in permutations(range(4), 2):
                if u[i] ^ u[j] != 7:
                    continue
                if sorted(u[k] for k in range(4) if k not in (i, j)) != [1, 2]:
                    continue
                # Each hit on Z_v leaves the theta complement from
                # prod(theta-theta'). Scalar spectators are even.
                pair = sig
                for v in [u[i], u[j]]:
                    pair *= (-1) ** v.bit_count() * wedge(v, 7 - v)
                left, right = sorted([i, j])
                pair *= wedge(7 - u[left], 7 - u[right])
                # Ghost color 1 on both outputs, scalar color 3 on
                # both unhit inputs.  Sum both adjoints and internal edge.
                contraction = 0
                for A, B, R, z in product(range(1, 4), repeat=4):
                    c = tuple(A if k == i else B if k == j else 3 for k in range(4))
                    contraction += (
                        eps((A, 1, R))
                        * eps((B, R, 1))
                        * eps(c[:slot] + (z,) + c[slot + 2 :])
                        * eps((z,) + c[slot : slot + 2])
                    )
                if not contraction:
                    continue
                for sign in (1, -1):
                    p = tuple(
                        sign if k == i else -sign if k == j else 0 for k in range(4)
                    )
                    q = p[:slot] + (p[slot] + p[slot + 1],) + p[slot + 2 :]
                    result.append((pair * contraction, q))
    return result


def raw(d):
    count = terms = 0
    for s, k in primitives(d):
        # Every x derivative is on the incident momenta after Q0.
        # In the triangle transfer the two opposite endpoint momenta
        # get scaled together by 1-r-s. Its degree-d integral is
        # 1/((d+1)(d+2)). Both ghost orders have the same spin sign
        # after moving xi,eta to the reference order.
        row = []
        for c, p in split_and_hit(s):
            row.append(c * p[0] ** k[0] * p[1] ** k[1] * p[2] ** k[2])
        assert sum(row) == 0
        count += 1
        terms += sum(bool(x) for x in row)
    return count, terms


@cache
def centered(d, l):
    # Independent uniform p,q on [-1/2,1/2], after summing paths.
    def moment(i):
        return F() if i % 2 else F(1, (i + 1) * 2**i)

    return sum(
        (-1) ** i * comb(d, i) * moment(l + i) * moment(d - i) for i in range(d + 1)
    )


def translated(D):
    diag = []
    for d in range(4, D + 1, 2):
        k = D - d
        for l in range(k + 1):
            # Integrate -d/dP[P^k(Q-P)^(d+1)] with P=z+pt,Q=z+qt.
            v = (d + 1) * centered(d, l)
            if l:
                v -= l * centered(d + 1, l - 1)
            v *= comb(k, l)
            assert v == F(comb(k, l) * (1 + (-1) ** l), (d + 2) * 2**l)
            if l == 0:
                diag.append(v)
    assert all(diag)
    return len(diag)


def main():
    triangles = [scalar_triangle(d) for d in range(33)]
    assert triangles[4] == F(-1, 3)
    cubic = [raw(d) for d in range(0, 17, 2)]
    charge = {
        (r, s, d): trace_factor(r, s) * triangles[d]
        for r, s, d in product(range(1, 9), range(8), range(4, 33, 2))
    }
    assert all(charge.values())
    print(
        json.dumps(
            {
                "triangle_over_g_squared_tau_squared_and_loop_scale": list(
                    map(str, triangles)
                ),
                "cubic_counts_and_nonzero_terms_at_even_D_0_to_16": cubic,
                "all_cubic_tests": sum(c[0] for c in cubic),
                "all_nonzero_summands": sum(c[1] for c in cubic),
                "nonzero_marked_responses": len(charge),
                "descendant_rank_at_weight_two_D_4_to_32": [
                    translated(D) for D in range(4, 33)
                ],
                "first_in_units_of_g_squared_over_32_pi_squared": str(
                    charge[(1, 0, 4)]
                ),
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
