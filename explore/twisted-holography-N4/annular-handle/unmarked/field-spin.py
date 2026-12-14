"""Exterior weights and nonzero normalized contacts for field-spin.md."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, factorial as fact
import json


def supports():
    # Tangent vectors, normal vectors, tangent barred forms, normal barred forms.
    weights = (-1, 1, 0, 0, 0, -1, 1, 0, 0, 0)
    full = Counter()
    angular = Counter()
    for slots in product(range(2), repeat=10):
        w = sum(x * y for x, y in zip(weights, slots))
        full[w] += 1
        if not any(slots[5:7]):
            angular[w] += 1
    assert max(map(abs, full)) == 2 and max(map(abs, angular)) == 1
    return {
        "all": dict(sorted(full.items())),
        "no_tangent_barred_forms": dict(sorted(angular.items())),
    }


def exterior(n, d):
    length = n + d
    private = 1 if length % 2 else 2
    # Include the ghost multiplier xi as a member of the first private group.
    choices = []
    for mask in range(1 << (2 * private + 1)):
        i = mask % 2 ** (private + 1)
        j = mask // 2 ** (private + 1)
        # The preserving rescalings within each private group give zero weight.
        if any((i >> k & 1) != (i & 1) for k in range(1, private + 1)):
            continue
        if any((j >> k & 1) != (j & 1) for k in range(1, private)):
            continue
        # Reflect the two off-diagonal colors.
        if (i + j) % 2:
            continue
        choices.append((mask, (i & 1) + (j & 1)))
    valid = []
    for mask, load in choices:
        for shared in range(1 << (2 * length)):
            if any((shared >> (2 * k) & 3).bit_count() != load for k in range(length)):
                continue
            if not mask and not shared:
                continue
            weight = sum(shared >> (2 * k + 1) & 1 for k in range(length))
            # At most one diagonal ghost survives substitution of one eta.
            valid.extend([weight] + [weight - j for j in range(n + 1)])
    assert sorted(valid) == sorted([length] + list(range(d, length + 1)))
    return len(valid)


def commutator(i, v):
    # Coordinates in Pauli matrices divided by two.
    j = (i + 1) % 3
    k = (i + 2) % 3
    ans = [0] * 3
    ans[k] = v[j]
    ans[j] = -v[k]
    return ans


def color(n):
    # Divide twice the trace by i^(n+1) throughout.
    angle = 0 if n % 2 else 1
    for pos in range(n + 1):
        path = [2] * pos + [0] + [2] * (n - pos)
        values = []
        for reverse in (0, 1):
            left, right = (2, angle) if reverse else (angle, 2)
            v = [int(j == right) for j in range(3)]
            for c in reversed(path):
                v = commutator(c, v)
            values.append(v[left] * (-1) ** ((n + 1) * reverse))
        wanted = (-1) ** (1 + (n + 1) // 2)
        assert values == [wanted if pos == n else 0, wanted if pos == 0 else 0]


def moment(n, d):
    # Independent factors of p_m: the odd fan variables, last one from a
    # triangle with weight b^(n-1).  Compute both E p^k and E(1-p)^d.
    ans = F(0)
    for k in range(d + 1):
        m = F(fact(n + 1) * fact(k), fact(n + k + 1))
        for j in range(1, n):
            m *= F(n - j + 1, n - j + 1 + k)
        expected = F(
            fact(k) * fact(k + 1) * fact(n) * fact(n + 1), fact(n + k) * fact(n + k + 1)
        )
        assert expected == m
        ans += (-1) ** k * comb(d, k) * m
    assert ans > 0
    return ans


def contact(n, d):
    return moment(n, d) * F(fact(n + d), fact(d) * fact(n) * fact(n + 1))


def main():
    weights = sum(exterior(n, d) for n in range(1, 5) for d in range(5))
    for n in range(1, 21):
        color(n)
        for d in range(25):
            contact(n, d)
    assert contact(1, 3) == F(4, 5)
    assert contact(2, 2) == F(43, 60)
    assert contact(2, 3) == F(21, 20)
    print(
        json.dumps(
            {
                "tensor_weights": supports(),
                "surviving_exterior_weights": weights,
                "oriented_pauli_chains": sum(2 * (n + 1) for n in range(1, 21)),
                "positive_fan_moments": 500,
                "responses_without_phase_or_tau": [
                    [str(contact(n, d)) for d in range(6)] for n in range(1, 7)
                ],
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
