"""Independent terminal-power checks by a one-star position calculation and scalar beta averages."""

from fractions import Fraction as F
from functools import cache, lru_cache
from hashlib import sha256
from itertools import product
from math import comb, factorial, prod
from pathlib import Path
import json
import sys

from flint import fmpq_mat

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [
    str(ROOT / "explore/circuit-general/cores"),
    str(ROOT / "explore/five-d-cs-costello/order-six/diamonds/chain"),
]
import odd_three_point as position
import sharp
import chain

# The same exact recurrence, with a larger cache at q=39/2.
position._triangle = lru_cache(maxsize=262144)(position._triangle.__wrapped__)
half = F(1, 2)


@cache
def gamma(a):
    n = int(a)
    assert a > 0 and a.denominator in (1, 2)
    if n == a:
        return F(factorial(n - 1))
    return F(factorial(2 * n), 4**n * factorial(n))


def beta(a, b):
    return gamma(a) * gamma(b) / gamma(a + b)


@cache
def block(h, i):
    """Direct signed sum of normalized three-distance moments on a completed square."""
    q = 2 * h + 7 * half
    pairs = []
    for j in range(h + 1):
        a, b = j + 1, 2 * h - j + 1
        z = position.tetrahedron((q - i, a, b), (b, 3 + i, a), q)
        signed = (1 + (j < h)) * (-1) ** j * comb(2 * h, j)
        pairs.append(tuple(signed * c for c in z))
    return tuple(map(sum, zip(*pairs)))


@cache
def squares(s, h, start):
    """Assemble by two beta integrations for each cut and both terminal scale ratios."""
    q = 2 * h + 7 * half
    coeff = [F(1)]
    for r in range(s):
        i = start + r
        a, b = block(h, i)
        coeff = [a * x + b * y for x, y in zip(coeff + [0], [0] + coeff)]
        if r == s - 1:
            continue
        f = 3 + i
        g = q - i - 1
        x, y = q - f, q - g
        # Integrate link lengths and right scale with fixed left resistance.
        factor = beta(1, q - 1) * beta(1, q - 2) * beta(x, y) / (beta(f, x) * beta(g, y))
        coeff = [factor * v for v in coeff]
    return coeff


def local(depth, split, H, receive, send, self_count):
    """Own parallel fraction and direct evaluation of self powers via complementary beta moments."""
    q = H + receive + send + 7 * half
    w = H + send
    if split:
        exponent = w + self_count
        if exponent % 2:
            return F(0)
        scalar = F(2, (exponent + 1) * (exponent + 2)) * beta(3 * half, 3 * half)
        index = w + half
        weight = 1
    else:
        scalar = F(1, (w + 1) * (w + 2))
        index = w + 1
        weight = -1
    # For z=x*d(log U)/dx, write z=1-U(0)/U, then use beta moments.
    scalar *= (
        weight**self_count
        * sum(
            (-1) ** j * comb(self_count, j) * beta(index, q - index + j) for j in range(self_count + 1)
        )
        / beta(index, q - index)
    )
    if not split:
        index += 2
    for j in range(depth):
        if j or not split:
            scalar *= beta(q - index, 5 * half)
            index -= 5 * half
        scalar *= beta(index, 1) * beta(index + 1, 1)
        index += 2
    assert index == w + 3 - depth * half
    return scalar


def terminal(s, m, l, flags, side, k):
    h = s + (m + l - 1) // 2
    ans = [0] * (s + 1)
    for j in range(k + 1):
        if (h + j) % 2:
            continue
        odd = m if m % 2 else l
        first = 1 + odd // 2 + j * int(side == (l % 2))
        receiver = (m, l)[side]
        source = (l, m)[side]
        a = local(receiver, flags[side], h, j, 0, k - j)
        b = local(source, flags[1 - side], h, 0, j, 0)
        sign = (-1) ** (h * (s + 1) + (h + 1) * sum(flags) + j * (s + flags[1 - side]))
        factor = sign * F(factorial(2 * h + 2), 4 ** (h + 1) * factorial(h + 1)) * comb(k, j) * a * b
        for r, y in enumerate(squares(s, (h + j) // 2, first)):
            ans[r] += factor * y
    return tuple(ans)


def filtration():
    """Generate local omission masks by their degree constraints and compare both channels."""
    one = {
        (a, 2 + a - sum(row), *row)
        for a in (0, 1)
        for row in product((0, 1), repeat=4)
        if 0 <= 2 + a - sum(row) <= 1
        and min(row[0] + row[2], row[1] + row[3]) >= a
        and max(row[0] + row[1], row[2] + row[3]) <= 1 + a
    }
    assert len(one) == 16

    @cache
    def tetra(q, g, f, a, b, c, d):
        return position.tetrahedron((g, a, b), (c, f, d), q)

    counts = []
    digest = sha256()
    for k in range(4):
        masks = {tuple(map(sum, zip(*row))) for row in product(one, repeat=k)} if k else {(0,) * 6}
        total = zero = 0
        for H in range(1, 11 - k):
            q = H + k + 7 * half
            for i in range(1, H + 1):
                for a, d, *extra in sorted(masks):
                    if H + 2 * k + 3 - 2 * i - a - d > 0:
                        continue
                    g, f = q - i - a, 3 + i + d
                    z = [F(0)] * 2
                    for j in range(H + 1):
                        powers = tuple(1 + x + y for x, y in zip(extra, (j, H - j, H - j, j)))
                        values = tetra(q, g, f, *powers)
                        for r, x in enumerate(values):
                            z[r] += (-1) ** (H - j) * comb(H, j) * x
                    assert tuple(z) == chain.square(q, H, g, f, tuple(extra)) and not z[1]
                    total += 1
                    zero += not z[0]
                    digest.update(f"{H} {i} {k} {a} {d} {extra} {z[0]}\n".encode())
        counts.append(dict(k=k, masks=len(masks), cases=total, vanishing=zero))
    return dict(counts=counts, scalar_settings=tetra.cache_info().currsize, sha256=digest.hexdigest())


def evaluate():
    counts = {"central": 0, "late": 0, "early": 0}
    digest = sha256()
    for h in range(1, 9):
        for i in range(1, 2 * h + 1):
            a, b = block(h, i)
            assert (a, b) == sharp.local(h, i)
            assert bool(b) == (i <= h + 1)
            counts["early" if i < h else "late" if i > h + 1 else "central"] += 1
            digest.update(f"{h} {i} {a} {b}\n".encode())
    cases = terms = 0
    powers = sha256()
    ranks = {}
    for s in range(1, 6):
        for total in (1, 3, 5):
            for m in range(total + 1):
                l = total - m
                h = s + total // 2
                distance = (m - l - 1) // 2 if m % 2 else (l - m - 1) // 2
                for flags in product(range(1 + int(m > 0)), range(1 + int(l > 0))):
                    cases += 1
                    rows = []
                    K = s + abs(distance - 2)
                    for side in range(2):
                        for k in range(K + flags[side] * (h % 2) + 1):
                            result = terminal(s, m, l, flags, side, k)
                            assert result == sharp.terminal(s, m, l, side, k, flags), (
                                s,
                                m,
                                l,
                                flags,
                                side,
                                k,
                            )
                            powers.update((" ".join(map(str, result)) + "\n").encode())
                            rows.append(list(map(str, result)))
                            terms += 1
                    rank = fmpq_mat(rows).rank()
                    assert rank == s + 1
                    ranks[rank] = ranks.get(rank, 0) + 1
    return dict(
        squares=counts,
        position_monomials=sum(2 * h * (h + 1) for h in range(1, 9)),
        square_sha256=digest.hexdigest(),
        cases=cases,
        terminals=terms,
        ranks=ranks,
        terminal_sha256=powers.hexdigest(),
        filtration=filtration(),
    )


if __name__ == "__main__":
    print(json.dumps(evaluate(), indent=2))
