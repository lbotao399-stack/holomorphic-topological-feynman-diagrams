"""Direct common endpoint constants for every exceptional mixed pole pair."""

from fractions import Fraction as Q
from functools import cache
from math import comb
from pathlib import Path
import sys, json

sys.path.insert(
    0,
    str(
        Path(__file__).resolve().parents[2]
        / "explore/five-d-cs-costello/order-six/bipartite"
    ),
)
import signed_spoke as reference


def sign(j):
    return -1 if j % 2 else 1


@cache
def odd(m):
    """Constant part of integral x**m dx for odd m, x=tan(theta)."""
    assert m % 2
    return Q(sign((m + 1) // 2), abs(m + 1)) if m != -1 else Q(0)


@cache
def rational(k):
    """Constant part of integral x**(2k+1)/(1+x**2) dx."""
    if k in (0, -1):
        return Q(0)
    if k > 0:
        return odd(2 * k - 1) - rational(k - 1)
    return odd(2 * k + 1) - rational(k + 1)


@cache
def angle(m):
    assert m % 2 == 0
    k = (abs(m + 1) - 1) // 2
    edge = -sign(k) * sum(Q(1, 2 * j + 1) for j in range(k + 1))
    return (edge - rational(m // 2)) / (m + 1)


def integrate(p, q):
    # sin**p cos**q times (arctan(x) if p even else 1), x=tan(theta)
    assert (p + q) % 2 == 0 and p + q <= -2
    degree = -(p + q) // 2 - 1
    primitive = odd if p % 2 else angle
    return sum(comb(degree, j) * primitive(p + 2 * j) for j in range(degree + 1))


def odd_beta(h, u):
    # Decompose as A theta + cos(theta) sum b_j sin(theta)**(2j+1)
    d = (u - 1) // 2
    p = {j + (h - 1) // 2: 2 * sign(j) * comb(d, j) for j in range(d + 1)}
    b = {}
    for j in range(max(p), 0, -1):
        b[j - 1] = -Q(p[j], 2 * j)
        p[j - 1] = p.get(j - 1, 0) - (2 * j - 1) * b[j - 1]
    return p[0], b


def pair(h, r, u):
    assert h % 2 and u % 2 and not r % 2
    a, b = odd_beta(h, u)
    d = r // 2 - 1
    answer = Q()
    for i in range(d + 1):
        p = h + 2 * i - 23
        factor = Q(4 * sign(i) * comb(d, i), h + 2 * i)
        for q in (12 - h - r - u, 14 - h - r - u):
            answer += factor * (
                a * integrate(p, q)
                + sum(c * integrate(p + 2 * j + 1, q + 1) for j, c in b.items())
            )
    return answer


def test():
    allpairs = {}
    for f in range(2, 13, 2):
        rows = []
        for r in range(2, f, 2):
            for u in range(1, f, 2):
                if r + u < f:
                    continue
                h = 13 - f
                result = pair(h, r, u)
                for x, y in ((r, u), (u, r)):
                    z = dict(reference.pair_signed(h, x, 1, y, 1))
                    assert set(z) <= {"", "l", "t"}
                    assert result == z.get("", 0), (h, x, y, z, result)
                rows.append([r, u, str(result)])
        allpairs[f] = rows
    return dict(count=sum(map(len, allpairs.values())), pairs=allpairs)


if __name__ == "__main__":
    print(json.dumps(test(), indent=2))
