"""Rigorous positive real enclosures for the two common adjacent moments."""

from flint import arb, ctx, fmpq as Q
from itertools import product
from pathlib import Path
import json

parts = 14
degree = 42
radius = Q(1, 10)
u, v, w = Q(1047, 298), Q(864, 149), Q(333, 149)
a = Q(1293, 149)
b0 = Q(19872, 894)
c0, cx, cy, cxy = [Q(n, 894) for n in (292032, 58944, 39996, 7684)]
Cterms = (
    cxy * u * v,
    cy * v - cxy * u * v,
    cx * u - cxy * u * v,
    c0 - cy * v - cx * u + cxy * u * v,
)
assert min(*Cterms, b0 - u * v, w, a - v) > 0


def terms(r, q, e):
    s, t = (r, r * q) if e else (r * q, r)
    s2, t2 = s * s, t * t
    z, zs, zt, zst = Cterms
    return [
        (v + u * q * q if e else u + v * q * q) + w * r * r * q * q,
        u * v + (b0 - u * v) * s2 * t2,
        z + zs * s2 + zt * t2 + zst * s2 * t2,
        v + (a - v) * t2,
    ]


def estimate():
    rates = []
    l = Q(1, 2 * parts)
    for i, j, e, k in product(range(parts), range(parts), range(2), range(2)):
        r, q = (2 * i + 1) * l, (2 * j + 1) * l
        x = terms(r + k * l, q + (1 - k) * l, e)
        y = terms(r + k * l + radius * (1 - k), q + (1 - k) * l + radius * k, e)
        z = terms(r - k * l, q - (1 - k) * l, e)
        rates.append(max((v - u) / w for u, v, w in zip(x, y, z)))
    assert max(rates) < Q(1, 5), max(rates)
    assert (u + v + w) * c0 < (Q(16, 5) * u * v) ** 2
    assert 4 * u * v < 84
    assert Q(4, 5) * min(u, v) > 1 and Q(4, 5) * u * v > 16 and Q(4, 5) * v > 4
    assert Q(11, 10) ** 4 < 2
    assert Q(11, 20) ** 2 + Q(12, 25) ** 2 < Q(3, 4) ** 2
    ratio = l / radius
    error = 8 * 40 * ratio ** (2 * degree) / (1 - ratio)
    return max(rates), error


def rule():
    nodes = []
    for k in range(degree):
        x, b = arb.legendre_p_root(degree, k, weight=True)
        assert b > 0
        for i in range(parts):
            nodes.append(((2 * i + 1 + x) / (2 * parts), b / (2 * parts)))
    return nodes


def evaluate():
    result = [arb(0), arb(0)]
    nodes = rule()
    const = arb.pi() / 2
    for r, wr in nodes:
        for q, wq in nodes:
            for e in [0, 1]:
                t = r * q if e else r
                A, B, C, Y = terms(r, q, e)
                root = A.sqrt()
                angle = const - (r * root * C.sqrt() / B).atan()
                first = 4 * u * v * wr * wq * angle / (root * B)
                result[0] += first
                result[1] += first * t * t / Y
    return result


def main():
    chart = json.loads(Path(__file__).with_name("periods5.json").read_text())
    V = chart["pencils"][0][2]
    assert a == Q(chart["shifts"][0])
    assert [[Q(x, V) for x in row] for row in chart["pencils"][:3]] == [
        [u + v + w, 1, 1, 0],
        [c0, cy, cx, cxy],
        [b0, u, v, 1],
    ]
    ctx.prec = 220
    rate, error = estimate()
    out = []
    for z in evaluate():
        width = 10**32
        expanded = z + arb(0, arb(error))
        lower = int((expanded * width).lower().floor().unique_fmpz())
        assert expanded > arb(Q(lower, width)) and expanded < arb(Q(lower + 1, width))
        out.append([lower, lower + 1])
    return dict(
        pieces=parts,
        nodes=degree,
        rate=str(rate),
        error=str(error),
        denominator=width,
        enclosures=out,
    )


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
