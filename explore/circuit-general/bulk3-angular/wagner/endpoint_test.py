"""Direct differential checks of every auxiliary Laplace source."""

from math import factorial
from flint import fmpq as Q
import json
from endpoint_ext import prior, sources, laplace, signed


def direct(t):
    u, v, w, a, b = t
    star = prior.star
    P, i, j, d = star.star(8, u, v, w)
    E = star.Rat(P, a + i, b + j, d)
    A, B, D = star.A, star.B, star.D
    X = star.partial(E, 0)
    Y = star.partial(E, 1)
    value = 8 * D * (B * X.p + A * Y.p) + B * star.partial(X, 0).p + A * star.partial(Y, 1).p
    value += (A + B - 1) * star.partial(X, 1).p
    if d > 4:
        value, rem = divmod(value, D ** (d - 4))
        assert not rem
    else:
        value *= D ** (4 - d)
    return {
        (int(x) - i - a - 1, int(y) - j - b - 1, int(k), int(l), int(m)): c
        for (x, y, k, l, m), c in value.terms()
    }


def bubble(p, h):
    """Two-propagator radial convolution coefficient at q=8."""
    assert 1 <= min(p, h) <= max(p, h) <= 7 and p + h > 8
    f = factorial
    return Q(f(7 - p) * f(7 - h) * f(p + h - 9), f(p - 1) * f(h - 1) * f(15 - p - h))


def main():
    all_sources = set()
    lists = []
    for h in range(3, 8):
        E = set(sources(h, (7, 7, 7)))
        all_sources.update(E)
        pure = ladder = 0
        for t in signed(h):
            leaf, w, hub = prior.anchors(t, h)
            if not w:
                assert sum(x > 0 for x in hub) >= 2
                pure += 1
                continue
            order = next(p for p in prior.PERMUTATIONS if hub[p[0]] > 0 and hub[p[1]] == 0)
            tag, gamma = prior.shape(h, prior.permute(t, h, order))
            assert tag[0] == "path" and gamma > 0
            ladder += 1
        lists.append(dict(h=h, sources=len(E), extra_pure=pure, extra_ladders=ladder))
    terms = 0
    for t in sorted(all_sources):
        a = direct(t)
        assert a == laplace(t), t
        terms += len(a)
    ratios = []
    for h in range(2, 8):
        for p in range(max(1, 8 - h), 7):
            value = p * (p - 7) * bubble(p + 1, h)
            if h == 7:
                assert value == Q(-1, 720)
            else:
                assert value == h * (h - 7) * bubble(p, h + 1)
            ratios.append([h, p, str(value)])
    print(
        json.dumps(
            dict(
                by_bridge=lists,
                distinct_sources=len(all_sources),
                terms=terms,
                radial_coefficients=ratios,
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
