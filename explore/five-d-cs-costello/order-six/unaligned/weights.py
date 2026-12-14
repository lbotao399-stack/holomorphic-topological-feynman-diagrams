"""Transfer the source polynomials to the four solved or reduced strata."""

from collections import defaultdict
from math import prod
from flint import fmpq
from ibp import boundary, complete, identity, read_routes, targets
import mzero


def weighted():
    width = 22
    terms = defaultdict(lambda: [fmpq(0)] * width)
    for v, *data in targets():
        # v has two odd entries. The unrecorded gamma factor is sqrt(pi).
        scale = prod(map(mzero.gamma, v)) / mzero.gamma(13)
        p = complete(v)
        assert p not in terms
        row = terms[p]
        row[:] = [scale * fmpq(c) for part in data for c in part]
        assert len(row) == width
    for p, b, x, y, j in reversed(list(read_routes())):
        if p not in terms:
            continue
        vec = terms.pop(p)
        if not any(vec):
            continue
        row = identity(b, x, y, j)
        pivot = row.pop(p)
        for u, c in row.items():
            scale = fmpq(-c, pivot)
            dst = terms[boundary(u)[1]]
            for k, y in enumerate(vec):
                if y:
                    dst[k] += scale * y
    out = dict(star={}, m0={}, d0={}, mixed={})
    for u, t in sorted(terms.items()):
        name, p = boundary(u)
        assert name and u == p
        if any(t):
            out[name][p] = tuple(t)
    return out
