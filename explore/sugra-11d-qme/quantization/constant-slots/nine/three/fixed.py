"""Direct highest-wave columns of prescribed content."""

from base import *
from functools import lru_cache
from itertools import combinations, product
from collections import defaultdict


@lru_cache(32768)
def content(widths, counts, last=()):
    width = widths[0] if widths else 0
    if not width:
        return ((),) if not any(counts) else ()
    avail = [i for i, k in enumerate(counts) if k]
    out = []
    left = len(widths) - 1
    for X in combinations(avail, width):
        if any(x > y for x, y in zip(last, X)):
            continue
        if any(c > left and i not in X for i, c in enumerate(counts)):
            continue
        K = tuple(c - int(i in X) for i, c in enumerate(counts))
        num = sum(1 << i for i in X)
        out.extend((num,) + z for z in content(widths[1:], K, X))
    return tuple(out)


@lru_cache(32)
def cols(a, orders):
    n = len(orders)
    widths = tuple(sum(x > j for x in a) for j in range(max(a)))
    neg = tuple(-x for x in reversed(a) if x < 0)
    out = []
    for y in f["tableaux"](neg, n, True):
        free = set().union(*y)
        opts = [
            (None,) if i in free else tuple(j for j in range(n) if j != i and orders[j])
            for i in range(n)
        ]
        tail = tuple(64 + sum(1 << i for i in X) for X in y)
        for label in product(*opts):
            counts = tuple(c - label.count(i) for i, c in enumerate(orders))
            if min(counts) < 0:
                continue
            cards = content(widths, counts)
            if not cards:
                continue
            end = tail + tuple(
                128 + 6 * i + j for i, j in enumerate(label) if j is not None
            )
            out.extend(
                " ".join(map(str, (len(card) + len(end), *card, *end)))
                for card in cards
            )
    return out


f["mdata"].__globals__["cols"] = cols
