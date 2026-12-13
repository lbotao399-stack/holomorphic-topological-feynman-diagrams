"""Re-integrate the witness polynomials with a separate scalar implementation."""
from collections import Counter
from functools import lru_cache
from pathlib import Path
import sys

import networkx as nx
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[4] / 'notes/reviews'))
from verify_20261213_w4_family import BETA, decode, require, wheel


@lru_cache(maxsize=131072)
def radial(code, n):
    x = tuple((code >> (3*k)) & 7 for k in range(2*n))
    return wheel.indices(x[:n], x[n:], 8)


def integrate(core, lengths, payload, denominator):
    raw = payload.splitlines()
    digits, valid = decode(core)
    require(len(raw) == len(valid), 'Archive length')
    ii = [j for j, value in enumerate(raw) if value != b'0']
    require(valid[ii].all(), 'Reciprocal support')
    values = [int(raw[j]) for j in ii]
    alpha = np.asarray(lengths)[:, None] + 4 - digits[:, ii]
    require(alpha.min() > 0 and alpha.max() < 8 and (alpha.sum(axis=0) == 40).all(), 'Powers')
    factors = np.ones(len(ii), dtype=np.int64)
    live = list(zip(core, alpha))
    # At most four reductions, so 720^4 is a safe signed 64-bit bound.
    for _ in range(4):
        multiplicities = Counter(e for e, _ in live)
        pair = next((e for e, v in multiplicities.items() if v > 1), None)
        if pair:
            first, second = (k for k, (e, _) in enumerate(live) if e == pair)
            a, b = live[first][1], live[second][1]
            out, power = pair, a+b-8
            factors *= BETA[8-a, 8-b]
        else:
            mid = next((v for v, d in nx.Graph(multiplicities.keys()).degree if d == 2), None)
            if mid is None:
                break
            first, second = (k for k, (e, _) in enumerate(live) if mid in e)
            (e, a), (f, b) = live[first], live[second]
            out, power = tuple(sorted((set(e) | set(f)) - {mid})), a+b
            factors *= BETA[a, b]
        require(power.min() > 0 and power.max() < 8 and factors.min() > 0, 'Beta factors')
        del live[second], live[first]
        live.append((out, power))
        denominator *= 720
    graph = nx.Graph(e for e, _ in live)
    n = len(graph)-1
    require(len(live) == 2*n and nx.is_isomorphic(graph, nx.wheel_graph(n+1)),
            'Terminal scalar graph')
    hub = min(v for v in graph if graph.degree(v) == n)
    graph.remove_node(hub)
    rim, = nx.cycle_basis(graph)
    order = [(hub, v) for v in rim] + list(zip(rim, rim[1:]+rim[:1]))
    powers = dict(live)
    codes = sum(powers[tuple(sorted(e))] << (3*j) for j, e in enumerate(order))
    grouped = Counter()
    for code, f, v in zip(codes.tolist(), factors.tolist(), values, strict=True):
        histogram, scale = radial(code, n)
        grouped[histogram] += f*v*scale
    result = Counter()
    for histogram, integer in grouped.items():
        for weight, scalar in wheel.period(8, histogram):
            result[weight] += integer*scalar
    return ({str(k): str(v / denominator) for k, v in result.items() if v},
            len(raw), len(ii), max(map(abs, values)))
