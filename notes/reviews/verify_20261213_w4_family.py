"""Re-integrate every archived W4 polynomial. No producer imports or writes."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from math import factorial, prod
from pathlib import Path
from random import Random
import gzip
import json
import sys

import networkx as nx
import numpy as np
from sympy import isprime

BASE = Path(__file__).resolve().parents[2] / 'explore/circuit-general'
sys.path.insert(0, str(BASE / 'cores'))
import wheel

NEW = BASE / 'twistor-completion/cases'
OLD = BASE / 'twistor-wheel-periods'
RAW = BASE / 'fiveloop'


def require(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def original(i, row):
    root = row['O']
    ids = [v for v in range(12) if v != root] + [root]
    edges = sorted(tuple(sorted((ids.index(a), ids.index(b)))) for a, b in row['edges'])
    rng = Random(1000*i+7)
    src = [[0, 0, 0] for _ in ids]
    for node in row['S0']:
        if node != root:
            src[ids.index(node)] = [rng.randint(-3, 3) for _ in range(3)]
    src[-1] = [-sum(col) for col in zip(*src)]
    return edges, src


def is_w4(edges):
    # Collapse each parallel pair immediately by working with a simple graph.
    g = nx.Graph(edges)
    while True:
        mid = next((v for v in sorted(g) if g.degree(v) == 2), None)
        if mid is None:
            return nx.is_isomorphic(g, nx.wheel_graph(5))
        u, v = g[mid]
        g.remove_node(mid)
        g.add_edge(u, v)


def compress(edges):
    g = nx.Graph(edges)
    anchors = sorted(x for x in g if g.degree(x) != 2)
    paths = []
    for a in anchors:
        for b in sorted(g[a]):
            u, v, length = a, b, 1
            while v not in anchors:
                u, v = v, next(t for t in g[v] if t != u)
                length += 1
            if a < v:
                paths.append(((anchors.index(a), anchors.index(v)), length))
    require(len(paths) == 10 and sum(k for _, k in paths) == 16, "Chain shape")
    return tuple(e for e, _ in paths), tuple(k for _, k in paths)


def check_shift(edges, src, shift):
    # A shift along a single chain must preserve both the length and
    # every source-dependent offset of the weighted chain voltage.
    active = {e: s for e, s in zip(edges, shift, strict=True) if s}
    require(active and sum(active.values()) == 0, "Shift length")
    g = nx.Graph(edges)
    for start in g:
        if g.degree(start) == 2:
            continue
        for step in g[start]:
            u, v = start, step
            offset = [0]*3
            voltage = [0]*3
            hits = 0
            while True:
                s = active.get(tuple(sorted((u, v))), 0)
                hits += bool(s)
                voltage = [a+s*b for a, b in zip(voltage, offset)]
                if g.degree(v) != 2:
                    break
                offset = [a+b for a, b in zip(offset, src[v])]
                u, v = v, next(t for t in g[v] if t != u)
            if hits == len(active):
                require(not any(voltage), "Shifted chain voltage")
                return
    raise ArithmeticError("Unsupported shift")


def partitions(n):
    if n == 1:
        yield (0,)
    else:
        for prefix in partitions(n-1):
            for tail in range(max(prefix)+2):
                yield prefix+(tail,)


@lru_cache(maxsize=8)
def decode(core):
    # Full 5^9 enumeration, edge zero is dehomogenized. The remaining
    # 203 vertex partitions include all proper graphic flats.
    codes = np.arange(5**9, dtype=np.int32)
    digits = np.zeros((10, len(codes)), dtype=np.int8)
    for a in range(1, 10):
        digits[a] = codes % 5
        codes //= 5
    digits = digits[:, digits.sum(axis=0) <= 16]
    constraints = {}
    for blocks in partitions(6):
        if not max(blocks):
            continue
        subset = tuple(i for i, (a, b) in enumerate(core) if blocks[a] == blocks[b])
        cap = 5*(5-max(blocks))-len(subset)
        if cap < min(16, 4*len(subset)):
            constraints[subset] = min(cap, constraints.get(subset, 16))
    good = np.ones(digits.shape[1], dtype=bool)
    for subset, cap in constraints.items():
        good &= digits[list(subset)].sum(axis=0) <= cap
    digits = digits[:, good]
    digits[0] = 16-digits.sum(axis=0)
    valid = digits[0] <= 4
    for subset, cap in constraints.items():
        valid &= digits[list(subset)].sum(axis=0) <= cap
    return digits, valid


def triangle(a, b):
    # 6! B(a,b) with 1 <= a,b and a+b <= 7.
    return (720*factorial(a-1)*factorial(b-1))//factorial(a+b-1)


BETA = np.array([[triangle(a, b) if min(a, b) > 0 and a+b <= 7 else 0
                  for b in range(8)] for a in range(8)], dtype=np.int64)


@lru_cache(maxsize=131072)
def wheel_value(code):
    x = tuple((code >> (3*k)) & 7 for k in range(8))
    return wheel.indices(x[:4], x[4:], 8)


def integrate(core, lengths, payload, denominator):
    raw = payload.splitlines()
    digits, valid = decode(core)
    require(len(raw) == len(valid), "Archive length")
    ii = [j for j, value in enumerate(raw) if value != b'0']
    require(valid[ii].all(), "Reciprocal support")
    values = [int(raw[j]) for j in ii]
    alpha = np.asarray(lengths)[:, None] + 4 - digits[:, ii]
    require(alpha.min() > 0 and alpha.max() < 8 and (alpha.sum(axis=0) == 40).all(), "Powers")
    doubled, = [e for e, count in Counter(core).items() if count == 2]
    a, b = alpha[[j for j, e in enumerate(core) if e == doubled]]
    factor = BETA[8-a, 8-b]
    powers = dict(zip(core, alpha))
    powers[doubled] = a+b-8
    middle, = [v for v, d in nx.Graph(powers.keys()).degree if d == 2]
    first, second = [e for e in powers if middle in e]
    a, b = powers.pop(first), powers.pop(second)
    require(factor.min() > 0 and a.min() > 0 and b.min() > 0, "Parallel reduction")
    factor *= BETA[a, b]
    require(factor.min() > 0, "Series reduction")
    merged = tuple(sorted((set(first) | set(second)) - {middle}))
    require(merged not in powers, "Duplicate spoke")
    powers[merged] = a+b
    g = nx.Graph(powers.keys())
    hub, = [v for v, d in g.degree if d == 4]
    g.remove_node(hub)
    rim, = nx.cycle_basis(g)
    require(len(rim) == 4, "Wheel reduction")
    order = [(hub, v) for v in rim] + list(zip(rim, rim[1:]+rim[:1]))
    codes = sum(powers[tuple(sorted(e))] << (3*j) for j, e in enumerate(order))
    grouped = Counter()
    for code, f, v in zip(codes.tolist(), factor.tolist(), values, strict=True):
        histogram, scale = wheel_value(code)
        grouped[histogram] += f*v*scale
    result = Counter()
    for histogram, integer in grouped.items():
        for weight, scalar in wheel.period(8, histogram):
            result[weight] += integer*scalar
    return ({str(k): str(v / (denominator*720**2)) for k, v in result.items() if v},
            len(raw), len(ii), max(map(abs, values)))


def run():
    data = json.loads((RAW/'enum_d3.json').read_text())['twistor']
    original_rows = data['tree'] + data['unicyclic']
    zeros = {}
    for line in (RAW/'source_rank/density_certificates.jsonl').read_text().splitlines():
        r = json.loads(line)
        if r['family'] == 'twistor' and r['density_status'] == 'zero':
            require(r['index'] not in zeros, 'Duplicate zero witness')
            zeros[r['index']] = r
    totals = Counter()
    summary = []
    require(len(original_rows) == 555, 'Original census size')
    for i, row in enumerate(original_rows):
        require(is_w4(row['edges']) == (row['core'] == 'W4'), 'Wheel classification')
        if row['core'] != 'W4':
            continue
        edges, src = original(i, row)
        core, lengths = compress(edges)
        candidates = [d / f'case_{i:03}.json' for d in (OLD, NEW)]
        present = [p for p in candidates if p.exists()]
        require(len(present)+(i in zeros) == 1, f"Missing or duplicate record {i}")
        if i in zeros:
            r = zeros[i]
            require(r['edges'] == list(map(list, edges)) and r['sources'] == src[:-1], "Zero input")
            check_shift(edges, src, r['resistance_shift'])
            totals['zero'] += 1
            summary.append([i, "zero", r['resistance_shift']])
            continue
        path, = present
        r = json.loads(path.read_text())
        require((r['index'], r['core']) == (i, 'W4') and r['original_edges'] == list(map(list, edges))
                and r.get('full_balanced_sources', r.get('sources')) == src, "Original data")
        if path.parent == OLD:
            require(i == 245 and r['chains'] == list(lengths), "Earlier polynomial")
            den, bound = int(r['cleared_denominator']), int(r['height_bound'])
            totals['earlier'] += 1
        else:
            require(r['core_edges'] == list(map(list, core)) and r['period_pole'] == 8, "Core data")
            cert = r['height_certificate']
            den, bound = int(cert['denominator']), int(cert['coefficient_bound'])
            totals['completion'] += 1
        payload = gzip.decompress(path.with_suffix('.txt.gz').read_bytes())
        require(sha256(payload).hexdigest() == r['integer_sha256'], "Archive digest")
        primes = r['primes']
        require(den > 0 and len(primes) == len(set(primes)) and prod(primes) > 2*bound
                and all(isprime(p) and den % p for p in primes), "Reconstruction modulus")
        channels, slots, terms, maximum = integrate(core, lengths, payload, den)
        require(maximum <= bound and slots == r['interpolation_nodes'] and
                terms == r['nonzero_coefficients'] and channels == r['channels'], f"Period {i}")
        totals['coefficient_slots'] += slots
        totals['terms'] += terms
        totals['zeta5'] += int('5' in channels)
        summary.append([i, r['integer_sha256'], channels])
        if len(summary) % 20 == 0:
            print(len(summary), "rows complete", file=sys.stderr, flush=True)
    require(len(summary) == 191 and totals['completion'] == 185 and totals['zero'] == 5, "Coverage")
    return dict(totals, wheel_membership_tests=len(original_rows), total=len(summary), row_digest=sha256(
        json.dumps(summary, sort_keys=True, separators=(',', ':')).encode()).hexdigest())


if __name__ == '__main__':
    print(json.dumps(run(), indent=2, sort_keys=True))
