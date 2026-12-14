"""Check exact polynomial values against the original 16-edge current map."""

from math import prod
from flint import fmpq, fmpq_mat
import sys, subprocess
from random import Random
import numpy as np
from generator import (
    BULK,
    ROWS,
    mons,
    primes,
    graph_data,
    table,
    order,
)

sys.path.insert(0, str(BULK.parents[2] / "notes/reviews"))
from verify_20261213_bulk3_angular import original


def validate(i, shape, coeff):
    edges = list(map(tuple, ROWS[i]["edges"]))
    graph = [[] for _ in range(12)]
    for u, v in edges:
        graph[u].append(v)
        graph[v].append(u)
    chains = []
    for u in range(8):
        for v in sorted(graph[u]):
            path = [u, v]
            while path[-1] >= 8:
                (w,) = set(graph[path[-1]]) - {path[-2]}
                path.append(w)
            if path[-1] > u:
                chains.append(path)
    assert len(chains) == 12
    check = original(i)
    C = fmpq_mat(graph_data(ROWS[i])[:5])
    reader = table["readers"][i]
    selected = reader["rows"]
    inverse = fmpq_mat([[int(v) for v in r] for r in reader["inverse"]])
    pins = graph_data(ROWS[i])[-4:]
    sub = fmpq_mat(
        [
            [
                C[k // 3, e] * (int(k % 3 == j) - int(j == 3))
                for j, (e, a, b) in enumerate(pins)
            ]
            for k in selected
        ]
    )
    assert sub.det() == reader["determinant"] and abs(sub.det()) == 1
    assert inverse * sub == fmpq_mat(
        [[int(a == b) for b in range(4)] for a in range(4)]
    )
    p = primes[0]
    sign = []
    for k, weights in enumerate(shape):
        # Distinct off-grid shares, ordered from the first endpoint.
        fractions = [None] * 4
        times = [None] * 16
        for chain, R in zip(chains, weights):
            cuts = [0] + sorted(1 + ((7 * v + 3 * k) % 17) for v in chain[1:-1]) + [18]
            for v, a in zip(chain[1:-1], cuts[1:-1]):
                fractions[v - 8] = a
            for u, v, a, b in zip(chain, chain[1:], cuts, cuts[1:]):
                times[edges.index(tuple(sorted((u, v))))] = fmpq((b - a) * R, 18)
        value, current = check(times)
        # Direct the last segment of each chain in increasing core order.
        last = []
        for chain in chains:
            u, v = chain[-2:]
            index = edges.index(tuple(sorted((u, v))))
            last.append([current[index, j] * (1 if u < v else -1) for j in range(3)])
        T = fmpq_mat([[a * r for a, r in zip(row, weights)] for row in C.tolist()])
        crl = T * fmpq_mat(last)
        marked = inverse * fmpq_mat([[crl[j // 3, j % 3]] for j in selected])
        for j, (e, _, _) in enumerate(pins):
            assert marked[j, 0] == fmpq(fractions[j] * weights[e], 18)
        U = (T * C.transpose()).det()
        direct = value * U**3 * weights[-1] / prod(times)
        x = fractions + [18]
        scaled = (
            sum(
                int(c) * prod(a**b for a, b in zip(x, e))
                for c, e in zip(coeff[k], mons)
            )
            % p
        )
        expect = (
            int(direct.numerator)
            * pow(int(direct.denominator), -1, p)
            * pow(18, 11, p)
            % p
        )
        assert (scaled**2 - expect**2) % p == 0, (i, k, scaled, expect)
        if expect:
            sign.append(1 if scaled == expect else -1)
        if len(sign) == 2:
            break
    assert len(sign) == 2 and sign[0] == sign[1], (i, sign)
    return k + 1, sign[0]


def point_check(i, exe):
    rng = Random(5151 + i)
    shape = [[rng.randrange(1, 6) for _ in range(12)] for _ in range(16)]
    data = " ".join(
        map(str, [0] + sum(graph_data(ROWS[i]), []) + [len(shape)] + sum(shape, []))
    ).encode()
    coeff = np.frombuffer(
        subprocess.check_output([exe], input=data), dtype=np.uint32
    ).reshape(len(shape), 625)
    return validate(i, shape, coeff[:, order])
