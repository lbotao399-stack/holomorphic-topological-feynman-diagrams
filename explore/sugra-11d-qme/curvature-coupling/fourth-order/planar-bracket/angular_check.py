"""Independent scalar, symmetry, signed-record and full polynomial controls."""

import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import networkx as nx
from flint import fmpq

sys.path.insert(0, str(Path(__file__).resolve().parent))
from angular import Collector
from soft_core import graphs, period
from soft_double import CTX, basis, combi, edges, plan, shuffle

HERE = Path(__file__).resolve().parent


def orbit(i, alpha):
    core = [(p[0], p[-1]) for p in graphs[i]["chains"]]
    graph = nx.Graph(core)
    index = {frozenset(e): j for j, e in enumerate(core)}
    for move in nx.isomorphism.GraphMatcher(graph, graph).isomorphisms_iter():
        yield tuple(alpha[index[frozenset((move[u], move[v]))]] for u, v in core)


def control(i, alpha):
    k33 = i == 42
    scalar = tuple(fmpq(x.numerator, x.denominator) for x in period(i, alpha))
    shifts = list(orbit(i, alpha))
    assert len(shifts) == (72 if k33 else 12)
    order = (3, 5, 8, 0, 1, 6, 7, 4)

    def record(a, w):
        return bytes(a[j] - 1 for j in order) + w.to_bytes(16, "little", signed=True)

    with TemporaryDirectory() as tmp:
        path = Path(tmp) / "records"
        factor = 10**55 + 7
        weights = [-(1 << 127), (1 << 127) - 1] + list(range(2, len(shifts)))
        path.write_bytes(b"".join(record(a, w) for a, w in zip(shifts, weights)))
        with Collector(k33) as c:
            assert c.add_file(path, order, [1] * 9, 2, scale=factor) == len(shifts)
            assert len(c) == 1
            assert c.integral() == tuple(x * sum(weights) * factor for x in scalar)
        with Collector(k33, batch_limit=1) as c:
            c.add_file(path, order, [1] * 9, 2, scale=3)
            path.write_bytes(record(alpha, -3 * sum(weights) + 1))
            c.add_file(path, order, [1] * 9, 2)
            assert c.integral() == scalar
        with Collector(k33) as c:
            c.add_file(path, order, [1] * 9, 2, scale=-1)
            c.add_file(path, order, [1] * 9, 2)
            assert c.integral() == (0, 0)
        bad = (
            (13, 1, 1, 10, 9, 2, 8, 8, 10)
            if not k33
            else (12, 4, 4, 11, 11, 5, 5, 5, 5)
        )
        assert sum(bad) == 62
        for buf in (b"?", bytes([32]) * 24, record(bad, 1)):
            path.write_bytes(buf)
            with Collector(k33) as c:
                try:
                    c.add_file(path, order, [1] * 9, 2)
                except ValueError:
                    continue
                raise AssertionError("invalid record accepted")
    print(
        "scalar",
        i,
        *alpha,
        "symmetries",
        len(shifts),
        "signed endpoints, chunks, cancellation, 3 rejections",
        flush=True,
    )


def polynomial(i):
    k33 = i >= 29
    e, f, _, _, _, order = edges(i)
    inputs = plan(i)
    with Collector(k33) as c:
        for j in range(8, 13):
            z = combi(i, inputs, j)
            assert z.context() == CTX
            off = [1] * 9
            off[f] = j + 3
            assert c.add(z, order, off, e) == len(z)
            del z
        n, unique = c.n, len(c)
        result = c.integral()
    row = next(
        line.split()
        for line in (HERE / "soft_double.log").read_text().splitlines()
        if line.startswith(f"off-edge {i} ")
    )
    assert n == int(row[5])
    d = -shuffle[i] * 4 * int(row[3]) * basis()[1]
    actual = tuple(x / d for x in result)
    assert actual == tuple(map(fmpq, row[6:]))
    print("class", i, "monomials", n, "bins", unique, *actual, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    control(32, (4, 10, 11, 7, 6, 11, 3, 3, 7))
    control(42, (5, 6, 8, 6, 8, 6, 7, 7, 9))
    polynomial(29)
    polynomial(16)
