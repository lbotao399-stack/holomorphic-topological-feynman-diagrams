"""Planar four-loop square and pair moments at four balanced probes."""

import json
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path

here = Path(__file__).resolve().parent
order_six = here.parents[3] / "five-d-cs-costello/order-six"
graphs = (0, 3, 12, 16, 23, 35)
probes = (
    ((1, 0), (0, 1), (1, 1), (-2, -2)),
    ((1, 0), (-1, 0), (0, 1), (0, -1)),
    ((1, 0), (0, 1), (-2, -1), (1, 0)),
    ((1, 0), (0, 1), (-2, 1), (1, -2)),
)


def minors(probe):
    assert all(sum(col) == 0 for col in zip(*probe, strict=True))
    return tuple(
        probe[i][0] * probe[j][1] - probe[i][1] * probe[j][0]
        for i, j in ((0, 1), (1, 2), (2, 0))
    )


def extract(sectors):
    pairs = {
        s["kind"]: tuple(map(Q, s["normalized"])) for s in sectors if s["rank"] == 4
    }
    assert set(pairs) == {"square", "pair"}
    return pairs["square"] + pairs["pair"]


def historical(index, graph):
    if index == 0:
        file = order_six / f"quadratic/graph{graph:02}.json"
        return extract(json.loads(file.read_text())["sectors"])
    assert index == 1
    file = order_six / "planar/squares.json"
    return extract(json.loads(file.read_text())[str(graph)]["sectors"])


def run():
    sys.path.insert(0, str(order_six / "quadratic"))
    import calculate as quad

    ordinary, original = quad.color_modes, quad.probe
    assert len(quad.colors) == 50 and tuple(map(tuple, original)) == probes[0]

    def leading(graph):
        result = []
        for sources, channels in ordinary(graph):
            top = [(k, w) for k, w in channels if k[1] == 4]
            if top:
                result.append((sources, top))
        return result

    with tempfile.TemporaryDirectory() as directory:
        exe = Path(directory) / "quadratic"
        subprocess.run(
            [
                "g++",
                "-O3",
                "-std=c++17",
                "-fsanitize=signed-integer-overflow",
                "-fno-sanitize-recover=all",
                str(quad.HERE / "quadratic.cpp"),
                "-o",
                exe,
            ],
            check=True,
        )
        quad.color_modes = leading
        try:
            for i, probe in enumerate(probes):
                quad.probe = probe
                assert tuple(g for g in range(50) if leading(g)) == graphs
                for g in graphs:
                    worker = quad._BulkPeriodWorker(timeout=600)
                    try:
                        data = quad.calculate(g, exe, worker)
                    finally:
                        worker.close()
                    values = extract(data["sectors"])
                    if i < 2:
                        assert values == historical(i, g)
                    print("probe", *minors(probe), "graph", g, *values, flush=True)
        finally:
            quad.color_modes = ordinary
            quad.probe = original


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run()
