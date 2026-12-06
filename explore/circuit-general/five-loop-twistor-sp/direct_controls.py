"""Reintegrate selected original-edge currents as explicit polynomial insertions."""

from fractions import Fraction
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "code"))
from htk import Graph, SPReduction

sources = {
    row["idx"]: row
    for row in map(json.loads, (HERE.parent / "fiveloop/d3_sp_twistor.jsonl").read_text().splitlines())
}
saved = {row["index"]: row for row in json.loads((HERE / "kernels.json").read_text())}
for index, edge, coordinate in ((0, 0, 0), (1, 10, 1), (94, 4, 2), (33, 11, 0)):
    row = sources[index]
    graph = Graph(row["nv"], row["edges"])
    reduction = SPReduction(graph, D=3)
    value = reduction.integrate(row["sources"], powers={(edge, coordinate): 1}, check=2)
    expected = Fraction(saved[index]["currents"][edge][coordinate])
    if value != expected:
        raise ArithmeticError("Independent original-edge moment differs.")
    print(f"Graph {index}, edge {edge}, component {coordinate}: {value}", flush=True)
