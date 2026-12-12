"""Original oriented graphs for a six-loop kernel on three complex coordinates."""

from fractions import Fraction
from math import prod
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path[:0] = [str(ROOT / "code"), str(HERE.parent / "six-loop-source-polynomials")]

from htk.graph import Graph
from htk.linalg import det
from weights import FIXTURES, graph_for

SHAPE = "three_edge_path"
SELECTED = (2, 3, 4, 7, 8, 11)
CORE_SELECTED = (1, 2, 3, 5, 6, 8)
CHANNELS = ("1", "z3", "z5")


def parent_graph():
    allocation = next(allocation for shape, allocation, _ in FIXTURES if shape == SHAPE)
    return graph_for(allocation)


def child_graph(selected=SELECTED):
    parent = parent_graph()
    positions = {edge: index for index, edge in enumerate(selected)}
    root = parent.root + len(selected)

    def renamed(vertex):
        return root if vertex == parent.root else vertex

    first, second = [], []
    for edge, (tail, head) in enumerate(parent.edges):
        tail, head = renamed(tail), renamed(head)
        if edge in positions:
            vertex = parent.root + positions[edge]
            first.append((tail, vertex))
            second.append((vertex, head))
        else:
            first.append((tail, head))
    return Graph(root + 1, first + second)


def orientation(selected=SELECTED):
    graph = parent_graph()
    minor = det([[row[edge] for edge in selected] for row in graph.cycle_matrix()])
    if minor not in (-1, 1):
        raise ValueError("The selected edges are not a cotree of the parent graph")
    return int(minor)


def balanced_parent_sources(rows):
    if len(rows) != 8 or any(len(row) != 2 for row in rows):
        raise ValueError("Expected all eight balanced original two-component sources")
    if any(isinstance(value, (float, bool)) for row in rows for value in row):
        raise ValueError("Exact rational sources are required")
    rows = [[Fraction(value) for value in row] for row in rows]
    if any(sum(row[j] for row in rows) for j in range(2)):
        raise ValueError("The original two-component sources do not sum to zero")
    return rows


def lifted_sources(rows, charges=(1, 1, 1, 1, 1, 1), old_third=(0, 0, 0, 0, 0, 0, 0)):
    """Retain every old source, six new charges, and seven old third components.

    Only the source at the grounded vertex is set by conservation. The two old
    components at each newly inserted vertex are zero in this declared family.
    """
    rows = balanced_parent_sources(rows)
    if len(charges) != 6 or len(old_third) != 7:
        raise ValueError("Expected six inserted charges and seven old third components")
    if any(isinstance(value, (float, bool)) for value in tuple(charges) + tuple(old_third)):
        raise ValueError("Exact rational sources are required")
    charges, old_third = list(map(Fraction, charges)), list(map(Fraction, old_third))
    result = [rows[i] + [old_third[i]] for i in range(7)]
    result += [[Fraction(0), Fraction(0), charge] for charge in charges]
    result.append(rows[-1] + [-sum(charges) - sum(old_third)])
    if any(sum(row[j] for row in result) for j in range(3)):
        raise ArithmeticError("The original lifted sources lost conservation")
    return result


def split_times(times, ratios, selected=SELECTED):
    if len(times) != 13 or len(ratios) != 6:
        raise ValueError("Expected thirteen parent times and six subdivision fractions")
    times, ratios = list(map(Fraction, times)), list(map(Fraction, ratios))
    if min(times) <= 0 or any(not 0 < ratio < 1 for ratio in ratios):
        raise ValueError("Positive times and fractions strictly between zero and one are required")
    values = list(times)
    for edge, ratio in zip(selected, ratios):
        values[edge] = (1 - ratio) * times[edge]
        values.append(ratio * times[edge])
    return values


def coefficient_factor(charges=(1, 1, 1, 1, 1, 1)):
    return orientation() * prod(map(Fraction, charges))
