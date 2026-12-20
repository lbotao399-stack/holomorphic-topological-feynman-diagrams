"""Shared exact inputs for the bulk and fibre routes, without a flint dependency."""

from fractions import Fraction
from operator import index

from . import brute


def _integer(value, name, minimum=0):
    if isinstance(value, bool):
        raise TypeError(name + " must be an integer")
    try:
        value = index(value)
    except TypeError as error:
        raise TypeError(name + " must be an integer") from error
    if value < minimum:
        raise ValueError(name + " must be at least " + str(minimum))
    return value


def _rational(value):
    if isinstance(value, (float, complex, bool)):
        raise TypeError("exact rational values are required")
    return Fraction(value)


def source_vectors(graph, sources, H=None):
    """Validate every supplied vertex and component before normalization.

    In particular the conserved root row is checked in full, and unknown
    dictionary vertices cannot be silently discarded by the older helper.
    """
    dimension = None if H is None else _integer(H, "holomorphic dimension")
    if sources is None:
        if dimension not in (None, 0):
            raise ValueError("exact rational source vectors are required when H is positive")
        return [[] for _ in range(graph.nv-1)]
    if isinstance(sources, dict):
        supplied = {}
        for vertex, row in sources.items():
            vertex = _integer(vertex, "original source vertex")
            if vertex >= graph.nv:
                raise ValueError("source vertex outside the original graph")
            supplied[vertex] = list(row)
        rows = list(supplied.values())
    else:
        supplied = [list(row) for row in sources]
        if len(supplied) not in (graph.nv-1, graph.nv):
            raise ValueError("need one source vector per original non-root vertex, or per vertex")
        rows = supplied
    if dimension is None:
        dimension = len(rows[0]) if rows else 0
    for row in rows:
        if len(row) != dimension:
            raise ValueError("every supplied source row, including the root, must have H components")
        for value in row:
            _rational(value)
    return [[_rational(value) for value in row]
            for row in brute.sources(graph, supplied, H=dimension)]
