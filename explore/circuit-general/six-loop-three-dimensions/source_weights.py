"""Complete source-independent integration weights for the 19-edge C^3 child.

The parent is the three-edge-path subdivision of K5.  The six selected
original edges are unsplit parent chains, so cotree subdivision raises their
six scalar powers by one and the denominator from eight to nine.  The
original oriented child has cycle minor -1.  All 683,834 interpolation
monomials, including the zero complement of homogeneous support, are
checked separately in each of the three period channels.
"""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import gcd
from pathlib import Path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent / "six-loop-source-polynomials"
sys.path.insert(0, str(PARENT))

from weights import CHANNELS, EDGES, NewtonGrid, shape_plan
from first_currents import Periods
from k5_bridge import K5Lookup

ALLOCATION = (0, 4, 7)
SELECTED_ORIGINAL = (2, 3, 4, 7, 8, 11)
SELECTED_CORE = (1, 2, 3, 5, 6, 8)
CYCLE_MINOR = -1


def complete_moments(plan, periods):
    """Return all three signed scalar functionals in the Newton lower set."""
    exponents = plan.exponents()
    support = plan.support_mask(exponents)
    original = plan.period_powers(exponents[support]).astype(np.int32)
    order = [next(i for i, edge in enumerate(plan.core_edges)
                  if tuple(sorted(edge)) == e) for e in EDGES]
    powers = original[:, order]
    shifted = powers.copy()
    shifted[:, SELECTED_CORE] += 1
    if (np.any(shifted <= 0) or np.any(shifted >= 9)
            or np.any(shifted.sum(axis=1) != 54)):
        raise ArithmeticError("The complete child support violates projective degree or edge convergence.")
    for size, threshold in ((3, 9), (4, 27)):
        for vertices in combinations(range(5), size):
            edges = [i for i, (u, v) in enumerate(EDGES)
                     if u in vertices and v in vertices]
            if np.any(shifted[:, edges].sum(axis=1) <= threshold):
                raise ArithmeticError("A retained child scalar monomial is divergent.")
    indices = periods.shifted(periods.halves(powers), SELECTED_CORE)
    result = np.zeros((plan.lower_set.M, 3), dtype=object)
    result[support] = CYCLE_MINOR * periods.integers[indices]

    # Independent canonicalization uses weighted vertex signatures, rather
    # than the two-half positional index used in first_currents.Periods.
    lookup = K5Lookup(plan.core_edges, 9)
    shift_in_chain_order = np.array([int(EDGES.index(tuple(sorted(e))) in SELECTED_CORE)
                                    for e in plan.core_edges], dtype=np.int32)
    controls = []
    for i in np.linspace(0, len(indices) - 1, 67, dtype=int):
        powers_in_chain_order = original[i] + shift_in_chain_order
        expected = lookup.period(tuple(map(int, powers_in_chain_order)))
        observed = [Fraction(int(v), d) for v, d in
                    zip(periods.integers[indices[i]], periods.scales)]
        if any(value != expected.get(channel, 0)
               for channel, value in zip(CHANNELS, observed)):
            raise ArithmeticError("Independent level-nine scalar lookup failed.")
        controls.append({"powers_in_chain_order": list(map(int, powers_in_chain_order)),
                         "unsigned_channels": {ch: str(v) for ch, v in zip(CHANNELS, observed)}})
    return result, support, indices, controls


def build(write=False):
    plan = shape_plan(ALLOCATION)
    periods = Periods()
    moments, support, indices, controls = complete_moments(plan, periods)
    grid = NewtonGrid(plan.lower_set)
    record = {
        "schema": "six-loop-three-dimensions-source-weights-v1",
        "parent_shape": "three_edge_path",
        "parent_allocation": list(ALLOCATION),
        "selected_original_edges": list(SELECTED_ORIGINAL),
        "selected_lexicographic_core_edges": list(SELECTED_CORE),
        "cycle_minor": CYCLE_MINOR,
        "child_denominator_level": 9,
        "core_edges": list(map(list, plan.core_edges)),
        "chain_lengths": list(plan.chain_lengths),
        "gauge": plan.gauge,
        "nodes": int(plan.lower_set.M),
        "homogeneous_terms": int(support.sum()),
        "represented_scalar_orbits": len(np.unique(indices)),
        "period_table_sha256": periods.digest,
        "node_digits_sha256": sha256(plan.lower_set.dig.astype("uint8").tobytes()).hexdigest(),
        "independent_scalar_lookups": controls,
        "channels": {},
    }
    for j, channel in enumerate(CHANNELS):
        column = grid.weights(moments[:, j])
        grid.check_moments(column, moments[:, j])
        denominator = periods.scales[j] * grid.scale
        divisor = gcd(denominator, *column)
        denominator //= divisor
        column //= divisor
        payload = ("\n".join(map(str, column)) + "\n").encode("ascii")
        path = HERE / f"source.{channel}.txt.gz"
        if write:
            with path.open("wb") as raw, gzip.GzipFile(
                    filename="", fileobj=raw, mode="wb", mtime=0, compresslevel=6) as stream:
                stream.write(payload)
        elif gzip.decompress(path.read_bytes()) != payload:
            raise ArithmeticError(f"Complete integration weights changed for {channel}.")
        record["channels"][channel] = {
            "denominator": str(denominator),
            "integers_sha256": sha256(payload).hexdigest(),
            "nonzero_weights": int(np.count_nonzero(column)),
            "period_denominator": str(periods.scales[j]),
            "sum_abs_integer_moments": str(sum(map(abs, moments[:, j]))),
            "complete_monomial_equations_checked": int(plan.lower_set.M),
        }
        print(f"{channel}: all {plan.lower_set.M} monomial equations passed; "
              f"{np.count_nonzero(column)} nonzero weights", flush=True)
    payload = json.dumps(record, indent=2) + "\n"
    path = HERE / "source_weights.json"
    if write:
        path.write_text(payload)
    elif path.read_text() != payload:
        raise ArithmeticError("Source-weight metadata changed.")
    return record


def load_weights(plan):
    record = json.loads((HERE / "source_weights.json").read_text())
    if (record["core_edges"] != list(map(list, plan.core_edges))
            or record["chain_lengths"] != list(plan.chain_lengths)
            or record["gauge"] != plan.gauge
            or record["nodes"] != plan.lower_set.M
            or record["cycle_minor"] != CYCLE_MINOR
            or record["selected_lexicographic_core_edges"] != list(SELECTED_CORE)
            or record["node_digits_sha256"] != sha256(
                plan.lower_set.dig.astype("uint8").tobytes()).hexdigest()):
        raise ArithmeticError("The requested source polynomial has different graph conventions.")
    columns = []
    for channel in CHANNELS:
        payload = gzip.decompress((HERE / f"source.{channel}.txt.gz").read_bytes())
        if sha256(payload).hexdigest() != record["channels"][channel]["integers_sha256"]:
            raise ArithmeticError("An integration-weight file changed.")
        column = np.fromiter(map(int, payload.splitlines()), dtype=object)
        if len(column) != plan.lower_set.M:
            raise ArithmeticError("An integration-weight column is incomplete.")
        columns.append(column)
    return columns, record


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    build(write=args.write)
