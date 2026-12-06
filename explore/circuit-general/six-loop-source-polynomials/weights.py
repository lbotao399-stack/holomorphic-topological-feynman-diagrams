"""Source-independent coefficients of the three six-loop K5 kernel polynomials."""
import argparse
import gzip
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations
import json
from math import comb, factorial, gcd, lcm
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
FIBRES = HERE.parent / "series-fibres"
sys.path.insert(0, str(FIBRES))
from run_k5_family import FIXTURES, graph_for
from htk.series import SeriesReduction
from reciprocal import reciprocal_plan

TABLE = HERE.parent / "k5/tables/K5_q8.json"
EDGES = tuple(combinations(range(5), 2))
CHANNELS = ("1", "z3", "z5")


def shape_plan(allocation):
    graph = graph_for(allocation)
    # The reciprocal support depends on the graph. A zero source frame
    # suffices to construct it and avoids imposing any source normalization.
    return reciprocal_plan(SeriesReduction(graph, [[0, 0] for _ in range(graph.nv)]))


def orbit_codes(powers, radix=8):
    """Minimum positional encoding under all 120 vertex permutations."""
    edge_id = {edge: i for i, edge in enumerate(EDGES)}
    positional = np.array([radix**j for j in range(10)], dtype=np.int64)
    permutations_as_weights = []
    for perm in permutations(range(5)):
        image = [edge_id[tuple(sorted((perm[u], perm[v])))] for u, v in EDGES]
        permutations_as_weights.append(positional[image])
    matrix = np.asarray(permutations_as_weights).T.copy()
    return np.concatenate([(rows @ matrix).min(axis=1) for rows in np.array_split(powers, 1 + len(powers)//8192)])


def table_data():
    raw = json.loads(TABLE.read_bytes())
    if raw["q"] != 8 or raw["edges"] != list(map(list, EDGES)) or len(raw["values"]) != 41428:
        raise ArithmeticError("The level-eight K5 table has a different convention or orbit count.")
    codes = orbit_codes(np.asarray([row[0] for row in raw["values"]], dtype=np.int64))
    order = np.argsort(codes)
    if np.any(np.diff(codes[order]) == 0):
        raise ArithmeticError("Duplicate K5 table orbit.")
    triples = [[Fraction(raw["values"][i][2].get(channel, 0)) for channel in CHANNELS] for i in order]
    denominators = [lcm(*(row[j].denominator for row in triples)) for j in range(3)]
    moments = np.array([[int(x * denominator) for x, denominator in zip(row, denominators)]
                        for row in triples], dtype=object)
    return codes[order], denominators, moments


def monomial_orbits(plan, codes):
    exponents = plan.exponents()
    support = plan.support_mask(exponents)
    powers = plan.period_powers(exponents[support])
    order = [next(i for i, edge in enumerate(plan.core_edges) if tuple(sorted(edge)) == e) for e in EDGES]
    powers = powers[:, order]
    if np.any(powers < 1) or np.any(powers >= 8) or np.any(powers.sum(axis=1) != 48):
        raise ArithmeticError("Invalid projective K5 scalar powers.")
    for size, threshold in ((3, 8), (4, 24)):
        for vertices in combinations(range(5), size):
            internal = [j for j, (u, v) in enumerate(EDGES) if u in vertices and v in vertices]
            if np.any(powers[:, internal].sum(axis=1) <= threshold):
                raise ArithmeticError("A source monomial has a divergent period.")
    keys = orbit_codes(powers)
    rows = np.searchsorted(codes, keys)
    if np.any(rows >= len(codes)) or not np.array_equal(codes[rows], keys):
        raise ArithmeticError("Missing scalar period on the homogeneous support.")
    # Independent period interface uses weighted vertex signatures instead
    # of minimum packed codes. Check powers in the original chain order.
    from k5_bridge import K5Lookup
    lookup = K5Lookup(plan.core_edges, 8)
    original = plan.period_powers(exponents[support])
    probes = np.linspace(0, len(rows)-1, 67, dtype=int)
    return support, rows, [(int(rows[i]), lookup.period(original[i])) for i in probes]


class NewtonGrid:
    def __init__(self, lower):
        self.lower = lower
        # For degree k on axis i the same rows with that digit lowered to
        # 0,...,k exist, in matching order. Store row numbers, not coefficients.
        self.lines = []
        for axis, stride in enumerate(lower.stride):
            groups = []
            for k in range(lower.deg + 1):
                source = np.flatnonzero(lower.dig[:, axis] == k).astype(np.int32)
                smaller = [lower.pos_of(lower.cube[source] - (k-j)*stride).astype(np.int32) for j in range(k)]
                groups.append(smaller + [source])
            self.lines.append(groups)
        fac = np.array([factorial(k) for k in range(lower.deg + 1)], dtype=np.int64)
        self.factorials = np.prod(fac[lower.dig], axis=1)
        self.scale = lcm(*map(int, np.unique(self.factorials)))

    def upwards(self, data, matrix, prime=None):
        for groups in self.lines:
            after = np.empty_like(data)
            for k, lower_rows in enumerate(groups):
                result = np.zeros(len(lower_rows[-1]), dtype=data.dtype)
                for j, rows in enumerate(lower_rows):
                    if matrix[k][j]:
                        result += matrix[k][j] * data[rows]
                after[lower_rows[-1]] = result
            data = after if prime is None else after % prime
        return data

    def downwards(self, data, matrix, prime=None):
        for groups in self.lines:
            after = np.zeros_like(data)
            for k, lower_rows in enumerate(groups):
                values = data[lower_rows[-1]]
                for j, rows in enumerate(lower_rows):
                    if matrix[k][j]:
                        after[rows] += matrix[k][j] * values
            data = after if prime is None else after % prime
        return data

    def weights(self, moments, prime=None):
        """Integer weights scaled by self.scale, or unscaled weights modulo prime."""
        # Monomials -> unnormalized Newton moments -> evaluation weights.
        falling = [[1]]
        for k in range(1, self.lower.deg + 1):
            previous = falling[-1]
            falling.append([a - k*b for a, b in zip([0] + previous, previous + [0])])
        differences = [[(-1)**(k-j) * comb(k, j) for j in range(k+1)]
                       for k in range(self.lower.deg + 1)]
        transformed = self.upwards(moments, falling, prime)
        if prime is None:
            transformed *= self.scale // self.factorials
        else:
            factors, index = np.unique(self.factorials, return_inverse=True)
            inverses = np.array([pow(int(d), -1, prime) for d in factors], dtype=np.int64)
            transformed = (transformed * inverses[index]) % prime
        return self.downwards(transformed, differences, prime)

    def check_moments(self, weights, moments, prime=None):
        # Independently sum binomial moments at grid points, then expand
        # each power in binom(x-1,j) by its ordinary finite differences.
        degree = self.lower.deg
        binomial = [[comb(k, j) for j in range(k+1)] for k in range(degree+1)]
        powers = []
        for k in range(degree+1):
            values = [(1+j)**k for j in range(k+1)]
            differences = []
            while values:
                differences.append(values[0])
                values = [y-x for x, y in zip(values, values[1:])]
            powers.append(differences)
        recovered = self.upwards(self.downwards(weights, binomial, prime), powers, prime)
        expected = self.scale * moments if prime is None else moments % prime
        if not np.array_equal(recovered, expected):
            raise ArithmeticError("An exact monomial moment failed.")


def build(shape, allocation, table, write):
    plan = shape_plan(allocation)
    grid = NewtonGrid(plan.lower_set)
    codes, denominators, period_values = table
    support, rows, probes = monomial_orbits(plan, codes)
    for row, expected in probes:
        if any(Fraction(period_values[row, j], denominators[j]) != expected.get(ch, 0)
               for j, ch in enumerate(CHANNELS)):
            raise ArithmeticError("Inconsistent scalar edge order or period lookup.")
    info = {"shape": shape, "core_edges": plan.core_edges, "chain_lengths": plan.chain_lengths,
            "gauge": plan.gauge, "nodes": int(plan.lower_set.M), "homogeneous_terms": int(support.sum()),
            "represented_period_orbits": len(np.unique(rows)), "period_table_sha256": sha256(TABLE.read_bytes()).hexdigest(),
            "independent_period_lookups": len(probes), "variable_edges": list(plan.variable_edges),
            "node_constraints": [[list(axes), bound] for axes, bound in plan.lower_set.constraints],
            "node_digits_sha256": sha256(plan.lower_set.dig.astype("uint8").tobytes()).hexdigest(),
            "channels": {}}
    for j, channel in enumerate(CHANNELS):
        moments = np.zeros(plan.lower_set.M, dtype=object)
        moments[support] = period_values[rows, j]
        weights = grid.weights(moments)
        grid.check_moments(weights, moments)
        denominator = denominators[j] * grid.scale
        common = gcd(denominator, *weights)
        weights //= common
        denominator //= common
        data = ("\n".join(map(str, weights)) + "\n").encode("ascii")
        path = HERE / f"{shape}.{channel}.txt.gz"
        if write:
            with path.open("wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", compresslevel=6, mtime=0) as stream:
                stream.write(data)
        else:
            with gzip.open(path, "rb") as stream:
                if stream.read() != data:
                    raise ArithmeticError(f"Stored weights differ in {path.name}.")
        info["channels"][channel] = {"denominator": str(denominator), "integers_sha256": sha256(data).hexdigest(),
            "nonzero": int(np.count_nonzero(weights)), "period_denominator": str(denominators[j]),
            "sum_abs_integer_moments": str(sum(map(abs, moments)))}
        print(f"{shape}, {channel}: {len(weights)} exact moment equations, {info['channels'][channel]['nonzero']} nonzero weights", flush=True)
    return info


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Regenerate signed integer weights and their manifest.")
    args = parser.parse_args()
    table = table_data()
    records = [build(shape, allocation, table, args.write) for shape, allocation, _ in FIXTURES]
    data = json.dumps(records, indent=2) + "\n"
    path = HERE / "weights.json"
    if args.write:
        path.write_text(data)
    elif data != path.read_text():
        raise ArithmeticError("The weight manifest differs.")


if __name__ == "__main__":
    main()
