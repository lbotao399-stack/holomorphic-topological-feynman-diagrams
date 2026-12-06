"""Exact first currents on the thirteen original edges of a six-loop K5 subdivision."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from math import lcm
from pathlib import Path

import numpy as np

from source_polynomial import FAMILY, rational_sources
from weights import CHANNELS, EDGES, FIBRES, HERE, SeriesReduction, graph_for
from core_numerator import primes_for
from core_sample import CoreSampler
from reciprocal import integer_certificate, reciprocal_plan
from htk.graph import Graph
from htk.treeflow import tree_flow

PERIOD_TABLE = HERE.parent / "k5/tables/K5_q9.json"


class Periods:
    """Index the two five-edge halves by their remaining homogeneous weight."""

    def __init__(self):
        data = PERIOD_TABLE.read_bytes()
        self.digest = sha256(data).hexdigest()
        raw = json.loads(data)
        if (
            raw["q"] != 9
            or raw["coverage"] != "complete"
            or raw["edges"] != list(map(list, EDGES))
            or len(raw["values"]) != 136940
        ):
            raise ArithmeticError(
                "Expected the complete K5 level-nine table in lexicographic edge order"
            )
        self.strides = 8 ** np.arange(5, dtype=np.int32)
        codes = np.arange(8**5, dtype=np.int32)
        totals = sum((codes // s) % 8 + 1 for s in self.strides)
        sizes = np.bincount(totals, minlength=55)
        self.rank = np.empty_like(codes)
        for k, size in enumerate(sizes):
            self.rank[totals == k] = np.arange(size)
        lengths = sizes[54 - totals]
        self.offset = np.cumsum(lengths, dtype=np.int32) - lengths
        self.row = np.full(int(lengths.sum()), -1, dtype=np.int32)
        rows = raw["values"]
        powers = np.asarray([r[0] for r in rows], dtype=np.int32)
        numbers = np.arange(len(rows), dtype=np.int32)
        for p in permutations(range(5)):
            image = [EDGES.index(tuple(sorted((p[u], p[v])))) for u, v in EDGES]
            left, right = self.halves(powers[:, image])
            where = self.offset[left] + self.rank[right]
            old = self.row[where]
            if np.any((old != -1) & (old != numbers)):
                raise ArithmeticError("Period orbits overlap")
            self.row[where] = numbers
        if np.count_nonzero(self.row >= 0) != 16049810:
            raise ArithmeticError("Labelled period count differs from the Burnside certificate")
        values = [[Fraction(r[2].get(ch, 0)) for ch in CHANNELS] for r in rows]
        self.scales = [lcm(*(v[j].denominator for v in values)) for j in range(3)]
        self.integers = np.asarray(
            [[v.numerator * (d // v.denominator) for v, d in zip(row, self.scales)] for row in values],
            dtype=object,
        )

    def halves(self, powers):
        return (powers[:, :5] - 1) @ self.strides, (powers[:, 5:] - 1) @ self.strides

    def shifted(self, halves, cotree):
        left, right = halves
        a = sum(int(self.strides[e]) for e in cotree if e < 5)
        b = sum(int(self.strides[e - 5]) for e in cotree if e >= 5)
        rows = self.row[self.offset[left + a] + self.rank[right + b]]
        if np.any(rows < 0):
            raise ArithmeticError("A shifted scalar period is absent")
        return rows


def moment_polynomials(reduction, plan, threads):
    proof = integer_certificate(reduction)
    # One distinguished fraction raises one interval degree from 5 to 6.
    # The barycentric denominator then divides 420 instead of 60.
    denominator = 7 * proof["denominator"]
    bound = 7 * proof["coefficient_bound"]
    sampler = CoreSampler(reduction, threads=threads, fraction_moments=True)
    points, exponents = plan.sample_points(), plan.exponents()
    support = plan.support_mask(exponents)
    powers = plan.period_powers(exponents[support]).astype(np.int32)
    if (
        np.any(powers < 1)
        or np.any(powers > 7)
        or np.any(powers.sum(axis=1) != 48)
        or len(powers) != 518124
    ):
        raise ArithmeticError("Unexpected six-loop homogeneous monomial support")
    # Exclude primes singular for the rational elimination as well as the physical sources.
    excluded = lcm(
        denominator,
        reduction.determinant_factor.denominator,
        *(v.denominator for row in reduction.elimination_rows for v in row),
    )
    modulus, used, integers = 1, [], None
    for p in primes_for(reduction):
        if p <= plan.grid_laplacian_bound or excluded % p == 0 or not sampler.accepts_prime(p):
            continue
        samples = sampler.samples(points, p)
        residues = np.empty((len(powers), 4), dtype=np.int64)
        for j in range(4):
            column = plan.lower_set.newton_to_monomial(samples[:, j], p)
            if np.any(column[~support]):
                raise ArithmeticError("Fraction moment lies outside the proved homogeneous support")
            residues[:, j] = column[support] * (denominator % p) % p
        if integers is None:
            integers = residues.astype(object)
        else:
            delta = ((residues - (integers % p).astype(np.int64)) * pow(modulus, -1, p)) % p
            if np.any(delta):
                integers += modulus * delta.astype(object)
        modulus *= p
        # Center residues at each step. When the coefficients have already
        # stabilized, later primes still verify every coefficient up to the bound.
        integers[integers > modulus // 2] -= modulus
        used.append(p)
        print(f"fraction polynomials: {modulus.bit_length()} certified residue bits", flush=True)
        if modulus > 2 * bound:
            break
    if modulus <= 2 * bound or np.max(np.abs(integers)) > bound:
        raise ArithmeticError("Insufficient reconstruction modulus or violated coefficient bound")
    manifest = dict(
        primes=used,
        modulus=str(modulus),
        coefficient_bound=str(bound),
        denominator=str(denominator),
        grid_points=len(points),
        supported_monomials=len(powers),
        nonzero_counts=[int(np.count_nonzero(c)) for c in integers.T],
    )
    return powers, integers, denominator, manifest


def tree_flows(reduction, plan):
    """Integer or rational corner flows in the traversal fractions of the three split edges."""
    core = Graph(5, plan.core_edges)
    split = [c for c, chain in enumerate(reduction.chains) if chain.length == 2]
    if len(split) != 3 or any(chain.length > 2 for chain in reduction.chains):
        raise ValueError("Expected exactly three length-two chains")
    for tree in combinations(range(10), 4):
        try:
            tree_flow(core, [[0]] * 5, tree)
        except ValueError:
            continue
        cotree = tuple(c for c in range(10) if c not in tree)

        def corner(bits):
            # In each broken chain omit segment 0 with probability x, segment 1
            # with probability 1-x. A full core tree edge retains every segment.
            broken = {reduction.chains[c].edges[0] for c in cotree if c not in split}
            for j, c in enumerate(split):
                if c in cotree:
                    broken.add(reduction.chains[c].edges[1 - bits[j]])
            original_tree = [e for e in range(13) if e not in broken]
            return np.asarray(
                tree_flow(reduction.G, reduction.full_sources, original_tree), dtype=object
            )

        base = corner((0, 0, 0))
        slopes = [corner(tuple(int(k == j) for k in range(3))) - base for j in range(3)]
        for bits in product((0, 1), repeat=3):
            if not np.array_equal(corner(bits), base + sum(w * v for w, v in zip(bits, slopes))):
                raise ArithmeticError("Conditional tree flow is not affine in the three fractions")
        yield cotree, np.asarray([base] + slopes)


def channel_values(values):
    return {ch: str(v) for ch, v in zip(CHANNELS, values)}


def evaluate(shape, sources, periods, threads=4):
    sources = rational_sources(sources)
    graph = graph_for(FAMILY[shape][0])
    reduction = SeriesReduction(graph, sources)
    currents = np.full((13, 2, 3), Fraction(0), dtype=object)
    bare = [Fraction(0)] * 3
    proof = {"zero": "dependent constant columns"}
    if not reduction.zero:
        plan = reciprocal_plan(reduction)
        powers, coeff, denominator, proof = moment_polynomials(reduction, plan, threads)
        order = [
            next(i for i, edge in enumerate(plan.core_edges) if tuple(sorted(edge)) == e) for e in EDGES
        ]
        halves = periods.halves(powers[:, order])
        # At fixed tree the labelled powers are distinct. At most 120 of them
        # share an S5 orbit. Use fixed-width orbit sums only with this bound.
        if 120 * int(np.max(np.abs(coeff))) <= np.iinfo(np.int64).max:
            coeff = coeff.astype(np.int64)
        grouped = np.empty((len(periods.integers), 4), dtype=coeff.dtype)
        total_trees = 0
        for cotree, flows in tree_flows(reduction, plan):
            canonical_cotree = [order.index(e) for e in cotree]
            rows = periods.shifted(halves, canonical_cotree)
            grouped.fill(0)
            for j in range(4):
                np.add.at(grouped[:, j], rows, coeff[:, j])
            keep = np.any(grouped != 0, axis=1)
            integrals = grouped[keep].T.astype(object) @ periods.integers[keep]
            for h, scale in enumerate(periods.scales):
                moments = [Fraction(int(v), denominator * scale) for v in integrals[:, h]]
                bare[h] += moments[0]
                currents[:, :, h] += sum(f * w for f, w in zip(flows, moments))
            total_trees += 1
        if total_trees != 125:
            raise ArithmeticError("Incorrect tree count")
        proof["tree_shifts"] = total_trees
        proof["period_table_sha256"] = periods.digest
    for vertex, row in enumerate(sources):
        for j in range(2):
            for h in range(3):
                divergence = sum(
                    (int(u == vertex) - int(v == vertex)) * currents[e, j, h]
                    for e, (u, v) in enumerate(graph.edges)
                )
                if divergence != row[j] * bare[h]:
                    raise ArithmeticError(f"Nonzero integrated divergence residual at {(vertex, j, h)}")
    return dict(
        shape=shape,
        sources=[[str(x) for x in row] for row in sources],
        edges=list(map(list, graph.edges)),
        bare=channel_values(bare),
        first_currents=[[channel_values(value) for value in edge] for edge in currents],
        certificate=proof,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("shape", choices=FAMILY)
    parser.add_argument(
        "sources", nargs="?", type=Path, help="Eight balanced rational source pairs in JSON"
    )
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument(
        "--bivalent", action="store_true", help="Use the unit frame on the three subdividing vertices"
    )
    parser.add_argument(
        "--write", action="store_true", help="Write the checked historical-source fixture"
    )
    args = parser.parse_args()
    if args.sources and (args.write or args.bivalent):
        parser.error("Use a custom source file or a stored source fixture")
    fixture = json.loads((FIBRES / FAMILY[args.shape][1]).read_bytes())
    sources = json.loads(args.sources.read_bytes()) if args.sources else fixture["full_balanced_sources"]
    suffix = ".currents.json"
    reference = fixture["exact_value"]
    if args.bivalent:
        baseline = json.loads((HERE / "checks.json").read_bytes())[args.shape]
        sources = baseline["bivalent_sources"]
        reference = baseline["bivalent"]["channels"]
        suffix = ".bivalent-currents.json"
    result = evaluate(args.shape, sources, Periods(), args.threads)
    if args.sources:
        print(json.dumps(result, indent=2))
        return
    if result["bare"] != reference:
        raise ArithmeticError("Tree sum failed the independent level-eight bare integral")
    path = HERE / (args.shape + suffix)
    if args.write:
        path.write_text(json.dumps(result, indent=2) + "\n")
    elif result != json.loads(path.read_bytes()):
        raise ArithmeticError(f"Replay differs from {path.name}")
    print(f"{args.shape}: all 26 components and 48 scalar conservation equations verified")


if __name__ == "__main__":
    main()
