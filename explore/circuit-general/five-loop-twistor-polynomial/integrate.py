"""Finite integration of five-loop twistor graphs with polynomial current coordinates."""

from argparse import ArgumentParser
from fractions import Fraction
from functools import cache
from math import isqrt, lcm, prod
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import os
import random
import shutil
import subprocess
import sys

import networkx as nx
import sympy
from flint import fmpq, fmpq_mat, fmpq_mpoly_ctx, nmod_poly

HERE = Path(__file__).resolve().parent
CIRCUITS = HERE.parent
sys.path[:0] = [str(CIRCUITS / "atlas"), str(CIRCUITS / "fiveloop/source_rank")]
from check import input_cases
from polyreduce import FullReduction, lam_dict, sign_dy
from reduce_search import Network, moves
from htk.treeflow import tree_flow


def elimination(graph, sources, seed):
    full, _ = lam_dict(graph, sources)
    network = nx.Graph()
    network.add_nodes_from(range(graph.nv))
    network.add_edges_from(graph.edges)
    net = Network(network, [v for v, value in full.items() if any(value)])
    rng = random.Random(seed)

    @cache
    def finish(mask):
        if mask.bit_count() == graph.nv - 2:
            return ()
        choices = [(v, mode) for v, mode in moves(net, mask) if mode != "Y1"]
        rng.shuffle(choices)
        for v, mode in choices:
            rest = finish(mask | (1 << v))
            if rest is not None:
                return (("S" if mode == "S" else "Y", v),) + rest
        return None

    plan = finish(0)
    if plan is None:
        raise ValueError("This source assignment requires a sourced star.")
    return plan


def chord_map(graph, sources, plan):
    red = FullReduction(graph, plan)
    if any(len(block) != 2 for block in red.el.blocks):
        raise ValueError("This chart must consist of binary resistance fractions.")
    ctx = fmpq_mpoly_ctx.get(tuple(red.el.coords))
    one = ctx.constant(1)
    fractions = red.el.bary_values(dict(zip(red.el.coords, ctx.gens())), one)
    full, h = lam_dict(graph, sources)
    given = {v: [one * fmpq(k.numerator, k.denominator) for k in vec] for v, vec in full.items()}
    reduced = red.el.sources(given, fractions, None, None, polynomial=True)
    currents = red.el.currents({red.fe: reduced[red.pf]}, fractions, None, polynomial=True)
    chord = [currents[e][i] for e in graph.cotree() for i in range(h)]
    if len(chord) != len(red.el.coords) or any(max(p.degrees()) > 1 for p in chord):
        raise ArithmeticError("The original chord map is not square and multiaffine.")
    return red, chord


def projective_dimension(vector):
    factor = next(k for k in vector if k)
    for p in vector:
        if p:
            factor = factor.gcd(p)
    polynomials = [(p // factor).to_dict() for p in vector]
    monomials = sorted(set().union(*polynomials))
    rank = fmpq_mat([[p.get(key, 0) for key in monomials] for p in polynomials]).rank()
    variable_count = sum(any(key[j] for key in monomials) for j in range(len(monomials[0])))
    return min(rank - 1, variable_count)


def degree_bounds(chord, h):
    n = len(chord) // h
    bounds = []
    for j in range(len(chord)):
        b = [p.derivative(j) for p in chord]
        pivot = next((k for k, value in enumerate(b) if value), None)
        if pivot is None:
            return None
        i, component = divmod(pivot, h)
        left = [b[h * k + component] for k in range(n)]
        right = b[h * i:h * (i + 1)]
        for k in range(n):
            for l in range(h):
                if b[h*k+l] * b[pivot] != left[k] * right[l]:
                    raise ArithmeticError("The derivative fails the column rank-one identity.")
        bounds.append(projective_dimension(left) + projective_dimension(right))
    return bounds


def orders(bounds, moments):
    return [max(2, (degree + int(moments) + 2) // 2) for degree in bounds]


def select(graph, sources, moments, seeds):
    best = None
    seen = set()
    for seed in seeds:
        plan = elimination(graph, sources, seed)
        if plan in seen:
            continue
        seen.add(plan)
        red, chord = chord_map(graph, sources, plan)
        bounds = degree_bounds(chord, len(sources[0]))
        if bounds is None:
            raise ValueError("A constant parameter direction makes this density identically zero.")
        cost = prod(orders(bounds, moments))
        if best is None or cost < best[0]:
            best = cost, plan, red, chord, bounds
    return best


def coefficients(chord, bounds, moments):
    d = len(chord)
    rows = []
    squared = [0] * d
    current_bound = 1
    for poly in chord:
        row = {}
        grad = [0] * d
        for exp, value in poly.terms():
            if value.q != 1:
                raise ValueError("Integral source coefficients required for integer reconstruction.")
            value = int(value.p)
            mask = sum(int(x) << i for i, x in enumerate(exp))
            row[mask] = value
            for j, power in enumerate(exp):
                if power:
                    grad[j] += abs(value)
        current_bound = max(current_bound, sum(map(abs, row.values())))
        squared = [old + k*k for old, k in zip(squared, grad)]
        rows.append(row)
    height = prod(isqrt(x-1)+1 for x in squared)
    if moments:
        height *= current_bound
    denominator = prod(lcm(*range(1, k+int(moments)+2)) for k in bounds)
    return rows, denominator, denominator * height


@cache
def gauss(order, prime):
    # Coefficients of the shifted Legendre polynomial on [0,1].
    from math import comb
    coeff = [(-1)**(order-j) * comb(order, j) * comb(order+j, j) for j in range(order+1)]
    roots = sorted(int(x) for x, m in nmod_poly(coeff, prime).roots() if m == 1)
    if len(roots) != order:
        return None
    weights = []
    for x in roots:
        p = nmod_poly([1], prime)
        denominator = 1
        for y in roots:
            if y != x:
                p *= nmod_poly([-y, 1], prime)
                denominator = denominator * (x-y) % prime
        weights.append(sum(int(c)*pow(k+1, -1, prime) for k, c in enumerate(p))
                       * pow(denominator, -1, prime) % prime)
    if any(sum(w * pow(x, k, prime) for x, w in zip(roots, weights)) % prime
           != pow(k+1, -1, prime) for k in range(2*order)):
        raise ArithmeticError("The quadrature failed its exact monomial moments.")
    return roots, weights


def modular_integral(executable, rows, sizes, prime, moments, threads):
    lines = [f"{len(rows)} {prime} {int(moments)} {threads}"]
    for size in sizes:
        nodes, weights = gauss(size, prime)
        lines.append(" ".join(map(str, [size] + nodes + weights)))
    for row in rows:
        lines.append(str(len(row)))
        lines.extend(f"{mask} {value % prime}" for mask, value in sorted(row.items()))
    completed = subprocess.run([str(executable)], input="\n".join(lines)+"\n",
                               text=True, stdout=subprocess.PIPE, check=True)
    values = list(map(int, completed.stdout.split()))
    if len(values) != 1 + int(moments) * len(rows) or any(x < 0 or x >= prime for x in values):
        raise ArithmeticError("Incomplete cubature output.")
    return values


def reconstruct(rows, bounds, denominator, height, sign, executable, moments, threads):
    sizes = orders(bounds, moments)
    needed = set(sizes)
    product = 1
    integers = [0] * (1 + int(moments) * len(rows))
    residues = []
    for prime in reversed(list(sympy.primerange(10000, 65522))):
        if any(gauss(order, prime) is None for order in needed):
            continue
        values = modular_integral(executable, rows, sizes, prime, moments, threads)
        for j, value in enumerate(values):
            delta = ((sign*denominator*value - integers[j]) * pow(product, -1, prime)) % prime
            integers[j] += product * delta
        product *= prime
        residues.append([prime, values])
        if product > 2*height:
            break
    if product <= 2*height:
        raise ArithmeticError("The available primes do not certify the height.")
    centered = [x if 2*x <= product else x-product for x in integers]
    if max(map(abs, centered)) > height:
        raise ArithmeticError("The signed answer exceeds its proved height.")
    return [Fraction(x, denominator) for x in centered], residues


def calculation(index, graph, sources, executable, moments, threads, seeds):
    cost, plan, red, chord, bounds = select(graph, sources, moments, seeds)
    rng = random.Random(1259)
    signs = set()
    for _ in range(2):
        point = red.random_point(rng)
        original, direct, jac = red.check_point(sources, point)
        orientation = (1 if jac > 0 else -1) * graph.sigma()**len(sources[0]) * sign_dy(
            graph.loops, len(sources[0]))
        signs.add(orientation)
        args = [fmpq(point[k].numerator, point[k].denominator) for k in red.el.coords]
        signed = orientation * fmpq_mat([
            [p.derivative(j)(*args) for j in range(len(chord))] for p in chord]).det()
        if len(signs) != 1 or original != direct or Fraction(int(signed.p), int(signed.q)) != direct:
            raise ArithmeticError("Chart orientation disagrees with the original network.")
    rows, denominator, height = coefficients(chord, bounds, moments)
    sign = signs.pop()
    values, residues = reconstruct(rows, bounds, denominator, height, sign, executable, moments, threads)
    result = {"index": index, "plan": list(map(list, plan)), "degrees": bounds, "orientation": sign, "nodes_per_prime": cost,
              "denominator_bound": str(denominator), "integer_height_bound": str(height),
              "raw_cubature_residues": residues, "bare": str(values[0])}
    if moments:
        h = len(sources[0])
        cycle = graph.fundamental_cycles()
        flow = tree_flow(graph, sources)
        currents = [[flow[e][j] * values[0] +
                     sum(c[e]*values[1+i*h+j] for i,c in enumerate(cycle))
                     for j in range(h)] for e in range(graph.ne)]
        balanced, _ = lam_dict(graph, sources)
        for v, source in balanced.items():
            for j in range(h):
                if sum((int(a == v)-int(b == v)) * currents[e][j]
                       for e, (a,b) in enumerate(graph.edges)) != source[j] * values[0]:
                    raise ArithmeticError("An integrated Kirchhoff equation failed.")
        result["original_first_currents"] = [list(map(str, vector)) for vector in currents]
    return result


def compile_solver(folder):
    preferred = os.environ.get("CXX")
    compiler = preferred or shutil.which("g++-15") or shutil.which("g++") or shutil.which("c++")
    if not compiler:
        raise RuntimeError("A C++17 compiler is required.")
    binary = Path(folder) / "cube"
    flags = [compiler, "-O3", "-std=c++17"]
    version = subprocess.check_output([compiler, "--version"], text=True)
    if "clang" not in version.lower():
        flags.append("-fopenmp")
    subprocess.run(flags + [str(HERE/"cube.cpp"), "-o", str(binary)], check=True)
    return binary


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("indices", nargs="+", type=int)
    parser.add_argument("--moments", action="store_true")
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--seed", type=int, help="use one reproducible elimination order")
    parser.add_argument("--write", action="store_true", help="save fully reconstructed answers")
    args = parser.parse_args()
    cases = {i: (g,s) for family,i,g,s in input_cases() if family == "twistor"}
    with TemporaryDirectory(prefix="twistor-cubature-") as build_dir:
        binary = compile_solver(build_dir)
        for i in args.indices:
            result = calculation(i, *cases[i], binary, args.moments, args.threads,
                                 range(12) if args.seed is None else [args.seed])
            fname = HERE / (("current" if args.moments else "bare") + f"_{i:03}.json")
            if args.write:
                fname.write_text(json.dumps(result, indent=2)+"\n")
            elif result != json.loads(fname.read_text()):
                raise ArithmeticError(f"The saved calculation changed for {i}.")
            print(i, result["bare"], result["nodes_per_prime"], len(result["raw_cubature_residues"]),
                  flush=True)
