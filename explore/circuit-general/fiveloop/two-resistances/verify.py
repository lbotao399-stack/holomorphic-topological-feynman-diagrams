"""Independent integrations and exact graph/census checks for the eleven open kernels."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
import random
import sys

import networkx as nx
import sympy as sp
from flint import fmpq_mat

from marginal import Kernel, as_flint, beta, fraction, graphs, historical_sources, integrate
from htk import brute

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from skel5 import sp_skeleton

FAMILIES = {"Z5": [49, 51, 53, 54, 58], "K33+e": [57, 61, 65],
            "V7_0": [66], "V7_2": [68], "V7_3": [67]}


def width_order(edges):
    full = (1 << len(edges))-1
    vertices = set(v for edge in edges for v in edge)
    incident = [sum(1 << i for i, edge in enumerate(edges) if v in edge) for v in vertices]

    @lru_cache(None)
    def best(mask):
        if mask == full:
            return 0, ()
        choices = []
        for i in range(len(edges)):
            if mask & (1 << i):
                continue
            used = mask | (1 << i)
            frontier = sum(bool(used & inc) and bool((full ^ used) & inc) for inc in incident)
            later, order = best(used)
            choices.append((max(frontier, later), (i,)+order))
        return min(choices)
    return best(0)


def separate_poles(kirchhoff, polynomial):
    """Integrate the second variable by residues at its two negative poles."""
    y = sp.symbols("y")
    A, B, C, D = kirchhoff
    first_integral = sum(c*beta(i+1, 6-i)*y**j/((A*y+B)**(i+1)*(C*y+D)**(6-i))
                         for (i, j), c in polynomial.items())
    terms = sp.Add.make_args(sp.apart(first_integral, y))
    result = F(0)
    residues = Counter()
    for term in terms:
        if not term:
            continue
        top, bottom = term.as_numer_denom()
        coefficient, factors = sp.factor_list(bottom, y)
        (factor, exponent), = factors
        slope = factor.coeff(y)
        shift = F(factor.subs(y, 0)/slope)
        value = F(top/(coefficient*slope**exponent))
        if exponent == 1:
            residues[shift] += value
        else:
            result += value*shift**(1-exponent)/(exponent-1)
    if sum(residues.values()) != 0:
        raise ArithmeticError("Uncancelled logarithm at infinity")
    log = -residues[B/A] if A else F(0)
    return result, log, B*C/(A*D) if log else F(1)


def transfer_check(kernel, times, first, second, abcd):
    A, B, C, D = abcd
    diagonal = fmpq_mat(11, 11)
    for e, t in enumerate(times):
        if e not in (first, second):
            diagonal[e, e] = as_flint(t)
    M0 = kernel.C*diagonal*kernel.transpose
    transfer = kernel.transpose*M0.inv()*kernel.C
    if (fraction(M0.det()) != D or fraction(transfer[first, first])*D != B
            or fraction(transfer[second, second])*D != C
            or fraction(transfer[first, second])**2*D**2 != B*C-A*D):
        raise ArithmeticError("Transfer-square check failed")


def log_bounds(argument, terms):
    """Use the positive atanh series after reducing each argument to [1,2]."""
    def reduced(x):
        t = (x-1)/(x+1)
        partial = 2*sum(t**(2*j+1)/(2*j+1) for j in range(terms))
        tail = 2*t**(2*terms+1)/((2*terms+1)*(1-t*t))
        return partial, partial+tail

    power = max(0, argument.numerator.bit_length()-argument.denominator.bit_length())
    if 2**power > argument:
        power -= 1
    small = reduced(argument/2**power)
    two = reduced(F(2))
    return tuple(small[i]+power*two[i] for i in (0, 1))


def certified_sign(value):
    a, b, argument = value
    if not b:
        return int(a > 0)-int(a < 0)
    for terms in (2, 4, 8, 16, 32, 64, 128, 256):
        low, high = sorted(a+b*t for t in log_bounds(argument, terms))
        if low > 0:
            return 1
        if high < 0:
            return -1
    raise ArithmeticError("Log enclosure did not separate this value from zero")


def opposite_signs(kernel, index, first, second):
    rng = random.Random(2000+index)
    witnesses = {}
    fixed = next(e for e in range(11) if e not in (first, second))
    for _ in range(200):
        times = [2**rng.randrange(6) for _ in range(11)]
        times[first] = times[second] = times[fixed] = 1
        abcd, polynomial = kernel.polynomial(times, first, second)
        value = integrate(polynomial, abcd)
        sign = certified_sign(value)
        if sign and sign not in witnesses:
            witnesses[sign] = {"times": times, "value": list(map(str, value))}
        if len(witnesses) == 2:
            return {"first": first, "second": second,
                    "negative": witnesses[-1], "positive": witnesses[1]}
    raise ArithmeticError(f"Opposite signs were not found for graph {index}")


def example(index, family, skel, previous):
    graph = graphs()[index]
    sources = historical_sources(index)
    if not nx.is_isomorphic(nx.Graph(sp_skeleton(graph.edges)), nx.Graph(skel)):
        raise ArithmeticError((index, family))
    kernel = Kernel(graph, sources)
    saved = previous[index]
    if brute.density(graph, saved["times"], sources).rational() != F(saved["density"]):
        raise ArithmeticError("Historical source density mismatch")
    counts = Counter()
    digest = sha256()
    sample = None
    for first, second in combinations(range(11), 2):
        times = [F(1)]*11
        abcd, polynomial = kernel.polynomial(times, first, second)
        A, B, C, D = abcd
        transfer_check(kernel, times, first, second, abcd)
        value = integrate(polynomial, abcd)
        swapped = integrate({(j, i): c for (i, j), c in polynomial.items()}, (A, C, B, D))
        if value != swapped:
            raise ArithmeticError("Fubini order changed the result")
        times[first], times[second] = x, y = F(7, 2), F(11, 3)
        U = A*x*y+B*x+C*y+D
        at_point = sum(c*x**i*y**j for (i, j), c in polynomial.items())/U**7
        if brute.density(graph, times, sources).rational() != at_point:
            raise ArithmeticError("Original grounded-Laplacian interpolation check failed")
        row = [first, second, *map(str, value)]
        digest.update((json.dumps(row, separators=(",", ":"))+"\n").encode())
        mode = "series" if not A else "factorized" if B*C == A*D else "distinct_poles"
        counts[mode] += 1
        counts["with_log"] += bool(value[1])
        sign = certified_sign(value)
        counts[{-1: "negative", 0: "zero", 1: "positive"}[sign]] += 1
        if sample is None and value[1]:
            if separate_poles(abcd, polynomial) != value:
                raise ArithmeticError("Independent partial-fraction integral failed")
            sample = row
    if sample is None:
        raise ArithmeticError("No logarithmic marginal found")
    return dict(index=index, family=family, counts=dict(counts),
                checks_sha256=digest.hexdigest(), partial_fraction_sample=sample,
                sign_change=opposite_signs(kernel, index, sample[0], sample[1]))


def build():
    cores = {r["name"]: r["edges"] for r in json.loads((HERE.parent/"skel5.json").read_text())}
    rows = [json.loads(line) for line in
            (HERE.parent/"source_rank/density_certificates.jsonl").read_text().splitlines()]
    previous = {r["index"]: r for r in rows if r["family"] == "D2"}
    results, widths = [], {}
    for family, indices in FAMILIES.items():
        width, order = width_order(cores[family])
        widths[family] = {"minimum": width, "edge_order": list(order)}
        for index in indices:
            results.append(example(index, family, cores[family], previous))
    # Rank-one and independent transfer columns have removable endpoint cases.
    for abcd, polynomial in [((0, 2, 3, 5), {(1, 2): 3}), ((6, 2, 3, 1), {(2, 1): 1})]:
        abcd = tuple(map(F, abcd))
        if integrate(polynomial, abcd) != separate_poles(abcd, polynomial):
            raise ArithmeticError("Degenerate transfer")
    totals = sum((Counter(row["counts"]) for row in results), Counter())
    return {"input": "All remaining resistances equal one; pairs in lexicographic original edge order.",
            "check": "A row is [first,second,rational,log_coefficient,log_argument]. One JSON row per line for the hash.",
            "widths": widths, "totals": dict(totals), "cases": sorted(results, key=lambda r: r["index"])}


if __name__ == "__main__":
    cert = build()
    if sys.argv[1:] == ["--json"]:
        print(json.dumps(cert, indent=2))
    else:
        if cert != json.loads((HERE/"checks.json").read_text()):
            raise ArithmeticError("Saved certificate differs")
        print(f"11 census graphs, 605 resistance pairs in both orders; {cert['totals']['with_log']} logarithmic marginals.")
        print("605 original grounded-Laplacian values; 605 transfer squares; 11 independent partial fractions; 5 exact widths.")
        print("Rational logarithm bounds certify both signs of the integrated marginal on all 11 graphs.")
