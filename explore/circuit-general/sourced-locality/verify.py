"""Independent exact replay of finite-cutoff sourced subnetwork locality.

Run from any working directory.  --write regenerates the certificate;
the default command is a read-only comparison with the committed data.
"""

import argparse
import copy
import hashlib
import itertools
import json
from fractions import Fraction
from pathlib import Path
import random
import sys
import time

from flint import fmpq, fmpq_mat, fmpq_poly
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "code"))
from htk import brute
from htk.bulk_momentum import FourierBulkKernel
from htk.graph import Graph, polygon, theta
from htk.linalg import basic_coefficient, wedge_all
from htk.sourced_locality import SourcedGaussianNetwork, fourier_moment


def rational(v):
    return Fraction(int(v.numerator), int(v.denominator))


def encode(value):
    if isinstance(value, Fraction):
        return str(value)
    if isinstance(value, dict):
        return {str(k): encode(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [encode(v) for v in value]
    return value


def direct_data(graph, times, sources, momenta, H, T):
    """Separate SymPy vertex integral; does not call the elimination API."""
    B = sp.Matrix(graph.incidence())
    W = sp.diag(*(sp.Rational(1, 1) / sp.Rational(t) for t in times)) * B
    laplacian = B.T * W
    inverse = laplacian.inv()
    hol = W * inverse * sp.Matrix(graph.nv - 1, H, [s for row in sources for s in row])
    real = sp.Matrix(graph.nv - 1, T, [s for row in momenta for s in row])
    means = W * inverse * real
    covariance = W * inverse * W.T / 2
    return {
        "holomorphic_currents": [[Fraction(v) for v in row] for row in hol.tolist()],
        "fourier_means": [[Fraction(v) for v in row] for row in means.tolist()],
        "covariance": [[Fraction(v) for v in row] for row in covariance.tolist()],
        "energy": Fraction(sp.trace(real.T * inverse * real)),
        "determinant": Fraction(laplacian.det()),
    }


def involution_moment(slots, means, covariance):
    """Enumerate the partitions into singletons/pairs before evaluating."""
    partitions = [[]]
    for position in range(len(slots)):
        new = []
        for partition in partitions:
            new.append(partition + [(position,)])
            for j, block in enumerate(partition):
                if len(block) == 1:
                    new.append(partition[:j] + [(block[0], position)] + partition[j + 1:])
        partitions = new
    # The construction gives each involution once: its last point either
    # is singleton or joins one earlier singleton.
    answer = Fraction()
    for partition in partitions:
        value = Fraction(1)
        for block in partition:
            e, mu = slots[block[0]]
            if len(block) == 1:
                value *= means[e][mu]
            else:
                f, nu = slots[block[1]]
                value *= -covariance[e][f] if mu == nu else 0
        answer += value
    return answer


def direct_form(graph, times, sources, momenta, H, T):
    """Original cycle-covariance forms; Fourier continuation by interpolation."""
    cycles = graph.cycle_matrix()
    hol = brute.psi_forms(graph, times, brute.currents(graph, times, sources), cycles)
    degree = graph.loops * T
    masks = tuple(sum(1 << e for e in chosen)
                  for chosen in itertools.combinations(range(graph.ne), (H + T) * graph.loops))
    polynomials = {mask: fmpq_poly([]) for mask in masks}
    for s in range(degree + 1):
        forms = [brute.topological_form(graph, times, cycles,
                                       [s * row[mu] for row in momenta])[0]
                 for mu in range(T)]
        raw = wedge_all(forms + hol)
        basis = fmpq_poly([1])
        for j in range(degree + 1):
            if j != s:
                basis *= fmpq_poly([-j, 1]) / (s - j)
        for mask in masks:
            value = raw.get(mask, Fraction())
            polynomials[mask] += basis * fmpq(value.numerator, value.denominator)
    result = {}
    for mask, polynomial in polynomials.items():
        assert all(not polynomial[j] for j in range(degree + 1) if (degree - j) % 2)
        value = sum(((-1)**((degree - j)//2) * rational(polynomial[j])
                     for j in range(degree % 2, degree + 1, 2)), Fraction())
        if value:
            result[mask] = value
    return result


def sources_for(graph, H, T, seed):
    rng = random.Random(seed)
    hol = [[rng.randrange(-5, 6) for _ in range(H)] for _ in range(graph.nv - 1)]
    momenta = [[rng.randrange(-5, 6) for _ in range(T)] for _ in range(graph.nv - 1)]
    return hol, momenta


def run():
    definitions = [
        ("triangle_T2", polygon(3), 0, 2),
        ("quadrilateral_T3", polygon(4), 0, 3),
        ("quadrilateral_H1T2", polygon(4), 1, 2),
        ("quadrilateral_H3", polygon(4), 3, 0),
        ("bigon_T1", polygon(2), 0, 1),
        ("theta_122_T2", theta(1, 2, 2)[0], 0, 2),
        ("theta_223_H1T2", theta(2, 2, 3)[0], 1, 2),
        ("theta_223_T3", theta(2, 2, 3)[0], 0, 3),
        ("theta_234_H2T2", theta(2, 3, 4)[0], 2, 2),
        ("theta_333_H1T3", theta(3, 3, 3)[0], 1, 3),
        ("K33_H1T1", Graph(6, [(a, b) for a in range(3) for b in range(3, 6)]), 1, 1),
    ]
    cases = []
    counts = dict(gaussian_orders=0, gaussian_entries=0, original_form_coefficients=0,
                  current_words=0, wick_words=0, nonzero_forms=0,
                  omitted_dirichlet_contact_rejected=0,
                  omitted_dirichlet_energy_rejected=0,
                  omitted_affine_current_rejected=0,
                  omitted_transferred_source_rejected=0)
    for case_index, (name, graph, H, T) in enumerate(definitions):
        for sample in range(3):
            rng = random.Random(2026120900 + case_index * 17 + sample)
            times = [Fraction(rng.randrange(1, 8), rng.randrange(1, 4)) for _ in graph.edges]
            hol, momenta = sources_for(graph, H, T, 751 + 17 * case_index + sample)
            if name in ("triangle_T2", "quadrilateral_T3"):
                momenta = [[int(i == j) for j in range(T)] for i in range(T)]
            network = SourcedGaussianNetwork(graph, times, hol, momenta, H=H, T=T)
            original = direct_data(graph, times, hol, momenta, H, T)
            assert network.data() == original
            vertices = list(range(graph.nv - 1))
            orders = list(itertools.permutations(vertices)) if len(vertices) <= 4 else []
            if not orders:
                for _ in range(12):
                    rng.shuffle(vertices)
                    orders.append(tuple(vertices))
            for order in orders:
                reduced = network
                for vertex in order:
                    reduced = reduced.eliminate([vertex])
                assert reduced.data() == original
                counts["gaussian_orders"] += 1
            # Two-stage elimination, actual star subnetwork, and simultaneous
            # elimination independently check the same original observables.
            middle = max(1, len(vertices)//2)
            reduced = network.eliminate(vertices[:middle]).eliminate(vertices[middle:])
            assert reduced.data() == original
            star = [e for e, pair in enumerate(graph.edges) if 0 in pair]
            partial = network.eliminate_subnetwork(star)
            assert partial.data() == original
            counts["gaussian_entries"] += graph.ne * (H + T + graph.ne) + 2
            form = partial.form()
            independently = direct_form(graph, times, hol, momenta, H, T)
            assert form == independently
            counts["original_form_coefficients"] += graph.ne
            counts["nonzero_forms"] += bool(form)
            density = partial.density()
            assert density["coefficient"] == basic_coefficient(independently, times)
            for order in range(5):
                if order and not H:
                    continue
                for _ in range(4):
                    word = tuple((rng.randrange(graph.ne), rng.randrange(H)) for _ in range(order))
                    value = density["coefficient"]
                    for e, a in word:
                        value *= original["holomorphic_currents"][e][a]
                    assert partial.density(word)["coefficient"] == value
                    counts["current_words"] += 1
            if T:
                for length in range(7):
                    for _ in range(8):
                        slots = tuple((rng.randrange(graph.ne), rng.randrange(T)) for _ in range(length))
                        expected = involution_moment(slots, original["fourier_means"], original["covariance"])
                        assert partial.moment(slots) == expected
                        counts["wick_words"] += 1
                bad = copy.copy(partial)
                bad.dirichlet_covariance = fmpq_mat(graph.ne, graph.ne)
                counts["omitted_dirichlet_contact_rejected"] += bad.form() != form
                bad = copy.copy(partial)
                bad.dirichlet_energy = fmpq(0)
                counts["omitted_dirichlet_energy_rejected"] += bad.data()["energy"] != original["energy"]
                bad = copy.copy(partial)
                bad.fourier_offset = fmpq_mat(graph.ne, T)
                counts["omitted_affine_current_rejected"] += bad.form() != form
                bad = copy.copy(partial)
                bad.fourier_sources = fmpq_mat(len(partial.vertices), T,
                                               [momenta[v][mu] for v in partial.vertices for mu in range(T)])
                counts["omitted_transferred_source_rejected"] += bad.data() != original
            cases.append(dict(name=name, sample=sample, H=H, T=T, edges=graph.edges,
                              times=times, sources=hol, momenta=momenta,
                              density=density, form=form,
                              first_eliminated=partial.steps,
                              data_sha256=hashlib.sha256(json.dumps(encode(original), sort_keys=True).encode()).hexdigest()))
        print(name, "three complete original-form comparisons passed", flush=True)
    assert counts["omitted_dirichlet_contact_rejected"] > 0
    assert counts["omitted_affine_current_rejected"] > 0
    assert counts["omitted_transferred_source_rejected"] > 0

    finite = []
    for T in (2, 3):
        graph = polygon(T + 1)
        hol = [[] for _ in range(T)]
        momenta = [[int(i == j) for j in range(T)] for i in range(T)]
        polynomial = FourierBulkKernel(graph, hol, momenta, H=0, T=T)
        interval = polynomial.interval(Fraction(1), Fraction(9, 8), subdivisions=2, bits=48)
        assert interval[0] > 0 or interval[1] < 0
        for times in ([1] * (T + 1), list(range(1, T + 2)), [Fraction(3, 2)] * (T + 1)):
            network = SourcedGaussianNetwork(graph, times, hol, momenta, H=0, T=T).eliminate([0])
            value = network.density()
            assert value["coefficient"] == Fraction((-1)**T, sum(times))
            U = value["kirchhoff"]
            shift = polynomial.power - value["power"]
            assert shift.denominator == 1
            rational_times = [fmpq(Fraction(t).numerator, Fraction(t).denominator) for t in times]
            assert value["coefficient"] * U**int(shift) == rational(polynomial.numerator(*rational_times))
            assert polynomial.check_at(times)
        finite.append(dict(T=T, epsilon="1", upper="9/8", phase_power=T % 4,
                           interval=interval, source_matrix=momenta,
                           all_original_faces=graph.ne))
    print("strict nonzero finite-cutoff controls at T=2 and T=3", flush=True)
    print(counts, flush=True)
    return encode(dict(cases=cases, finite_cutoff=finite, counts=counts))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    start = time.monotonic()
    result = run()
    path = HERE / "checks.json"
    if args.write:
        path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
        print("certificate written")
    else:
        assert json.loads(path.read_text()) == result
        print("certificate replay: equal")
    print("seconds", round(time.monotonic() - start, 3))
