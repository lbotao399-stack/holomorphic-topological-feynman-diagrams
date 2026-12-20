"""One exact evaluator for admissible bulk kernels in any (H,T).

Routes: exact bulk vanishing, complete current/source polynomials when
available, series-parallel integration, general polynomial numerator plus
read-only scalar periods, and a complete convergent rational series.
Sources and finite original holomorphic-current words are retained in all
routes.  Balanced topological Fourier momenta are accepted for the local
kernel and for complete finite or unbounded heat-boundary enclosures.
Defects are outside this API.
"""
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from math import comb, factorial, prod
from pathlib import Path
from types import MappingProxyType, SimpleNamespace
import json
import subprocess
import sys
import weakref

from . import brute
from .bulk_series import ExactBulkSeries
from .forest_cubes import _integer, _rational
from .forest_periods import (_PeriodWorker, _stop_process, MissingForestPeriod,
                             ForestPeriodBudgetExceeded)
from .graph import Graph
from .parallel_paths import find_paths, integrate_paths, odd_source_symmetry
from .series import series_chains
from .simplex import PiNumber
from .spred import sp_reduce, NotSeriesParallel
from .topological_polynomial import BulkPolynomial, BulkPolynomialBudgetExceeded, rational, source_vectors

__all__ = ["evaluate_bulk", "BulkKernelValue"]


@dataclass(frozen=True)
class BulkKernelValue:
    coefficients: object
    route: str
    evidence: object

    def as_sympy(self):
        import sympy as sp
        result = sp.Integer(0)
        for label, coefficient in self.coefficients.items():
            term = sp.Rational(coefficient.numerator, coefficient.denominator)
            if label != "1":
                for factor in label.split("*"):
                    if factor.startswith("sqrtpi^"):
                        term *= sp.pi**sp.Rational(int(factor[7:]), 2)
                    elif factor.startswith("pi^"):
                        term *= sp.pi**int(factor[3:])
                    elif factor.startswith("z") and factor[1:].isdigit():
                        term *= sp.zeta(int(factor[1:]))
                    else:
                        raise ValueError("unknown exact scalar label: " + factor)
            result += term
        return result


def _value(coefficients, route, **evidence):
    return BulkKernelValue(MappingProxyType({k: rational(v) for k, v in coefficients.items() if v}),
                           route, MappingProxyType(evidence))


class _BulkPeriodWorker(_PeriodWorker):
    def __init__(self, timeout):
        self.timeout = timeout
        path = Path(__file__).with_name("_bulk_period_worker.py")
        self.process = subprocess.Popen([sys.executable, "-u", str(path)], stdin=subprocess.PIPE,
                                        stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                                        text=True, bufsize=1)
        self._finalizer = weakref.finalize(self, _stop_process, self.process)


def _saved_source_polynomial(graph, sources, word, H, T):
    if (H, T) != (1, 1):
        return None
    directory = Path(__file__).resolve().parents[2] / "explore/circuit-general"
    if (graph.nv, graph.ne) == (6, 9) and len(word) <= 1:
        banks = [(name, directory / "topological-completion" / (name+"_complete_polynomials.json"))
                 for name in ("prism", "K33")]
    elif (graph.nv, graph.ne) == (8, 13) and not word:
        if sorted(graph.degree(v) for v in range(8)) != [2,3,3,3,3,4,4,4]:
            return None
        banks = [("K34", directory / "subdivided-bipartite" / "bare.json")]
    else:
        return None
    import networkx as nx
    if len(set(tuple(sorted(e)) for e in graph.edges)) != graph.ne:
        return None
    for name, path in banks:
        if not path.exists():
            continue
        data = json.loads(path.read_text())
        canonical = [tuple(e) for e in data["edges"]]
        mapping = next(nx.algorithms.isomorphism.GraphMatcher(
            nx.Graph(graph.edges), nx.Graph(canonical)).isomorphisms_iter(), None)
        if mapping is None:
            continue
        indices = {tuple(sorted(e)): i for i, e in enumerate(canonical)}
        edge_map = [indices[tuple(sorted((mapping[a], mapping[b])))] for a, b in graph.edges]
        orientation = (-1)**sum(a > b for i, a in enumerate(edge_map) for b in edge_map[i+1:])
        full = [row[0] for row in sources] + [-sum(row[0] for row in sources)]
        canonical_source = [Fraction(0)]*graph.nv
        for old, new in mapping.items():
            canonical_source[new] = full[old]
        output = 0
        if word:
            edge, component = word[0]
            output = 1+edge_map[edge]
            a, b = graph.edges[edge]
            if (mapping[a], mapping[b]) != canonical[edge_map[edge]]:
                orientation *= -1
        if name == "K34":
            rows = data["bare_polynomial"]
            independent = [canonical_source[i] for i in data["source_vertices"]]
        else:
            rows = data["bare_and_all_nine_current_polynomials"][output]
            independent = canonical_source[:-1]
        coefficients = {}
        for exponent, label, scalar in rows:
            coefficient = orientation*Fraction(scalar)*prod(x**p for x, p in zip(independent, exponent))
            coefficients[label] = coefficients.get(label, Fraction(0)) + coefficient
        return _value(coefficients, "complete source polynomial", core=name,
                      all_original_sources_retained=True, all_original_current_slots_retained=True)
    return None


def _scalar_components(density, word):
    numerator, power = density.inserted(word)
    graph = density.graph
    chains = series_chains(graph)
    anchors = sorted({chain.vertices[0] for chain in chains} | {chain.vertices[-1] for chain in chains})
    labels = {v: i for i, v in enumerate(anchors)}
    edges = [(labels[chain.vertices[0]], labels[chain.vertices[-1]]) for chain in chains]
    coefficients = {}
    for exponent, coefficient in numerator.to_dict().items():
        alpha = tuple(sum(int(exponent[e])+1 for e in chain.edges) for chain in chains)
        beta_factor = Fraction(1)
        for chain, total in zip(chains, alpha):
            beta_factor *= Fraction(prod(factorial(int(exponent[e])) for e in chain.edges), factorial(total-1))
        coefficients[alpha] = coefficients.get(alpha, Fraction(0)) + rational(coefficient)*beta_factor
    return edges, {a: c for a, c in coefficients.items() if c}, power, chains


def _check_admissible(graph, dimension):
    """Check all local Laman inequalities by endpoint capacities.

    Assign D-1 copies of each processed edge to endpoints of capacity D.
    Before inserting (u, v), empty BOTH endpoints by reversing directed
    paths to spare capacity. A failed search gives a violating set: all
    vertices reachable from u or v, except these two, are full, and at
    least one old charge remains at u or v. All charges in the set are
    internal. Adding D-1 exceeds D*|S|-D-1. Conversely, on success every
    set containing the edge meets this bound. Other sets are unchanged.
    """
    if dimension == 1:
        return True
    used = [0] * graph.nv
    # A charged copy at x on {x,y} can be reassigned from x to y.
    out = [{} for _ in used]
    for i, (u, v) in enumerate(graph.edges):
        while used[u] or used[v]:
            parent = {u: None, v: None}
            queue = [u, v]
            for x in queue:
                if x != u and x != v and used[x] < dimension:
                    break
                for y in out[x]:
                    if y not in parent:
                        parent[y] = x
                        queue.append(y)
            else:
                raise ValueError(f"local Laman inequality violated at edge {i} on {sorted(parent)}")
            # Send a whole batch along the path, limited by each multiplicity.
            amount = dimension - used[x]
            y = x
            while parent[y] is not None:
                p = parent[y]
                amount = min(amount, out[p][y])
                y = p
            used[x] += amount
            used[y] -= amount
            while parent[x] is not None:
                p = parent[x]
                out[p][x] -= amount
                if not out[p][x]:
                    del out[p][x]
                out[x][p] = out[x].get(p, 0) + amount
                x = p
        used[u] = dimension - 1
        out[u][v] = dimension - 1
    return True


def _dipole_word(graph, lam, word):
    """Integrate repeated marks in an edge's own dipole source component."""
    if not word:
        return word, Fraction(1)
    full = [*lam, [-sum(column) for column in zip(*lam)]]
    dimension = len(lam[0])
    counts = Counter(word)
    for (edge, component), count in counts.most_common():
        tail, head = graph.edges[edge]
        strength = full[tail][component]
        if not strength or any(row[component] != strength * (int(v == tail) - int(v == head))
                               for v, row in enumerate(full)):
            continue
        if any(e != edge and j != component for e, j in counts):
            continue
        reduced = tuple(slot for slot in word if slot != (edge, component))
        direct = sum(e == edge for e, _ in reduced)
        # Other direct components transform with c/D, and dipole currents
        # on other edges with 1/D, where D=1+(c-1)y_e/strength.
        top = comb(dimension + direct + count - 1, count)
        bottom = comb(graph.loops + dimension + len(word) - 1, count)
        return reduced, strength**count * Fraction(top, bottom)
    return word, Fraction(1)


def _complete_integral(graph, sources, H, T, word, reason):
    """Original integral without a global numerator or automatic size limit."""
    if T == 0:
        from .holomorphic_cubes import HolomorphicCubes
        return HolomorphicCubes(graph, sources, H=H).series(word, reason=reason)
    if T == 1:
        from .bulk_fourier_boundary import ExactLocalFourierKernel
        return ExactLocalFourierKernel(graph, sources, H=H, word=word, reason=reason)
    raise ArithmeticError("a proved local zero reached the nonzero integral fallback")


def evaluate_bulk(graph, sources=None, *, H=None, T=0, word=(), route="auto",
                  period_timeout=180, polynomial_options=None, series_options=None,
                  momenta=None, boundary_cutoffs=None, fourier_options=None):
    """Evaluate the full bulk kernel or an original holomorphic-current word.

    A finite answer is a BulkKernelValue. Missing finite period data or a
    global-polynomial limit returns a complete integral with an explicit
    reason. Its ``interval`` and ``enclose`` use rational bounds. ``route``
    may force ``circuit`` without constructing a global numerator. ``series``
    also selects this complete route unless explicit legacy ``series_options``
    are supplied. All sources
    must be exact rationals; full and non-root source conventions are those
    of htk.brute.sources.  No dimension, source, or current is silently cut.

    ``momenta`` supplies balanced rational Fourier momenta in T real
    coordinates.  The local ultraviolet value equals the zero-momentum
    value.  ``boundary_cutoffs=(epsilon,L)`` instead returns the complete
    phase-stripped Fourier boundary as a convergent exact interval object;
    L=None includes the infinite tail.  ``fourier_options`` selects its
    original-circuit or polynomial evaluation.  Existing calls retain
    their previous return types.
    """
    T = _integer(T, "topological dimension")
    if route not in ("auto", "periods", "series", "circuit"):
        raise ValueError("route must be auto, periods, series, or circuit")
    lam = source_vectors(graph, sources, H=H)
    inferred = len(lam[0]) if lam else 0
    H = inferred if H is None else _integer(H, "holomorphic dimension")
    if H != inferred or any(len(row) != H for row in lam):
        raise ValueError("source dimensions disagree with H")
    if not graph.is_connected() or graph.ne != (H+T)*graph.loops+1:
        raise ValueError("a connected tight bulk graph is required")
    word = tuple((_integer(e, "original edge"), _integer(a, "spinor index")) for e, a in word)
    if any(e >= graph.ne or a >= H for e, a in word):
        raise ValueError("current slot outside the original graph/source vectors")
    if momenta is not None or boundary_cutoffs is not None:
        if T < 1:
            raise ValueError("topological Fourier data require T >= 1")
        real = source_vectors(graph, {} if momenta is None else momenta, H=T)
    if boundary_cutoffs is not None:
        if route != "auto":
            raise ValueError("use fourier_options.method for a heat-boundary route")
        from .bulk_fourier_boundary import ExactFourierBoundary
        options = dict(fourier_options or {})
        if polynomial_options is not None:
            if "polynomial_options" in options:
                raise ValueError("polynomial_options was supplied twice")
            options["polynomial_options"] = polynomial_options
        return ExactFourierBoundary(graph, lam, real, H=H, T=T, word=word,
                                    cutoffs=boundary_cutoffs, **options)
    if fourier_options is not None:
        raise ValueError("fourier_options requires boundary_cutoffs")
    if graph.loops == 0:
        current = brute.currents(graph, [1], lam)
        orientation = graph.sigma() ** (H + T)
        return _value({"1": orientation * prod(current[e][a] for e, a in word)}, "single edge")
    _check_admissible(graph, H+T)
    if T >= 2 or (T == 1 and graph.loops % 2):
        return _value({}, "exact bulk vanishing", reason="rho squared" if T >= 2 else "odd Gaussian moment",
                      original_current_slots=word,
                      zero_topological_momentum=momenta is None or not any(value for row in real for value in row),
                      evaluated_at_zero_topological_momentum=True,
                      local_fourier_independence=momenta is not None)
    if route == "circuit" or (route == "series" and series_options is None):
        return _complete_integral(graph, lam, H, T, word, "complete original integral explicitly requested")
    reduced_word, factor = word, Fraction(1)
    dipole_evidence = {}
    if route == "auto":
        if H + T == 1:
            # Tightness forces two vertices. All-forward orientation is
            # positive in both the conductance simplex and the heat primitive.
            signs = [1 if u == 0 else -1 for u, _ in graph.edges]
            orientation = prod(signs)
            if T:
                return _value({f"pi^{graph.loops // 2}": orientation}, "worldline heat primitive",
                              local_fourier_independence=momenta is not None)
            degree = graph.loops + len(word)
            moment = prod(factorial(m) for m in Counter(word).values())
            coefficient = (orientation * prod(signs[e] for e, _ in word)
                           * lam[0][0] ** degree * moment / factorial(degree))
            return _value({"1": coefficient}, "conductance simplex", original_current_slots=word)
        if H == T == 1 and graph.loops >= 6:
            sources = [row[0] for row in lam]
            sources.append(-sum(sources))
            swap = odd_source_symmetry(graph, sources, word)
            if swap is not None:
                return _value({}, "odd source-preserving transposition", vertices=swap,
                              original_current_slots=word)
            paths = find_paths(graph)
            if paths:
                def parent_coefficients(parent, rows, marked):
                    value = evaluate_bulk(parent, rows, H=1, T=1, word=marked,
                                          period_timeout=period_timeout,
                                          polynomial_options=polynomial_options,
                                          series_options=series_options)
                    return value.coefficients if isinstance(value, BulkKernelValue) else None
                integrated = integrate_paths(graph, paths, sources, word, parent_coefficients)
                if integrated is not None:
                    coefficients, calls = integrated
                    return _value(coefficients, "integrated parallel paths",
                                  paths=paths.paths, parent_loops=paths.parent.loops,
                                  parent_integrals=calls, original_current_slots=word)
        saved = _saved_source_polynomial(graph, lam, word, H, T)
        if saved is not None:
            return saved
        if T == 0:
            reduced_word, factor = _dipole_word(graph, lam, word)
            if reduced_word != word:
                dipole_evidence = dict(original_current_slots=word, reduced_word=reduced_word,
                                       dipole_moment_factor=factor)
        try:
            reduction = sp_reduce(graph, D=H+T)
        except NotSeriesParallel:
            reduction = None
        if reduction is not None:
            result = reduction.integrate(lam, T=T, powers=dict(Counter(reduced_word)), check=2)
            if isinstance(result, PiNumber):
                coefficients = {"1" if not k else "pi^%d" % k: factor * v for k, v in result.c.items()}
            else:
                coefficients = {"1": factor * rational(result)}
            return _value(coefficients, "series-parallel", independent_density_controls=2,
                          all_original_current_slots_retained=True, **dipole_evidence)
    try:
        density = BulkPolynomial(graph, lam, H=H, T=T, **(polynomial_options or {}))
        if not density.numerator:
            return _value({}, "exact zero polynomial", complete_polynomial_circuit_identities=True)
        density.check_at(tuple(Fraction(e+2, e+1) for e in range(graph.ne)))
        edges, coefficients, power, chains = _scalar_components(density, reduced_word)
    except BulkPolynomialBudgetExceeded as error:
        return _complete_integral(graph, lam, H, T, word, str(error))
    if factor != 1:
        coefficients = {powers: factor * value for powers, value in coefficients.items()}
    if not coefficients:
        return _value({}, "exact series-fibre cancellation", complete_original_current_word=word)
    if any(a == b for a, b in edges):
        # A pure polygon contracts to one scalar loop; its projective
        # zero-dimensional integral is one.  Other self loops are not
        # silently assigned a period.
        if len(edges) == 1 and len(coefficients) == 1:
            return _value({"1": next(iter(coefficients.values()))}, "complete series fibres")
        raise ValueError("the contracted scalar graph contains a nontrivial self loop")
    reason = "complete rational series explicitly requested"
    if route != "series":
        worker = _BulkPeriodWorker(_integer(period_timeout, "period_timeout", 1))
        try:
            value, stats = worker.integrate(edges, str(power), coefficients)
            return _value(value, "exact scalar periods", **stats,
                          full_graph_density_control=True, all_source_fibres_integrated=True,
                          **dipole_evidence)
        except (MissingForestPeriod, ForestPeriodBudgetExceeded) as error:
            reason = str(error)
        finally:
            worker.close()
    if series_options is None:
        return _complete_integral(graph, lam, H, T, word, reason)
    core = Graph(1+max(v for edge in edges for v in edge), edges)
    from flint import fmpq_mpoly_ctx
    context = fmpq_mpoly_ctx.get(tuple("t%d" % e for e in range(core.ne)))
    from .forest_cube_expansion import _q
    numerator = context.from_dict({tuple(a-1 for a in alpha): _q(c) for alpha, c in coefficients.items()})
    scalar = SimpleNamespace(graph=core, symbolic_sources=False,
                             inserted=lambda _: (numerator, power))
    result = ExactBulkSeries(scalar, reason=reason, **(series_options or {}))
    result.original_graph = graph
    result.original_sources = tuple(map(tuple, lam))
    result.original_word = word
    result.series_chains = chains
    return result
