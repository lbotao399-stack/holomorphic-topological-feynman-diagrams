"""Single entry point for holomorphic-topological graph kernels.

    evaluate(edges, H, T, lam, kappa=None, word=None, fixed=None, method="auto", *,
             cutoffs=None, width=None, max_cells=None, period_timeout=180, polynomial_budget=1,
             escalate=True, rss_limit=1500, wall_limit=None, boundary=None, mixed=None) -> Result
    cost_estimate(edges, H, T, lam=None, kappa=None, word=None, fixed=None, method="auto", *,
                  cutoffs=None, width=None, level=None, boundary=None, mixed=None, ...) -> dict

Bulk graphs (fixed=None) dispatch to htk.bulk_kernels.evaluate_bulk, htk.spred,
htk.bulk_fourier_boundary and htk.oracle; (D-1)Gamma not (D,D+1)-tight (pebble game,
subject/foundations/checks/pebble.py): exact 0 (Cor. 9.5).  Fixed (line-defect) vertices dispatch to
explore/line-defects/chain.py and explore/line-defects/higher_f/interval.py.  boundary=...: fixed-t
image-propagator fibre integral of Theorem 4.7 (subject/foundations/boundary/check_boundary.py).
Exact bulk routes run in a forked child under rss_limit / wall_limit (_run_guarded);
BulkPolynomial determinants of size <= LAPLACE_MAX use Laplace expansion (_laplace).
Conventions, domain and cost: README.md in this directory.
"""
import importlib.util
import json
import os
import pickle
import signal
import subprocess
import sys
import tempfile
import time
from collections import Counter
from contextlib import contextmanager
from dataclasses import dataclass, field
from fractions import Fraction
from math import comb, factorial
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
if str(REPO / "code") not in sys.path:
    sys.path.insert(0, str(REPO / "code"))

from htk.graph import Graph, _natural  # noqa: E402
import htk.bulk_kernels as _BK  # noqa: E402
from htk.bulk_kernels import evaluate_bulk, BulkKernelValue, _check_admissible, _complete_integral  # noqa: E402
from htk.topological_polynomial import BulkPolynomial, source_vectors  # noqa: E402
from htk.simplex import PiNumber  # noqa: E402
from htk.spred import sp_reduce, NotSeriesParallel  # noqa: E402

__all__ = ["evaluate", "Result", "UnsupportedCase", "METHODS", "canonical_label", "sign_n", "tree_sign",
           "LaplaceBulkPolynomial", "ESCALATION_OPTIONS", "sparsity_tight", "boundary_directions",
           "cost_estimate", "SPARSITY_ROUTE", "BOUNDARY_ROUTE"]

METHODS = ("auto", "exact", "series-parallel", "periods", "series", "g-series", "boundary", "oracle")

# Second polynomial attempt after a budget failure: the options of subject/atlas/build_values_computed.py
# (POLY), with which every entry of subject/atlas/values_computed.json was computed.
ESCALATION_OPTIONS = {"max_terms": 10_000_000, "max_total_terms": 40_000_000, "max_minors": 1_000_000}
ESCALATION_BUDGET = 10
LAPLACE_MAX = 8
_BUDGET_REASONS = ("max_terms", "max_total_terms", "max_minors")


class UnsupportedCase(NotImplementedError):
    """The requested (graph, H, T, kappa, word, fixed, method) is outside every htk route."""


def sign_n(n):
    """(-1)^{n(n+1)/2}."""
    return -1 if (n * (n + 1) // 2) % 2 else 1


def tree_sign(G, D):
    """chi^D, chi = sgn det B^T for a tree (n=0): Omega_tree = chi^D (README section 2)."""
    if G.loops != 0:
        raise ValueError("tree_sign is defined for zero-loop graphs")
    return G.sigma() ** _natural(D, "dimension")


# ---------------------------------------------------------------------------- Laplace determinants

class LaplaceBulkPolynomial(BulkPolynomial):
    """htk BulkPolynomial; determinants of size <= LAPLACE_MAX by row-by-row Laplace expansion.

    Same exact polynomial as the fraction-free Bareiss determinant (no divisions); smaller
    intermediates.  Recipe of subject/atlas/build_values_computed.py (install_laplace).
    """

    def determinant(self, matrix):
        rows = [list(r) for r in matrix]
        size = len(rows)
        if size == 0 or size > LAPLACE_MAX:
            return super().determinant(matrix)
        terms = {0: self.context.constant(1)}
        for row in rows:
            nxt = {}
            for mask, minor in terms.items():
                for j, value in enumerate(row):
                    if mask >> j & 1 or not value:
                        continue
                    new = mask | (1 << j)
                    signed = value * minor
                    if (mask >> (j + 1)).bit_count() % 2:
                        signed = -signed
                    nxt[new] = self._bounded(nxt[new] + signed) if new in nxt else signed
            terms = nxt
            self._buffer(terms.values())
        return terms.get((1 << size) - 1, self.context.constant(0))


@contextmanager
def _laplace():
    """htk.bulk_kernels.evaluate_bulk builds LaplaceBulkPolynomial inside the block (htk unchanged)."""
    old = _BK.BulkPolynomial
    _BK.BulkPolynomial = LaplaceBulkPolynomial
    try:
        yield
    finally:
        _BK.BulkPolynomial = old


# ---------------------------------------------------------------------------- guarded child process

def _tree_rss_mb(pid):
    """RSS of pid and all its descendants (MB), as subject/atlas/guard.py."""
    out = subprocess.run(["ps", "-A", "-o", "pid=,ppid=,rss="], capture_output=True, text=True).stdout
    kids, rss = {}, {}
    for line in out.split("\n"):
        parts = line.split()
        if len(parts) == 3:
            p, pp, r = map(int, parts)
            kids.setdefault(pp, []).append(p)
            rss[p] = r
    total, stack = 0, [pid]
    while stack:
        p = stack.pop()
        total += rss.get(p, 0)
        stack.extend(kids.get(p, []))
    return total / 1024


def _kill_group(pid):
    for kill in (lambda: os.killpg(pid, signal.SIGKILL), lambda: os.kill(pid, signal.SIGKILL)):
        try:
            kill()
            break
        except (ProcessLookupError, PermissionError):
            continue
    try:
        os.waitpid(pid, 0)
    except ChildProcessError:
        pass


def _run_guarded(job, rss_limit, wall_limit):
    """job() in a forked child (own process group, period workers included).

    Returns (status, payload, info): ("ok", job(), info) | ("error", exception, info) |
    ("killed", text, info); info = {"peak_mb", "seconds"}.  The child is killed when the RSS of its
    process tree exceeds rss_limit MB or its wall time exceeds wall_limit s (None: no limit), and on
    any exception in the parent (e.g. KeyboardInterrupt, SIGALRM).  RSS (ps) sampled every 0.2 s, every
    0.05 s above rss_limit / 2; the parent's own RSS is not counted.
    """
    buf = tempfile.TemporaryFile(prefix="evaluate_")  # unlinked at creation: nothing left if this process is killed
    sys.stdout.flush()
    sys.stderr.flush()
    pid = os.fork()
    if pid == 0:
        code = 0
        try:
            try:
                os.setpgid(0, 0)
            except OSError:
                pass
            try:
                out = ("ok", job())
            except BaseException as err:  # noqa: BLE001
                try:
                    pickle.dumps(err)
                    out = ("error", err)
                except Exception:  # noqa: BLE001
                    out = ("error", RuntimeError("%s: %s" % (type(err).__name__, err)))
            pickle.dump(out, buf)
            buf.flush()
        except BaseException:  # noqa: BLE001
            code = 1
        finally:
            os._exit(code)
    try:
        os.setpgid(pid, pid)
    except OSError:
        pass
    t0 = time.time()
    peak, delay, next_ps, done = 0.0, 0.002, t0 + 0.1, False
    try:
        while True:
            if os.waitpid(pid, os.WNOHANG)[0]:
                done = True
                break
            now = time.time()
            if now >= next_ps:
                mb = _tree_rss_mb(pid)
                peak = max(peak, mb)
                # 0.05 s above half the limit: allocation spikes of > 1 GB/s (V0598 attempt 2: 1768 MB sampled at
                # rss_limit 1500 with a 0.2 s period)
                next_ps = now + (0.05 if rss_limit is not None and mb > rss_limit / 2 else 0.2)
                if rss_limit is not None and mb > rss_limit:
                    return "killed", "RSS %.0f MB > rss_limit %s MB after %.1f s" % (mb, rss_limit, now - t0), \
                        {"peak_mb": round(peak), "seconds": round(now - t0, 2)}
            if wall_limit is not None and now - t0 > wall_limit:
                return "killed", "wall %.1f s > wall_limit %s s" % (now - t0, wall_limit), \
                    {"peak_mb": round(peak), "seconds": round(now - t0, 2)}
            time.sleep(delay)
            delay = min(2 * delay, 0.05)
        info = {"peak_mb": round(peak), "seconds": round(time.time() - t0, 2)}
        try:
            buf.seek(0)
            status, payload = pickle.load(buf)
        except (OSError, EOFError, pickle.UnpicklingError):
            return "killed", "child process ended without a result", info
        return status, payload, info
    finally:
        if not done:
            _kill_group(pid)
        buf.close()


def _plain(evidence):
    out = {}
    for k, v in dict(evidence).items():
        try:
            pickle.dumps(v)
            out[k] = v
        except Exception:  # noqa: BLE001
            out[k] = repr(v)
    return out


# ---------------------------------------------------------------------------- exact labels

def canonical_label(label):
    """'pi^k', 'sqrtpi^k', 'zN', products with '*'  ->  'pi^a' or 'sqrtpi^b' (b odd), then sorted zetas."""
    half, zetas, other = 0, [], []
    for factor in str(label).split("*"):
        if factor in ("", "1"):
            continue
        if factor.startswith("sqrtpi^"):
            half += int(factor[7:])
        elif factor.startswith("pi^"):
            half += 2 * int(factor[3:])
        elif factor.startswith("z") and factor[1:].isdigit():
            zetas.append(int(factor[1:]))
        else:
            other.append(factor)
    parts = []
    if half:
        parts.append("pi^%d" % (half // 2) if half % 2 == 0 else "sqrtpi^%d" % half)
    parts += ["z%d" % k for k in sorted(zetas)] + sorted(other)
    return "*".join(parts) if parts else "1"


def _canonical(coefficients):
    out = {}
    for label, c in coefficients.items():
        key = canonical_label(label)
        out[key] = out.get(key, Fraction(0)) + Fraction(c)
    return {k: v for k, v in out.items() if v}


def _label_sympy(label):
    import sympy as sp
    term = sp.Integer(1)
    if label == "1":
        return term
    for factor in label.split("*"):
        if factor.startswith("sqrtpi^"):
            term *= sp.pi ** sp.Rational(int(factor[7:]), 2)
        elif factor.startswith("pi^"):
            term *= sp.pi ** int(factor[3:])
        elif factor.startswith("z") and factor[1:].isdigit():
            term *= sp.zeta(int(factor[1:]))
        elif factor.startswith("w^") or factor.startswith("z^"):
            term *= sp.Symbol(factor[0]) ** int(factor[2:])
        else:
            raise ValueError("unknown label factor " + factor)
    return term


# ---------------------------------------------------------------------------- result

@dataclass
class Result:
    """method: dispatch label (README table); kind: exact | series | interval | numeric | form.

    exact     value = {canonical label: Fraction}, K = sum_label value[label] * label
    series    series = htk object with certified .enclose(width) / .interval(level); interval None
    interval  as series, plus interval = (lower, upper) certified for the requested width
    numeric   value = {"1": float}, error = oracle estimate (not certified)
    form      boundary route: value = {(U, Phi): {mask: c}}, fibre integral
              sum c prod_a U_a^(-w_a) e^Phi omega_mask (README section 4b); c, Phi Gaussian rationals (.re, .im)
    """
    method: str
    kind: str
    route: str
    H: int
    T: int
    n: int
    N: int
    value: dict = None
    interval: tuple = None
    error: float = None
    series: object = None
    phase_power: int = 0
    normalization: str = "K_Gamma(lambda;0), code/htk/CONVENTIONS.md section 2"
    evidence: dict = field(default_factory=dict)

    def as_sympy(self):
        import sympy as sp
        if self.value is None:
            raise ValueError("no exact value (kind=%s)" % self.kind)
        if self.kind == "form":
            return _form_sympy(self.value, self.evidence["w"], self.evidence["bits"])
        total = sp.Integer(0)
        for label, c in self.value.items():
            coeff = sp.Rational(c.numerator, c.denominator) if isinstance(c, Fraction) else sp.Float(c)
            total += coeff * _label_sympy(label)
        return total

    def __float__(self):
        if self.value is not None:
            return float(self.as_sympy().evalf(30))
        if self.interval is not None:
            return float((self.interval[0] + self.interval[1]) / 2)
        raise ValueError("no value; call enclose(width)")

    def enclose(self, width, **kw):
        """Certified rational enclosure of the real number K (series/interval kinds)."""
        if self.series is None:
            raise ValueError("kind=%s has no certified series" % self.kind)
        r = self.series.enclose(_positive_width(width), **kw)
        self.interval = (Fraction(r.lower), Fraction(r.upper))
        self.kind = "interval"
        self.evidence["enclosure"] = {k: getattr(r, k) for k in ("level", "order", "cells", "evaluations")
                                      if hasattr(r, k)}
        return self.interval

    def physical(self, c):
        """F_Gamma = (-1)^{n(n+1)/2} c^n K_Gamma (sympy); c = htk.conventions.raw_factor(source, 1)."""
        import sympy as sp
        return sp.nsimplify(sign_n(self.n)) * sp.sympify(c) ** self.n * self.as_sympy()


_ROUTES = {
    "single edge": "single-edge",
    "worldline heat primitive": "worldline",
    "conductance simplex": "conductance-simplex",
    "exact bulk vanishing": "local-vanishing",
    "odd source-preserving transposition": "odd-symmetry-zero",
    "integrated parallel paths": "parallel-paths",
    "complete source polynomial": "saved-source-polynomial",
    "series-parallel": "series-parallel",
    "exact zero polynomial": "zero-polynomial",
    "exact series-fibre cancellation": "series-fibre-zero",
    "complete series fibres": "series-fibres",
    "exact scalar periods": "scalar-periods",
}


# ---------------------------------------------------------------------------- input handling

def _graph(edges):
    if isinstance(edges, Graph):
        return edges
    edges = [tuple(_natural(x, "vertex") for x in e) for e in edges]
    if not edges:
        raise ValueError("at least one edge is required")
    if any(len(e) != 2 or min(e) < 0 for e in edges):
        raise ValueError("edges are pairs (tail, head) of nonnegative vertex labels")
    return Graph(1 + max(max(e) for e in edges), edges)


def _slot_index(x, e, a):
    """Integer edge / component index of a word slot (integral rationals accepted, as for the power)."""
    try:
        q = Fraction(x)
    except (TypeError, ValueError, OverflowError):
        q = None
    if isinstance(x, bool) or q is None or q.denominator != 1:
        raise ValueError("word slot (%r,%r): edge and component indices must be integers" % (e, a))
    return int(q)


def _word_slots(word, G, H, T):
    """Word -> tuple of (edge, index) slots: power-0 entries dropped, integer slots, edge in 0..N-1, index in
    0..H+T-1 (ValueError)."""
    if word is None:
        return ()
    if isinstance(word, dict):
        if word and not all(isinstance(k, tuple) for k in word):
            raise ValueError("bulk word: {(edge, index): power} or a sequence of (edge, index)")
        out = []
        for (e, a), p in word.items():
            if isinstance(p, bool) or Fraction(p) != int(Fraction(p)) or p < 0:
                raise ValueError("word {(edge, index): power}: power %r of slot (%s,%s) is not a nonnegative "
                                 "integer" % (p, e, a))
            out += [(_slot_index(e, e, a), _slot_index(a, e, a))] * int(p)
        word = out
    word = tuple((_slot_index(e, e, a), _slot_index(a, e, a)) for e, a in word)
    for e, a in word:
        if not 0 <= e < G.ne:
            raise ValueError("word slot (%d,%d): edge outside 0..%d" % (e, a, G.ne - 1))
        if not 0 <= a < H + T:
            raise ValueError("word slot (%d,%d): holomorphic component outside 0..%d" % (e, a, H - 1))
    return word


def _word(word, G, H, T):
    word = _word_slots(word, G, H, T)
    for e, a in word:
        if a >= H:
            raise UnsupportedCase("topological-current insertion (edge %d, real component %d): "
                                  "integrated moments of the real currents are not implemented in htk "
                                  "(sourced_locality gives them only at fixed Schwinger times)" % (e, a - H))
    return word


def check_bulk_inputs(G, H, T, lam, word=None):
    """Input validation shared by evaluate, cost_estimate and subject/fast (fast._lam_rows, evaluate_fast).

    lam -> nv-1 rows of Fractions by htk source_vectors (the bulk route's normalization): None iff H = 0; nv-1 rows,
    nv rows summing to zero, or {vertex: row} (root row checked); rows of length H (ValueError), exact rationals
    (TypeError for float / bool).  word -> tuple of (edge, holomorphic index) slots (_word: power-0 entries dropped,
    integer slots, ranges; ValueError; UnsupportedCase for a topological slot)."""
    w = _word(word, G, H, T)
    return source_vectors(G, lam, H=H), w


def _check_g_channel(G, D, kappa):
    """At zero momenta _sparsity_zero already checked. D=1 has two vertices."""
    if D >= 2 and not _zero_rows(kappa) and not sparsity_tight(G, D):
        raise UnsupportedCase("non-admissible graph at nonzero Fourier momenta")


def _check_bulk(G, H, T):
    _check_tight(G, H, T)
    if G.loops == 0:
        return
    try:
        _check_admissible(G, H + T)
    except ValueError as err:
        raise UnsupportedCase("non-admissible graph (%s): the Schwinger integral has a UV "
                              "subdivergence; no renormalized evaluator exists in htk" % err)


def _from_bulk_value(v, H, T, G, method_hint=None):
    method = _ROUTES.get(v.route, v.route)
    return Result(method=method_hint or method, kind="exact", route=v.route, H=H, T=T, n=G.loops, N=G.ne,
                  value=_canonical(v.coefficients), evidence=dict(v.evidence))


def _from_series(obj, H, T, G, width, max_cells, method):
    route = type(obj).__name__
    r = Result(method=method, kind="series", route=route, H=H, T=T, n=G.loops, N=G.ne, series=obj,
               phase_power=getattr(obj, "phase_power", 0),
               evidence={"reason": getattr(obj, "reason", None)})
    if method == "fourier-boundary":
        r.normalization = ("real coefficient of i^phase_power of the heat-boundary integral "
                           "int_{min t = eps, t <= L} D(t) iota_E vol, code/htk/bulk_fourier_boundary.py")
    if width is not None:
        kw = {} if max_cells is None else {"max_cells": max_cells}
        r.enclose(width, **kw)
    return r


_SERIES_NAMES = {
    "ExactHolomorphicCubeSeries": "holomorphic-cube-series",
    "ExactLocalFourierKernel": "local-fourier-circuit",
    "ExactFourierBoundary": "fourier-boundary",
    "ExactBulkSeries": "bulk-series",
}


# ---------------------------------------------------------------------------- defects

def _load(name, path, extra_path=None):
    if name in sys.modules:
        return sys.modules[name]
    if extra_path is not None:
        sys.path.insert(0, str(extra_path))
    try:
        spec = importlib.util.spec_from_file_location(name, path)
        mod = importlib.util.module_from_spec(spec)
        sys.modules[name] = mod
        spec.loader.exec_module(mod)
    finally:
        if extra_path is not None:
            sys.path.remove(str(extra_path))
    return mod


def _chain_module():
    return _load("htk_line_defect_chain", REPO / "explore/line-defects/chain.py",
                 REPO / "explore/line-defects")


def _fan_module():
    return _load("htk_line_defect_interval", REPO / "explore/line-defects/higher_f/interval.py",
                 REPO / "explore/line-defects/higher_f")


def _adjacency(G):
    adj = {v: [] for v in range(G.nv)}
    for a, b in G.edges:
        adj[a].append(b)
        adj[b].append(a)
    return adj


def _caterpillar(G, fixed):
    """Spine s_1..s_{m+1} (bulk), spokes s_i - d_i, d_i = fixed[i-1]; None if G is not of this form."""
    fixed = [_natural(v, "fixed vertex") for v in fixed]
    if any(v >= G.nv for v in fixed):
        raise ValueError("fixed vertex outside graph")
    if len(set(fixed)) != len(fixed) or len(fixed) < 2:
        return None
    m = len(fixed) - 1
    if G.nv != 2 * m + 2 or G.ne != 2 * m + 1 or not G.is_connected():
        return None
    if len(set(tuple(sorted(e)) for e in G.edges)) != G.ne:
        return None
    adj = _adjacency(G)
    spine = []
    for d in fixed:
        if len(adj[d]) != 1 or adj[d][0] in fixed:
            return None
        spine.append(adj[d][0])
    if len(set(spine)) != m + 1:
        return None
    for i in range(m):
        if spine[i + 1] not in adj[spine[i]]:
            return None
    return spine


def _exponents(values, size):
    row = tuple(_natural(x, "defect exponent") for x in values)
    if len(row) != size:
        raise ValueError(f"expected {size} defect exponents")
    return row


def _defect_spec(G, H, T, lam, kappa, word, fixed, method):
    """Checks of the defect routes (shared by evaluate and cost_estimate): ("gauge-box", spine, (hol, bar, p, q)) or
    ("ordered-fan", spine, (r, t, outputs))."""
    if method not in ("auto", "exact"):
        raise UnsupportedCase("fixed vertices: only the exact defect routes exist (method=%r)" % method)
    if T != 0 or H != 3:
        raise UnsupportedCase("fixed vertices with (H,T)=(%d,%d): the only defect evaluators are "
                              "the holomorphic line in C^3, (H,T)=(3,0)" % (H, T))
    if kappa is not None:
        raise UnsupportedCase("fixed vertices with topological momenta")
    if lam is not None:
        raise UnsupportedCase("fixed vertices with bulk holomorphic sources lam: the defect routes take "
                              "the fixed-vertex data and the numerator from `word`")
    fixed = list(fixed.keys()) if isinstance(fixed, dict) else list(fixed)
    if not isinstance(word, dict):
        raise UnsupportedCase("fixed vertices: `word` must be a dict, {'hol','bar','tangent'} (gauge box) "
                              "or {'r','t','outputs'} (ordered fan)")
    spine = _caterpillar(G, fixed)
    if spine is None:
        raise UnsupportedCase("fixed vertices %s on graph %s: only the caterpillar (bulk spine s_1..s_{m+1}, "
                              "spokes s_i-d_i to fixed d_i on one holomorphic line) is implemented"
                              % (fixed, G.edges))
    m = len(spine) - 1
    if {"hol", "bar"} <= set(word):
        if m != 1:
            raise UnsupportedCase("gauge-box numerator on a %d-loop caterpillar: chain.gauge_box is one-loop" % m)
        hol, bar = _exponents(word["hol"], 4), _exponents(word["bar"], 4)
        p, q = _exponents(word.get("tangent", (1, 0)), 2)
        return "gauge-box", spine, (hol, bar, p, q)
    if {"r", "t", "outputs"} <= set(word):
        r, t = _exponents(word["r"], 2), _exponents(word["t"], 2)
        outputs = tuple(_exponents(k, 2) for k in word["outputs"])
        if len(outputs) != m + 1:
            raise ValueError("ordered fan: %d outputs for %d defect attachments" % (len(outputs), m + 1))
        return "ordered-fan", spine, (r, t, outputs)
    raise UnsupportedCase("fixed vertices: word keys %s name no implemented defect observable "
                          "(gauge box: hol, bar[, tangent]; ordered fan: r, t, outputs)" % sorted(word))


def _defect(G, H, T, lam, kappa, word, fixed, method):
    kind, spine, data = _defect_spec(G, H, T, lam, kappa, word, fixed, method)
    m = len(spine) - 1
    if kind == "gauge-box":
        hol, bar, p, q = data
        coeffs = _chain_module().gauge_box(hol, bar, p, q)
        value = {"w^%d*z^%d" % (p + q - j, j): Fraction(c) for j, c in enumerate(coeffs) if c}
        return Result(method="defect-gauge-box", kind="exact", route="chain.gauge_box", H=H, T=T, n=1,
                      N=G.ne, value=value,
                      normalization="pi^2 (w-z) M / dbar(z0), Fernandez arXiv:2302.14292 (C.2): "
                                    "fixed[0] at (w,0,0), fixed[1] at (z,0,0)",
                      evidence={"hol": hol, "bar": bar, "tangent": (p, q), "spine": spine})
    r, t, outputs = data
    scaled = Fraction(_fan_module().ordered(r, t, outputs))
    value = {"pi^%d" % (-2 * m): scaled / 16 ** m} if scaled else {}
    return Result(method="defect-ordered-fan", kind="exact", route="higher_f.interval.ordered", H=H, T=T,
                  n=m, N=G.ne, value=value,
                  normalization="f^{(m)}_{(r,t)}(k_1..k_{m+1}) of Fernandez-Paquette arXiv:2412.17168; "
                                "fixed[i] = attachment of output k_{i+1}, fixed[0] at the P end",
                  evidence={"r": r, "t": t, "outputs": outputs, "spine": spine,
                            "scaled_(16pi^2)^m_f": scaled})


# ---------------------------------------------------------------------------- subject/foundations modules

def _load_foundation(name, path):
    """Import a subject/foundations script unchanged: no bytecode written there, sys.path restored."""
    if name in sys.modules:
        return sys.modules[name]
    saved_path, saved_flag = list(sys.path), sys.dont_write_bytecode
    sys.dont_write_bytecode = True
    try:
        return _load(name, path, Path(path).parent)
    finally:
        sys.path[:] = saved_path
        sys.dont_write_bytecode = saved_flag


def _pebble_module():
    return _load_foundation("htk_foundations_pebble", REPO / "subject/foundations/checks/pebble.py")


def _boundary_module():
    return _load_foundation("htk_foundations_check_boundary",
                            REPO / "subject/foundations/boundary/check_boundary.py")


# ---------------------------------------------------------------------------- sparsity zero (Cor. 9.5)

SPARSITY_ROUTE = "sparsity (Cor. 9.5)"


def sparsity_tight(G, D):
    """(D-1)Gamma (D,D+1)-tight by the pebble game of subject/foundations/checks/pebble.py.

    D >= 2, N = Dn+1, Gamma connected: True iff Gamma is admissible (Cor. 9.5, label prop:matroid)."""
    pb = _pebble_module()
    ok, left = pb.pebble_tight(G.nv, pb.fold(G.edges, D), D, D + 1)
    return bool(ok) and left == D + 1


def _zero_rows(rows):
    if rows is None:
        return True
    values = rows.values() if isinstance(rows, dict) else rows
    return not any(Fraction(x) for row in values for x in row)


def _check_tight(G, H, T):
    if not G.is_connected():
        raise ValueError("the graph is not connected")
    n, N = G.loops, G.ne
    if N != (H + T) * n + 1:
        raise ValueError("degree mismatch: |I| = %d but (H+T)n+1 = %d; Omega_Gamma has degree n(H+T) "
                         "and K_Gamma is defined only for |I|-1 = n(H+T)" % (N, (H + T) * n + 1))


def _sparsity_zero(G, H, T, kappa):
    """Exact 0 if (D-1)Gamma is not (D,D+1)-tight: Omega_Gamma = 0 identically (Cor. 9.5); None otherwise.

    Applies at kappa = 0 (Lemma 9.4 and the T=0 proof are statements about Omega_Gamma; the local value at
    kappa != 0, Thm 4.1, is defined for admissible graphs only)."""
    D = H + T
    if D < 2 or G.loops == 0 or not _zero_rows(kappa):
        return None
    if sparsity_tight(G, D):
        return None
    return Result(method="sparsity-zero", kind="exact", route=SPARSITY_ROUTE, H=H, T=T, n=G.loops, N=G.ne,
                  value={}, evidence={"pebble_game": "(D,D+1) = (%d,%d) on (D-1)Gamma: an edge is rejected"
                                      % (D, D + 1), "folded_edges": (D - 1) * G.ne,
                                      "reason": "(D-1)Gamma not (D,D+1)-tight: Omega_Gamma = 0 identically",
                                      "source": "subject/foundations/text/sections/s09_quantization.tex "
                                                "prop:matroid; subject/foundations/checks/pebble.py"})


# ---------------------------------------------------------------------------- boundary vertices (Thm 4.7)

BOUNDARY_ROUTE = "thm:bdry (Theorem 4.7), check_boundary.formula_total"
_BOUNDARY_SHORT = {"t", "eta", "vertices", "direction"}
_BOUNDARY_FULL = {"t", "directions"}


def _rat(x, what):
    if isinstance(x, (bool, float, complex)):
        raise TypeError("%s: exact rational required, got %r" % (what, x))
    return Fraction(x)


def _positive_width(width):
    width = _rat(width, "width")
    if width <= 0:
        raise ValueError("positive width required")
    return width


def _vertex_map(rows, nv, name):
    result = {}
    for key, row in rows.items():
        v = _natural(key, name + " vertex")
        if v >= nv or v in result:
            raise ValueError(f"{name}: repeated vertex or vertex outside 0..{nv - 1}")
        result[v] = row
    return result


def _gauss(x, what):
    QI = _boundary_module().QI
    if isinstance(x, QI):
        return x
    if hasattr(x, "re") and hasattr(x, "im"):
        return QI(_rat(x.re, what), _rat(x.im, what))
    if isinstance(x, (tuple, list)) and len(x) == 2:
        return QI(_rat(x[0], what), _rat(x[1], what))
    return QI(_rat(x, what))


def _eta(eta, N, what):
    if isinstance(eta, (int, Fraction)) and not isinstance(eta, bool):
        eta = (eta,) * N
    eta = tuple(eta)
    if len(eta) != N or any(isinstance(h, bool) or h not in (1, -1) for h in eta):
        raise ValueError("%s: eta is +1 (Neumann) or -1 (Dirichlet), or a tuple of N=%d such values" % (what, N))
    return tuple(int(h) for h in eta)


def _vertex_rows(rows, nv, width, name, allow_nonroot):
    out = [[Fraction(0)] * width for _ in range(nv)]
    if rows is None:
        return out
    if isinstance(rows, dict):
        items = _vertex_map(rows, nv, name).items()
    else:
        rows = list(rows)
        if len(rows) == nv - 1 and allow_nonroot:
            rows = rows + [[0] * width]
        if len(rows) != nv:
            raise ValueError("boundary: %s needs %s rows or {vertex: row} (no balance condition)"
                             % (name, "nv-1 or nv" if allow_nonroot else "nv"))
        items = enumerate(rows)
    for v, row in items:
        if len(row) != width:
            raise ValueError("boundary: %s row of vertex %s: vertex outside 0..%d or length != %d"
                             % (name, v, nv - 1, width))
        out[v] = [_rat(x, name) for x in row]
    return out


def boundary_directions(G, H, T, lam, kappa, boundary):
    """(t, directions) of Theorem 4.7 in the data format of subject/foundations/boundary/BOUNDARY.md section 0.

    Short form {"t", "eta", "vertices", "direction"}: directions 0..H-1 holomorphic, H..H+T-1 real; boundary
    direction H+direction (default direction 0): vertices fixed at u = height ({v: height}, or a set: height 0),
    the others integrated on [0, inf), source kappa; every other direction: root nv-1 fixed at 0 (bulk gauge),
    sources lam (holomorphic) and kappa (real).  Full form {"t", "directions": [spec, ...]}: specs as given
    (kind, fixed, source, anti, eta), lam = kappa = None.
    """
    if not isinstance(boundary, dict):
        raise ValueError("boundary must be a dict (README section 4b)")
    keys = set(boundary)
    nv, N, root = G.nv, G.ne, G.nv - 1
    if "t" not in boundary:
        raise ValueError("boundary: 't' (Schwinger times, N positive rationals) is required: Theorem 4.7 is a "
                         "fixed-t identity")
    t = [_rat(x, "boundary t") for x in boundary["t"]]
    if len(t) != N or any(x <= 0 for x in t):
        raise ValueError("boundary: t must be N=%d positive rationals" % N)
    if "directions" in boundary:
        if keys - _BOUNDARY_FULL:
            raise ValueError("boundary: full form takes keys %s, got %s" % (sorted(_BOUNDARY_FULL), sorted(keys)))
        if lam is not None or kappa is not None:
            raise ValueError("boundary: full form carries its sources in the direction specs; lam = kappa = None")
        specs = list(boundary["directions"])
        dirs = []
        for a, d in enumerate(specs):
            what = "boundary direction %d" % a
            if not isinstance(d, dict) or d.get("kind") not in ("hol", "real") or \
                    set(d) - {"kind", "fixed", "source", "anti", "eta"}:
                raise ValueError("%s: dict with kind 'hol' | 'real' and keys fixed, source, anti, eta" % what)
            fixed, source, anti = (
                _vertex_map(dict(d.get(key) or {}), nv, what) for key in ("fixed", "source", "anti")
            )
            if d["kind"] == "hol":
                if d.get("eta") is not None:
                    raise ValueError("%s: boundary conditions eta exist in real directions only" % what)
                fx = {}
                for v, X in fixed.items():
                    if not isinstance(X, (tuple, list)) or len(X) != 2:
                        raise ValueError("%s: holomorphic fixed vertex %s needs (z, zbar)" % (what, v))
                    fx[v] = (_gauss(X[0], what), _gauss(X[1], what))
                dirs.append(dict(kind="hol", fixed=fx,
                                 source={v: _gauss(x, what) for v, x in source.items()},
                                 anti={v: _gauss(x, what) for v, x in anti.items()},
                                 eta=None))
            else:
                if anti:
                    raise ValueError("%s: anti-holomorphic sources exist in holomorphic directions only" % what)
                eta = None if d.get("eta") is None else _eta(d["eta"], N, what)
                dirs.append(dict(kind="real", fixed={v: _rat(x, what) for v, x in fixed.items()},
                                 source={v: _rat(x, what) for v, x in source.items()}, eta=eta))
        if sum(d["kind"] == "hol" for d in dirs) != H or sum(d["kind"] == "real" for d in dirs) != T:
            raise ValueError("boundary: the direction specs must contain H=%d holomorphic and T=%d real "
                             "directions" % (H, T))
        return t, dirs
    if keys - _BOUNDARY_SHORT or "eta" not in keys:
        raise ValueError("boundary: short form takes keys %s ('t', 'eta' required), got %s"
                         % (sorted(_BOUNDARY_SHORT), sorted(keys)))
    if T < 1:
        raise ValueError("boundary: the boundary x^R = 0 lies in a topological direction; T >= 1 required")
    j = boundary.get("direction", 0)
    if isinstance(j, bool) or int(j) != j or not 0 <= j < T:
        raise ValueError("boundary: direction is a topological index 0..%d" % (T - 1))
    j = int(j)
    eta = _eta(boundary["eta"], N, "boundary")
    verts = boundary.get("vertices") or {}
    if not isinstance(verts, dict):
        verts = dict.fromkeys(verts, 0)
    verts = {v: _rat(h, "boundary height") for v, h in _vertex_map(verts, nv, "boundary").items()}
    if H == 0 and lam is not None:
        raise ValueError("sources lam given at H=0")
    lam_rows = _vertex_rows(lam, nv, H, "lam", True)
    kap_rows = _vertex_rows(kappa, nv, T, "kappa", False)
    QI = _boundary_module().QI
    dirs = []
    for i in range(H):
        dirs.append(dict(kind="hol", fixed={root: (QI(0), QI(0))},
                         source={v: QI(lam_rows[v][i]) for v in range(nv) if v != root and lam_rows[v][i]},
                         anti={}, eta=None))
    for jj in range(T):
        if jj == j:
            dirs.append(dict(kind="real", fixed=dict(verts),
                             source={v: kap_rows[v][jj] for v in range(nv) if v not in verts and kap_rows[v][jj]},
                             eta=eta))
        else:
            dirs.append(dict(kind="real", fixed={root: Fraction(0)},
                             source={v: kap_rows[v][jj] for v in range(nv) if v != root and kap_rows[v][jj]},
                             eta=None))
    return t, dirs


def _form_labels(N, dirs, bits):
    labels = {e: "dt%d" % e for e in range(N)}
    for a, (d, fb) in enumerate(zip(dirs, bits)):
        for v, b in fb.items():
            labels[b] = "d%s[%d,%d]" % ("zb" if d["kind"] == "hol" else "u", a, v)
    return labels


def _form_symbol(mask, labels):
    import sympy as sp
    names = [labels[b] for b in sorted(labels) if mask >> b & 1]
    return sp.Integer(1) if not names else sp.Symbol("^".join(names), commutative=True)


def _qi_sympy(c):
    import sympy as sp
    re, im = (Fraction(c.re), Fraction(c.im)) if hasattr(c, "re") else (Fraction(c), Fraction(0))
    return sp.Rational(re.numerator, re.denominator) + sp.I * sp.Rational(im.numerator, im.denominator)


def _form_sympy(value, w, labels):
    import sympy as sp
    total = sp.Integer(0)
    for (Us, phi), form in value.items():
        pref = sp.exp(_qi_sympy(phi))
        for U, wa in zip(Us, w):
            pref *= sp.Rational(Fraction(U).numerator, Fraction(U).denominator) ** -sp.Rational(
                Fraction(wa).numerator, Fraction(wa).denominator)
        for mask, c in form.items():
            total += _qi_sympy(c) * pref * _form_symbol(mask, labels)
    return total


def _boundary_spec(G, H, T, lam, kappa, word, fixed, method, cutoffs, boundary):
    """Checks of the boundary route (shared by evaluate and cost_estimate) -> (t, directions)."""
    if method not in ("auto", "exact"):
        raise ValueError("boundary: method 'auto' or 'exact' (one route: Theorem 4.7), not %r" % method)
    if cutoffs is not None or fixed is not None:
        raise ValueError("boundary: cutoffs and fixed are not used (fixed vertices: boundary['vertices'] or "
                         "the direction specs)")
    if _word_slots(word, G, H, T):
        raise UnsupportedCase("boundary with a current word: Theorem 4.7 has vertex sources only "
                              "(vertex numerators: kappa-derivatives of the projected sources, BOUNDARY.md "
                              "section 3; not implemented)")
    cb = _boundary_module()
    t, dirs = boundary_directions(G, H, T, lam, kappa, boundary)
    nv = G.nv
    for a, d in enumerate(dirs):
        if d["eta"] is None:
            continue
        for v in range(nv):
            if v not in d["fixed"] and cb.chi(nv, G.edges, d["eta"], v) > 0 and not d["source"].get(v, 0):
                raise UnsupportedCase("boundary direction %d, vertex %d: chi = +1 and kappa = 0; the projected "
                                      "source c = (1 - chi)/2 = 0, the plain half-line integral has erf terms "
                                      "(BOUNDARY.md section 7.1, not covered)" % (a, v))
    return t, dirs


def _boundary(G, H, T, lam, kappa, word, fixed, method, cutoffs, boundary):
    """Theorem 4.7 at fixed t: 2^-k sum_{sigma in Sigma} w_eta(sigma) ... (BOUNDARY.md section 3)."""
    t, dirs = _boundary_spec(G, H, T, lam, kappa, word, fixed, method, cutoffs, boundary)
    cb = _boundary_module()
    nv, N = G.nv, G.ne
    total, per, nonunimodular = cb.formula_total(nv, list(G.edges), t, dirs)
    bits = cb.assign_bits(nv, N, dirs)
    labels = _form_labels(N, dirs, bits)
    bdry = [a for a, d in enumerate(dirs) if d["eta"] is not None]
    return Result(method="half-space-images", kind="form", route=BOUNDARY_ROUTE, H=H, T=T, n=G.loops, N=N,
                  value=total,
                  normalization="int_{X_b} (wedge_e P_e) e^src, measure pi^(-1/2) du, fixed t (s04 Theorem 4.7) "
                                "= sum_{(U,Phi)} prod_a U_a^(-w_a) e^Phi sum_mask c omega_mask",
                  evidence={"t": t, "directions": dirs, "w": [Fraction(1) if d["kind"] == "hol" else Fraction(1, 2)
                                                             for d in dirs],
                            "bits": labels, "boundary_directions": bdry,
                            "k": sum(sum(1 for v in range(nv) if v not in dirs[a]["fixed"]) for a in bdry),
                            "sign_patterns": sum(2 ** N if d["eta"] is not None else 1 for d in dirs),
                            "nonunimodular_patterns": nonunimodular,
                            "source": "subject/foundations/boundary/BOUNDARY.md; check_boundary.log (48/48)"})


# ---------------------------------------------------------------------------- exact bulk routes

def _stages(budget, escalate):
    """(determinant, polynomial_options, label) of the exact attempts, in order."""
    stages = [("laplace", _budget(budget), "polynomial_budget %d, Laplace" % budget)]
    if escalate and budget < ESCALATION_BUDGET:
        stages += [("bareiss", dict(ESCALATION_OPTIONS), "ESCALATION_OPTIONS, Bareiss"),
                   ("laplace", dict(ESCALATION_OPTIONS), "ESCALATION_OPTIONS, Laplace")]
    return stages


def _bulk_job(G, lam, route, common, determinant, options):
    """evaluate_bulk -> ("exact", coefficients, htk route, evidence) or ("series", reason)."""
    def job():
        if determinant == "laplace":
            with _laplace():
                v = evaluate_bulk(G, lam, route=route, polynomial_options=options, **common)
        else:
            v = evaluate_bulk(G, lam, route=route, polynomial_options=options, **common)
        if isinstance(v, BulkKernelValue):
            return ("exact", dict(v.coefficients), v.route, _plain(v.evidence))
        return ("series", str(getattr(v, "reason", "")))
    return job


def _guarded(job, rss_limit, wall_limit):
    if rss_limit is None and wall_limit is None:
        return ("ok", job(), {"in_process": True})
    return _run_guarded(job, rss_limit, wall_limit)


def _is_sp(G, D):
    try:
        sp_reduce(G, D=D)
        return True
    except NotSeriesParallel:
        return False


def _exact_bulk(G, lam, H, T, w, method, common, budget, escalate, rss_limit, wall_limit, width, max_cells):
    """Exact attempts of _stages, each in its own guarded child; the next stage runs after a polynomial
    budget failure or a kill.  A killed auto attempt on a series-parallel graph is repeated with
    route='periods'.  No exact value: certified series (auto) or UnsupportedCase (exact, periods)."""
    route = "periods" if method == "periods" else "auto"
    stages, log, reason, i = _stages(budget, escalate), [], None, 0
    while i < len(stages):
        determinant, options, label = stages[i]
        status, payload, info = _guarded(_bulk_job(G, lam, route, common, determinant, options), rss_limit,
                                         wall_limit)
        log.append(dict(route=route, stage=label, status=status if status != "ok" else payload[0], **info))
        if status == "error":
            raise payload
        if status == "ok" and payload[0] == "exact":
            _, coefficients, hroute, evidence = payload
            r = Result(method=_ROUTES.get(hroute, hroute), kind="exact", route=hroute, H=H, T=T, n=G.loops,
                       N=G.ne, value=_canonical(coefficients), evidence=evidence)
            r.evidence.update(polynomial_stage=label, guard=log)
            return r
        if status == "killed":
            reason = "exact route stopped (%s, %s); raise rss_limit / wall_limit" % (label, payload)
            if route == "auto" and _is_sp(G, H + T):
                # series-parallel reduction over the limit (D6n3-240, D6n3-242 at (6,0)): global polynomial
                route = "periods"
                continue
        else:
            reason = payload[1]
            if not any(b in reason for b in _BUDGET_REASONS):
                break
        i += 1
    if method in ("exact", "periods"):
        raise UnsupportedCase("no exact value for this graph/word (method=%r): %s; a certified series "
                              "exists (method='auto' or 'series')" % (method, reason))
    obj = _complete_integral(G, source_vectors(G, lam, H=H), H, T, w, reason)
    r = _from_series(obj, H, T, G, width, max_cells, _SERIES_NAMES.get(type(obj).__name__, type(obj).__name__))
    r.evidence["guard"] = log
    return r


# ---------------------------------------------------------------------------- shared checks (evaluate, cost_estimate)

def _dimensions(H, T):
    return _natural(H, "H"), _natural(T, "T")


def _common_args(method, H, T, rss_limit, wall_limit, polynomial_budget):
    if method not in METHODS:
        raise ValueError("method must be one of %s" % (METHODS,))
    H, T = _dimensions(H, T)
    for name, limit in (("rss_limit", rss_limit), ("wall_limit", wall_limit)):
        if limit is not None and not limit > 0:
            raise ValueError("%s must be positive or None" % name)
    _budget(polynomial_budget)
    return H, T, int(polynomial_budget)


def _bulk_checks(G, H, T, lam, kappa, word, method, cutoffs):
    """Bulk inputs (fixed = boundary = None): word and sources (check_bulk_inputs), kappa, cutoffs -> word slots."""
    w = check_bulk_inputs(G, H, T, lam, word)[1]
    if kappa is not None and T == 0:
        raise ValueError("topological momenta kappa require T >= 1")
    if kappa is not None:
        source_vectors(G, kappa, H=T)
    if cutoffs is not None and method not in ("auto", "boundary"):
        raise ValueError("cutoffs select the heat-boundary route (method 'auto' or 'boundary'), "
                         "not method=%r" % method)
    if cutoffs is not None or method == "boundary":
        if cutoffs is None:
            raise ValueError("method='boundary' requires cutoffs=(epsilon, L or None)")
        if T == 0:
            raise ValueError("heat-boundary cutoffs require T >= 1")
    return w


# ---------------------------------------------------------------------------- entry point


def _mixed_spec(G, H, T, lam, kappa, word, fixed, method, cutoffs, width, boundary, mixed):
    """The mixed route is opt-in. Axis labels always refer to the supplied direction order."""
    if not isinstance(mixed, dict) or "directions" not in mixed:
        raise ValueError("mixed requires an ordered directions list")
    if any(x is not None for x in (lam, kappa, fixed, boundary)):
        raise ValueError("mixed carries all positions and sources inside directions")
    domain = mixed.get("domain", "local")
    if domain not in ("fibre", "local", "box", "uv", "ir"):
        raise ValueError("mixed domain must be fibre, local, box, uv or ir")
    fibre = domain == "fibre"
    if method != "auto" and method != ("exact" if fibre else "series"):
        raise ValueError("use auto or the domain's exact (fibre) / series (integrated) method")
    if set(mixed) - ({"directions", "domain", "t"} if fibre else
                     {"directions", "domain", "part", "exterior"}):
        raise ValueError("unknown or incompatible mixed key")
    if fibre and ("t" not in mixed or width is not None):
        raise ValueError("fibre requires t, without a width")
    part = mixed.get("part", "real")
    if part not in ("real", "imag"):
        raise ValueError("mixed part must be real or imag")
    if not G.ne or not H + T:
        raise ValueError("mixed requires edges and directions")
    limits = None
    if domain in ("fibre", "local"):
        if cutoffs is not None:
            raise ValueError("cutoffs apply only to uv, ir, box")
    else:
        if cutoffs is None:
            raise ValueError("finite cutoffs required")
        lo, hi = (_rat(t, "mixed cutoff") for t in cutoffs)
        if not 0 < lo < hi:
            raise ValueError("mixed requires 0 < epsilon < L")
        limits = lo, hi
    specs = list(mixed["directions"])
    for d in specs:
        if not isinstance(d, dict):
            raise ValueError("direction must be a dict")
        for key in ("fixed", "source", "anti"):
            rows = d.get(key, {})
            if not isinstance(rows, dict) or any(type(v) is not int for v in rows):
                raise ValueError("mixed positions and sources need integer vertex keys")
        if set(d.get("fixed", {})) & (set(d.get("source", {})) | set(d.get("anti", {}))):
            raise ValueError("no sources on fixed vertices")
    t, dirs = boundary_directions(G, H, T, None, None,
                                  {"directions": specs, "t": mixed.get("t", [1] * G.ne)})
    slots = _word_slots(word, G, H, T)
    words = [tuple(e for e, j in slots if j == a) for a in range(H + T)]
    cb = _boundary_module()
    bits = cb.assign_bits(G.nv, G.ne, dirs)
    ext = 0
    for a, v in mixed.get("exterior", ()):
        if type(a) is not int or type(v) is not int or not 0 <= a < len(bits) or v not in bits[a]:
            raise ValueError("mixed exterior selects (axis, fixed vertex) pairs")
        slot = 1 << bits[a][v]
        if ext & slot:
            raise ValueError("repeated mixed exterior slot")
        ext |= slot
    if not fibre:
        degree = sum(G.ne - G.nv + len(d["fixed"]) for d in dirs)
        if degree != G.ne - int(domain != "box") + ext.bit_count():
            raise ValueError("mixed time and exterior degree mismatch")
    if domain == "local":
        # Theorem 4.10: local UV specialization only after imposing (MA).
        for a, d in enumerate(dirs):
            real = d["kind"] == "real"
            if ext or any((bool(x) if real else any(x)) for x in d["fixed"].values()):
                raise ValueError("mixed local requires zero fixed values and empty exterior")
            if real:
                if words[a]:
                    raise UnsupportedCase("real current contacts require fibre or finite cutoffs"
                                          " (a tree square already diverges)")
                d["source"] = {}
            else:
                d["anti"] = {}
    module = _load_foundation("htk_mixed_heat", Path(__file__).with_name("mixed_heat.py"))
    return module, dirs, words, domain, ext, limits, int(part == "imag"), t


def _mixed(G, H, T, spec, width, max_cells):
    module, dirs, words, domain, ext, limits, part, t = spec
    evidence = {"directions": dirs, "words": words, "domain": domain,
                "w": [Fraction(1, 2) if d["kind"] == "real" else Fraction(1) for d in dirs],
                "bits": _form_labels(G.ne, dirs, module.assign_bits(G.nv, G.ne, dirs))}
    params = dict(method="mixed-" + domain, route="mixed_heat", H=H, T=T, n=G.loops, N=G.ne,
                  evidence=evidence, normalization="mixed position-space heat form in supplied axis order")
    if domain == "fibre":
        evidence.update(t=t)
        return Result(**params, kind="form", value=module.fibre(G, dirs, words, t))
    series = module.integrate(G, dirs, words, domain, ext, limits, part)
    evidence.update(charts=len(series.charts), part="imag" if part else "real", exterior=ext, cutoffs=limits)
    result = Result(**params, kind="series", series=series)
    if width is not None:
        result.enclose(width, max_cells=max_cells)
    return result


def evaluate(edges, H, T, lam, kappa=None, word=None, fixed=None, method="auto", *,
             cutoffs=None, width=None, max_cells=None, period_timeout=180, polynomial_budget=1,
             escalate=True, rss_limit=1500, wall_limit=None, boundary=None, mixed=None):
    """K_Gamma(lam; 0) or its moment prod_{(e,i) in word} y^i_e, normalization of CONVENTIONS.md section 2.

    edges   list of (tail, head), vertices 0..nv-1, root nv-1; or an htk Graph
    H, T    holomorphic and topological dimensions
    lam     H-vectors: nv-1 non-root rows, nv balanced rows, or {vertex: row}; None for H=0
    kappa   balanced rational T-vectors (topological Fourier momenta), same formats; requires T>=1
    word    sequence of (edge, holomorphic index) or {(edge, index): power >= 0}; fixed: dict (README)
    fixed   ordered list of fixed vertices on one holomorphic line (defect routes), else None
    method  auto | exact | series-parallel | periods | series | g-series | boundary | oracle
    cutoffs (epsilon, L or None): heat-boundary integral at kappa (method auto or boundary)
    width   if given, certified series are enclosed to this rational width
    polynomial_budget  integer k: BulkPolynomial limits max_terms, max_total_terms, max_minors times k
    escalate  after a polynomial budget failure (k < 10): retry with ESCALATION_OPTIONS (Bareiss, then Laplace)
    rss_limit, wall_limit  MB, s: exact bulk routes and the oracle run in a child process that is killed
                           beyond these limits (None, None: in process, unguarded)
    boundary  dict: fixed-t image-propagator fibre integral of Theorem 4.7 (README section 4b), kind 'form'
    mixed     dict: directions, domain, component and exterior selection (README section 4c)
    Zero-loop graph: K = chi^D prod y, chi = sgn det B^T (README section 2).
    (D-1)Gamma not (D,D+1)-tight, D >= 2, kappa = 0: exact 0, route SPARSITY_ROUTE (Cor. 9.5), every method.
    """
    H, T, budget = _common_args(method, H, T, rss_limit, wall_limit, polynomial_budget)
    if width is not None:
        width = _positive_width(width)
    if max_cells is not None:
        max_cells = _natural(max_cells, "max_cells")
        if not max_cells:
            raise ValueError("positive max_cells required")
    G = _graph(edges)
    if mixed is not None:
        spec = _mixed_spec(G, H, T, lam, kappa, word, fixed, method, cutoffs, width, boundary, mixed)
        return _mixed(G, H, T, spec, width, max_cells)
    if boundary is not None:
        return _boundary(G, H, T, lam, kappa, word, fixed, method, cutoffs, boundary)
    if fixed is not None:
        return _defect(G, H, T, lam, kappa, word, fixed, method)
    w = _bulk_checks(G, H, T, lam, kappa, word, method, cutoffs)
    if cutoffs is not None or method == "boundary":
        _check_bulk(G, H, T)
        obj = evaluate_bulk(G, lam, H=H, T=T, word=w, momenta=kappa if kappa is not None else
                            [[0] * T for _ in range(G.nv - 1)], boundary_cutoffs=tuple(cutoffs),
                            polynomial_options=_budget(budget))
        return _from_series(obj, H, T, G, width, max_cells, "fourier-boundary")
    _check_tight(G, H, T)
    zero = _sparsity_zero(G, H, T, kappa)
    if zero is not None:
        return zero
    if method == "g-series" and G.loops:
        _check_g_channel(G, H + T, kappa)
        if T >= 2 or (T == 1 and G.loops % 2):
            return Result(method="local-vanishing", kind="exact", route="exact bulk vanishing",
                          H=H, T=T, n=G.loops, N=G.ne, value={})
        from htk.g_kernel import GKernel
        obj = GKernel(G, source_vectors(G, lam, H=H), T, w)
        result = _from_series(obj, H, T, G, width, max_cells, method)
        result.evidence.update(bound=obj.bound, local_fourier_independence=kappa is not None)
        return result
    _check_bulk(G, H, T)
    common = dict(H=H, T=T, word=w, momenta=kappa, period_timeout=period_timeout)

    if G.loops == 0:
        r = _from_bulk_value(evaluate_bulk(G, lam, **common), H, T, G)
        chi = tree_sign(G, H + T)
        r.evidence.update(tree_sign=chi, tree_convention="Omega_tree = (sgn det B^T)^(H+T)")
        return r

    if method == "oracle":
        from htk.oracle import kernel as oracle_kernel
        if T > 1:
            raise UnsupportedCase("oracle with T=%d: the oracle density exists for T in {0,1}" % T)
        if kappa is not None and any(any(x for x in row) for row in
                                     (kappa.values() if isinstance(kappa, dict) else kappa)):
            raise UnsupportedCase("oracle at nonzero kappa (use the local value, method='auto')")
        rows = None if H == 0 else _lam_rows(G, lam, H)
        status, payload, info = _guarded(lambda: oracle_kernel(G, rows, T, powers=dict(Counter(w)) or None),
                                         rss_limit, wall_limit)
        if status == "error":
            if isinstance(payload, (ValueError, NotImplementedError, AssertionError)):
                raise UnsupportedCase("oracle: %s" % payload)
            raise payload
        if status == "killed":
            raise UnsupportedCase("oracle: stopped (%s)" % payload)
        val, err = payload
        return Result(method="oracle-lattice", kind="numeric", route="htk.oracle.kernel", H=H, T=T,
                      n=G.loops, N=G.ne, value={"1": val}, error=err,
                      evidence={"certified": False, "guard": [info]})

    if T >= 2 or (T == 1 and G.loops % 2):
        return _from_bulk_value(evaluate_bulk(G, lam, **common), H, T, G)

    if method == "series-parallel":
        rows = source_vectors(G, lam, H=H)

        def sp_job():
            try:
                red = sp_reduce(G, D=H + T)
            except NotSeriesParallel:
                return None
            res = red.integrate(rows, T=T, powers=dict(Counter(w)), check=2)
            return ({("1" if not k else "pi^%d" % k): v for k, v in res.c.items()}
                    if isinstance(res, PiNumber) else {"1": Fraction(res)})
        status, payload, info = _guarded(sp_job, rss_limit, wall_limit)
        if status == "error":
            raise payload
        if status == "killed":
            raise UnsupportedCase("method='series-parallel': stopped (%s)" % payload)
        if payload is None:
            raise UnsupportedCase("method='series-parallel': the graph is not series-parallel for D=%d"
                                  % (H + T))
        return Result(method="series-parallel", kind="exact", route="spred.integrate", H=H, T=T,
                      n=G.loops, N=G.ne, value=_canonical(payload),
                      evidence={"independent_density_controls": 2, "guard": [info]})

    if method == "series":
        obj = evaluate_bulk(G, lam, route="circuit", **common)
        if isinstance(obj, BulkKernelValue):
            return _from_bulk_value(obj, H, T, G)
        return _from_series(obj, H, T, G, width, max_cells, _SERIES_NAMES.get(type(obj).__name__,
                                                                           type(obj).__name__))

    return _exact_bulk(G, lam, H, T, w, method, common, budget, escalate, rss_limit, wall_limit, width,
                       max_cells)


def _budget(k):
    if isinstance(k, bool) or int(k) != k:
        raise ValueError("polynomial_budget must be a positive integer")
    k = int(k)
    if k < 1:
        raise ValueError("polynomial_budget must be a positive integer")
    if k == 1:
        return None
    return dict(max_terms=k * 1_000_000, max_total_terms=k * 3_000_000, max_minors=k * 100_000)


def _lam_rows(G, lam, H):
    return [[float(x) for x in row] for row in source_vectors(G, lam, H=H)]


# ---------------------------------------------------------------------------- cost statements (README section 6.1)

HERE = Path(__file__).resolve().parent
_NON_SP_EXACT = ("scalar-periods", "zero-polynomial", "series-fibre-zero", "series-fibres",
                 "saved-source-polynomial", "odd-symmetry-zero", "parallel-paths")
_MEASURED = {}
ORACLE_MAXPTS = 60_000_000   # htk.oracle.kernel_lattice: maxpts per lattice run, 2 runs


def _measured_rows():
    if not _MEASURED:
        scan = []
        path = HERE / "review_scan.jsonl"
        if path.exists():
            for line in path.read_text().split("\n"):
                if line.strip():
                    scan.append(json.loads(line))
        bench = json.loads((HERE / "bench.json").read_text()) if (HERE / "bench.json").exists() else []
        _MEASURED.update(scan=scan, bench=bench)
    return _MEASURED


def _class_stats(rows, source, wall="wall", rss="peak_mb"):
    if not rows:
        return None
    walls = sorted(float(r[wall]) for r in rows)
    return {"source": source, "entries": len(rows), "median_wall_s": walls[len(walls) // 2],
            "max_wall_s": walls[-1], "peak_mb": max(float(r[rss]) for r in rows)}


def _measured(D, n, T, methods):
    """Wall / RSS of earlier runs of the same class: review_scan.jsonl (this evaluator, n <= 4), else bench.json."""
    data = _measured_rows()
    rows = [r for r in data["scan"] if r.get("H", 0) + r.get("T", 0) == D and r.get("n") == n and
            r.get("T") == T and r.get("method") in methods and r.get("kind") == "exact"]
    if rows:
        return _class_stats(rows, "review_scan.jsonl (D=%d, n=%d, T=%d)" % (D, n, T))
    rows = [r for r in data["bench"] if r.get("H", 0) + r.get("T", 0) == D and r.get("n") == n and
            r.get("T") == T and r.get("status") == "ok" and str(r.get("method")).split(" ")[0] in methods]
    return _class_stats(rows, "bench.json (pre-review evaluator; D=%d, n=%d, T=%d)" % (D, n, T), rss="rss")


def _measured_bench(method, n, T):
    rows = [r for r in _measured_rows()["bench"] if r.get("method") == method and r.get("n") == n and
            r.get("T") == T and r.get("status") == "ok"]
    return _class_stats(rows, "bench.json (%s, n=%d, T=%d)" % (method, n, T), rss="rss")


def _levels(per_level, level, cumulative):
    """per_level(l) for l = level (and the cumulative sum through level when the route refines all levels)."""
    if level is None:
        return {}
    level = int(level)
    out = {"level": level, "cells": per_level(level)}
    if cumulative:
        out["cells_cumulative"] = sum(per_level(j) for j in range(level + 1))
    return out


def _fourier_cells(obj, N, width, level):
    """ExactFourierBoundary cells at refinement level l: N (s 2^l)^(N-1), s = base segments of [eps, L]."""
    out = {"epsilon": obj.epsilon}
    limit = obj.upper_cutoff
    if limit is None and N == 1:
        limit = obj.epsilon
    if limit is None and width is not None:
        constant = obj.tail_bound(obj.epsilon)
        quotient = 8 * constant / Fraction(width)
        limit = obj.epsilon * max(1, -(-quotient.numerator // quotient.denominator)) ** 4
    if limit is None:
        out.update(segments=None, note="L = infinity: s = number of dyadic segments of [eps, L(width)]; "
                                       "give width")
        return out
    s = len(obj._base_segments(limit))
    out.update(upper_cutoff=limit, segments=s, cells_formula="N*(s*2^l)^(N-1) = %d*(%d*2^l)^%d" % (N, s, N - 1))
    out.update(_levels(lambda j: N * (s << j) ** (N - 1), level, False))
    return out


def _series_cost(G, H, T, lam, w, width, level):
    """Certified series fallback: cells as a function of the requested refinement level (order) l."""
    from htk import brute
    n, N = G.loops, G.ne
    if T == 0:
        charts = int(brute.symanzik_U(G, [1] * N)) * factorial(n)
        bound = {"charts": charts, "cells_formula": "tau(Gamma)*n!*2^(l(N-1)) = %d*2^(%d l)" % (charts, N - 1)}
        bound.update(_levels(lambda j: charts * 2 ** (j * (N - 1)), level, True))
        return ("holomorphic-cube-series", "series",
                "cells(l) = tau(Gamma) n! 2^(l(N-1)) at level l, all levels 0..l refined (htk.holomorphic_cubes); "
                "each cell: one interval determinant of size n*H", bound)
    if T == 1 and n % 2 == 0:
        bound = {"cells_formula": "N*(s*2^l)^(N-1), s = dyadic segments of [1, L(width)]"}
        if lam is not None or H == 0:
            from htk.bulk_fourier_boundary import ExactLocalFourierKernel
            obj = ExactLocalFourierKernel(G, source_vectors(G, lam, H=H), H=H, word=w).boundary
            bound.update(_fourier_cells(obj, N, width, level))
        return ("local-fourier-circuit", "series",
                "cells(l) = N (s 2^l)^(N-1) at level l, eps = 1, L = ceil(8 tail(1)/width)^4, s = dyadic segments "
                "(htk.bulk_fourier_boundary); levels 0..l refined", bound)
    return (None, None, "no certified series (T=%d, n=%d)" % (T, n), None)


NONSP_COUNT_BUDGET = 200_000   # DP states per level of the count |B|; above it the chain count bounds |B|


def _nonsp_bound(G, H, T, w):
    """A priori sizes of the exact non-SP polynomial routes (s08 Prop. 'Cost of exact non-series-parallel
    evaluation', subject/fast/COST.md): BulkPolynomial numerator P = N0/U^k with the word factors (k = 0 worst
    case), chain collapse of _scalar_components, period table.  Graph data only, nothing integrated."""
    cb = _load("htk_fast_cost_bound", REPO / "subject/fast/cost_bound.py")
    n, N = G.loops, G.ne
    b = cb.apriori(G, H, T, k=0, wl=len(w), budget=NONSP_COUNT_BUDGET)
    size = n * n - 1
    if T == 0 or (n in (2, 4) and H >= 2):
        algorithm = {"method": "linear_minor" if T == 0 else "gaussian_minor", "size": size,
                     "determinants": 1 if T == 0 else (N if n == 2 else N * N),
                     "entries": "linear forms in N times", "minor_terms_max": b["minor_terms_max"]}
        if size <= LAPLACE_MAX:
            algorithm.update(laplace_steps_max=b["laplace_steps_full"], laplace_products_max=b["laplace_products_full"])
        else:
            algorithm.update(bareiss_products_max=b["bareiss_products_max"])
    else:
        algorithm = {"method": "pfaffian", "topological_minors": comb(N - 1, n), "holomorphic_minor_size": N - 1 - n}
    return {"numerator_degree": b["degree"], "numerator_degree_formula": "n^2-1-nT/2-nk+n|w|, k = U-division exponent",
            "edge_degree_max": b["edge_degree_max"], "chain_degree_max": b["chain_degree_max"],
            "core_edges": b["chains"], "core_edges_max": 3 * n - 3 if n >= 2 else 1, "chain_lengths": b["lengths"],
            "exponent_vectors": b["alpha"], "exponent_vectors_matroid": b["alpha_matroid"],
            "exponent_vectors_chain": b["alpha_chain"], "exponent_vectors_power": b["alpha_power"],
            "period_table_entries": b["alpha"], "monomials": b["monomials"], "monomials_chain": b["monomials_chain"],
            "beta_factors_per_monomial": b["beta_factors_per_monomial"],
            "collapse_operations": (N + b["chains"]) * b["monomials"], "determinant": algorithm,
            "previous_bound": {"exponent_vectors_s07": b["alpha_old_s07"], "monomials_s08": b["monomials_old_s08"],
                               "q'": b["q_old"]}}


def cost_estimate(edges, H, T, lam=None, kappa=None, word=None, fixed=None, method="auto", *, cutoffs=None,
                  width=None, level=None, boundary=None, mixed=None, polynomial_budget=1, escalate=True, rss_limit=1500,
                  wall_limit=None):
    """Cost statement of the route evaluate() takes, before evaluation (README section 6.1).

    Returns {"route", "kind", "statement", "bound", "measured", "guard", "fallback"}:
      route      predicted dispatch label (exact-attempts: htk polynomial routes, label known after the run)
      bound      a priori counts (None: measured only)
      measured   wall / RSS of the same class in review_scan.jsonl or bench.json (None: no earlier run)
      guard      limits bounding every guarded exact attempt (attempts x wall_limit, rss_limit)
      fallback   cost of the certified series reached when no exact attempt succeeds (auto)
    level: refinement level (series order) at which the series cells are evaluated; width: Fourier cutoffs.
    Nothing is integrated: graph recognition (pebble game, series-parallel reduction plan) only.
    """
    H, T, budget = _common_args(method, H, T, rss_limit, wall_limit, polynomial_budget)
    if width is not None:
        width = _positive_width(width)
    if level is not None:
        level = _natural(level, "level")
    G = _graph(edges)
    n, N, D = G.loops, G.ne, H + T
    out = {"route": None, "kind": None, "statement": None, "bound": None, "measured": None, "guard": None,
           "fallback": None, "n": n, "N": N, "D": D}
    if mixed is not None:
        module, dirs, words, domain, *_ = _mixed_spec(
            G, H, T, lam, kappa, word, fixed, method, cutoffs, width, boundary, mixed)
        out.update(route="mixed-" + domain, kind="form" if domain == "fibre" else "series",
                   statement="mixed_heat: signed incidence minors, Wick states and coefficient supports",
                   bound=module.cost(G, dirs, words, domain, level))
        return out
    if boundary is not None:
        t, dirs = _boundary_spec(G, H, T, lam, kappa, word, fixed, method, cutoffs, boundary)
        out.update(route="half-space-images", kind="form",
                   statement="Theorem 4.7: 2^N sign patterns per boundary direction, 1 per other direction; per "
                             "pattern one exact elimination of |V^a_b| vertices (A^sigma, rational) and the Wick "
                             "expansion of m_a = N-|V^a_b| rows; directions combined by one wedge product",
                   bound={"sign_patterns": sum(2 ** N if d["eta"] is not None else 1 for d in dirs),
                          "eliminations": [2 ** N if d["eta"] is not None else 1 for d in dirs],
                          "m": [N - sum(1 for v in range(G.nv) if v not in d["fixed"]) for d in dirs]})
        return out
    if fixed is not None:
        kind, spine, _ = _defect_spec(G, H, T, lam, kappa, word, fixed, method)
        m = len(spine) - 1
        label = "defect-" + kind
        out.update(route=label, kind="exact", measured=_measured_bench(label, m, 0),
                   statement="closed forms: gauge box (one loop, chain.gauge_box), ordered fan (iterated integral, "
                             "higher_f.interval.ordered); measured")
        return out
    w = _bulk_checks(G, H, T, lam, kappa, word, method, cutoffs)
    if cutoffs is not None or method == "boundary":
        from htk.bulk_fourier_boundary import ExactFourierBoundary
        _check_bulk(G, H, T)
        obj = ExactFourierBoundary(G, source_vectors(G, lam, H=H), kappa if kappa is not None else
                                   [[0] * T for _ in range(G.nv - 1)], H=H, T=T, cutoffs=tuple(cutoffs), word=w)
        out.update(route="fourier-boundary", kind="series", bound=_fourier_cells(obj, N, width, level),
                   statement="cells(l) = N (s 2^l)^(N-1) at level l; s = 1 (finite L, uniform mesh) or dyadic "
                             "segments of [eps, L(width)] (L = infinity); levels 0..l refined; N <= 9: global "
                             "polynomial first (BulkPolynomial budget)")
        return out
    _check_tight(G, H, T)
    if _sparsity_zero(G, H, T, kappa) is not None:
        k = (D - 1) * N
        out.update(route="sparsity-zero", kind="exact",
                   statement="(D,D+1) pebble game on (D-1)Gamma: (D-1)N insertions, each <= D+2 depth-first "
                             "searches over |V| + (D-1)N vertices and edges",
                   bound={"pebble_insertions": k, "pebble_steps": k * (D + 2) * (G.nv + k)})
        return out
    if method == "g-series" and n:
        _check_g_channel(G, D, kappa)
        if T >= 2 or (T == 1 and n % 2):
            out.update(route="local-vanishing", kind="exact", statement="local real form vanishes")
            return out
        from htk.g_kernel import cost_bound
        out.update(route="g-series", kind="series", bound=cost_bound(G, T, len(w), level),
                   statement="rational Newton samples, one beta integral per core monomial, "
                             "accelerated G-series with rational a priori error (periods/ALL_ORDERS.md)")
        return out
    _check_bulk(G, H, T)
    if n == 0:
        out.update(route="single-edge", kind="exact", statement="chi^D prod y: multiply each slot and the sign",
                   bound={"operations": len(w) + 1})
        return out
    admissibility = {"pebble_insertions": (D - 1) * N, "capacity_searches": 4 * D * N if D >= 2 else 0}
    if method == "oracle":
        if T > 1:
            raise UnsupportedCase("oracle with T=%d: the oracle density exists for T in {0,1}" % T)
        if not _zero_rows(kappa):
            raise UnsupportedCase("oracle at nonzero kappa (use the local value, method='auto')")
        out.update(route="oracle-lattice", kind="numeric", measured=_measured_bench("oracle-lattice", n, T),
                   statement="trapezoidal lattice rule in N-1 = %d log coordinates, 2 runs of <= maxpts points "
                             "(htk.oracle.kernel_lattice), guarded" % (N - 1),
                   bound={"lattice_points": 2 * ORACLE_MAXPTS},
                   guard={"rss_limit": rss_limit, "wall_limit": wall_limit})
        return out
    if T >= 2 or (T == 1 and n % 2):
        out.update(route="local-vanishing", kind="exact", bound=admissibility,
                   statement="admissibility by endpoint capacities (two checks of at most 2DN searches), then 0")
        return out
    if method == "series":
        label, kind, statement, bound = _series_cost(G, H, T, lam, w, width, level)
        out.update(route=label, kind=kind, statement=statement, bound=bound)
        return out
    if D == 1 and method in ("auto", "exact"):
        out.update(route="worldline" if T else "conductance-simplex", kind="exact",
                   statement="two vertices: heat primitive or Dirichlet moment, O(N+|word|) arithmetic operations",
                   bound={"edges": N, "slots": len(w), "factorial_argument_max": n + len(w) if H else 0},
                   guard={"attempts": 1, "rss_limit": rss_limit, "wall_limit": wall_limit})
        return out
    stages = _stages(budget, escalate)
    sp = method != "periods" and _is_sp(G, D)
    attempts = len(stages) + (1 if sp and method in ("auto", "exact") else 0)
    guard = {"attempts": attempts if method != "series-parallel" else 1, "rss_limit": rss_limit,
             "wall_limit": wall_limit,
             "wall_bound_s": None if wall_limit is None else (attempts if method != "series-parallel" else 1) * wall_limit}
    if sp or method == "series-parallel":
        if not sp:
            raise UnsupportedCase("method='series-parallel': the graph is not series-parallel for D=%d" % D)
        q = Fraction(H * (n + 1)) + Fraction(T * (n + 1), 2) + len(w)
        periods = comb(int(n * q) - 1, N - 1)
        out.update(route="series-parallel", kind="exact", guard=guard,
                   statement="Prop. 8.10: <= binom(nq'-1, N-1) periods I_q'(Gamma; alpha), each N-2 Beta factors "
                             "and one bigon factor Gamma(a1)Gamma(a2)/Gamma(q'); q' = H(n+1)+T(n+1)/2+|word|",
                   bound={"q'": q, "periods": periods, "beta_factors_per_period": N - 2,
                          "bigon_factors_per_period": 1, "beta_factors": periods * (N - 2)},
                   measured=_measured(D, n, T, ("series-parallel",)))
        return out
    label, kind, statement, bound = _series_cost(G, H, T, lam, w, width, level)
    out.update(route="exact-attempts", kind="exact", guard=guard, bound=_nonsp_bound(G, H, T, w),
               statement="BulkPolynomial (budget polynomial_budget*(1e6, 3e6, 1e5) terms, then ESCALATION_OPTIONS) and "
                         "scalar periods, each attempt in a guarded child: wall <= wall_limit, RSS <= rss_limit. "
                         "A priori sizes (s08 Prop. 'Cost of exact non-series-parallel evaluation', "
                         "subject/fast/COST.md): numerator P = N0/U^k homogeneous of degree n^2-1-nT/2-nk+n|w|; "
                         "sum_{e in S} a_e <= (n-k+|w|) r*(S) - cc*(S) for every edge set S, chain sums "
                         "<= n-1-k+|w|; period-table entries #alpha <= |B| <= [x^d](1+...+x^(n-1+|w|))^m, m <= 3n-3 "
                         "core edges; monomials <= sum_B prod_c binom(beta_c+l_c-1, l_c-1); N-m Beta factors per "
                         "monomial; k = 0 worst case. Wall/RSS: guard and measured class",
               measured=_measured(D, n, T, _NON_SP_EXACT))
    if method == "auto" and label is not None:
        out["fallback"] = {"route": label, "kind": kind, "statement": statement, "bound": bound}
    return out
