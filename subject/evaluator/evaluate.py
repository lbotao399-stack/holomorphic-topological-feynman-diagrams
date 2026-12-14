"""Single entry point for holomorphic-topological graph kernels.

    evaluate(edges, H, T, lam, kappa=None, word=None, fixed=None, method="auto", *,
             cutoffs=None, width=None, max_cells=None, period_timeout=180, polynomial_budget=1,
             escalate=True, rss_limit=1500, wall_limit=None) -> Result

Bulk graphs (fixed=None) dispatch to htk.bulk_kernels.evaluate_bulk, htk.spred,
htk.bulk_fourier_boundary and htk.oracle.  Fixed (line-defect) vertices dispatch to
explore/line-defects/chain.py and explore/line-defects/higher_f/interval.py.
Exact bulk routes run in a forked child under rss_limit / wall_limit (_run_guarded);
BulkPolynomial determinants of size <= LAPLACE_MAX use Laplace expansion (_laplace).
Conventions, domain and cost: README.md in this directory.
"""
import importlib.util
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
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
if str(REPO / "code") not in sys.path:
    sys.path.insert(0, str(REPO / "code"))

from htk.graph import Graph  # noqa: E402
import htk.bulk_kernels as _BK  # noqa: E402
from htk.bulk_kernels import evaluate_bulk, BulkKernelValue, _check_admissible, _complete_integral  # noqa: E402
from htk.topological_polynomial import BulkPolynomial, source_vectors  # noqa: E402
from htk.linalg import det  # noqa: E402
from htk.simplex import PiNumber  # noqa: E402
from htk.spred import sp_reduce, NotSeriesParallel  # noqa: E402

__all__ = ["evaluate", "Result", "UnsupportedCase", "METHODS", "canonical_label", "sign_n", "tree_sign",
           "LaplaceBulkPolynomial", "ESCALATION_OPTIONS"]

METHODS = ("auto", "exact", "series-parallel", "periods", "series", "boundary", "oracle")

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
    B = G.incidence()
    d = det([[Fraction(B[e][v]) for v in range(G.nv - 1)] for e in range(G.ne)])
    return 1 if d > 0 or D % 2 == 0 else -1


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
    """method: dispatch label (README table); kind: exact | series | interval | numeric.

    exact     value = {canonical label: Fraction}, K = sum_label value[label] * label
    series    series = htk object with certified .enclose(width) / .interval(level); interval None
    interval  as series, plus interval = (lower, upper) certified for the requested width
    numeric   value = {"1": float}, error = oracle estimate (not certified)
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
        r = self.series.enclose(Fraction(width), **kw)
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
    edges = [tuple(int(x) for x in e) for e in edges]
    if not edges:
        raise ValueError("at least one edge is required")
    if any(len(e) != 2 or min(e) < 0 for e in edges):
        raise ValueError("edges are pairs (tail, head) of nonnegative vertex labels")
    return Graph(1 + max(max(e) for e in edges), edges)


def _word(word, G, H, T):
    if word is None:
        return ()
    if isinstance(word, dict):
        out = []
        for (e, a), p in word.items():
            if isinstance(p, bool) or Fraction(p) != int(Fraction(p)) or p < 0:
                raise ValueError("word {(edge, index): power}: power %r of slot (%s,%s) is not a nonnegative "
                                 "integer" % (p, e, a))
            out += [(int(e), int(a))] * int(p)
        word = out
    word = tuple((int(e), int(a)) for e, a in word)
    for e, a in word:
        if not 0 <= e < G.ne:
            raise ValueError("word slot (%d,%d): edge outside 0..%d" % (e, a, G.ne - 1))
        if H <= a < H + T:
            raise UnsupportedCase("topological-current insertion (edge %d, real component %d): "
                                  "integrated moments of the real currents are not implemented in htk "
                                  "(sourced_locality gives them only at fixed Schwinger times)" % (e, a - H))
        if not 0 <= a < H:
            raise ValueError("word slot (%d,%d): holomorphic component outside 0..%d" % (e, a, H - 1))
    return word


def _check_bulk(G, H, T):
    if not G.is_connected():
        raise ValueError("the graph is not connected")
    n, N = G.loops, G.ne
    if N != (H + T) * n + 1:
        raise ValueError("degree mismatch: |I| = %d but (H+T)n+1 = %d; Omega_Gamma has degree n(H+T) "
                         "and K_Gamma is defined only for |I|-1 = n(H+T)" % (N, (H + T) * n + 1))
    if n == 0:
        return
    try:
        _check_admissible(G, H + T)
    except ValueError as err:
        if "limit" in str(err):
            raise UnsupportedCase("admissibility check: %s" % err)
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
    fixed = [int(v) for v in fixed]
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


def _defect(G, H, T, lam, kappa, word, fixed, method):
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
        hol, bar = tuple(int(x) for x in word["hol"]), tuple(int(x) for x in word["bar"])
        p, q = (int(x) for x in word.get("tangent", (1, 0)))
        coeffs = _chain_module().gauge_box(hol, bar, p, q)
        value = {"w^%d*z^%d" % (p + q - j, j): Fraction(c) for j, c in enumerate(coeffs) if c}
        return Result(method="defect-gauge-box", kind="exact", route="chain.gauge_box", H=H, T=T, n=1,
                      N=G.ne, value=value,
                      normalization="pi^2 (w-z) M / dbar(z0), Fernandez arXiv:2302.14292 (C.2): "
                                    "fixed[0] at (w,0,0), fixed[1] at (z,0,0)",
                      evidence={"hol": hol, "bar": bar, "tangent": (p, q), "spine": spine})
    if {"r", "t", "outputs"} <= set(word):
        r, t = tuple(int(x) for x in word["r"]), tuple(int(x) for x in word["t"])
        outputs = tuple(tuple(int(x) for x in k) for k in word["outputs"])
        if len(outputs) != m + 1:
            raise ValueError("ordered fan: %d outputs for %d defect attachments" % (len(outputs), m + 1))
        scaled = Fraction(_fan_module().ordered(r, t, outputs))
        value = {"pi^%d" % (-2 * m): scaled / 16 ** m} if scaled else {}
        return Result(method="defect-ordered-fan", kind="exact", route="higher_f.interval.ordered", H=H, T=T,
                      n=m, N=G.ne, value=value,
                      normalization="f^{(m)}_{(r,t)}(k_1..k_{m+1}) of Fernandez-Paquette arXiv:2412.17168; "
                                    "fixed[i] = attachment of output k_{i+1}, fixed[0] at the P end",
                      evidence={"r": r, "t": t, "outputs": outputs, "spine": spine,
                                "scaled_(16pi^2)^m_f": scaled})
    raise UnsupportedCase("fixed vertices: word keys %s name no implemented defect observable "
                          "(gauge box: hol, bar[, tangent]; ordered fan: r, t, outputs)" % sorted(word))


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


# ---------------------------------------------------------------------------- entry point

def evaluate(edges, H, T, lam, kappa=None, word=None, fixed=None, method="auto", *,
             cutoffs=None, width=None, max_cells=None, period_timeout=180, polynomial_budget=1,
             escalate=True, rss_limit=1500, wall_limit=None):
    """K_Gamma(lam; 0) or its moment prod_{(e,i) in word} y^i_e, normalization of CONVENTIONS.md section 2.

    edges   list of (tail, head), vertices 0..nv-1, root nv-1; or an htk Graph
    H, T    holomorphic and topological dimensions
    lam     H-vectors: nv-1 non-root rows, nv balanced rows, or {vertex: row}; None for H=0
    kappa   balanced rational T-vectors (topological Fourier momenta), same formats; requires T>=1
    word    sequence of (edge, holomorphic index) or {(edge, index): power >= 0}; fixed: dict (README)
    fixed   ordered list of fixed vertices on one holomorphic line (defect routes), else None
    method  auto | exact | series-parallel | periods | series | boundary | oracle
    cutoffs (epsilon, L or None): heat-boundary integral at kappa (method auto or boundary)
    width   if given, certified series are enclosed to this rational width
    polynomial_budget  integer k: BulkPolynomial limits max_terms, max_total_terms, max_minors times k
    escalate  after a polynomial budget failure (k < 10): retry with ESCALATION_OPTIONS (Bareiss, then Laplace)
    rss_limit, wall_limit  MB, s: exact bulk routes and the oracle run in a child process that is killed
                           beyond these limits (None, None: in process, unguarded)
    Zero-loop graph: K = chi^D prod y, chi = sgn det B^T (README section 2).
    """
    if method not in METHODS:
        raise ValueError("method must be one of %s" % (METHODS,))
    H, T = int(H), int(T)
    if H < 0 or T < 0:
        raise ValueError("H, T must be nonnegative")
    for name, limit in (("rss_limit", rss_limit), ("wall_limit", wall_limit)):
        if limit is not None and not limit > 0:
            raise ValueError("%s must be positive or None" % name)
    _budget(polynomial_budget)
    budget = int(polynomial_budget)
    G = _graph(edges)
    if fixed is not None:
        return _defect(G, H, T, lam, kappa, word, fixed, method)
    if isinstance(word, dict) and word and not all(isinstance(k, tuple) for k in word):
        raise ValueError("bulk word: {(edge, index): power} or a sequence of (edge, index)")
    w = _word(word, G, H, T)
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
        if G.loops == 0:
            raise UnsupportedCase("heat boundary of a zero-loop graph (single edge): not implemented "
                                  "in bulk_fourier_boundary")
        _check_bulk(G, H, T)
        obj = evaluate_bulk(G, lam, H=H, T=T, word=w, momenta=kappa if kappa is not None else
                            [[0] * T for _ in range(G.nv - 1)], boundary_cutoffs=tuple(cutoffs),
                            polynomial_options=_budget(budget))
        return _from_series(obj, H, T, G, width, max_cells, "fourier-boundary")
    _check_bulk(G, H, T)
    common = dict(H=H, T=T, word=w, momenta=kappa, period_timeout=period_timeout)

    if G.loops == 0:
        # htk returns prod y (Omega_tree = 1); the kernel convention det(B^T; C) > 0 at n = 0 is chi^D.
        r = _from_bulk_value(evaluate_bulk(G, lam, **common), H, T, G)
        chi = tree_sign(G, H + T)
        r.value = {k: chi * v for k, v in r.value.items()}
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
