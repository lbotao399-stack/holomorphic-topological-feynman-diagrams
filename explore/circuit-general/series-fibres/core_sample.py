"""Compiled exact sampling after integration over every series-chain simplex.

``CoreSampler(reduction).samples(points, prime)`` takes rows of CORE
CONDUCTANCES, in ``reduction.chains`` order, and returns the reciprocal
series-integrated bare numerator

  (prod_c g_c**(n-1)) * U(1/g)**(n+H)
      * integral_chain_fractions D(t(R=1/g, x)) dx.

There is NO series-coordinate Jacobian in this numerator. A gauge coordinate
need not equal one. All original sources are retained. At T=0 and n<=6 each
chain has total fraction degree at most n-1. Intervals use ceil(n/2) Gauss
nodes in a splitting prime field. Longer chains use the rational simplex
rule in htk.dirichlet, with the ordinary simplex volume.
Six loops with three interval chains need 27 determinant evaluations
per core point. The core solve and affine determinant coefficients are reused
at these nodes; determinant pivots are batch-inverted.

The shared library is compiled from the adjacent C++ source into the system
temporary directory. Only source code belongs in the repository. The sampler
raises on singular modular core points or bad coefficient denominators.
"""
import ctypes
from fractions import Fraction
from functools import lru_cache
import hashlib
from itertools import accumulate, product
from numbers import Rational
from pathlib import Path
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np
from sympy import isprime, sqrt_mod

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "code"))
from htk.series import SeriesReduction
from htk.dirichlet import simplex_rule

__all__ = ["CoreSampler", "SingularSampleError", "splitting_prime"]


class SingularSampleError(ArithmeticError):
    """A rational sampling formula has a zero denominator modulo the prime."""

    def __init__(self, indices):
        self.indices = tuple(int(i) for i in indices)
        super().__init__("singular core sample at row(s) %s" % (self.indices[:12],))


def _mod(value, prime):
    if not isinstance(value, Rational):
        raise TypeError("sampler data must be exact integers or rational numbers")
    value = Fraction(value)
    denominator = value.denominator % prime
    if not denominator:
        raise ArithmeticError("coefficient denominator is zero modulo the prime")
    return (value.numerator % prime) * pow(denominator, -1, prime) % prime


def splitting_prime(prime, loops=6):
    """Whether the required 1-, 2-, or 3-node Gauss rule splits over F_prime."""
    prime = int(prime)
    if not 5 < prime < 2 ** 31 or not isprime(prime):
        return False
    order = (int(loops) + 1) // 2
    if order <= 1:
        return True
    radicand = (pow(3, -1, prime) if order == 2 else 3 * pow(5, -1, prime)) % prime
    return pow(radicand, (prime - 1) // 2, prime) == 1


def _gauss(loops, prime):
    order = (loops + 1) // 2
    half = pow(2, -1, prime)
    if order == 1:
        return ((half, 1),)
    radicand = (pow(3, -1, prime) if order == 2 else 3 * pow(5, -1, prime)) % prime
    root = sqrt_mod(radicand, prime)
    if root is None:
        raise ValueError("Gauss nodes do not split over the requested prime field")
    low, high = ((1 - int(root)) * half) % prime, ((1 + int(root)) * half) % prime
    if order == 2:
        return ((low, half), (high, half))
    return ((low, _mod(Fraction(5, 18), prime)),
            (half, _mod(Fraction(4, 9), prime)),
            (high, _mod(Fraction(5, 18), prime)))


@lru_cache(maxsize=128)
def fraction_rule(prime):
    """Four-point Gauss-Legendre on [0,1] in a splitting prime field."""
    if not 7 < prime < 2**31 or not isprime(prime):
        return ()
    root30 = sqrt_mod(30, prime)
    if root30 is None:
        return ()
    rule = []
    for sign in (-1, 1):
        square = (15+sign*2*int(root30))*pow(35,-1,prime) % prime
        root = sqrt_mod(square, prime)
        if root is None:
            return ()
        weight = (18-sign*int(root30))*pow(72,-1,prime) % prime
        rule.extend((((1+s*int(root))*pow(2,-1,prime) % prime), weight) for s in (-1,1))
    if any(sum(w*pow(x,k,prime) for x,w in rule) % prime != pow(k+1,-1,prime)
           for k in range(8)):
        raise ArithmeticError("Four-point rule failed its moment equations")
    return tuple(rule)


_LIBRARY = None


def _library():
    global _LIBRARY
    if _LIBRARY is not None:
        return _LIBRARY
    source = HERE / "core_sample.cpp"
    digest = hashlib.sha256(source.read_bytes()).hexdigest()[:20]
    target = Path(tempfile.gettempdir()) / ("htk-core-sample-" + digest + ".so")
    if not target.exists():
        temporary = target.with_name(target.name + "." + str(os.getpid()) + ".tmp")
        compiler = os.environ.get("CXX") or shutil.which("g++-15") or "g++"
        flags = [compiler, "-O3", "-std=c++17", "-fPIC", "-shared"]
        if "clang" not in subprocess.check_output([compiler, "--version"], text=True).lower():
            flags.append("-fopenmp")
        subprocess.run(flags + [str(source), "-o", str(temporary)], check=True,
                       capture_output=True, text=True)
        os.replace(temporary, target)
    library = ctypes.CDLL(str(target))
    i64_pointer = ctypes.POINTER(ctypes.c_int64)
    library.htk_core_samples.argtypes = [
        ctypes.c_size_t, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        i64_pointer, ctypes.c_uint64, i64_pointer, i64_pointer, i64_pointer,
        ctypes.POINTER(ctypes.c_int), i64_pointer, ctypes.c_uint64, ctypes.c_int,
        i64_pointer, i64_pointer, ctypes.c_int, ctypes.c_int, i64_pointer]
    library.htk_core_samples.restype = ctypes.c_int
    _LIBRARY = library
    return library


class CoreSampler:
    """Reusable compiled sampler for a source-complete ``SeriesReduction``.

    ``threads`` controls OpenMP point parallelism. ``max_nodes`` bounds the
    tensor Gauss rule before compilation or allocation. No compilation occurs
    until a valid supported graph and a valid splitting prime are supplied.
    """

    def __init__(self, reduction, *, threads=4, max_nodes=100000, fraction_moments=False):
        if not isinstance(reduction, SeriesReduction):
            raise TypeError("reduction must be a SeriesReduction")
        if not 1 <= reduction.n <= 6:
            raise ValueError("compiled chain sampler currently supports loops 1 through 6")
        if not isinstance(threads, int) or threads < 1:
            raise ValueError("threads must be a positive integer")
        if not isinstance(max_nodes, int) or max_nodes < 1:
            raise ValueError("max_nodes must be a positive integer")
        self.reduction = reduction
        self.threads = threads
        self.interiors = tuple((i, v) for i, chain in enumerate(reduction.chains)
                               for v in chain.vertices[1:-1])
        self.block_chains = tuple(i for i, _ in self.interiors)
        self.dimensions = tuple(chain.length-1 for chain in reduction.chains if chain.length > 1)
        self.has_intervals = 1 in self.dimensions
        if fraction_moments and (not self.dimensions or any(d != 1 for d in self.dimensions)):
            raise ValueError("Fraction moments require length-two interval chains")
        self.fraction_moments = fraction_moments
        self.gauss_order = 4 if fraction_moments else (reduction.n + 1) // 2
        self.simplex_rules = {d: simplex_rule(d, reduction.n-1, max_nodes=max_nodes)
                              for d in set(self.dimensions) if d > 1}
        self.node_count = 1
        for d in self.dimensions:
            self.node_count *= self.gauss_order if d == 1 else len(self.simplex_rules[d])
            if self.node_count > max_nodes:
                raise ValueError("tensor cubature rule exceeds max_nodes")
        self._cache = {}

    def accepts_prime(self, prime):
        if self.fraction_moments:
            return bool(fraction_rule(prime))
        return splitting_prime(prime, self.reduction.n if self.has_intervals else 1)

    def _data(self, prime):
        if prime in self._cache:
            return self._cache[prime]
        if not self.accepts_prime(prime):
            raise ValueError("need a prime 5 < p < 2**31 over which the Gauss rule splits")
        reduction = self.reduction
        H, n, m, dimension = reduction.H, reduction.n, len(reduction.chains), reduction.determinant_size

        def array(values):
            return np.ascontiguousarray([_mod(value, prime) for value in values], dtype=np.int64)

        cycles = array(value for column in reduction.core_cycles for value in column)
        last_flow = array(chain.signs[-1] * reduction.y0[chain.edges[-1]][i]
                          for chain in reduction.chains for i in range(H))
        source = array(reduction.full_sources[v][i] for _, v in self.interiors for i in range(H))
        lift = array(sum(reduction.elimination_rows[row][i * n + r]
                         * reduction.core_cycles[c][r] for r in range(n))
                     for c in range(m) for row in range(dimension) for i in range(H))
        factor = _mod(reduction.determinant_factor, prime)
        rules = {}
        if self.has_intervals:
            rule = fraction_rule(prime) if self.fraction_moments else _gauss(n, prime)
            rules[1] = [((x,), w) for x,w in rule]
        for d, rule in self.simplex_rules.items():
            rules[d] = [(tuple(_mod(x, prime) for x in accumulate(block[0][:-1])), _mod(w, prime))
                        for block,w in rule.nodes]
        node_rows, node_weights = [], []
        for entries in product(*(rules[d] for d in self.dimensions)):
            node_rows.extend(x for point, _ in entries for x in point)
            weight = 1
            for _, part in entries:
                weight = weight * part % prime
            node_weights.append(weight)
        data = (cycles, last_flow, source,
                np.ascontiguousarray(self.block_chains, dtype=np.int32), lift, factor,
                np.ascontiguousarray(node_rows, dtype=np.int64),
                np.ascontiguousarray(node_weights, dtype=np.int64))
        self._cache[prime] = data
        return data

    def samples(self, points, prime):
        """Return reciprocal core numerator values, with no series Jacobian.

        With fraction_moments, return the bare value and its integrals weighted
        by each interval fraction, in the order of the chain interiors.
        Rows must contain exact nonzero conductances in chain order. A zero
        period-matrix determinant at a modular sample raises
        ``SingularSampleError`` with all failing row indices.
        """
        if not isinstance(prime, (int, np.integer)):
            raise TypeError("prime must be an integer")
        prime = int(prime)
        if not self.accepts_prime(prime):
            raise ValueError("need a prime 5 < p < 2**31 over which the Gauss rule splits")
        raw = np.asarray(points)
        if raw.ndim != 2 or raw.shape[1] != len(self.reduction.chains):
            raise ValueError("points must have one column per maximal chain")
        if np.issubdtype(raw.dtype, np.integer):
            values = np.ascontiguousarray(raw % prime, dtype=np.int64)
        else:
            values = np.ascontiguousarray([_mod(x, prime) for x in raw.flat], dtype=np.int64).reshape(raw.shape)
        if np.any(values == 0):
            raise ValueError("conductances must be nonzero modulo the prime")
        columns = 1+len(self.interiors) if self.fraction_moments else 1
        shape = (len(values), columns) if self.fraction_moments else len(values)
        output = np.empty(shape, dtype=np.int64)
        if not len(values):
            return output
        if self.reduction.zero:
            output.fill(0)
            return output
        cycles, last_flow, source, block_chains, lift, factor, nodes, weights = self._data(prime)

        def pointer(array):
            return array.ctypes.data_as(ctypes.POINTER(ctypes.c_int64))

        result = _library().htk_core_samples(
            len(values), self.reduction.n, self.reduction.H, len(self.reduction.chains),
            len(self.block_chains), self.reduction.gauge, pointer(values), prime,
            pointer(cycles), pointer(last_flow), pointer(source),
            block_chains.ctypes.data_as(ctypes.POINTER(ctypes.c_int)), pointer(lift), factor,
            self.node_count, pointer(nodes), pointer(weights), self.threads, columns, pointer(output))
        if result:
            raise RuntimeError("compiled sampler rejected validated arguments")
        failed = np.flatnonzero((output[:, 0] if self.fraction_moments else output) < 0)
        if len(failed):
            raise SingularSampleError(failed)
        return output

    samples_reciprocal = samples
