"""Independent conductance-simplex chart for ordered, marked cubic product forests."""

from collections import Counter
from functools import cache
from math import factorial, prod

from flint import fmpq as Q
from flint import fmpq_mpoly_ctx

from network import bracket, kirchhoff, llc_sign, parity, plus, times


def context(n):
    return fmpq_mpoly_ctx.get(tuple(f"x{i}" for i in range(n)))


@cache
def trees(n):
    """Plane binary trees quotiented by child exchange, A and B distinct."""
    if n == 0:
        return ("A", "B")
    labels = set()
    for i in range(n):
        for left in trees(i):
            for right in trees(n - 1 - i):
                if left == right and left in ("A", "B"):
                    continue
                labels.add(canonical((left, right)))
    return tuple(sorted(labels, key=repr))


def canonical(tree):
    if isinstance(tree, str):
        return tree
    return tuple(
        sorted(
            (canonical(x) for x in tree), key=lambda x: (isinstance(x, tuple), repr(x))
        )
    )


def forest_key(forest):
    return tuple(sorted((canonical(t) for t in forest), key=repr))


@cache
def forests(n):
    if n == 0:
        return frozenset({()})
    return frozenset(
        forest_key((t, *f))
        for j in range(1, n + 1)
        for t in trees(j)
        for f in forests(n - j)
    )


def parse(label):
    """Read only balanced pairs of A and B from the archive."""
    tokens = iter(label)

    def read():
        c = next(tokens)
        if c in ("A", "B"):
            return c
        assert c == "("
        left = read()
        assert next(tokens) == ","
        right = read()
        assert next(tokens) == ")"
        return (left, right)

    value = read()
    assert next(tokens, None) is None
    return value


def symmetry(tree):
    if isinstance(tree, str):
        return 1
    return prod(symmetry(x) for x in tree) * (
        1 + (canonical(tree[0]) == canonical(tree[1]))
    )


class Chart:
    def __init__(self, forest):
        self.forest = forest
        self.automorphisms = prod(symmetry(t) for t in forest) * prod(
            factorial(c) for c in Counter(forest_key(forest)).values()
        )
        ports = []
        self.roots = []
        self.owner = []
        self.splits = []
        self.weight_order = []

        def visit(tree, component):
            if isinstance(tree, str):
                return tree
            v = len(ports)
            ports.append(None)
            self.owner.append(component)
            pair = tuple(visit(x, component) for x in tree)
            ports[v] = pair
            children = [child for child in pair if isinstance(child, int)]
            self.weight_order.extend(children)
            if len(children) == 1:
                side = next(child for child in pair if isinstance(child, str))
                self.splits.append((v, side))
            elif len(children) == 2:
                self.splits.extend([(v, "A"), (v, "B")])
            return v

        for i, tree in enumerate(forest):
            self.roots.append(visit(tree, i))
        self.n = n = len(ports)
        self.k = len(forest)
        self.weight_order.extend(self.roots)
        assert (
            sorted(self.weight_order) == list(range(n))
            and len(self.splits) == n - self.k
        )
        self.sizes = tuple(self.owner.count(i) for i in range(self.k))
        self.ports = [
            tuple({"A": n, "B": n + 1}.get(child, child) for child in pair)
            for pair in ports
        ]
        self.edges = sorted(
            [(v, w) for v, pair in enumerate(self.ports) for w in pair] + [(n, n + 1)]
        )
        self.external = [(v, w) for v, w in self.edges if v < n <= w]
        assert len(self.external) == n + self.k and len(self.edges) == 2 * n + 1

    def shape(self, params):
        """Fractions of the two outgoing terminal conductances directed to the first port."""
        n = self.n
        one = params[0] * 0 + 1
        zero = one * 0
        ratios = dict(zip(self.splits, params[: n - self.k], strict=True))
        shares = []
        for v, (first, second) in enumerate(self.ports):
            assert second < n or first >= n
            if second >= n:
                assert (first, second) == (n, n + 1)
                shares.append((one, zero))
            elif first == n:
                shares.append((ratios[v, "A"], zero))
            elif first == n + 1:
                shares.append((zero, ratios[v, "B"]))
            else:
                shares.append((ratios[v, "A"], ratios[v, "B"]))
        return shares

    def flow(self, params, w):
        """All y_e = alpha_e lambda_root + beta_e T, and signed density before w0 and brackets."""
        n = self.n
        allocation = self.shape(params)
        weights = dict(zip(self.weight_order, w, strict=True))
        s = params[n - self.k :]
        incoming = {
            r: ((1 - x, x), (x * 0, x * 0)) for r, x in zip(self.roots, s, strict=True)
        }
        area = parity(n - self.k)
        edges = {}
        for v, (a, b) in enumerate(allocation):
            (left, right), (lmark, rmark) = incoming[v]
            lmark -= weights[v]
            rmark += weights[v]
            area *= a - b
            if (v, "A") in self.splits:
                area *= left
            if (v, "B") in self.splits:
                area *= right
            for child, x, y in zip(self.ports[v], (a, 1 - a), (b, 1 - b), strict=True):
                incoming[child] = ((x * left, y * right), (x * lmark, y * rmark))
                edges[v, child] = (x * left + y * right, x * lmark + y * rmark)
        return edges, area

    def times(self, params, w):
        """Inverse Kron reduction at total conductance 1 and absolute radial Jacobian."""
        n = self.n
        weights = dict(zip(self.weight_order, w, strict=True))
        splitparams = params[n - self.k :]
        admittance = {(n, n + 1): 1 - sum(w)}
        jac = Q(1)
        port_conductance = {}
        for v, s in zip(self.roots, splitparams, strict=True):
            g = weights[v]
            port_conductance[v] = (g / s, g / (1 - s))
            jac *= g / (s * (1 - s)) ** 2
        for v, (a, b) in enumerate(self.shape(params)):
            L, H = port_conductance[v]
            if (v, "A") in self.splits:
                jac *= L
            if (v, "B") in self.splits:
                jac *= H
            for child, x, y in zip(self.ports[v], (a, 1 - a), (b, 1 - b), strict=True):
                l, h = x * L, y * H
                if child >= n:
                    admittance[v, child] = l + h
                else:
                    g = weights[child]
                    disc = l * h + g * (l + h)
                    admittance[v, child] = disc / g
                    port_conductance[child] = (disc / h, disc / l)
                    jac *= disc**3 / (l * h * g) ** 2
        t = [1 / admittance[e] for e in self.edges]
        return t, jac * prod(t) ** 2

    def check(self, seed):
        n = self.n
        # Distinct allocations keep all branch differences away from zero.
        params = [Q(j + 1 + seed, n + seed + 2) for j in range(n)]
        if seed % 2:
            params = [1 - x for x in params]
        w = [Q(j + seed + 1, (n + 1) * (n + seed + 1)) for j in range(n)]
        lams = [(Q(j + 2), Q((j + 1) ** 2)) for j in range(self.k)]
        sources = [(Q(0), Q(0)) for _ in range(n)] + [(Q(-3), Q(5))]
        J = sources[n]
        for v, lam, s in zip(self.roots, lams, params[n - self.k :], strict=True):
            sources[v] = lam
            J = plus(J, times(lam, 1 - s))
        t, jac = self.times(params, w)
        currents, minor = kirchhoff(self.edges, t, sources, reverse=bool(seed % 2))
        flows, area = self.flow(params, w)
        for (u, v), y in zip(self.edges, currents, strict=True):
            if u == n:
                assert y == times(J, 1 - sum(w))
            else:
                alpha, beta = flows[u, v]
                assert y == plus(times(lams[self.owner[u]], alpha), times(J, beta))
        predicted = area * (1 - sum(w)) * prod(bracket(lams[i], J) for i in self.owner)
        assert predicted and minor
        assert minor * jac * llc_sign(n) == predicted, (
            self.forest,
            minor * jac * llc_sign(n) / predicted,
        )
        return predicted
