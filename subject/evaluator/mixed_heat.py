"""Mixed Schwinger kernels. Loaded by evaluate after its foundation modules.

The first stage is Laurent arithmetic in the original edge times. Incidence
minors do both the Gaussian elimination and the exterior expansion. The second
stage integrates rational Taylor coefficients and bounds the remainder.
"""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import (
    accumulate,
    combinations,
    combinations_with_replacement,
    permutations,
    product,
)
from math import ceil, comb, factorial, isqrt, prod

from flint import fmpq, fmpq_mpoly_ctx
from halfspace import assign_bits, reorder_sign, signed_incidence, weight
from htk.linalg import det, perm_sign
from posspace import I_UNIT, QI


def _put(p, k, c):
    if c:
        s = p.get(k, 0) + c
        if s:
            p[k] = s
        else:
            p.pop(k, None)


def _sum(terms):
    p = {}
    for c, q in terms:
        if c:
            for k, v in q.items():
                _put(p, k, v * c)
    return p


def _mul(p, q):
    r = {}
    for x, c in p.items():
        for y, v in q.items():
            _put(r, tuple(a + b for a, b in zip(x, y, strict=True)), c * v)
    return r


def _divide(p, *slots):
    counts = Counter(slots)
    return {tuple(a - counts[i] for i, a in enumerate(k)): v for k, v in p.items()}


def _at(poly, t):
    return sum(
        (q * prod(x**i for x, i in zip(t, k, strict=True)) for k, q in poly.items()),
        QI(0),
    )


def _minors(B, free):
    """Return U and U A^{-1} by Cauchy-Binet, with no t-dependent pivots."""
    n, b = len(B), len(free)
    U = {}
    V = [[{} for _ in free] for _ in free]
    for size in (b, b - 1):
        if size < 0:
            continue
        for chosen in combinations(range(n), size):
            power = tuple(int(i not in chosen) for i in range(n))
            rows = [[B[e][v] for v in free] for e in chosen]
            if size == b:
                _put(U, power, det(rows) ** 2)
            else:
                minors = [
                    (-1) ** i * det([r[:i] + r[i + 1 :] for r in rows])
                    for i in range(b)
                ]
                for i, x in enumerate(minors):
                    for j, y in enumerate(minors):
                        _put(V[i][j], power, x * y)
    return U, V


def _gaussian(B, free, d, U, V):
    """Scaled means U E[J_e], exponent U Phi and U^2 Cov(J_e,J_f)."""
    n = len(B)
    unit = (0,) * n
    real = d["kind"] == "real"
    fx = d["fixed"]
    xb = [
        sum((QI.of(fx[v] if real else fx[v][1]) * r[v] for v in fx), QI(0)) for r in B
    ]
    xh = xb if real else [sum((QI.of(fx[v][0]) * r[v] for v in fx), QI(0)) for r in B]

    def linear(field, src):
        p = [{} for _ in free]
        for j, v in enumerate(free):
            _put(p[j], unit, QI.of(src.get(v, 0)) * (I_UNIT if real else 1))
            for e, x in enumerate(field):
                if B[e][v] and x:
                    _put(p[j], tuple(-int(i == e) for i in range(n)), -B[e][v] * x)
        return p

    right = linear(xb, d["source"])
    left = right if real else linear(xh, d["anti"])
    sol = [_sum((1, _mul(r, q)) for r, q in zip(row, right, strict=True)) for row in V]
    projected = [_sum((B[e][v], sol[j]) for j, v in enumerate(free)) for e in range(n)]
    mean = [_divide(_sum(((1, projected[e]), (xb[e], U))), e) for e in range(n)]
    phase = _sum(
        [(1, _mul(x, y)) for x, y in zip(left, sol, strict=True)]
        + [(-x * y, _divide(U, e)) for e, (x, y) in enumerate(zip(xb, xh, strict=True))]
    )
    pairs = {}
    if real:
        for e, f in combinations_with_replacement(range(n), 2):
            moment = _sum(
                (B[e][v] * B[f][w], V[i][j])
                for i, v in enumerate(free)
                for j, w in enumerate(free)
            )
            pairs[e, f] = _sum([(F(1, 2), _divide(_mul(U, moment), e, f))])
    return mean, pairs, phase


def _wick(slots, mean, pairs):
    """Iterate sub-multisets. Repetitions pair with all remaining copies."""
    n = len(mean)
    counts = Counter(slots)
    target = tuple(counts[i] for i in range(n))
    cache = {}
    for m in product(*(range(k + 1) for k in target)):
        i = next((j for j, k in enumerate(m) if k), None)
        if i is None:
            cache[m] = {(0,) * n: QI(1)}
            continue
        rest = list(m)
        rest[i] -= 1
        terms = [(1, _mul(mean[i], cache[tuple(rest)]))]
        if pairs:
            for j, k in enumerate(rest):
                if k:
                    rest[j] -= 1
                    terms.append((k, _mul(pairs[i, j], cache[tuple(rest)])))
                    rest[j] += 1
        cache[m] = _sum(terms)
    return cache[target]


def _merge(p, q):
    out = {}
    for m, c in p.items():
        for b, v in q.items():
            if not (m & b):
                k = m | b
                sign = (-1) ** sum(
                    (m >> (i + 1)).bit_count()
                    for i in range(b.bit_length())
                    if b >> i & 1
                )
                out[k] = _sum(((1, out.get(k, {})), (sign, _mul(c, v))))
                if not out[k]:
                    del out[k]
    return out


@dataclass
class Image:
    denominator: dict
    phase: dict
    twice_power: int
    form: dict


def _images(G, d, bits, word, selected, local, times=None):
    n = G.ne
    free = [v for v in range(G.nv) if v not in d["fixed"]]
    fixed = list(bits)
    eta = d["eta"]
    patterns = product((1, -1), repeat=n) if eta is not None else [(1,) * n]
    for sig in patterns:
        B = signed_incidence(G.nv, G.edges, sig)
        U, V = _minors(B, free)
        if not U:
            continue
        fac = F(1) if eta is None else F(weight(sig, eta), 2 ** len(free))
        mean, pairs, phase = _gaussian(B, free, d, U, V)
        if times is not None:
            # For a fibre, collapse before Wick multiplication. Degree-24
            # tests never need the full degree-24 Laurent numerator.
            zero = (0,) * n
            mean = [{zero: _at(x, times)} if x else {} for x in mean]
            pairs = {k: {zero: _at(v, times)} if v else {} for k, v in pairs.items()}
        if local and phase:
            raise ArithmeticError("local phase was not specialized")
        if selected is None:
            subsets = (s for k in range(len(fixed) + 1) for s in combinations(fixed, k))
        else:
            subsets = [tuple(v for v in fixed if selected >> bits[v] & 1)]
        for ext in subsets:
            seq = free + list(ext)
            size = n - len(seq)
            if size < 0:
                continue
            ext_mask = sum(1 << bits[v] for v in ext)
            form = {}
            for slots in combinations(range(n), size):
                rest = [i for i in range(n) if i not in slots]
                # Column order [integrated, fixed, dt]. Move dt before fixed
                # and include the minus sign of each dt in the heat form.
                minor = det([[B[e][v] for v in seq] for e in rest])
                if minor:
                    sign = perm_sign(rest + list(slots)) * (-1) ** (
                        size * (1 + len(ext))
                    )
                    moment = _wick(slots + word, mean, pairs)
                    if moment:
                        form[ext_mask + sum(1 << e for e in slots)] = _sum(
                            [(fac * sign * minor, moment)]
                        )
            if form:
                yield Image(
                    U,
                    phase,
                    2 * (size + len(word)) + (1 if d["kind"] == "real" else 2),
                    form,
                )


def _at_images(d, images, t):
    result = {}
    for image in images:
        u = _at(image.denominator, t).re
        phase = _at(image.phase, t) / u
        r = (image.twice_power - (1 if d["kind"] == "real" else 2)) // 2
        form = result.setdefault((u, phase), {})
        for m, c in image.form.items():
            _put(form, m, _at(c, t) / u**r)
    return {key: f for key, f in result.items() if f}


def _support_checks(G, dirs):
    """(MA) tests via minimum cotree overlaps, including all wall images."""
    n = G.ne
    totals = [0] * (1 << n)
    for d in dirs:
        free = [v for v in range(G.nv) if v not in d["fixed"]]
        patterns = product((1, -1), repeat=n) if d["eta"] is not None else [(1,) * n]
        worst = [-1] * (1 << n)
        for sig in patterns:
            B = signed_incidence(G.nv, G.edges, sig)
            cuts = [
                ((1 << n) - 1) ^ sum(1 << e for e in basis)
                for basis in combinations(range(n), len(free))
                if det([[B[e][v] for v in free] for e in basis])
            ]
            if not cuts:
                continue
            for mask in range(1 << n):
                worst[mask] = max(
                    worst[mask], min((c & mask).bit_count() for c in cuts)
                )
        if worst[0] < 0:
            return False
        totals = [x + y for x, y in zip(totals, worst, strict=True)]
    for mask in range(1, (1 << n) - 1):
        if totals[mask] >= mask.bit_count():
            raise ValueError(f"mixed (MA) fails at proper edge mask {mask}")
    return True


def _chart(poly, order, freeze):
    out = {}
    for k, v in poly.items():
        if freeze is None:
            # t_{order[i]} = x_i ... x_{n-2}; t_{order[-1]}=1

            key = tuple(accumulate(k[i] for i in order[:-1]))
        else:
            key = tuple(k[i] for i in order)
            v *= prod(t ** k[i] for i, t in freeze.items())
        _put(out, key, v)
    return out


def _offset(p, z):
    return {tuple(a + b for a, b in zip(k, z, strict=True)): c for k, c in p.items()}


def _minimum(p):
    return tuple(map(min, zip(*p, strict=True)))


def _q(x):
    return fmpq(x.numerator, x.denominator)


def _f(x):
    return F(int(x.p), int(x.q))


def _complex_poly(ctx, poly):
    return tuple(
        ctx.from_dict({k: _q(getattr(QI.of(c), a)) for k, c in poly.items()})
        for a in ("re", "im")
    )


def _norm(c):
    z = QI.of(c)
    return abs(z.re) + abs(z.im)


def _mass(poly, b):
    return sum((_norm(c) * b ** sum(k) for k, c in poly.items()), F(0))


def _plus(x, y):
    return (x[0] + y[0], x[1] + y[1])


def _times(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def _scale(x, r):
    return (x[0] * r, x[1] * r)


def _moments(p, exponents, limits):
    if not p:
        return F(0)
    tables = []
    for s, deg in zip(exponents, p.degrees(), strict=True):
        if limits is None:
            tables.append([fmpq(2, s + 2 * j) for j in range(int(deg) + 1)])
        else:
            lo, hi = limits
            tables.append(
                [
                    _q((hi ** (j + 1) - lo ** (j + 1)) / (j + 1))
                    for j in range(int(deg) + 1)
                ]
            )
    return _f(
        sum(
            (
                c * prod(tab[int(j)] for tab, j in zip(tables, k, strict=True))
                for k, c in p.terms()
            ),
            fmpq(0),
        )
    )


@dataclass
class Chart:
    numerator: tuple
    factors: tuple
    exponents: tuple
    limits: tuple
    radius: F
    constant: F

    def terms(self, part):
        """One auxiliary geometric series and its iterate for each factor."""
        f = self.numerator
        zero = _scale(f, 0)
        g = [zero] * len(self.factors)
        h = list(g)
        order = 0
        while True:
            yield _moments(f[part], self.exponents, self.limits)
            nxt = zero
            for i, (pole, delta, phase) in enumerate(self.factors):
                g[i] = _plus(f, _scale(g[i], delta))
                h[i] = _plus(g[i], _scale(h[i], delta))
                nxt = _plus(nxt, _scale(g[i], pole * delta))
                nxt = _plus(nxt, _times(phase, h[i]))
            order += 1
            f = _scale(nxt, fmpq(1, order))


def _compile(numerator, images, order, freeze, limits):
    # In each term the exponent is a SUM of rational functions. Keep each
    # denominator separate to avoid multiplying the conditioning constants.
    local = freeze is None
    n = len(order) - int(local)
    ctx = fmpq_mpoly_ctx.get(tuple(f"x{i}" for i in range(n)))
    p = _chart(numerator, order, freeze)
    if not p:
        return None
    factors = []
    if local:
        shift = _minimum(p)
        p = _offset(p, tuple(-v for v in shift))
        exponents = [2 * (v + i + 1) for i, v in enumerate(shift)]
    else:
        shift = tuple(max(0, -v) for v in _minimum(p))
        p = _offset(p, shift)
        one = (0,) * n
        for i, k in enumerate(shift):
            if k:
                factors.append(({one[:i] + (1,) + one[i + 1 :]: F(1)}, 2 * k, {}))
        exponents = [2] * n
    for im in images:
        u = _chart(im.denominator, order, freeze)
        phi = _chart(im.phase, order, freeze)
        if local:
            m = _minimum(u)
            u = _offset(u, tuple(-v for v in m))
            exponents = [
                w - im.twice_power * v for w, v in zip(exponents, m, strict=True)
            ]
            if (0,) * n not in u:
                raise ArithmeticError("missing greedy basis")
        if phi:
            offset = tuple(max(0, -v) for v in _minimum(phi))
            if any(offset):
                factors.append((_offset(u, offset), 0, _offset(phi, offset)))
                phi = {}
        factors.append((u, im.twice_power, phi))
    if min(exponents, default=1) <= 0:
        raise ArithmeticError("nonintegrable mixed sector")
    if local:
        volume = prod(F(2, s) for s in exponents)
        a, b = F(0), F(1)
    else:
        a, b = limits
        volume = (b - a) ** n

    # Combine matching denominators exactly, even for opposite phases.
    groups = {}
    for u, power, phi in factors:
        key = tuple(sorted(u.items()))
        s, z = groups.get(key, (0, {}))
        groups[key] = (s + power, _sum(((1, z), (1, phi))))
    pieces = []
    qmax = F(0)
    mass = volume * _mass(p, b)
    scale = F(1)
    for key, (power, phi) in groups.items():
        u = dict(key)
        low = _mass(u, a)
        high = _mass(u, b)
        if not (0 < low <= high) or any(c <= 0 for c in u.values()):
            raise ArithmeticError("expected positive denominator")
        if power % 2:
            # A square rational upper endpoint gives a rational constant.
            r = high.numerator
            s = high.denominator
            root = F(1 + isqrt(65536 * r * s - 1), 256 * s)
            bound = root * root
            scale *= root ** (-power)
        else:
            bound = high
            scale *= bound ** (-int(power // 2))
        delta = 1 - ctx.from_dict({k: _q(c / bound) for k, c in u.items()})
        q = 1 - low / bound
        qmax = max(qmax, q)
        pieces.append(
            (
                fmpq(power, 2),
                delta,
                _scale(_complex_poly(ctx, phi), _q(1 / bound)),
                q,
                _mass(phi, b) / bound,
            )
        )
    radius = 1 + (1 - qmax) / 2 if qmax else F(2)
    mass *= scale
    exp = F(0)
    for pole, _, _, q, r in pieces:
        den = 1 - radius * q
        mass /= den ** ceil(_f(pole))
        exp += radius * r / den
    mass *= 3 ** ceil(exp)
    if not qmax and exp == 0:
        mass = F(0)
    return Chart(
        _scale(_complex_poly(ctx, p), _q(scale)),
        tuple(piece[:3] for piece in pieces),
        tuple(exponents),
        limits,
        radius,
        mass,
    )


@dataclass(frozen=True)
class Bound:
    lower: F
    upper: F
    level: int
    cells: int


def _index(value):
    if type(value) is not int or value < 0:
        raise ValueError("nonnegative integer series level or cell budget required")
    return value


@dataclass
class MixedSeries:
    charts: tuple
    part: int

    def _order(self, width, max_cells):
        if isinstance(width, (bool, float)) or F(width) <= 0:
            raise ValueError("positive rational width required")
        if not self.charts:
            return 0

        def enough(j):
            return 2 * sum(c.constant / c.radius ** (j + 1) for c in self.charts) <= F(
                width
            )

        left, right = -1, 0
        while not enough(right):
            left = right
            if max_cells is not None and (left + 2) * len(self.charts) > _index(
                max_cells
            ):
                raise ArithmeticError("mixed series cell budget exceeded")
            right = 2 * right + 1
        while right - left > 1:
            mid = (left + right) // 2
            if enough(mid):
                right = mid
            else:
                left = mid
        return right

    def interval(self, level, max_cells=None):
        cells = (_index(level) + 1) * len(self.charts)
        if max_cells is not None and cells > _index(max_cells):
            raise ArithmeticError("mixed series cell budget exceeded")
        total = error = F(0)
        for c in self.charts:
            stream = c.terms(self.part)
            total += sum(next(stream) for _ in range(level + 1 if c.constant else 1))
            error += c.constant / c.radius ** (level + 1)
        return Bound(total - error, total + error, level, cells)

    def enclose(self, width, max_cells=None):
        return self.interval(self._order(width, max_cells), max_cells=max_cells)


def _facets(n, domain, limits):
    if domain == "local":
        for order in permutations(range(n)):
            e = order[-1]
            yield ((1 << n) - 1) ^ (1 << e), (-1) ** e, order, None
    elif domain == "box":
        yield (1 << n) - 1, 1, tuple(range(n)), {}
    else:
        t = limits[0 if domain == "uv" else 1]
        for e in range(n):
            yield (
                ((1 << n) - 1) ^ (1 << e),
                (-1) ** e,
                tuple(i for i in range(n) if i != e),
                {e: t},
            )


def integrate(G, dirs, words, domain, selected, limits, part):
    n = G.ne
    local = domain == "local"
    if local and not _support_checks(G, dirs):
        return MixedSeries((), part)
    bits = assign_bits(G.nv, n, dirs)
    sign = reorder_sign(n, dirs, G.nv)
    choices = [
        tuple(_images(G, d, b, w, selected, local))
        for d, b, w in zip(dirs, bits, words, strict=True)
    ]
    charts = []
    for images in product(*choices):
        form = {0: {(0,) * n: QI(sign)}}
        for im in images:
            form = _merge(form, im.form)
            if not form:
                break
        if not form:
            continue
        for m, orientation, order, freeze in _facets(n, domain, limits):
            if selected | m not in form:
                continue
            p = _sum([(orientation, form[selected | m])])
            c = _compile(p, images, order, freeze, limits)
            if c is not None:
                charts.append(c)
    return MixedSeries(tuple(charts), part)


def fibre(G, dirs, words, t):
    from halfspace import combine

    bits = assign_bits(G.nv, G.ne, dirs)
    per = [
        _at_images(d, _images(G, d, b, w, None, False, t), t)
        for d, b, w in zip(dirs, bits, words, strict=True)
    ]
    return combine(per, reorder_sign(G.ne, dirs, G.nv))


def cost(G, dirs, words, domain, level=None):
    n = G.ne
    walls = sum(d["eta"] is not None for d in dirs)
    images = 2 ** (n * walls)
    slots = [n + len(w) for w in words]
    fields = [G.nv - len(d["fixed"]) for d in dirs]
    result = {
        "joint_images": images,
        "minors_per_direction_image": [
            comb(n, b) + (b * comb(n, b - 1) if b else 0) for b in fields
        ],
        "exterior_minors_per_direction_image": [
            (comb(n + G.nv - b, n - b) if b <= n else 0) if domain == "fibre" else 2**n
            for b in fields
        ],
        "wick_states_per_minor": [2**r for r in slots],
        "admission_minors_per_direction_image": [
            comb(n, b) if domain == "local" else 0 for b in fields
        ],
        "subset_tests": (2**n - 2) if domain == "local" else 0,
    }
    if domain != "fibre":
        dim = n - int(domain != "box")
        charts = images * {"local": factorial(n), "box": 1, "uv": n, "ir": n}[domain]
        result.update(charts=charts, dimension=dim)
        if level is not None:
            j = _index(level)
            # Per-coordinate degrees, including Laurent clearing and
            # the cumulative powers in projective charts.
            degree = n * (3 * sum(slots) + 4 * j)
            result.update(
                series_cells=charts * (j + 1), coefficient_support=(degree + 1) ** dim
            )
    return result
