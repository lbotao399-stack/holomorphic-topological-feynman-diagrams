"""Admissible two-endpoint reduction, including signed direct powers and h=6,7."""

from collections import Counter, defaultdict
from functools import cache
from itertools import product
from math import factorial
from pathlib import Path
from tempfile import NamedTemporaryFile
import json
import os
import sys
from flint import fmpq as Q

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "path-end"))
import endpoint as prior


@cache
def signed(h):
    """Additional one-hub charts including negative powers at infinity."""
    out = set()
    for u, v, w in product(range(1, 8), repeat=3):
        if not 1 <= 16 - u - v - w <= 7:
            continue
        for a in range(1, 8):
            if 16 - h - w - a >= 0:
                continue
            t = (u, v, w, a, 0)
            if max(prior.orders(t, h)) > 7:
                continue
            for p in prior.PERMUTATIONS:
                out.add(prior.permute(t, h, p))
    if h == 7:
        for p in prior.PERMUTATIONS:
            out.add(prior.permute((0, 0, 0, 7, 7), h, p))
    return sorted(out)


@cache
def laplace(t):
    """Formal Laurent coefficients of D^6 times one quarter Laplacian."""
    u, v, w, a, b = t
    s = a + b + w - 7
    terms = [
        (u, v, w, a + 1, b, a * s),
        (u, v, w, a, b + 1, b * s),
        (u, v, w + 1, a, b, w * s),
        (u, v, w, a + 1, b + 1, -a * b),
        (u - 1, v, w + 1, a + 1, b, -a * w),
        (u, v - 1, w + 1, a, b + 1, -b * w),
    ]
    rv = Counter()
    for U, V, W, A, B, c in terms:
        if c:
            for key, z in prior.vector((U, V, W, A, B)).items():
                rv[key] += z * c
    return {k: v for k, v in rv.items() if v}


def sources(h, limits):
    """Triangle completion (u,v,2), finite orders one below either limit."""
    for u, v, w in product(range(2, 8), range(2, 8), range(1, 7)):
        if u + v + w != 14:
            continue
        for a, b in product(range(-7, 7), repeat=2):
            t = u, v, w, a, b
            s = prior.orders(t, h + 1)
            if all(x + (i < 2) <= y for i, (x, y) in enumerate(zip(s, limits))):
                yield t


def basis(keys):
    """Cache only candidate indices and Laurent labels, never rational answers."""
    folder = os.getenv("HTF_ENDPOINT_CACHE")
    if folder:
        path = Path(folder) / ("basis-" + prior.digest(keys) + ".json")
        if path.is_file():
            selected, rows, labels = json.loads(path.read_text())
            return selected, rows, [tuple(label) for label in labels]
    columns = [laplace(k[1]) if k[0] == "laplace" else prior.vector(k) for k in keys]
    names = sorted(set().union(*columns))
    loc = {k: i for i, k in enumerate(names)}
    matrix = prior.Mod(len(names), len(keys), prior.PRIME)
    for j, col in enumerate(columns):
        for k, c in col.items():
            matrix[loc[k], j] = prior.residue(c)
    selected = list(prior.pivots(matrix))
    rows = list(
        prior.pivots(
            prior.Mod(
                [[int(matrix[j, i]) for j in range(len(names))] for i in selected], prior.PRIME
            )
        )
    )
    if folder:
        path.parent.mkdir(parents=True, exist_ok=True)
        with NamedTemporaryFile(mode="w", dir=path.parent, delete=False) as tmp:
            json.dump([selected, rows, names], tmp, separators=(",", ":"))
        os.replace(tmp.name, path)
    return selected, rows, names


def replace(h, limits, block, identities, reverse):
    """Rational multiplication checks every selected span on all Laurent rows."""
    if h <= 2:
        yield from prior.replace(h, limits, block, identities, reverse)
        return
    wanted = sorted(set(t for row in block.values() for t in row))
    mixed = any(min(prior.anchors(t, h)[2]) < 0 for t in wanted)
    easy = [
        t
        for t in prior.candidates(h) + signed(h)
        if all(x <= y for x, y in zip(prior.orders(t, h), limits))
    ]
    deriv = sorted(sources(h, limits), key=lambda t: max(abs(x) for x in t[3:])) if mixed else []
    if reverse:
        easy.reverse()
        deriv.reverse()
    keys = easy + [("laplace", t) for t in deriv]
    selected, rows, labels = basis(keys)
    prior.check(len(rows) == len(selected), "Minor")
    mask = {labels[i]: j for j, i in enumerate(rows)}
    chosen = [prior.vector(keys[i]) if i < len(easy) else laplace(keys[i][1]) for i in selected]
    targets = [prior.vector(t) for t in wanted]
    # Include both actual supports independently of the pivot selection.
    names = sorted(set(labels).union(*chosen, *targets))
    loc = {k: i for i, k in enumerate(names)}
    sol = prior.dense(chosen, mask).solve(prior.dense(targets, mask))
    prior.check(
        prior.dense(chosen, loc) * sol == prior.dense(targets, loc),
        ("Incomplete endpoint span", h, limits, len(wanted), len(deriv)),
    )
    rhs = prior.Matrix(len(wanted), len(block))
    where = {k: i for i, k in enumerate(wanted)}
    for j, row in enumerate(block.values()):
        for t, c in row.items():
            rhs[where[t], j] = c
    coeff = sol * rhs
    identities.append(
        dict(
            h=h,
            limits=limits,
            rows=len(names),
            targets=len(wanted),
            endpoints=len(block),
            columns=len(selected),
            derivative_columns=sum(i >= len(easy) for i in selected),
            selected_sha256=prior.digest([keys[i] for i in selected]),
        )
    )
    for i, p in enumerate(selected):
        for j, right in enumerate(block):
            if coeff[i, j]:
                yield keys[p], right, coeff[i, j]


def contact_rows(contacts):
    """Lift the product of two endpoints over the common A^14 B^14 D^6."""
    m = prior.multiply
    sums = defaultdict(Counter)
    for (left, right), coeff in contacts.items():
        if coeff:
            sums[left][right] += coeff
    value = prior.star.ctx.constant(0)
    for left, block in sums.items():
        value += prior.aligned(left) * sum(c * prior.aligned(r) for r, c in block.items())
    total = m.C.constant(0)
    for powers, c in value.terms():
        i, j, k, l, a = map(int, powers)
        prior.check(0 <= a <= 2, powers)
        total += c * m.A**i * m.E**j * m.U**k * m.V**l * m.F**a * m.W ** (2 - a)
    return list(m.rows(total * Q(-1, factorial(14)), (14, 14, 12)))


def plane(weights, proof, reverse=False, *, aggregate=prior.plane):
    """Input values contain all original Gamma numerators and rational denominator.

    No Gamma(8) divisor is included. It cancels with the angular measure.
    The left side may be pure and the right always carries a triangle.
    """
    blocks = defaultdict(lambda: defaultdict(Counter))
    ladder = Counter()
    identities = []
    contacts = Counter()
    laplace_counts = Counter()
    shifts = Counter()

    def ready(h, left, right, value):
        _, w, hub = prior.anchors(left, h)
        if w:
            orders = [p for p in prior.PERMUTATIONS if hub[p[1]] == 0 and hub[p[0]] > 0]
        else:
            orders = [p for p in prior.PERMUTATIONS if min(hub[p[0]], hub[p[1]]) > 0]
        if not orders:
            return False
        p = orders[0]
        L, R = prior.permute(left, h, p), prior.permute(right, h, p)
        prior.check(prior.admissible(L, R, h), (L, R, h))
        ladder[h, L, R] += value
        return True

    def add(h, left, right, value):
        if not value:
            return
        prior.check(1 <= h <= 7 and right[2] and prior.admissible(left, right, h), (h, left, right))
        for endpoint in (left, right):
            leaf, w, hub = prior.anchors(endpoint, h)
            prior.check(endpoint[:3] == (0, 0, 0) or all(1 <= x <= 7 for x in (*leaf, w)), endpoint)
        if ready(h, left, right, value):
            return
        if left[2] and ready(h, right, left, value):
            return
        if left[2] and min(prior.anchors(left, h)[2]) < min(0, *prior.anchors(right, h)[2]):
            left, right = right, left
        limits = tuple(min(7, 15 - h - s) for s in prior.orders(right, h))
        order = tuple(sorted(range(3), key=lambda j: -limits[j]))
        bound = tuple(limits[j] for j in order)
        L, R = prior.permute(left, h, order), prior.permute(right, h, order)
        blocks[h, bound][R][L] += value

    for (h, left, right), value in weights.items():
        add(h, left, right, Q(value))
    # The divergence at h=1 creates h=2 insertions. Recompute their sharp
    # right-dependent bounds before forming the list of h=2 blocks.
    for h in range(1, 8):
        for _, limits in sorted(t for t in blocks if t[0] == h):
            raw = blocks.pop((h, limits))
            block = {
                r: {t: c for t, c in row.items() if c}
                for r, row in raw.items()
                if any(row.values())
            }
            if not block:
                continue
            for left, right, c in replace(h, limits, block, identities, reverse):
                if isinstance(left, tuple) and left[0] == "laplace":
                    E = left[1]
                    prior.check(prior.admissible(E, right, h + 1), (h, E, right))
                    laplace_counts[h] += 1
                    if h == 7:
                        contacts[E, right] -= c / factorial(6)
                    else:
                        add(h + 1, E, right, c * h * (h - 7))
                    continue
                if type(left) != int:
                    prior.check(ready(h, left, right, c), (left, right))
                    continue
                prior.check(h == 1, "unexpected dilation")
                E = prior.DERIVATIVES[left]
                if left == 2:
                    right = prior.permute(right, h, (1, 0, 2))
                shifts[left, max(prior.orders(right, h))] += 1
                add(2, (*E[:3], E[3] - 1, E[4]), right, c)
                add(2, E, (*right[:3], right[3] - 1, right[4]), -c)
    prior.check(not blocks, "unprocessed blocks")
    result = {k: v for k, v in ladder.items() if v}
    proof.update(
        identities=identities,
        nonzero_pairs=len(result),
        dilations=sorted([*k, n] for k, n in shifts.items()),
        reversed=reverse,
    )
    proof.update(
        laplacians=sorted(laplace_counts.items()), contacts=sum(bool(c) for c in contacts.values())
    )
    extra = contact_rows(contacts) if contacts else []
    if not result:
        proof["groups"] = {}
        return extra
    rows = aggregate(result, 1, proof)
    if not extra:
        return rows
    out = Counter()
    for row in rows + extra:
        out[tuple(row[:-1])] += Q(row[-1])
    return [[*k, str(v)] for k, v in sorted(out.items()) if v]
