"""Independent determinant-character and trace-slot checks, pure Python."""

from collections import Counter, defaultdict
from functools import cache
from itertools import product, permutations
import json
from math import comb, factorial, prod
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
FOLDER = ROOT / "explore/twisted-holography-N4/finiteN_k2/quantum-brane/persistence"
zero = (0,) * 5


def require(condition, detail):
    if not condition:
        raise ArithmeticError(detail)


def sign(x):
    return (-1) ** sum(u > v for i, u in enumerate(x) for v in x[i + 1 :])


def partitions(n, minimum=1):
    if not n:
        yield ()
    for i in range(minimum, n + 1):
        for q in partitions(n - i, i):
            yield q + (i,)


def classes(c):
    return factorial(sum(c)) // prod(factorial(n) * s**n for s, n in Counter(c).items())


@cache
def induce(c, bins):
    """Fixed ordered set partitions with specified part sizes."""
    if not c:
        return int(not bins)
    if c[0] == 1:
        return factorial(len(c)) // prod(factorial(b) for b in bins)
    ans = 0
    for j, b in enumerate(bins):
        if b < c[0]:
            break
        rem = list(bins)
        rem[j] -= c[0]
        ans += induce(c[1:], tuple(sorted(filter(bool, rem), reverse=True)))
    return ans


@cache
def jacobi(dual):
    """Determinant of complete functions of the conjugate shape."""
    out = Counter()
    for p in permutations(range(len(dual))):
        bins = tuple(v + p[i] - i for i, v in enumerate(dual))
        if min(bins) >= 0:
            out[tuple(sorted(filter(bool, bins), reverse=True))] += sign(p)
    return [(b, c) for b, c in out.items() if c]


def char(dual, c):
    return (-1) ** (sum(c) - len(c)) * sum(v * induce(c, b) for b, v in jacobi(dual))


def energy(q):
    return 2 * sum(q[:3]) + 3 * sum(q[3:])


def canonical(q):
    j = min(q[3], q[4])
    return (q[0] + j, q[1] + j, q[2] + j, q[3] - j, q[4] - j)


def dominant(q):
    return tuple(sorted(q[:3], reverse=True) + sorted(q[3:], reverse=True))


def plus(q, r):
    return tuple(i + j for i, j in zip(q, r))


# Each digit fits in base 16 through level 24.
def code(q):
    return sum(v << (4 * i) for i, v in enumerate(q))


def digits(u):
    return tuple((u >> (4 * i)) & 15 for i in range(5))


letters = sorted(
    (energy(q), code(q), (sum(q[:3]) + 1) % 2)
    for q in product(range(2), range(2), range(2), range(4), range(4))
    if 0 < energy(q) <= 10
)


def colour(c):
    """Multiply cycle Adams characters, truncating in excess above minimum."""
    budget = 24 - 2 * sum(c)
    terms = {(0, 0): 1}
    for m in c:
        out = Counter()
        for k, q, e in letters:
            over = m * (k - 2)
            if over > budget:
                break
            u = (-1) ** ((m - 1) * e)
            for (spent, a), v in terms.items():
                if over + spent <= budget:
                    out[spent + over, a + m * q] += u * v
        terms = out
    return terms


def representations():
    full = Counter()
    dimensions = []
    for n in range(8, 13):
        dual = [p for p in partitions(n) if len(p) > 1 and p[1] >= 4]
        raw = Counter()
        cycles = list(partitions(n))
        weights = [classes(c) for c in cycles]
        table = {c: tuple(char(d, c) for d in dual) for c in cycles}
        for i in range(len(dual)):
            for j in range(i + 1):
                require(
                    sum(w * table[c][i] * table[c][j] for c, w in zip(cycles, weights))
                    == factorial(n) * (i == j),
                    "orthogonality",
                )
        for c, w in zip(cycles, weights):
            c2 = tuple(
                sorted(
                    (x for i in c for x in ((i,) if i % 2 else (i // 2, i // 2))),
                    reverse=True,
                )
            )
            value = sum(v * v for v in table[c])
            flip = (-1) ** n * sum(table[c2])
            for (_, q), a in colour(c).items():
                raw[q, 0] += a * w * (value + flip)
                raw[q, 1] += a * w * (value - flip)
        totals = [0, 0]
        for (q, k), v in raw.items():
            d, r = divmod(v, 2 * factorial(n))
            require(r == 0 and d >= 0, "multiplicity")
            if d:
                full[n, digits(q), k] = d
            totals[k] += d
        dimensions.append([n, len(dual), *totals])
    return full, dimensions


def central_words():
    """Monomials of weight at most eight with repetition only on even letters."""

    def generate(start, n, q):
        yield n, digits(q)
        for i in range(start, len(letters)):
            k, a, e = letters[i]
            if k + energy(digits(q)) > 8:
                break
            yield from generate(i + e, n + 1, q + a)

    return Counter(generate(0, 0, 0))


def deconvolve(full, central):
    centered = Counter(full)
    for n in range(8, 13):
        for (k, q, t), v in list(centered.items()):
            if k != n:
                continue
            require(v >= 0, "negative central quotient")
            if not v:
                continue
            for (m, w), d in central.items():
                if not m or energy(q) + energy(w) > 24:
                    continue
                centered[n + m, plus(q, w), (t + m) % 2] -= d * v
    require(all(x >= 0 for x in centered.values()), "central quotient")
    return +centered


@cache
def content(q):
    """Full ordinary weights by the two-row determinant after removing det^c."""
    a, b, c, u, v = q
    a -= c
    b -= c

    def coefficient(z, n):
        # [t^n] product_i(1+...+t^z_i)
        return sum(
            (-1) ** sum(m) * comb(r + 2, 2)
            for m in product(range(2), repeat=3)
            if (r := n - sum(i * (j + 1) for i, j in zip(m, z))) >= 0
        )

    ans = Counter()
    for j in range(a + 1):
        for k in range(min(a, a + b - j) + 1):
            z = (j, k, a + b - j - k)
            if max(z) > a:
                continue
            d = coefficient(z, b) - coefficient(z, b - 1)
            require(d > 0, z)
            for p in range(v, u + 1):
                ans[(j + c, k + c, z[2] + c, p, u + v - p)] = d
    require(
        sum(ans.values()) == (a - b + 1) * (a + 2) * (b + 1) * (u - v + 1) // 2,
        "dimension",
    )
    return ans


def signed(n, q):
    return (-1) ** (n + sum(q[3:]) // 2 - 3)


def table(rep):
    by = defaultdict(Counter)
    size = Counter()
    index = Counter()
    for (n, q, t), v in rep.items():
        by[n, sum(q[:3]), sum(q[3:]), t][q] += v
        size[canonical(q)] += v
        index[canonical(q)] += v * signed(n, q)
    ir = Counter()
    graded = Counter()
    for (n, _, _, t), weights in by.items():
        for q in sorted(list(weights), reverse=True):
            value = weights[q]
            if not value:
                continue
            require(value > 0 and dominant(q) == q, "highest weight")
            for r, d in content(q).items():
                weights[r] -= value * d
            ir[t, canonical(q)] += value * signed(n, q)
            graded[n, q, t] += value
        require(not any(weights.values()), "unstripped weight")
    lower = Counter()
    for (_, q), v in ir.items():
        for r, d in content(q).items():
            lower[canonical(r)] += d * abs(v)
    return size, index, lower, graded


def extend(lower, central):
    result = Counter()
    for q, v in lower.items():
        for (_, a), d in central.items():
            r = plus(q, a)
            if energy(r) <= 24:
                result[canonical(r)] += d * v
    return result


def slot_coefficient(seed, traces):
    """Inverse trace-word test. Label the nine output slots, then contract dd to g."""
    labels, p = seed
    g = labels.index("g")
    final = labels.replace("g", "dd")
    trace = traces.split()
    word = "".join(trace)
    require(sorted(word) == sorted(final), "label content")
    alphabet = sorted(set(word))
    choices = [
        list(permutations(j for j, c in enumerate(final) if c == letter))
        for letter in alphabet
    ]
    divisor = prod(factorial(n) for n in Counter(trace).values())
    for t in trace:
        divisor *= sum(t == t[r:] + t[:r] for r in range(len(t)))
    coefficient = 0
    inverse = [p.index(str(i)) for i in range(8)]
    for choice in product(*choices):
        slots = {a: iter(v) for a, v in zip(alphabet, choice)}
        ordering = [next(slots[t]) for t in word]
        successor = [None] * 9
        start = 0
        for t in trace:
            cycle = ordering[start : start + len(t)]
            for i, x in enumerate(cycle):
                successor[x] = cycle[(i + 1) % len(t)]
            start += len(t)
        if successor[g] != g + 1:
            continue
        # Undo the one nonzero tree splitting. Keep the g vertex as one slot.
        pi = []
        for i in range(8):
            v = successor[i + (i >= g)]
            pi.append(inverse[v - (v > g)])
        if any((pi[i] < 4) == (pi[i + 4] < 4) for i in range(4)):
            continue
        columns = [min(pi[i], pi[i + 4]) for i in range(4)] + [
            max(pi[i], pi[i + 4]) for i in range(4)
        ]
        odd = [i for i in ordering if final[i] == "d"]
        coefficient += sign(columns) * sign(odd)
    value, remainder = divmod((-1) ** labels[:g].count("d") * coefficient, divisor)
    require(not remainder, "trace automorphisms")
    return value


def test_minor(test):
    mat = [
        [slot_coefficient(seed, t) for seed in test["seeds"]] for t in test["traces"]
    ]
    det = sum(
        sign(p) * prod(mat[i][j] for i, j in enumerate(p))
        for p in permutations(range(len(mat)))
    )
    require(
        mat == test["minor"] and det == test["determinant"] and det != 0, (mat, det)
    )
    return dict(q=test["q"], entries=mat, determinant=det)


def threshold(graded, central):
    # Each adjacent degree in each block costs at most its entire multiplicity.
    groups = defaultdict(Counter)
    for (n, q, t), v in graded.items():
        groups[canonical(q), t][n + sum(q[3:]) // 2 - 3] += v
    low = Counter()
    for (q, t), g in groups.items():
        for degree, size in g.items():
            k = size - g[degree - 1] - g[degree + 1]
            if k > 0:
                for w, v in content(q).items():
                    low[degree, canonical(w)] += v * k
    target = (4, 4, 4, 0, 0)
    # Adding a scalar monomial shifts length and floor of half the jet count.
    full = Counter()
    for (i, q), v in low.items():
        for (n, w), m in central.items():
            if canonical(plus(q, w)) == target:
                degree = i + n + (sum(q[3:]) + sum(w[3:])) // 2 - sum(q[3:]) // 2
                full[degree] += m * v
    return [[j, low[j, target], full[j]] for j in range(5, 10)]


def young_words(labels, p, columns):
    # Undo the fixed permutation after testing all 8! permutations of the rectangle.
    out = Counter()
    for v, sgn in columns:
        nxt = [int(p[i]) for i in v + (8,)]
        if any(j == i for i, j in enumerate(nxt)):
            continue
        words = []
        for i in range(9):
            if nxt[i] < 0:
                continue
            cur = i
            tag = ""
            while nxt[cur] >= 0:
                tag += labels[cur]
                nxt[cur], cur = -1, nxt[cur]
            words.append(rot(tag))
        out[tuple(sorted(words))] += sgn
    return {t: v for t, v in out.items() if v}


@cache
def rot(w):
    # These words have at most one odd slot.
    return min(w[i:] + w[:i] for i in range(len(w)))


def tree(words):
    split = {
        "A": [],
        "x": [("dA", 1), ("Ad", -1)],
        "y": [("dx", 1), ("xd", -1), ("gA", 1), ("Ag", -1)],
    }
    out = Counter()
    for key, v in words.items():
        for i, w in enumerate(key):
            for j, c in enumerate(w):
                for t, h in split[c]:
                    row = rot(w[:j] + t + w[j + 1 :])
                    out[tuple(sorted(key[:i] + (row,) + key[i + 1 :]))] += h * v
    return {t: x for t, x in out.items() if x}


def shifted(test, centered):
    first = (9, 0, 0, 2, 0)
    dims = [[centered[n, first, t] for n in range(9, 12)] for t in range(2)]
    require(dims == test["dims"], "shift dims")
    require(
        not any(
            v for (n, q, t), v in centered.items() if canonical(q) == first and n < 9
        ),
        "preceding rank",
    )
    columns = []
    for v in permutations(range(8)):
        if any((v[i] < 4) == (v[i + 4] < 4) for i in range(4)):
            continue
        columns.append((v, sign(v) * (-1) ** sum(i >= 4 for i in v[:4])))
    require(len(columns) == 9216, "rectangle factors")
    sources = [young_words(x, p, columns) for x, p in test["seeds"]]
    images = [tree(z) for z in sources]
    for z in sources:
        require(
            all(
                z.get(tuple(sorted(rot(u[::-1]) for u in word))) == v
                for word, v in z.items()
            ),
            "transpose",
        )
    determinants = []
    for name, fs in [("source", sources), ("target", images[:4])]:
        a = [[v.get(tuple(s.split()), 0) for v in fs] for s in test[name]]
        d = sum(
            sign(p) * prod(a[i][j] for i, j in enumerate(p))
            for p in permutations(range(len(a)))
        )
        require(a == test[name + "_minor"] and d != 0, (name, d, a))
        determinants.append(d)
    for z in test["cycles"]:
        require(
            all(
                sum(w * g.get(tag, 0) for w, g in zip(z, images)) == 0
                for tag in set().union(*images)
            ),
            "tree nullspace",
        )
    z, t = test["cycles"]
    require(z[-2] * t[-1] != t[-2] * z[-1], "independence")
    return dict(
        dims=dims,
        determinants=determinants,
        image_positions=len(set().union(*images)),
        cycles=test["cycles"],
    )


def check_capacity(graded):
    """Test saturation of the smaller parity by degree- and jet-compatible edges."""
    blocks = defaultdict(Counter)
    for (n, q, t), v in graded.items():
        blocks[t, canonical(q)][n + sum(q[3:]) // 2 - 3, min(q[3:])] += v
    tested = 0
    widths = []
    for dims in blocks.values():
        even = [k for k in dims if k[0] % 2 == 0]
        odd = [k for k in dims if k[0] % 2]
        if sum(dims[k] for k in even) > sum(dims[k] for k in odd):
            even, odd = odd, even
        widths.append(len(even))
        for mask in range(1, 1 << len(even)):
            part = [k for i, k in enumerate(even) if mask >> i & 1]
            neighbors = [
                k
                for k in odd
                if any(
                    abs(i - k[0]) == 1 and (i - k[0]) * (j - k[1]) >= 0 for i, j in part
                )
            ]
            require(
                sum(dims[k] for k in part) <= sum(dims[k] for k in neighbors),
                "Hall obstruction",
            )
            tested += 1
    return dict(
        types=len(blocks), tested_nonempty_subsets=tested, maximum_shore=max(widths)
    )


def axes(full, centered):
    """Compare the scalar and single-marker formulas with every available row."""
    a, b = Counter(), Counter()
    out = []
    for n in range(8, 13):
        for p in partitions(n):
            if len(p) >= 4 and p[3] >= 2:
                a[n] += 1
                b[n] += len(set(p))
        scalar = n, 0, 0, 0, 0
        marker = n - 1, 0, 0, 1, 0
        row = [n]
        for rep in (full, centered):

            def dimension(i, q):
                return sum(rep[i, q, k] for k in range(2))

            x = a[n] if rep is full else a[n] - a[n - 1]
            require(dimension(n, scalar) == x and x > 0, "scalar")
            y = None
            if energy(marker) <= 24:
                y = b[n] if rep is full else b[n] - b[n - 1] - a[n - 1] + a[n - 2]
                require(dimension(n, marker) == y and y >= x, "single marker")
                short = (
                    b[n - 1]
                    if rep is full
                    else b[n - 1] - b[n - 2] - a[n - 2] + a[n - 3]
                )
                require(dimension(n - 1, marker) == short, "shorter marker")
            row.extend([x, y])
        out.append(row)
    return out


def main():
    source = json.loads((FOLDER / "index.json").read_text())
    full, dimensions = representations()
    central = central_words()
    centered = deconvolve(full, central)
    total, index, bare, _ = table(full)
    size, chi, lower, graded = table(centered)
    grades = threshold(graded, central)
    require(grades == source["threshold"], grades)
    lifted = extend(lower, central)
    charge = {}
    for x in product(range(13), range(13), range(13), range(9), range(9)):
        if energy(x) <= 24:
            charge[x] = canonical(x)
    mult = Counter(dominant(q) for q in set(charge.values()))
    expect = {tuple(q): (m, v) for q, m, *v in source["charges"]}
    require(set(expect) == set(mult), "charges")
    levels = [[d, 0, 0, 0, 0, 0] for d in range(25)]
    extra = Counter()
    for q in set(charge.values()):
        key = dominant(q)
        result = [chi[q], lower[q], size[q], index[q], lifted[q], total[q]]
        require(expect[key] == (mult[key], result), (q, result, expect[key]))
        require(0 <= bare[q] <= lifted[q] <= total[q], "central bound")
        n, p = sum(q), sum(q[3:])
        clean = (
            n < 8 or n == 8 and (p >= 5 or key == (6, 0, 0, 2, 0)) or n == 9 and p == 6
        )
        require(bool(lower[q]) == bool(lifted[q]) == (not clean), "criterion")
        if not lower[q] and size[q]:
            extra[key] += 1
        row = levels[energy(q)]
        row[1] += 1
        row[2] += int(not lower[q])
        row[3] += int(bool(lower[q]))
        row[4] += lower[q]
        row[5] += lifted[q]
    require(levels == source["levels"], "levels")
    require(set(extra) == set(tuple(t["q"]) for t in source["checks"]), "missing test")
    for t in source["checks"]:
        q = tuple(t["q"])
        for rep in (centered, full):
            dim = Counter()
            for (n, r, k), v in rep.items():
                if canonical(r) == q:
                    dim[n, r] += v
            require(
                dim == {(8, q): len(t["seeds"]), (9, q): len(t["seeds"])},
                "source dimensions",
            )
    return dict(
        axis_counts=axes(full, centered),
        hall=check_capacity(graded),
        threshold=grades,
        shifted=shifted(source["representatives"][0], centered),
        minors=[test_minor(t) for t in source["checks"]],
        dimensions=dimensions,
        letters=len(letters),
        central_monomials=sum(central.values()),
        charges=len(charge),
        families=len(set(charge.values())),
        orbits=len(mult),
        positive=sum(r[3] for r in levels),
        levels=levels[16:],
    )


if __name__ == "__main__":
    print(json.dumps(main(), indent=1))
