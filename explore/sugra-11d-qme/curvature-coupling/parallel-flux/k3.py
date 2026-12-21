"""Parallel internal flux on two hyperkahler four-manifolds.

Eight tangent labels split as 0..3 and 4..7. Both chiral triples have
two-form norm squared 2. All calculations are integer or rational.
"""

import sys
from collections import Counter
from functools import cache, reduce
from itertools import permutations
from operator import xor

import numpy as np
import sympy as s

from flux import PLANES, add, components, sign, times, tree
from source import action

variables = s.symbols("m1 m2 f1:4 w1:4 v1:4")
m1, m2, f1, f2, f3, w1, w2, w3, v1, v2, v3 = variables
tracefree = {w3: -w1 - w2, v3: -v1 - v2}
digits = np.array([0] + [9**j for j in range(len(variables))], dtype=np.int64)


def triple(chirality):
    forms = np.zeros((3, 4, 4), dtype=np.int8)
    for i in range(3):
        j, k = (i + 1) % 3 + 1, (i + 2) % 3 + 1
        forms[i, 0, i + 1] = 1
        forms[i, j, k] = chirality
    return forms - forms.transpose((0, 2, 1))


def tensors():
    flux = np.zeros((8,) * 4, dtype=np.int8)
    curvature = np.zeros_like(flux)
    plus = triple(1)
    minus = triple(-1)
    for i in range(3):
        for j in range(3):
            assert (
                np.sum(plus[i] * plus[j]) == np.sum(minus[i] * minus[j]) == 4 * (i == j)
            )
            assert not np.sum(plus[i] * minus[j])
    for row in PLANES:
        if row == (0, 1, 2, 3):
            value = 1
        elif row == (4, 5, 6, 7):
            value = 2
        else:
            i, j, k, l = row
            value = sum(
                (r + 3) * int(z[i, j]) * int(z[k - 4, l - 4])
                for r, z in enumerate(plus)
            )
        assert value
        for word in permutations(row):
            flux[word] = sign(word) * value
    for block in range(2):
        span = slice(4 * block, 4 * block + 4)
        for r, z in enumerate(minus):
            curvature[(span,) * 4] += (6 + 3 * block + r) * np.einsum(
                "ij,kl->ijkl", z, z
            )
    for table in (flux, curvature):
        assert all(reduce(xor, entry) == 0 for entry in zip(*table.nonzero()))
    return {"G": flux, "R": curvature}


table = tensors()


def translations():
    """Signed permutations fixing both tables and transitive on each block."""
    candidates = tuple(
        tuple([1] + [(-1) ** ((v >> j) & 1) for j in range(3)]) for v in range(8)
    )
    for base in [0, 4]:
        for move in [1, 2, 3]:
            perm = [i ^ move if i // 4 == base // 4 else i for i in range(8)]
            for signs in candidates:
                signed = np.ones(8, dtype=np.int8)
                signed[base : base + 4] = signs
                phase = np.einsum("i,j,k,l->ijkl", signed, signed, signed, signed)
                if all(
                    np.array_equal(t[np.ix_(perm, perm, perm, perm)] * phase, t)
                    for t in table.values()
                ):
                    break
            else:
                raise AssertionError(move)
    print("signed translations: both factors transitive")


def constrained(word, pin, plan, pins, values):
    """Solve zero binary sums at each vertex with all first-vertex slots fixed."""
    root, edges = plan
    first = word[pin][1]
    free = sorted(set("".join(w for _, w in word)) - set(first) - {e for _, e in edges})
    assert len(free) == len(word) - 2
    index = np.arange(8 ** len(free), dtype=np.int32)
    colors = {
        e: ((index >> (3 * i)) & 7).astype(np.uint8)[None, :]
        for i, e in enumerate(free)
    }
    colors.update(zip(first, pins.T[:, :, None]))
    for i, last in edges:
        colors[last] = reduce(xor, (colors[e] for e in word[i][1] if e != last))
    assert np.all(reduce(xor, (colors[e] for e in word[root][1])) == 0)
    phase = np.ones((len(pins), len(index)), dtype=np.int8)
    code = np.zeros(phase.shape, dtype=np.int64)
    for t, w in word:
        entry = values[t][tuple(colors[e] for e in w)]
        phase *= np.sign(entry)
        code += digits_for(values[t].max().item())[np.abs(entry)]
    signed, counts = np.unique(code[phase != 0] * phase[phase != 0], return_counts=True)
    return {k: v for k, v in zip(signed.tolist(), counts.tolist())}


@cache
def digits_for(size):
    return np.array([0] + [9**j for j in range(size)], dtype=np.int64)


@cache
def ordinary(word):
    if any(len(set(w)) < 4 for _, w in word):
        # Flux antisymmetry, or Ricci zero after imposing each trace condition.
        return {}
    pin, plan = next((i, p) for i in range(len(word)) if (p := tree(word, i)))
    fixed = np.argwhere(table[word[pin][0]]).astype(np.uint8)
    fixed = fixed[fixed[:, 0] % 4 == 0]
    step = max(1, 2**18 // (8 ** (len(word) - 2)))
    result = Counter()
    for batch in range(0, len(fixed), step):
        pairs = constrained(word, pin, plan, fixed[batch : batch + step], table)
        for k, value in pairs.items():
            m = tuple(abs(k) // (9**i) % 9 for i in range(11))
            assert sum(m) == len(word)
            result[m] += (4 if k > 0 else -4) * value
    return {m: v for m, v in result.items() if v}


@cache
def affine():
    """Keep both components of each plane pair separate for the G^8 test."""
    planes = tuple(sorted(PLANES))
    indices = np.zeros((8,) * 4, dtype=np.int8)
    for j, plane in enumerate(planes, 1):
        for row in permutations(plane):
            indices[row] = j * sign(row)
    images = []
    for i, j, k in permutations(range(8), 3):
        first = i, j, k, i ^ j ^ k
        offset = i ^ min(set(range(8)) - set(first))
        perm = first + tuple(a ^ offset for a in first)
        images.append([int(table["G"][tuple(perm[a] for a in p)]) for p in planes])
    return {"G": indices}, np.array(images, np.int8)


@cache
def average(m):
    powers = [j for j, exp in enumerate(m) for _ in range(exp)]
    matrix = affine()[1][:, powers]
    phases = np.prod(np.sign(matrix), axis=1)
    codes = np.sum(digits[np.abs(matrix)], axis=1) * phases
    result = Counter()
    for key, count in Counter(codes.tolist()).items():
        exps = tuple(abs(key) // (9**i) % 9 for i in range(5)) + (0,) * 6
        result[exps] += count if key > 0 else -count
    return {m: v for m, v in result.items() if v}


def eight(word):
    pin, plan = next((i, p) for i in range(len(word)) if (p := tree(word, i)))
    pins = np.array([[0, 1, 2, 3]], dtype=np.uint8)
    terms = constrained(word, pin, plan, pins, affine()[0])
    result = Counter()
    for k, value in terms.items():
        m = tuple(abs(k) // (9**i) % 9 for i in range(14))
        assert sum(m) == len(word)
        add(result, average(m), value if k > 0 else -value)
    return {m: v for m, v in result.items() if v}


def scalar(data):
    translations()
    operators = {}
    for name in ("t8t8R4", "E", "G2R3", "g240", "g160", "g080"):
        result = Counter()
        for coeff, word in data[name]:
            calculate = eight if name == "g080" else ordinary
            add(result, reduce(times, map(calculate, components(word))), coeff)
        expr = s.Poly.from_dict(dict(result), variables, domain="QQ").as_expr()
        operators[name] = expr.xreplace(tracefree).expand()
        print(
            name,
            len(data[name]),
            len(operators[name].as_coefficients_dict()) if operators[name] else 0,
            flush=True,
        )
    return operators


def chern_simons(data):
    # In the pure trace the four curvatures must be in the same four-plane.
    # In the double trace the two factors must be on distinct four-planes.
    # Retain the upper 11D epsilon sign and all six orders of the external legs.
    (tr4,) = data["C_trR4"]
    (tr22,) = data["C_trR2sq"]
    assert tr4 == (
        4,
        (
            ("E", "abcdefghijk"),
            ("C", "abc"),
            ("R", "delm"),
            ("R", "fgmn"),
            ("R", "hino"),
            ("R", "jkol"),
        ),
    )
    assert tr22 == (
        -1,
        (
            ("E", "abcdefghijk"),
            ("C", "abc"),
            ("R", "delm"),
            ("R", "fgml"),
            ("R", "hino"),
            ("R", "jkon"),
        ),
    )
    # Compute both double traces in the diagonal curvature variables.
    pair = []
    for block in (0, 4):
        total = 0
        for p in permutations(range(4)):
            i, j, k, l = (x + block for x in p)
            for h in range(block, block + 4):
                for r in range(block, block + 4):
                    first = int(table["R"][i, j, h, r])
                    last = int(table["R"][k, l, r, h])
                    if first and last:
                        total += (
                            sign(p)
                            * int(np.sign(first * last))
                            * variables[abs(first) - 1]
                            * variables[abs(last) - 1]
                        )
        pair.append(total.xreplace(tracefree).expand())
    return -6 * 2 * tr22[0] * pair[0] * pair[1]


def quartic(first, second):
    norm = f1**2 + f2**2 + f3**2
    return (
        2512 * norm**2
        - 1536 * (f1 * f1 * f2 * f2 + f1 * f1 * f3 * f3 + f2 * f2 * f3 * f3)
        + norm * (-336 * first**2 + 1272 * first * second + 48 * second**2)
        - 1536 * first * f1 * f2 * f3
        + 86 * first**4
        - 68 * first**2 * second**2
        + 62 * second**4
    )


def check(data):
    operators = scalar(data)
    r1 = 16 * (w1**2 + w2**2 + w3**2).xreplace(tracefree)
    r2 = 16 * (v1**2 + v2**2 + v3**2).xreplace(tracefree)
    for name in ("t8t8R4", "E"):
        assert operators[name] == (24 * r1 * r2).expand()
    assert operators["g160"] == operators["G2R3"] == 0
    assert (chern_simons(data) - 48 * r1 * r2).expand() == 0
    print("coefficient of |R1|^2 |R2|^2: 24 + 24 + 48 A012")
    assert operators["g240"] == (r1 * quartic(m1, m2) + r2 * quartic(m2, m1)).expand()
    print("general parallel quartic and both odd curvature powers: verified")

    # On positive spinors four are parallel, four have G-eigenvalue 2m.
    eig = [
        -2 * m1 + 4 * (i * f1 + j * f2 + i * j * f3) for i in (-1, 1) for j in (-1, 1)
    ]
    det = s.prod(eig).expand()
    norm = 2 * m1**2 + 4 * (f1**2 + f2**2 + f3**2)
    assert sum(k * k for k in eig).expand() + 16 * m1**2 == 16 * norm.expand()
    parallel = quartic(m1, m1)
    assert (
        parallel - 3 * det / 2 - 28 * norm * (m1**2 + 19 * (f1**2 + f2**2 + f3**2))
    ).expand() == 0
    flux = operators["g080"].subs(m2, m1)
    assert s.rem(flux - 9 * m1**4 * det / 4, norm, m1) == 0
    spectrum = eig + [2 * m1] * 4
    traces = {k: sum(h**k for h in spectrum).expand() for k in range(2, 7)}
    expected = 9 * m1**4 * det / 4 + traces[2] * (
        190383011 * traces[6] / 983040
        - 71068573 * traces[4] * traces[2] / 786432
        + 3852889961 * traces[3] ** 2 / 23592960
        + 330440097601 * traces[2] ** 3 / 13589544960
    )
    assert (flux - expected).expand() == 0
    print("self-dual quartic, determinant and complete eight-flux identity: verified")
    primitive = {m1: -2 * f1, f3: f2}
    assert det.xreplace(primitive).expand() == 0
    assert (norm.xreplace(primitive) - 12 * f1**2 - 8 * f2**2).expand() == 0
    for name, polynomial in [("quartic", parallel), ("octic", flux)]:
        quotient = s.cancel((polynomial / norm).xreplace(primitive))
        assert quotient.is_polynomial(f1, f2)
        print("primitive", name, "divided by flux norm", quotient.factor())
    assert (
        operators["g080"] - operators["g080"].xreplace({m1: m2, m2: m1})
    ).expand() == 0
    assert s.cancel(48 * (768 * s.pi**2) ** 2 / ((2 * s.pi) ** 4 * 9 * 2**13)) == 24
    print("K3 pair in membrane units: scalar 24, external A012 24")
    # Holonomy distinguishes the four parallel spinors from the full eight.
    test = {m1: 0, f2: s.I * f1, f3: 0}
    assert norm.xreplace(test) == 0 and det.xreplace(test) == 1024 * f1**4
    assert flux.xreplace(test).expand() == 0
    assert parallel.xreplace(test).expand() == 1536 * f1**4
    print("nonparallel kernel: normalized flux response", 1536, 0)
    pinned = {m1: 0, f1: 0, f3: f2}
    assert parallel.xreplace(pinned).expand() == 8512 * f2**4
    assert flux.xreplace(pinned).expand() == 2994970503176 * f2**8 / 405
    v, u = s.symbols("V_1 V_2", positive=True)
    strength = (s.Integer(6) / (2 * v)) * (s.Integer(4) / (2 * u))
    charge = (norm.xreplace(pinned).subs(f2**2, strength) * v * u / 2).cancel()
    assert charge == 24
    print("primitive periods (6,4):", charge, "units of flux tadpole")


if __name__ == "__main__":
    with action(*sys.argv[1:]) as data:
        check(data)
