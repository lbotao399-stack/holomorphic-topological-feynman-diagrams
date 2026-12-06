"""Assemble the threshold meson cycle and check it in the formal word algebra."""

import json
from collections import Counter
from fractions import Fraction
from pathlib import Path

from boundary import ALG, BETA, BETA_SIGN, GAMMA, INDEX, KEYS, TARGET, add
from holography.bg_complex_k import BGk, T, M, P, MM, R

HERE = Path(__file__).resolve().parent
BG = BGk(ALG, 1)
NAMES = ("T", "M", "P", "MM", "R")
VACUUM = {((M, (), 0, 0),) * 2: 1}


def multiply(left, right):
    result = {}
    for a, x in left.items():
        for b, y in right.items():
            sign, mono = BG.canon(a + b)
            if sign:
                add(result, {mono: sign * x * y})
    return result


def trace(word, coefficient=1):
    sign, cyclic = ALG.canon_cyclic(tuple(word))
    return {((T, cyclic, 0, 0),): sign * coefficient} if sign else {}


def pair(a, m):
    """Tr(beta_a gamma^m) with the central colour subtracted at rank two."""
    b, g = BETA[a], GAMMA[m]
    value = trace((b, g), BETA_SIGN[a])
    add(value, multiply(trace((b,)), trace((g,))), -Fraction(BETA_SIGN[a], 2))
    return value


def prefactors(i):
    j, k = (i + 1) % 3, (i + 2) % 3
    diagonal = pair(i, i)
    add(diagonal, pair(j, j), -1)
    outside = multiply(diagonal, pair(k, i))
    target = multiply(pair(i, k), diagonal)
    add(target, multiply(pair(i, j), pair(j, k)))
    return outside, {m: -2 * c for m, c in target.items()}


def load_primitive():
    parts = {}
    for name, rows in json.loads((HERE / "primitive.json").read_text()).items():
        value = {}
        for row in rows:
            coefficient, *factors = row.split()
            monomial = []
            for factor in factors:
                kind, word = factor[:-1].split("[")
                letters = tuple(INDEX[tuple(map(int, s))] for s in word.split(",") if s)
                monomial.append((NAMES.index(kind), letters, 0, 0))
            sign, key = BG.canon(monomial)
            assert sign == 1 and key == tuple(monomial) and key not in value
            value[key] = Fraction(coefficient)
        parts[name] = value
    return parts


def cyclic_image(poly, shift):
    """Rotate theta^1, theta^2, theta^3, including the sign on theta^3 theta^1."""
    result = {}
    for monomial, c in poly.items():
        factors, sign = [], 1
        for kind, word, left, right in monomial:
            letters = []
            for letter in word:
                moved = [(a - 1 + shift) % 3 + 1 for a in KEYS[letter][2]]
                inversions = sum(
                    a > b for n, a in enumerate(moved) for b in moved[n + 1 :]
                )
                sign *= (-1) ** inversions
                letters.append(INDEX[tuple(sorted(moved))])
            letters = tuple(letters)
            if kind == T:
                cyclic_sign, letters = ALG.canon_cyclic(letters)
                sign *= cyclic_sign
            factors.append((kind, letters, left, right))
        order_sign, key = BG.canon(factors)
        if sign * order_sign:
            add(result, {key: c * sign * order_sign})
    return result


def action(bg, poly, operation):
    result = {}
    for mono, c in poly.items():
        if operation == "Q":
            row = bg.Q(list(mono))
        elif operation == "Delta":
            row = bg.Delta(list(mono), 2)
        elif operation == "rho":
            row = bg.rho((R, (), 0, 0), mono)
        else:
            raise ValueError(operation)
        add(result, row, c)
    return result


def extend_flavours(poly, k):
    spectator = tuple(
        (M, (), flavour, flavour) for flavour in range(1, k) for _ in range(2)
    )
    return multiply(poly, {spectator: 1})


def check_charges(bg, poly, sector, ghost, flavours, relation=False):
    expected = (3 if relation else 2,) + (2,) * (flavours - 1)
    for mono in poly:
        assert all(not bg.is_b_mode(g) for g in mono)
        assert sum(bg.gh(g) for g in mono) == ghost
        assert tuple(map(sum, zip(*(bg.charge(g) for g in mono)))) == expected * 2
        w = [ALG.wword(g[1]) for g in mono]
        assert tuple(map(sum, zip(*w))) == (*sector, 0, 0)


def assemble():
    parts = load_primitive()
    total, relation, target = {}, {}, {}
    for i in range(3):
        j = (i + 1) % 3
        outside, rhs = prefactors(i)
        assert not action(BG, outside, "Q") and not action(BG, rhs, "Q")
        add(target, multiply(outside, rhs))
        pieces = [cyclic_image(parts[f"C{a}"], i) for a in range(4)]
        assert pieces[0] == multiply(
            trace((BETA[j], BETA[i], BETA[i]), BETA_SIGN[j]), VACUUM
        )
        witness = cyclic_image(parts["rho2"], i)
        for a in range(4):
            actual = action(BG, pieces[a], "Q")
            if a < 3:
                add(actual, action(BG, pieces[a + 1], "Delta"))
            if a == 2:
                add(actual, action(BG, witness, "rho"))
            assert actual == (multiply(VACUUM, rhs) if a == 0 else {})
            add(total, multiply(outside, pieces[a]))
        add(relation, multiply(outside, witness))
    assert not target
    return total, relation


def verify(k, total, witness):
    bg = BGk(ALG, k)
    total, witness = extend_flavours(total, k), extend_flavours(witness, k)
    check_charges(bg, total, TARGET, -5, k)
    check_charges(bg, witness, TARGET, -3, k, relation=True)
    classical, quantum = action(bg, total, "Q"), action(bg, total, "Delta")
    add(classical, quantum)
    residue = len(classical)
    assert residue
    add(classical, action(bg, witness, "rho"))
    assert not classical
    return {
        "flavours": k,
        "cycle_terms": len(total),
        "relation_terms": len(witness),
        "d_before_coinvariants": residue,
        "residual_after_coinvariants": len(classical),
    }


if __name__ == "__main__":
    total, witness = assemble()
    counts = Counter(
        sum(int(t in (P, MM)) + 2 * int(t == R) for t, *_ in mono) for mono in total
    )
    print(
        json.dumps(
            {
                "antifield_degrees": dict(sorted(counts.items())),
                "checks": [verify(k, total, witness) for k in (1, 2, 3)],
            },
            indent=2,
        )
    )
