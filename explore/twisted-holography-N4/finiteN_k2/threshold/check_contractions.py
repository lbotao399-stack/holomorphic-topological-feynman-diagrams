"""Check every term by differentiating individual auxiliary endpoints and reconnecting colour lines."""

import json
from fractions import Fraction

from brane import ALG, BG, M, MM, P, R, T, assemble, extend_flavours, load_primitive
from boundary import EVAL, add, pack, threshold_value, threshold_words
from holography.uN_q0 import Evaluator

ENDS = {M: ("barpsi", "psi"), P: ("barpsi", "u"), MM: ("baru", "psi"), R: ("baru", "u")}
KIND = {ends: t for t, ends in ENDS.items()}


def contraction(mono, only_first=False):
    """Slots are (factor, position), so repeated fields remain distinguishable."""
    slots, odd = [], []
    for i, (kind, w, *_flavours) in enumerate(mono):
        positions = []
        if kind != T:
            positions.append((-1, ENDS[kind][0] == "barpsi"))
        positions.extend(enumerate(ALG.par[a] for a in w))
        if kind != T:
            positions.append((len(w), ENDS[kind][1] == "psi"))
        slots.append([(i, pos) for pos, parity in positions])
        odd.extend((i, pos) for pos, parity in positions if parity)
    answer = {}
    for a, (row_kind, wa, la, ra) in enumerate(mono):
        if row_kind == T:
            continue
        row = ENDS[row_kind][0]
        for b, (col_kind, wb, lb, rb) in enumerate(mono):
            if col_kind == T or la != rb or (only_first and 0 not in (a, b)):
                continue
            col = ENDS[col_kind][1]
            if (row, col) not in (("barpsi", "u"), ("baru", "psi")):
                continue
            odd_slot = (a, -1) if row == "barpsi" else (b, len(wb))
            remaining = [s for s in odd if s != odd_slot]
            sign = (-1) ** odd.index(odd_slot)
            factors, order = [], []
            for i, g in enumerate(mono):
                if i == b and a == b:
                    if wb:
                        sc, cyclic = ALG.canon_cyclic(wb)
                        sign *= sc
                        factors.append((T, cyclic, 0, 0))
                        order += slots[b][1:-1]
                    else:
                        sign *= 2
                elif i == b:
                    kind = KIND[ENDS[col_kind][0], ENDS[row_kind][1]]
                    factors.append((kind, wb + wa, lb, ra))
                    order += slots[b][:-1] + slots[a][1:]
                elif i != a:
                    factors.append(g)
                    order += slots[i]
            if not sign:
                continue
            ranks = {slot: i for i, slot in enumerate(remaining)}
            moved = [ranks[s] for s in order if s in ranks]
            assert len(moved) == len(remaining)
            sign *= (-1) ** sum(
                i > j for n, i in enumerate(moved) for j in moved[n + 1 :]
            )
            if only_first and any(t in (P, MM, R) and not w for t, w, *_ in factors):
                continue
            sc, key = BG.canon(factors)
            if sc:
                add(answer, {key: sign * sc})
    return answer


def classical(mono):
    result, preceding = {}, 0
    for pos, (t, w, a, b) in enumerate(mono):
        parity = preceding + int(t in (M, P))
        for n, letter in enumerate(w):
            for coefficient, pair in ALG.Q[letter]:
                new = w[:n] + pair + w[n + 1 :]
                sign = (-1) ** parity
                if t == T:
                    sc, new = ALG.canon_cyclic(new)
                    sign *= sc
                if sign:
                    factors = mono[:pos] + ((t, new, a, b),) + mono[pos + 1 :]
                    sc, key = BG.canon(factors)
                    if sc:
                        add(result, {key: sign * sc * coefficient})
            parity += ALG.par[letter]
        preceding += BG.par(mono[pos])
    return result


def check_primitive():
    parts = load_primitive()
    entries = 0
    for name, part in parts.items():
        for mono in part:
            if name.startswith("rho"):
                row = contraction(((R, (), 0, 0),) + mono, only_first=True)
                assert row == BG.rho((R, (), 0, 0), mono)
            else:
                assert contraction(mono) == BG.Delta(list(mono), 2)
                assert classical(mono) == {
                    m: c for m, c in BG.Q(list(mono)).items() if c
                }
            entries += 1
    return entries


def berezin_projection(total):
    """Evaluate the Berezin integral in full gl(2) entries, including its centre."""
    ev = Evaluator(ALG, 2)
    value = {}
    for mono, c in total.items():
        if any(t in (P, MM, R) for t, *_ in mono):
            continue
        assert [(w, a, b) for t, w, a, b in mono if t == M] == [((), 0, 0)] * 2
        words = tuple(w for t, w, *_ in mono if t == T)
        add(value, ev.mono(words), 2 * c)

    # On a general matrix subtract half the trace on each letter *before* evaluating
    # the source operator. Both coefficient dictionaries use the same independent entries.
    class TracelessPart(Evaluator):
        def entry(self, x, i, j):
            if i != j:
                return super().entry(x, i, j)
            return [(Fraction(1, 2), (x, i, i)), (-Fraction(1, 2), (x, 1 - i, 1 - i))]

    traceless = TracelessPart(ALG, 2)
    expected = {}
    special = {}
    for c, words in threshold_words():
        add(expected, traceless.mono(words), 2 * c)
        add(special, EVAL.mono(words), c)
    assert (
        value == expected
        and {pack(m): c for m, c in special.items()} == threshold_value()
    )
    return len(value)


def check_two_flavours(total, relation):
    coeffs = {}
    d_terms = 0
    for mono, c in extend_flavours(total, 2).items():
        q, delta = classical(mono), contraction(mono)
        d_terms += len(q) + len(delta)
        add(coeffs, q, c)
        add(coeffs, delta, c)
    before = len(coeffs)
    for mono, c in extend_flavours(relation, 2).items():
        add(coeffs, contraction(((R, (), 0, 0),) + mono, only_first=True), c)
    assert before and not coeffs
    return d_terms, before


if __name__ == "__main__":
    cycle, relation = assemble()
    rows = check_primitive()
    monomials = berezin_projection(cycle)
    terms, before = check_two_flavours(cycle, relation)
    print(
        json.dumps(
            {
                "primitive_and_relation_monomials": rows,
                "full_U2_Berezin_component_monomials": monomials,
                "two_flavour_d_terms_before_collecting_across_monomials": terms,
                "two_flavour_formal_terms_before_relative_relation": before,
                "two_flavour_residual": 0,
            },
            indent=2,
        )
    )
