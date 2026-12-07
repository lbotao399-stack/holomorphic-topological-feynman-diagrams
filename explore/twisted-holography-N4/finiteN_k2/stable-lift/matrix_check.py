"""Evaluate every formal residual trace on four independent entries per colour matrix."""

from functools import cache
from math import lcm

from primary import ALG, add, centered_level_36
from boundary import LETTERS, crossing
from descent import classical, trace_chain
from holography.uN_q0 import Evaluator
from polarized import cycles


def rectangular_check():
    ev = Evaluator(ALG, 2, special=False)
    odd, even = {}, {}
    for letter in LETTERS:
        variables = odd if ALG.par[letter] else even
        for i in range(2):
            for j in range(2):
                variables[letter, i, j] = len(variables)
    mask = (1 << len(odd)) - 1

    @cache
    def trace(word):
        out = {}
        for variables, c in ev.trace(word).items():
            idx = sum(
                1 << odd[v] if v in odd else 1 << (len(odd) + 4 * even[v])
                for v in variables
            )
            out[idx] = c
        return out

    def mult(left, right):
        out = {}
        for x, c in left.items():
            xo = x & mask
            for y, d in right.items():
                sign = crossing(xo, y & mask)
                if sign:
                    new = x + y
                    out[new] = out.get(new, 0) + sign * c * d
        return {m: c for m, c in out.items() if c}

    def evaluate(terms):
        scale = lcm(*(c.denominator for c in terms.values()))
        root = {}
        for words, c in terms.items():
            dest = root
            for word in words:
                dest = dest.setdefault(word, {})
            dest[None] = int(c * scale)

        def expand(node):
            out = {0: node[None]} if None in node else {}
            for w, child in node.items():
                if w is not None:
                    add(out, mult(trace(w), expand(child)))
            return out

        return expand(root), scale

    words = centered_level_36()
    state, scale = evaluate(words)
    full = trace_chain(words)
    residual = classical(full)
    assert residual and not classical(residual)
    traces = {}
    for (letters, perm, marks), c in residual.items():
        assert marks == "x" * len(letters)
        loops = cycles(perm)
        assert sum(loops, ()) == tuple(range(len(perm)))
        add(traces, {tuple(tuple(letters[i] for i in loop) for loop in loops): c})
    projected, _ = evaluate(traces)
    assert not projected
    return dict(
        centered_trace_terms=len(words),
        general_matrix_terms=len(state),
        common_denominator=scale,
        first_formal_residual=len(residual),
        projected_residual=len(projected),
        classical_square=0,
    )


if __name__ == "__main__":
    print(rectangular_check(), flush=True)
