"""Polynomial scalar descent on conserved labelled slots. Standard library only."""

from collections import Counter
from itertools import combinations, product


def multiply(a, b):
    return tuple(sorted(a+b))


def quotient(monomial, divisor):
    remaining = list(monomial)
    for variable in divisor:
        if variable not in remaining:
            return None
        remaining.remove(variable)
    return tuple(remaining)


def add(left, right, factor=1):
    out = Counter(left)
    for key, value in right.items():
        out[key] += factor * value
        if not out[key]:
            del out[key]
    return out


class Slots:
    """The first k of R slots are closed. Eliminate momentum R-1, indexing from zero."""

    def __init__(self, R, k):
        assert 2 <= R and 0 <= k <= R
        self.R, self.k = R, k
        # variables are written in decreasing priority, so min selects the leading term
        self.u = [tuple(3*i+j for j in ((1, 0, 2) if i == R-1 else (0, 1, 2)))
                  for i in range(k)]
        self.p = [tuple(3*k+3*i+j for j in range(3)) for i in range(R-1)]
        self.forms = [sorted((self.u[i][a], self.p[j][a])
                             for j in (range(R-1) if i == R-1 else (i,))
                             for a in range(3)) for i in range(k)]
        self.leading = [f[0] for f in self.forms]
        assert len(set(sum(self.leading, ()))) == 2*k
        assert all(self.p[j][2] not in sum(self.leading, ()) for j in range(R-1))

    def differential(self, chain, physical=False):
        result = Counter()
        for (slots, monomial), value in chain.items():
            for pos, i in enumerate(slots):
                sign = (-1)**pos
                if physical:
                    # Move past the preceding odd letters, and restore the eliminated momentum.
                    sign = (-1)**(i-pos+int(i == self.R-1))
                rest = slots[:pos] + slots[pos+1:]
                for term in self.forms[i]:
                    result[rest, multiply(monomial, term)] += value*sign
        return {key: value for key, value in result.items() if value}

    def transport(self, chain):
        return {(s, m): (-1)**(sum(s)+int(self.R-1 in s))*c
                for (s, m), c in chain.items()}

    def weight(self, key):
        slots, monomial = key
        return multiply(monomial, sum((self.leading[i] for i in slots), ()))

    def lift(self, chain):
        """Input is a normalized Koszul cycle, with zero class required in degree zero."""
        result = {}
        while chain:
            largest = min(map(self.weight, chain))
            i = next((i for i, f in enumerate(self.leading)
                      if quotient(largest, f) is not None), None)
            if i is None:
                raise ValueError("Nonzero transverse coefficient")
            chunk = {}
            for (slots, monomial), value in chain.items():
                if i in slots or self.weight((slots, monomial)) != largest:
                    continue
                pos = sum(j < i for j in slots)
                reduced = quotient(monomial, self.leading[i])
                assert reduced is not None
                chunk[slots[:pos]+(i,)+slots[pos:], reduced] = value*(-1)**pos
            result = add(result, chunk)
            chain = add(chain, self.differential(chunk), -1)
            if chain and min(map(self.weight, chain)) <= largest:
                raise ValueError("Input is not a cycle")
        return result


def test(R, m):
    s = R-4
    k = s+m
    module = Slots(R, k)
    total = cases = 0
    for slots in combinations(range(k), s+1):
        others = [i for i in range(k) if i not in slots]
        for axes in product(range(3), repeat=len(others)):
            uword = tuple(module.u[i][a] for i, a in zip(others, axes))
            # Pick a derivative degree attaining the required residue modulo three.
            degree = (-2*(m-1)) % 3
            pword = tuple(module.p[(i+sum(slots)) % (R-1)][i % 3] for i in range(degree))
            monomial = multiply(uword, pword)
            source = {(slots, monomial): 1}
            cycle = module.differential(source)
            assert not module.differential(cycle)
            assert module.differential(module.transport(source), physical=True) == module.transport(cycle)
            other = module.lift(cycle)
            assert module.differential(other) == cycle
            assert module.differential(module.transport(other), physical=True) == module.transport(cycle)
            for (labels, term) in other:
                assert len(labels) == s+1 and len(term) == len(monomial)
                assert sorted([v//3 for v in term if v < 3*k] + list(labels)) == list(range(k))
            cases += 1
            total += len(other)
    return cases, total


if __name__ == "__main__":
    for R in range(4, 9):
        results = [test(R, m) for m in range(1, 5)]
        print("scalar slots", R-4, "cycles", sum(n for n, _ in results),
              "lifted monomials", sum(n for _, n in results))
