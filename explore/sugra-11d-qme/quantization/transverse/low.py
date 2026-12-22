"""Binary low-slot identities in the eight-plus-four projection."""
from itertools import combinations, combinations_with_replacement
from flint import nmod_mat


def columns():
    # Three cubic Hamiltonian slots, one marked quadratic, four ordinary quadratics.
    for b in combinations(range(4), 3):
        for y in range(3):
            for a in combinations_with_replacement(range(3), 4):
                weight = sum(3-2*i for i in b) + 2-2*y + sum(2-2*i for i in a)
                if weight == 1:
                    yield b, y, a


def check():
    basis = list(columns())
    rows = {}

    def add(key, column, value):
        rows.setdefault(key, [0]*len(basis))[column] += value

    for i, (b, y, a) in enumerate(basis):
        for shift in (0, 1):
            for marked in (False, True):
                for j, t in enumerate((y,) if marked else a):
                    x = t+shift
                    if x in b:
                        continue
                    target = tuple(sorted((*b, x)))
                    rest = (0, a) if marked else (y, a[:j]+a[j+1:])
                    add((shift, marked, target, rest), i, (-1)**sum(u < x for u in b))
        if y:
            add(('raising', b, y-1, a), i, y)
        for j, t in enumerate(b):
            if t and t-1 not in b:
                add(('raising', b[:j]+(t-1,)+b[j+1:], y, a), i, t)
        for j, t in enumerate(a):
            if t:
                raised = tuple(sorted(a[:j]+(t-1,)+a[j+1:]))
                add(('raising', b, y, raised), i, t)
    ranks = []
    for used in ((), (False,), (True,), (False, True)):
        matrix = [v for key, v in rows.items() if key[0] == 'raising' or key[1] in used]
        ranks.append(nmod_mat(matrix, 127).rank())
    assert len(basis) == 26 and ranks == [23, 25, 24, 26]
    print('weight one columns', len(basis), 'ranks mod 127', *ranks)


def area(x, y):
    return x[0]*y[1]-x[1]*y[0]


def cubic(xs):
    # Vandermonde on binary cubics in increasing second exponent.
    out = 1
    for x, y in combinations(xs, 2):
        out *= area(x, y)
    return out


def matching(xs):
    return sum(area(xs[0], xs[i])**2 * area(*(xs[1:i]+xs[i+1:]))**2
               for i in range(1, 4))


if __name__ == '__main__':
    check()
    low = [(1, 0), (0, 2), (1, 1), (1, 0), (0, 1), (1, 0), (0, 1), (-4, -5)]
    assert not any(map(sum, zip(*low)))
    ordinary = low[3:]
    values = [cubic(low[:3]+[x])*matching(ordinary[:i]+ordinary[i+1:])
              for i, x in enumerate(ordinary)]
    diagonal = [v-sum(values) for v in values]
    assert sum(diagonal) == -4*sum(values) != 0
    print('ordinary replacements', *values)
    print('same-position replacements', *diagonal, 'sum', sum(diagonal))
