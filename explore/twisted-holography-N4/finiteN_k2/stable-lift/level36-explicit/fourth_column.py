"""Exact fourth-column maps at rank two and three auxiliary flavours.

Use only integer and rational operations, including all basis changes.
Each matrix acts on labelled diagram coefficients in a specified row and
column representation, without specializing to a physical source.
"""
import json
import sympy as s
from functools import cache
from itertools import combinations
from math import prod

N = 8
LABELS = tuple(range(8))


def pairings(labels):
    if not labels:
        yield ()
        return
    for j in range(1, len(labels), 2):
        for left in pairings(labels[1:j]):
            for right in pairings(labels[j+1:]):
                yield ((labels[0], labels[j]),) + left + right


PAIRS = list(pairings(LABELS))


def tensors(order):
    rows = []
    for ones in combinations(range(8), 4):
        a = [int(t in ones) for t in order]
        rows.append([prod(a[j]-a[i] for i, j in pairs) for pairs in PAIRS])
    return s.Matrix(rows)


V = tensors(LABELS)
TEST = list(V.T.rref()[1])
INVERSE = V[TEST, :].inv()
assert len(PAIRS) == len(TEST) == 14


@cache
def rectangle(i, j):
    order = list(range(8))
    order[i], order[j] = order[j], order[i]
    W = -tensors(order)
    M = INVERSE * W[TEST, :]
    assert V * M == W and M*M == s.eye(14)
    return M


@cache
def hook(degree, i, j):
    # Exterior powers of the sum-zero representation, basis e_i-e_5.
    a = list(range(6))
    a[i], a[j] = a[j], a[i]
    M = s.Matrix(5, 5, lambda u, v: int(a[v] == u) - int(a[5] == u))
    subsets = list(combinations(range(5), degree))
    return s.Matrix([[M[list(rows), list(cols)].det() for cols in subsets]
                     for rows in subsets])


def setup(n, flavours, left=None, right=None):
    global N, LABELS, R, C, E, swap, other, K
    K = flavours
    N = n
    LABELS = tuple(range(n))
    if n == 8:
        swap = other = rectangle
    else:
        swap = lambda i, j: hook(left, i, j)
        other = lambda i, j: hook(right, i, j)
    R, C = swap(0, 1).rows, other(0, 1).rows
    E = s.eye(R)
    perm.cache_clear()
    basis.cache_clear()
    differential.cache_clear()


@cache
def perm(p, right=False):
    order = list(LABELS)
    result = s.eye(C) if right else E
    for i, value in enumerate(p):
        j = order.index(value)
        if i != j:
            result = result * (other(i, j) if right else swap(i, j))
            order[i], order[j] = order[j], order[i]
    return result


def tags(h, y):
    return 'h'*h + 'y'*y + 'x'*(N-h-y)


@cache
def basis(h, y):
    """Signed simultaneous stabilizer equations in row-major entry order."""
    marks = tags(h, y)
    equations = {}
    row = 0
    for r in range(N-1):
        if marks[r] != marks[r+1]:
            continue
        sign = -1 if marks[r] == 'h' else 1

        def entries(mat):
            return [[(j, mat[i, j]) for j in range(mat.cols) if mat[i, j]]
                    for i in range(mat.rows)]

        coeff = entries(swap(r, r+1))
        dual = entries(other(r, r+1))
        for i in range(R):
            for j in range(C):
                for u, v in coeff[i]:
                    equations[row, u*C+j] = v
                for u, v in dual[j]:
                    ix = row, i*C+u
                    equations[ix] = equations.get(ix, 0) - sign*v
                row += 1
    rels = s.SparseMatrix(row, R*C, equations)
    result = [s.Matrix(a).reshape(R, C) for a in rels.nullspace()]
    for a in result:
        for r in range(N-1):
            if marks[r] == marks[r+1]:
                p = swap(r, r+1)
                assert p*a*other(r, r+1).T == (-1 if marks[r]=='h' else 1)*a
    return result


def action(h, y, a, channel):
    """Recover the coefficient at the identity wiring in the target order."""
    out = s.zeros(R, C)
    target = tags(h-1, y + (channel == 'y'))
    for i, t in enumerate(target):
        if t != channel:
            continue
        source = target[:i] + 'h' + target[i+1:]
        order = tuple(j for tag in 'hyx' for j, v in enumerate(source) if v == tag)
        p = perm(order)
        op = (K if channel == 'x' else 2)*E
        for j, v in enumerate(source):
            if channel == 'x' and i != j and v != 'x':
                op -= swap(i, j)
            if channel == 'y' and v == 'y':
                op += swap(i, j)
        out += (-1)**source[:i].count('h') * op * p * a * perm(order, True).T
    return out


def columns(matrices):
    if not matrices:
        return s.zeros(R*C, 0)
    return s.Matrix.hstack(*(a.reshape(R*C, 1) for a in matrices))


@cache
def differential(h, y, channel):
    source = basis(h, y)
    A = columns(basis(h-1, y+(channel == 'y')))
    B = columns([action(h, y, a, channel) for a in source])
    if not A.cols:
        assert B.is_zero_matrix
        return s.zeros(0, B.cols)
    pivots = list(A.T.rref()[1])
    D = A[pivots, :].inv()*B[pivots, :]
    assert A*D == B
    return D


def dx(h, y):
    return differential(h, y, 'x')


def dy(h, y):
    return differential(h, y, 'y')


def pairs(y):
    if y == 3:
        return [[p] for p in combinations(range(4, 7), 2)]
    return [[(4, j), tuple(i for i in range(5, 8) if i != j)] for j in range(5, 8)]


def linear(left, right, flavours):
    setup(6, flavours, left, right)
    cycles = dy(4, 2).nullspace()
    assert cycles
    image = dx(4, 2)*s.Matrix.hstack(*cycles)
    assert (dy(3, 2)*image).is_zero_matrix
    boundary = dy(4, 1)
    rank = boundary.row_join(image).rank() - boundary.rank()
    assert len(cycles) == 1
    assert rank == int(not (K == 3 and left == 2 and right == 5))
    return dict(column_exterior_power=left, row_exterior_power=right,
                column_dimension=R, row_dimension=C, multiplicity=rank,
                image=encode(image), boundary=encode(boundary),
                labelled_dimension=rank*R*C)


def encode(m):
    return [[str(x) for x in row] for row in m.tolist()]


def solve(flavours):
    setup(8, flavours)
    for y in range(5):
        assert (dx(3, y)*dx(4, y)).is_zero_matrix
        assert (dy(3, y+1)*dy(4, y)).is_zero_matrix
        assert (dx(3, y+1)*dy(4, y) + dy(3, y)*dx(4, y)).is_zero_matrix

    for y in (3, 4):
        a, = basis(4, y)
        total = sum((prod(E+swap(i,j) for i,j in matching)*a for matching in pairs(y)), s.zeros(R, C))
        assert total == (3 if y==3 else 6)*a
    z = s.Matrix([1])
    assert (dy(4,4)*z).is_zero_matrix
    w = dy(4,3).gauss_jordan_solve(-dx(4,4)*z)[0]
    v = dy(4,2).gauss_jordan_solve(-dx(4,3)*w)[0]
    c = dx(4,2)*v
    boundary = dy(4,1)

    if K == 3:
        assert [w[0], v[0], v[1]] == [s.Rational(-5, 2), s.Rational(25, 4), 10]
        assert c == s.Matrix([-40, -80, -90])
    else:
        assert [w[0], v[0], v[1]] == [-3, 9, 15]
        assert c == s.Matrix([-75, -150, -180])
    assert boundary == s.Matrix([-1, -2, 0])
    assert (dy(3, 2)*c).is_zero_matrix
    assert boundary.row_join(c).rank() == 2 and dy(3, 2).rank() == 1
    assert dy(4, 3).rank() == 1 == dy(4, 3).cols
    assert dy(4, 2).rank() == 2 == dy(4, 2).cols
    assert dy(4, 4).cols == 1 and dy(4, 4).rank() == 0

    return dict(representation_dimension=R, pairing_basis=PAIRS,
                dx=[encode(dx(4, y)) for y in range(5)],
                dy=[encode(dy(4, y)) for y in range(5)],
                target_dy=encode(dy(3, 2)), four_inverse=encode(z),
                three_inverse=encode(w), two_inverse=encode(v),
                cubic_image=encode(c), incoming=encode(boundary),
                quotient_coefficient=str(c[2]))



def earlier_maps():
    # Check the four-flavour version of both preceding induced linear maps.
    from linear_strand import insert, linear_map, module, raising, rank
    from polarized import delta, minor_primitive, alternating
    from second_builder import alternating_four
    from second_obstruction import minor_product
    from polarized import add, cycles, extend

    assert delta(minor_primitive(4, 2), 4, 2) == alternating('xxx')
    ranks = []
    for n, expected in ((4, 6), (5, 28)):
        incoming = {}
        for row in raising(n-1, n-2):
            insert(row, incoming)
        reps, _ = module(n)
        r = rank([linear_map(rep, incoming, 4) for rep in reps])
        assert r == expected
        ranks.append(r)
    # The signed sum of the induced four-path maps still gives minor relations.
    relations = []
    for dual in range(2):
        for i in range(1, 4):
            row = {}
            for (perm, marks), c in delta(alternating_four((0, i), dual), 4, 2).items():
                assert marks.count('x') == 1
                a = marks.index('x')
                b = perm[a]
                closed = ((a,),) if a == b else ()
                opened = [(v,) for v in range(4) if v not in (a, b)]
                if a != b:
                    opened.append((a, b))
                sign = (-1)**(3-len(cycles(perm))+len(closed))
                add(row, (closed, tuple(sorted(opened))), c * sign)
            residual = {}
            for key, c in row.items():
                extend(residual, minor_product(*key), c)
            assert not residual
            relations.append(row)
    assert rank(relations) == 6
    return ranks


if __name__ == '__main__':
    report = {'four_flavour_previous_ranks': earlier_maps()}
    for k in (3, 4):
        cubic = solve(k)
        rows = [linear(a, b, k) for a, b in [(2, 5), (5, 2), (3, 4), (4, 3)]]
        assert sum(v['labelled_dimension'] for v in rows) == (110 if k == 3 else 120)
        report[str(k)] = dict(cubic=cubic, linear=rows)
    print(json.dumps(report, indent=2))
