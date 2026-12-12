"""Exact one-flavour relative complex after rank-one polarization.

The commuting variables are X11,X12,X21,X22,b1,b2,c1,c2,m.
The exterior variables, in this order, are beta1,beta2,alpha1,alpha2.
All arithmetic is rational.  This module does not change a scoring file.
"""
from collections import defaultdict
from itertools import product
from flint import fmpq, fmpq_mat

DIM = 2


def set_dimension(q):
    global DIM
    DIM = q


def clean(p):
    return {k: v for k, v in p.items() if v}


def add(*polys):
    out = defaultdict(fmpq)
    for p in polys:
        for k, v in p.items():
            out[k] += v
    return clean(out)


def scale(p, a):
    return clean({k: a * v for k, v in p.items()})


def even_d(p, j):
    out = {}
    for (a, mask), v in p.items():
        if a[j]:
            aa = list(a)
            aa[j] -= 1
            out[(tuple(aa), mask)] = v * a[j]
    return out


def even_m(p, j):
    out = {}
    for (a, mask), v in p.items():
        aa = list(a)
        aa[j] += 1
        out[(tuple(aa), mask)] = v
    return out


def odd_d(p, j):
    out = {}
    for (a, mask), v in p.items():
        if mask >> j & 1:
            out[(a, mask ^ (1 << j))] = (-v if (mask & ((1 << j) - 1)).bit_count() & 1 else v)
    return out


def odd_m(p, j):
    out = {}
    for (a, mask), v in p.items():
        if not mask >> j & 1:
            out[(a, mask | (1 << j))] = (-v if (mask & ((1 << j) - 1)).bit_count() & 1 else v)
    return out


def delta(p):
    terms = []
    for i in range(DIM):
        for j in range(DIM):
            terms.append(even_m(odd_d(even_d(p, DIM*DIM + i), DIM + j), DIM * i + j))
            terms.append(even_m(odd_d(even_d(p, DIM*DIM + DIM + j), i), DIM * i + j))
        terms.append(odd_m(even_d(even_d(p, DIM*DIM + i), DIM*DIM + 2*DIM), i))
        terms.append(scale(odd_m(even_d(even_d(p, DIM*DIM + DIM + i), DIM*DIM + 2*DIM), DIM + i), -1))
    return add(*terms)


def relative(p):
    return add(*(even_m(odd_d(p, i), DIM*DIM + i) for i in range(DIM)),
               *(even_m(odd_d(p, DIM + j), DIM*DIM + DIM + j) for j in range(DIM)))


def raising(p, side, root=0):
    if side == 0:
        return add(*(even_m(even_d(p, DIM*(root+1)+j), DIM*root+j) for j in range(DIM)),
                   even_m(even_d(p, DIM*DIM+root+1), DIM*DIM+root),
                   odd_m(odd_d(p, root+1), root))
    return add(*(even_m(even_d(p, DIM*i+root+1), DIM*i+root) for i in range(DIM)),
               even_m(even_d(p, DIM*DIM+DIM+root+1), DIM*DIM+DIM+root),
               odd_m(odd_d(p, DIM+root+1), DIM+root))


def monomials(n, N):
    """Both external highest weights are (n,n); m charge is N."""
    out = defaultdict(list)
    possible_rows = [r for r in product(range(n+1), repeat=DIM) if sum(r)<=n]
    def matrices(rows, columns):
        if len(rows)==DIM:
            yield tuple(v for row in rows for v in row)
            return
        for row in possible_rows:
            new=tuple(a+b for a,b in zip(columns,row))
            if max(new)<=n:
                yield from matrices(rows+[row],new)
    for x in matrices([], (0,)*DIM):
        rows = tuple(sum(x[DIM*i+j] for j in range(DIM)) for i in range(DIM))
        cols = tuple(sum(x[DIM*i+j] for i in range(DIM)) for j in range(DIM))
        for mask in range(1 << (2*DIM)):
            beta = tuple(mask >> i & 1 for i in range(DIM))
            alpha = tuple(mask >> (DIM + j) & 1 for j in range(DIM))
            b = tuple(n - rows[i] - beta[i] for i in range(DIM))
            c = tuple(n - cols[j] - alpha[j] for j in range(DIM))
            if min(b + c) < 0:
                continue
            m = N - sum(alpha) + sum(b)
            assert m == N - sum(beta) + sum(c)
            if m >= 0:
                out[-sum(b + c)].append((x + b + c + (m,), mask))
    return {g: sorted(v) for g, v in out.items()}


def column_matrix(columns):
    if not columns:
        return fmpq_mat(0, 0), []
    keys = sorted(set().union(*(p.keys() for p in columns)))
    rows = {key: i for i, key in enumerate(keys)}
    matrix = fmpq_mat(len(keys), len(columns))
    for j, p in enumerate(columns):
        for key, value in p.items():
            matrix[rows[key], j] = value
    return matrix, keys


def rank(columns):
    matrix, _ = column_matrix(columns)
    return matrix.rank()


def highest_basis(keys):
    columns = []
    for key in keys:
        p = {key: fmpq(1)}
        col = {}
        for side in range(2):
            for root in range(DIM-1):
                col.update({(side, root, k): v for k, v in raising(p, side, root).items()})
        columns.append(col)
    mat, _ = column_matrix(columns)
    if mat.nrows() == 0:
        return [{key: fmpq(1)} for key in keys]
    reduced, rr = mat.rref()
    pivots = []
    for i in range(rr):
        pivots.append(next(j for j in range(len(keys)) if reduced[i, j]))
    free = sorted(set(range(len(keys))) - set(pivots))
    basis = []
    for j in free:
        p = {keys[j]: fmpq(1)}
        for i, pivot in enumerate(pivots):
            if reduced[i, j]:
                p[keys[pivot]] = -reduced[i, j]
        assert all(not raising(p, side, root) for side in range(2) for root in range(DIM-1))
        basis.append(p)
    return basis


def sector(n, N):
    raw = monomials(n, N)
    raw_source = monomials(n, N + 1)
    bases = {g: highest_basis(keys) for g, keys in raw.items()}
    source = {g: highest_basis(keys) for g, keys in raw_source.items()}
    relations = {g - 1: [relative(p) for p in bs] for g, bs in source.items()}
    images = {g + 1: [delta(p) for p in bs] for g, bs in bases.items()}
    for bs in bases.values():
        for p in bs:
            assert not delta(delta(p))
    for bs in source.values():
        for p in bs:
            assert not add(delta(relative(p)), relative(delta(p)))
    rel_rank = {g: rank(ps) for g, ps in relations.items()}
    sum_rank = {g: rank(relations.get(g, []) + images.get(g, []))
                for g in set(relations) | set(images) | set(bases)}
    dimensions = {}
    for g, bs in sorted(bases.items()):
        dim = len(bs) - sum_rank.get(g, 0) - sum_rank.get(g + 1, 0) + rel_rank.get(g + 1, 0)
        assert dim >= 0, (n, N, g, dim)
        if dim:
            dimensions[g] = dim
    return dict(n=n, N=N, external_dimension=DIM, letters=DIM*n, raw_dimensions={g: len(v) for g, v in raw.items()},
                highest_dimensions={g: len(v) for g, v in bases.items()},
                relation_ranks=rel_rank, combined_ranks=sum_rank, cohomology=dimensions), bases, relations


if __name__ == '__main__':
    import argparse, json, time
    parser = argparse.ArgumentParser()
    parser.add_argument('n', type=int)
    parser.add_argument('N', type=int)
    parser.add_argument('--dimension', type=int, default=2)
    args = parser.parse_args()
    started = time.monotonic()
    set_dimension(args.dimension)
    result, _, _ = sector(args.n, args.N)
    print(json.dumps(result, sort_keys=True))
    print('seconds', time.monotonic() - started, flush=True)
