"""Integer checks on all tensor entries of both return equations for higher powers.

The calculation uses t = 2u/hbar, multiplying each fundamental factor by its
linear denominator after removing its scalar. All checks are polynomial.
"""
from collections import defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import prod
import json


def basis(rank, degree, sign):
    if sign == 1:
        return list(combinations_with_replacement(range(rank), degree))
    return list(combinations(range(rank), degree))


@cache
def expansions(key, sign):
    return {w: sign**sum(i > j for i, j in combinations(w, 2))
            for w in permutations(key)}


def expand(a, b, signs):
    return {x+y: u*v for x, u in expansions(a, signs[0]).items()
            for y, v in expansions(b, signs[1]).items()}


def compact(row):
    return {k:v for k,v in row.items() if v}


def change(word, i, j):
    out = list(word)
    out[i], out[j] = word[j], word[i]
    return tuple(out)


def apply_product(initial, order, t):
    state = initial
    # The displayed matrix product acts rightmost first.
    for i,j,a in reversed(order):
        result = defaultdict(int)
        for word, coeff in state.items():
            result[word] += coeff*(t+a)
            result[change(word, i, j)] += 2*coeff
        state = compact(result)
    return state


def matchings(m,n,r):
    for left in combinations(range(m), r):
        for right in permutations(range(m, m+n), r):
            yield tuple(zip(left, right))


def apply_matching_sum(initial, rows):
    out = defaultdict(int)
    for row in rows:
        for word,v in initial.items():
            for i,j in row:
                word = change(word,i,j)
            out[word] += v
    return compact(out)


def reduce_columns(vectors, m, transform):
    # Keys (left output, right output, left input, right input).
    out = {}
    for (a,b), column in vectors.items():
        state = transform(column)
        reduced = {(word[:m],word[m:]):value for word,value in state.items()
                   if (word[:m],word[m:]) in vectors}
        assert state == {key:val*c for row,val in reduced.items()
                         for key,c in vectors[row].items()}
        out.update({(x,y,a,b):v for (x,y),v in reduced.items()})
    return out


def join(left,right,reverse=False):
    by_input = defaultdict(list)
    for a,b,i,j in left:
        val = left[a,b,i,j]
        if reverse:
            by_input[i,b].append((a,j,val))
        else:
            by_input[i,j].append((a,b,val))
    result = defaultdict(int)
    for (x,y,c,d),v in right.items():
        if reverse:
            for a,j,u in by_input[x,d]:
                result[a,y,c,j] += u*v
        else:
            for a,b,u in by_input[x,y]:
                result[a,b,c,d] += u*v
    return compact(result)


def linear(*terms):
    result = defaultdict(int)
    for scalar,matrix in terms:
        for key,v in matrix.items():
            result[key] += scalar*v
    return compact(result)


def verify(rank,m,n,e,f):
    labels = product(basis(rank,m,e), basis(rank,n,f))
    vectors = {(a,b):expand(a,b,(e,f)) for a,b in labels}
    factors = tuple((i, m+j, e*(2*i+1-m)-f*(2*j+1-n))
                    for i in range(m) for j in reversed(range(n)))
    matrices = []
    for r in range(min(m,n)+1):
        rows = list(matchings(m,n,r))
        matrices.append(reduce_columns(vectors,m,lambda x: apply_matching_sum(x,rows)))
    ident,exchange = matrices[:2]
    for r,X in enumerate(matrices[1:], 1):
        if e != f and r >= 2:
            assert not X
            continue
        double_commutator = linear((1,join(exchange,X)), (1,join(X,exchange)),
                                   (-1,join(exchange,X,True)), (-1,join(X,exchange,True)))
        assert double_commutator == linear((-2*r*(rank+e*(r-1)),X),
                                           (2*r*(m-r+1)*(n-r+1),matrices[r-1]))
    if m==1 or n==1 or e!=f:
        d = e*(m-1)+f*(n-1)
        assert join(exchange,exchange) == linear((m*n,ident),(d,exchange))
        assert join(exchange,exchange,True) == linear((rank+d,exchange))

    @cache
    def bare(t):
        return reduce_columns(vectors,m,lambda row:apply_product(row,factors,t))

    for t in range(-m*n,m*n+min(m,n)+1):
        x = bare(t)
        for reverse in (False,True):
            y = bare(-t-2*rank if reverse else -t)
            val = prod((t+a)*(-t-a-2*rank) if reverse else 4-(t+a)**2
                       for _,_,a in factors)
            assert join(x,y,reverse) == linear((val,ident))
        den = prod(t+a for _,_,a in factors)
        factors_r = [t-e*(m-1)-f*(n-1)+2*e*i for i in range(min(m,n))]
        value = linear(*[(den*2**r*prod(factors_r[r:]),M) for r,M in enumerate(matrices)])
        assert linear((prod(factors_r),x)) == value
    bare.cache_clear()
    return dict(rank=rank, degrees=[m,n], signs=[e,f], dimension=len(vectors),
                return_evaluations=2*(2*m*n+min(m,n)+1)*len(vectors)**2,
                matching_counts_checked=len(matrices)-1)


def main():
    tests = [(4,2,2),(3,2,3),(3,3,2),(2,2,2),(3,1,4),(3,3,3)]
    rows = [verify(N,m,n,e,f) for N,m,n in tests for e,f in product((1,-1),repeat=2)
            if (e==1 or m <= N) and (f==1 or n <= N)]
    rows.append(verify(6,3,3,-1,-1))
    return dict(exact_integer_return_entries=sum(c['return_evaluations'] for c in rows),
                cases=rows)


if __name__ == '__main__':
    print(json.dumps(main(),indent=2))
