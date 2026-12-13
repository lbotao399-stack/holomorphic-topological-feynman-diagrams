"""Alternating Ward path colors, actual generator products and growth of rank."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
import json
import sympy as sy
from degree import alternated, polynomial, basis, N, m


A = sy.Symbol("A")


def paths(order):
    """Canonical path triples with two open flags and one slot per vertex."""
    v = len(order)
    b = list(range(v,2*v-1))
    triples = [('X',0,b[0])]
    triples += [(b[i-1],i,b[i]) for i in range(1,v-1)]
    triples += [('Y',v-1,b[-1])]
    return triples


def color(order):
    pol = polynomial(alternated(tuple(order),paths(order)))
    # Eliminate the symmetric degree m via A=m^2+(m-1)N.
    c = sy.rem(pol,m*m+(m-1)*N-A,m)
    assert not c.has(m)
    k = (len(order)-1)//2
    assert sy.expand(c.subs(A,m*m+(m-1)*N)-pol)==0
    assert sy.expand(c.subs(N,0)-(A**k if len(order)%2 else 0))==0
    assert all(p+2*j<len(order) for (p,j),v in sy.Poly(c,N,A).terms())
    assert sy.expand(c.subs(A,1)-(-1)**(len(order)-1)*c.subs({A:1,N:-N}))==0
    return c


def row_step(data):
    """One more bracket on adjoint rows via the dual-generator monomial action.

    Entries are indexed by the two matrix indices and an input monomial.
    Output is evaluated on the pure first-letter word throughout.
    """
    new = defaultdict(int)
    for (i,j,index),v in data.items():
        for k in range(len(index)):
            # Right multiplication of the functional by x_k d_j.
            if index[k]:
                source = list(index)
                source[k] -= 1
                source[j] += 1
                new[i,k,tuple(source)] += v*source[j]
            # Right multiplication of the functional by x_i d_k.
            if index[i]:
                source = list(index)
                source[i] -= 1
                source[k] += 1
                new[k,j,tuple(source)] -= v*source[k]
    return {x:y for x,y in new.items() if y}


def recurrence(n,p,count):
    word = (p,)+(0,)*(n-1)
    observations = []
    checks = 0
    z = sy.Symbol("z")
    characteristic = sy.Poly((z-p)*(z+1)*(z+n)*(z+n+p),z)
    coeff = list(reversed(characteristic.all_coeffs()))
    for i,j in [(0,1),(1,0)]:
        data = {(i,j,word):1}
        entries = []
        # Apply the annihilating polynomial and test every resulting component.
        states = []
        for t in range(count+1):
            entries.append(data.get((i,j,word),0))
            states.append(data)
            if t>=4:
                total = defaultdict(int)
                for row,c in zip(states,coeff):
                    for k,v in row.items():
                        total[k] += v*int(c)
                assert not any(total.values())
                states.pop(0)
                checks += 1
            data = row_step(data)
        observations.append(entries)
    return checks,[Q(y-x,2*p) for x,y in zip(*observations)]


def coordinates(rows,k):
    """Linear independence in all weighted monomials."""
    columns = sorted({t for row in rows for t in sy.Poly(row,N,A).monoms()})
    return sy.Matrix([[sy.Poly(row,N,A).coeff_monomial(t) for t in columns] for row in rows])


def replay():
    observed = {}
    for v in range(2,8):
        natural = tuple(range(v))
        swap = (1,0)+natural[2:]
        orders = [natural,swap] if v>2 else [natural]
        observed[v] = {''.join(map(str,o)):color(o) for o in orders}
        if v>2:
            a,b = observed[v].values()
            assert sy.expand(a-b+N*next(iter(observed[v-1].values())))==0
    assert coordinates(list(observed[3].values()),1).rank()==2
    small = {}
    for v in (5,7):
        values = [sy.expand(c.subs(A,0)) for c in observed[v].values()]
        rows = [[x.coeff(N,i) for i in (1,2)] for x in values]
        assert sy.Matrix(rows).det()==-1
        small[v] = [[str(x) for x in row] for row in rows]
    checks = 0
    for n,p in product(range(2,6),range(1,6)):
        count,values = recurrence(n,p,31)
        checks += count
        assert values[1]==1
        for v in range(2,8):
            natural = next(iter(observed[v].values()))
            assert natural.subs({N:n,A:p*p+(p-1)*n})==values[v]
    ranks = {}
    for k in range(2,9):
        last = [A**(k-1)]+basis(k-1,N,A)
        products = [x*y for x in last for y in (A,N*N)]
        if k in (2,3):
            extra = list(observed[2*k+1].values())
        else:
            # Use the proven classes of the two final generators modulo
            # the product space. Only the two residual coordinates matter.
            extra = [N**2,N*(A-1)]
        dim = coordinates(products,k).rank()
        full = coordinates(products+extra,k).rank()
        assert dim==k*k-1 and full==k*k+1
        ranks[k] = [dim,full]
    return dict(color_by_word={v:{w:str(c) for w,c in y.items()} for v,y in observed.items()},
                linear_quadratic_at_A_zero=small,
                noncommutative_operator_tests=checks,product_then_full_rank=ranks)


if __name__=='__main__':
    print(json.dumps(replay(),indent=2))
