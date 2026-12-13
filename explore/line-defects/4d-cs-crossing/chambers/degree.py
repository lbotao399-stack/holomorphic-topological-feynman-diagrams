"""Check the rank and power dependence of the Wilson connection.

Rebuild symmetric powers by splitting Wilson words among occupied positions.
Independently check signed tensor contractions at a few honest ranks, the
full fourth-order color space, the interpolation nodes and leading powers.
"""
from collections import Counter
from functools import cache
from math import comb, factorial
from fractions import Fraction as Q
from itertools import product
import json

import sympy as sy
import links

N,m = sy.symbols('N m')


@cache
def partitions(n):
    """Set partitions in order of first use, preserving each letter order."""
    if n==1:
        return [((0,),)]
    result = []
    for words in partitions(n-1):
        result.append(words+((n-1,),))
        for i,w in enumerate(words):
            result.append(words[:i]+(w+(n-1,),)+words[i+1:])
    return result


def alternated(line,triples):
    """Half the difference of a color at (E12,E21) and (E21,E12).

    Output uses the basis (m-1)(m-2)...(m-d+1) N^f, d occupied positions,
    f remaining free circles, after dividing the matrix entry by m.
    """
    l = len(line)
    flags = list(line)+[a for triple in triples for a in triple]
    length = len(flags)
    X,Y = (flags.index(t) for t in ('X','Y'))
    edges = {}
    for i,t in enumerate(flags):
        edges.setdefault('pair' if t in ('X','Y') else t,[]).append(i)
    opposite = [0]*length
    for i,j in edges.values():
        opposite[i],opposite[j] = j,i

    counts = Counter()
    for bits in range(2**len(triples)):
        sign = (-1)**bits.bit_count()
        # The row label at a flag equals the column at its cyclic predecessor,
        # i.e. the row label at the opposite end of the predecessor.
        step = opposite.copy()
        for i in range(len(triples)):
            j = l+3*i
            shift = 2-(bits>>i & 1)
            step[j:j+3] = opposite[j+shift:j+3]+opposite[j:j+shift]
        for words in partitions(l):
            fixed = 0
            for word in words:
                for i,j in zip(word,word[1:]+(word[0],)):
                    step[j] = opposite[i]
                fixed |= 1<<word[0]
            choices = 3  # bit one for X at 1 and Y at 2, bit two for the reverse
            seen = free = 0
            for i in range(length):
                if seen>>i & 1:
                    continue
                circle = 0
                j = i
                while True:
                    circle |= 1<<j
                    j = step[j]
                    if i==j:
                        break
                if circle>>X & 1 and circle>>Y & 1:
                    choices = 0
                    break
                if circle & fixed:
                    if circle>>X & 1:
                        choices &= 1
                    if circle>>Y & 1:
                        choices &= 2
                    if not choices:
                        break
                elif not (circle>>X & 1 or circle>>Y & 1):
                    free += 1
                seen |= circle
            if choices in (1,2):
                counts[len(words),free] += sign*(3-2*choices)
    return tuple(sorted((d,f,v) for (d,f),v in counts.items() if v))


@cache
def polynomial(counts):
    return sy.expand(sum(sy.Rational(v,2)*sy.prod(m-i for i in range(1,d))*N**f
                         for d,f,v in counts))


def direct(line,triples,power,eps):
    """Alternate the two original tensor tests in the chamber program."""
    other = tuple(tuple({'X':'Y','Y':'X'}.get(t,t) for t in row) for row in triples)
    one = links.color(line,triples,power,eps)
    two = links.color(line,other,power,eps)
    return sum(sy.Rational(one.get(j,0)-two.get(j,0))*N**j/2 for j in set(one)|set(two))


def basis(k,n,u):
    # Basis after the known top coefficient has been subtracted.
    return ([n**(2*r)*u**j for r in range(1,k+1) for j in range(k+1-r)]
            +[n**(2*r+1)*(u-1)*u**j for r in range(k-1) for j in range(k-r-1)])


def nodes(k):
    for r in range(1,k+1):
        for eps in [1,-1]:
            for power in range(1 if eps==1 else 2,r+1):
                n = 2*r
                yield n,power,eps


def matrix(k):
    return sy.Matrix([basis(k,eps*n,p*p+eps*(p-1)*n) for n,p,eps in nodes(k)])


def census(h):
    k = h//2
    A = m*m+N*(m-1)
    rank = matrix(k)
    inv = rank.inv()
    @cache
    def coordinates(counts):
        pol = polynomial(counts)
        top = pol.coeff(m,h)
        rem = sy.expand(pol-top*A**k)
        vals = sy.Matrix([rem.subs({N:eps*n,m:p}) for n,p,eps in nodes(k)])
        row = tuple(inv*vals)
        assert not sy.expand(rem-sum(a*b for a,b in zip(row,basis(k,N,A))))
        return (top,)+row

    groups = Counter()
    first,kept = [],[]
    allrows = []
    direct_checks = 0
    for index,(line,triples,aut) in enumerate(links.representatives(h)):
        counts = alternated(line,triples)
        row = coordinates(counts)
        groups[row] += 1
        allrows.append(row)
        assert polynomial(counts).subs(m,1)==sy.expand(direct(line,triples,1,1))
        direct_checks += 1
        if len(line)==2 or links.Link(line,triples).zero:
            continue
        kept.append(row)
        if len(first)<k*k+1 and sy.Matrix([r for _,r in first]+[row]).rank()>len(first):
            first.append((index,row))
            for p,eps in product([2,3],[1,-1]):
                assert sy.expand(polynomial(counts).subs({N:eps*N,m:p})
                                 -direct(line,triples,p,eps))==0
                direct_checks += 1
    dim = sy.Matrix(allrows).rank()
    assert dim==len(first)==sy.Matrix(kept).rank()
    assert dim==k*k+1
    if h==4:
        assert len(allrows)==681
    return dict(graphs=len(allrows),kept_after_two_slot_and_radial_tests=len(kept),
                signed_power_comparisons=direct_checks,distinct_colors=len(groups),
                rank=dim,first_independent=[[i,list(map(str,r))] for i,r in first])


def leading(n):
    # Midpoint shifts strongly triangular in each degree. Compute the
    # Faulhaber leading term by differences at the integer powers m=0..j+1.
    for j in range(n+1):
        lead = sum((-1)**(j+1-r)*comb(j+1,r)*sum((2*i-r-1)**j for i in range(1,r+1))
                   for r in range(j+2))
        lead = Q(lead,factorial(j+1)*2**j)
        assert lead==(Q(1,(j+1)*2**j) if j%2==0 else 0)
    return dict(through_shift_power=n,values=[str(Q(1,2**j*factorial(j+1)))
                                                for j in range(0,13,2)])


def replay():
    nodes_table = []
    for k in range(1,7):
        a = matrix(k)
        assert a.shape==(k*k,k*k)
        d = a.det(method='domain-ge')
        assert d
        nodes_table.append([2*k,k*k,str(d)])
    return dict(leading=leading(60),nodes_order_size_determinant=nodes_table,
                fourth_order_node_rank_power_sign=list(nodes(2)),
                fourth_order_inverse=[[str(x) for x in row] for row in matrix(2).inv().tolist()],
                color_coordinates='top A^k, followed by basis(k,N,A) in program order',
                second=census(2),fourth=census(4))


if __name__=='__main__':
    print(json.dumps(replay(),indent=2))
