"""Certified rational series on all mixed six-vertex scalar inputs."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import combinations
from math import comb,lcm
import json

from two import HERE,BASES,automorphisms,faces_by_size,geometry,require


@cache
def subset_data(base):
    order = faces_by_size(geometry(base)[0])
    rules = []
    for mask in range(1,511):
        bits = [j for j in range(9) if mask>>j & 1]
        rules.append((bits[0],[mask^(1<<j) for j in bits],order[mask]))
    return rules,[511^(1<<j) for j in range(9)]


@cache
def shared(twice_q):
    den = lcm(*range(1,4*twice_q+1))
    return [0]+[den//n for n in range(1,4*twice_q+1)],den**8


@cache
def bound_integer(base,twice,twice_q):
    """Scaled full sum over the 9! length orders for the largest monomial."""
    rules,final = subset_data(base)
    divided,_ = shared(twice_q)
    weights = [0]
    subtotal = [1]
    for i,previous,loops in rules:
        s = weights[previous[0]]+twice[i]
        weights.append(s)
        margin = s-loops*twice_q
        if margin<=0:
            raise ArithmeticError('Divergent edge face')
        subtotal.append(sum(map(subtotal.__getitem__,previous))*divided[margin])
    return sum(map(subtotal.__getitem__,final))


@cache
def tree_terms(base):
    ranks = faces_by_size(geometry(base)[0])
    ans = []
    for ids in combinations(range(9),4):
        if not ranks[511-sum(1<<i for i in ids)]:
            ans.append(tuple(2*int(j in ids) for j in range(9)))
    require(len(ans)==(81 if base==59 else 75),'Spanning-tree count')
    return tuple(ans)


def moments(base,twice,degree):
    """Integrate 1,P,...,P^degree against the measure with U replaced by M."""
    require(len(twice)==9 and sum(twice)==52 and degree>=0,'Input')
    result = []
    terms = Counter({tuple(twice):1})
    for n in range(degree+1):
        pole = 13+2*n
        _,den = shared(pole)
        value = sum(c*bound_integer(base,key,pole) for key,c in terms.items())
        result.append(Q(2**8*value,den))
        if n==degree:
            break
        new = Counter()
        for term,c in terms.items():
            for tree in tree_terms(base):
                power = tuple(map(int.__add__,term,tree))
                key = min(tuple(power[j] for j in perm) for perm in automorphisms(base))
                new[key] += c
        require(sum(new.values())==len(tree_terms(base))**(n+1),'Tree multinomial')
        terms = new
    return result


def polynomials(degree):
    """Generate the coefficients including (4/5)^n, as polynomials in P."""
    prev,row = [],[Q(1)]
    for n in range(degree+1):
        yield row
        new = [Q(0)]*(n+2)
        for j,a in enumerate(row):
            v = a*Q(2*n+13,50*(n+1))
            new[j] += 41*v
            new[j+1] -= v
        for j,a in enumerate(prev):
            new[j] -= a*Q(16*(n+12),25*(n+1))
        prev,row = row,new


def tail(first_omitted):
    return (Q(4,5)**first_omitted*
            sum(comb(first_omitted+12,12-i)*4**i for i in range(13))/5**12)


def interval(values):
    total = sum(sum(a*x for a,x in zip(row,values)) for row in polynomials(len(values)-1))/5**13
    error = values[0]*tail(len(values))
    return max(values[0]/9**13,total-error),min(values[0],total+error)


def verify():
    data = json.loads((HERE/'two.json').read_text())
    out = {}
    for base in BASES:
        archive = data[str(base)]['rows']
        examples = []
        digest = sha256()
        for i,row in enumerate(archive):
            terms = moments(base,tuple(row[0]),1)
            h,p = terms
            require(h<p<len(tree_terms(base))*h,'Strict tropical comparisons')
            digest.update((str(row[0])+' '+str(h)+' '+str(p)+'\n').encode())
            if i==0:
                examples = list(map(str,terms))
        out[str(base)] = dict(powers=len(archive),first=examples,sha256=digest.hexdigest())
        print(base,len(archive),bound_integer.cache_info(),flush=True)
        bound_integer.cache_clear()
    require(tail(0)==1 and tail(512)<Q(1,2**113),'Convergence rate')
    for n,row in enumerate(polynomials(36)):
        for value,sgn in ((1,1),(81,-1)):
            require(sum(a*value**j for j,a in enumerate(row))==
                    comb(n+12,12)*Q(4*sgn,5)**n,'Endpoint recurrence')
        require(tail(n)-tail(n+1)==comb(n+12,12)*Q(4,5)**n/5**13,'Tail recurrence')
    return out


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    path = HERE/'two_series.json'
    text = json.dumps(verify(),indent=2)+'\n'
    if args.write:
        path.write_text(text)
    else:
        require(text==path.read_text(),'Moments archive')
