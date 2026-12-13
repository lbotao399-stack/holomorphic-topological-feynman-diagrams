"""Independent original-edge and tree-moment replay of the opposite contacts."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import combinations, product
from math import comb, factorial, prod
import json
import sys

import networkx as nx
from flint import fmpq, fmpq_mat

from classification import HERE,K4,cases,chart,require
sys.path.insert(0,str(HERE.parent))
from period import period

TIMES = (2,3,5,7,11,1)
TAILS = (F(4,5),F(2,5),F(3,4),F(1,3))
TRIPLES = ((F(1,3),F(1,5),F(1,4)),(F(2,5),F(1,3),F(3,7)))
# The columns below are the first coordinate and the covector (1,2) on the inputs.
INPUTS = ((1,1),(-1,1),(1,-1),(-1,-1))


def grounded(edges,times):
    """Ground the last vertex and solve both original Dirichlet systems together."""
    last = max(max(e) for e in edges)
    matrix = fmpq_mat(last,last)
    load = fmpq_mat(last,2)
    conductances = []
    for (a,b),t in zip(edges,times,strict=True):
        g = fmpq(t.denominator,t.numerator)
        conductances.append(g)
        if a!=last:
            matrix[a,a] += g
        if b!=last:
            matrix[b,b] += g
        if last not in (a,b):
            matrix[a,b] -= g
            matrix[b,a] -= g
    for v,p in enumerate(INPUTS[:-1],last-3):
        for j,c in enumerate(p):
            load[v,j] = c
    potential = matrix.solve(load)
    def at(v,j):
        return potential[v,j] if v!=last else 0
    return [[F(str((at(a,j)-at(b,j))*g)) for j in range(2)]
            for (a,b),g in zip(edges,conductances)]


@cache
def cut_data(two):
    """Flow on the two marked edges for unit offsets at either of them, on all 16 trees."""
    edges = list(K4)
    flip = 3 if two else 2
    edges[flip] = edges[flip][::-1]
    result = {}
    for chosen in combinations(range(6),3):
        g = nx.Graph()
        g.add_nodes_from(range(4))
        g.add_edges_from(edges[i] for i in chosen)
        if not nx.is_tree(g):
            continue
        def lift(e,j):
            value = -int(e==j)
            if e in chosen:
                g.remove_edge(*edges[e])
                side = nx.node_connected_component(g,edges[e][0])
                g.add_edge(*edges[e])
                value += int(edges[j][0] in side)-int(edges[j][1] in side)
            return value
        result[tuple(int(i not in chosen) for i in range(6))] = tuple(
            lift(e,j) for e in (2,3) for j in (2,3))
    require(len(result)==16,'All tetrahedral trees')
    return result


def point_checks(case,stats,digest):
    index,k,n,first,second = case
    h = (k+n-1)//2
    triples = tuple(TRIPLES[j%2] for j in range(k+n))
    X = prod(x for x,s,u in triples[:k])
    Y = prod(x for x,s,u in triples[k:])
    z,r = X*(TAILS[0]-TAILS[1]),Y*(TAILS[2]-TAILS[3])
    options = list(product((0,1),range(1+first),range(1+second)))
    signed_sum = Counter()
    witness = F()
    for flip,a,b in options:
        t = tuple(TIMES[j] for j in ((1,0,2,3,5,4) if flip else range(6)))
        normalized = tuple(F(x,t[-1]) for x in t)
        tails = tuple(TAILS[j] for j in (a,1-a,2+b,3-b))
        ed,tt,slots,_,_ = chart(*case,normalized,triples,tails)
        flow = grounded(ed,tt)
        stats['grounded_solves'] += 1
        U = 0
        expected = [F(),F()]
        for complement,coeffs in cut_data(index==55).items():
            weight = prod(x for x,c in zip(t,complement) if c)
            U += weight
            for j in (0,1):
                expected[j] += weight*((-1)**a*z*coeffs[2*j]+(-1)**b*r*coeffs[2*j+1])
        y2,y3 = flow[2][0],flow[slots[-3]][0]
        require([y2*U,y3*U]==expected,'Terminal cut lifts against original edges')
        stats['terminal_currents'] += 2
        digest.update((str((case,flip,a,b,y2,y3))+'\n').encode())
        if not h%2:
            sign = (-1)**(flip+a+b)
            if first and second:
                for e,p in enumerate(flow):
                    for j in range(2):
                        signed_sum[e,j] += sign*p[j]
                witness += sign*y2*flow[slots[k-1]][1]
            else:
                witness += sign*(y3 if first else y2)
    if not h%2:
        require(not any(signed_sum.values()),'All first insertions cancel with two splits')
        stats['double_split_first_cancellations'] += len(signed_sum)
        delta = TIMES[0]*TIMES[5]-TIMES[1]*TIMES[4]
        factor = TIMES[2]*z if first and not second else TIMES[3]*r
        if first and second:
            factor *= -(TAILS[0]-TAILS[1])/2
        require(witness and witness*U==len(options)*delta*factor,'Signed original current witness')
        stats['surviving_words'] += 1


def gamma2(j):
    """Gamma(j/2) with the half-integral sqrt(pi) stripped."""
    require(j>0,'Positive simplex parameter')
    return (F(factorial(j-1),4**(j//2)*factorial(j//2)) if j%2 else F(factorial(j//2-1)))


def beta2(a,b):
    return gamma2(a)*gamma2(b)/gamma2(a+b)


@cache
def local(k,n,split,increment,extra):
    """One arm's angular integral, by direct expansion in its two original tails."""
    difference = (k+n+1)//2+increment
    tail = F()
    for j in range(difference+1):
        m = difference-j+extra
        denominator = (j+1)*((m+1) if split else (m+j+2))
        tail += F((-1)**j*comb(difference,j),denominator)
    for i in range(k):
        tail *= beta2(n+3+i+2*increment,4)
        tail *= -beta2(3,3) if split and i==k-1 else beta2(5,k-i)
    return tail


@cache
def scalar(k,n,complement):
    """Integrate the full signed scalar polynomial times the indicated tree complement."""
    degree = (k+n+1)//2
    q = F(2*degree+7,2)+int(any(complement))
    values = [F(),F()]
    for j in range(degree+1):
        u,v = degree-j+1,j+1
        powers = (u,v,F(n+7,2),F(k+7,2),v,u)
        pair = period(tuple(a+b for a,b in zip(powers,complement)),q)
        for t in (0,1):
            values[t] += (-1)**j*comb(degree,j)*pair[t]
    return tuple(values)


def integrate(case,marked):
    _,k,n,a,b = case
    loops = k+n+3
    # Use the canonical orientation. The second-arm reversal cancels its extra minus.
    factor = F(factorial(loops),2**loops*factorial(loops//2))
    if not marked:
        pair = scalar(k,n,(0,)*6)
        angular = local(k,n,a,0,0)*local(n,k,b,0,0)
        return [str(x*factor*angular) for x in pair]
    result = [F(),F()]
    slot = int(a and not b)
    for complement,weights in cut_data(bool(n)).items():
        pair = scalar(k,n,complement)
        for offset in (0,1):
            value = factor*weights[2*slot+offset]
            # On the double split the term -m of the first-path current is the only
            # surviving summand. Its other pieces are symmetric in the first tails.
            value *= local(k,n,a,int(offset==0),int(a and b))
            value *= local(n,k,b,int(offset==1),0)
            if a and b:
                value = -value
            for j in (0,1):
                result[j] += value*pair[j]
    return list(map(str,result))


def verify():
    data = json.loads((HERE/'opposite.json').read_text())
    stats = Counter()
    digest = sha256()
    require([tuple(row['case']) for row in data]==[arg for loops in range(4,23,2)
            for arg in cases(loops) if arg[0] in (6,55)],'Opposite census')
    for row in data:
        case = tuple(row['case'])
        stats['graphs'] += 1
        require(row['loops']==case[1]+case[2]+3,'Loop count')
        expected = {'bare'}
        if row['loops']%4==0:
            a,b = case[-2:]
            expected.add('terminal_longitudinal_times_Y2x' if a and b else 'Y3x' if a else 'Y2x')
        require(set(row['values'])==expected,'Marked assignment')
        point_checks(case,stats,digest)
        for name,pair in row['values'].items():
            marked = name!='bare'
            require(integrate(case,marked)==pair,('Tree replay',case,name))
            stats['integrated_marked' if marked else 'integrated_bare'] += 1
    return dict(counts=dict(stats),terminal_current_sha256=digest.hexdigest())


if __name__=='__main__':
    from argparse import ArgumentParser
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    options = parser.parse_args()
    path = HERE/'opposite_checks.json'
    result = verify()
    text = json.dumps(result,indent=2)+'\n'
    if options.write:
        path.write_text(text)
    else:
        require(text==path.read_text(),'Opposite replay receipt')
    print(text,end='')
