"""Lift all original-edge currents from tetrahedral trees, with the four source slots retained."""
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import prod
from typing import NamedTuple
import json

from flint import fmpq, fmpq_mpoly_ctx

from original import EXAMPLES, GRAPHS, IDS, chart, net_and_cycles, require

VARIABLES = ('x1','s1','u1','x2','s2','u2','x3','s3','u3','m','n','r','t','p0','p1','p2')
RING = fmpq_mpoly_ctx.get(VARIABLES)
ZERO,ONE = RING.constant(0),RING.constant(1)
G = RING.gens()
SOURCES = (*G[-3:], -sum(G[-3:]))
TAILS = G[9:13]


class Link(NamedTuple):
    total: object
    offset: object
    lift: object


def chain(vertices):
    p = [SOURCES[v-10] for v in vertices[1:-1]]
    tails = [ONE]+[TAILS[v-10] for v in vertices[1:-1]]+[ZERO]
    total = sum(p,ZERO)
    offset = sum((a*b for a,b in zip(tails[1:-1],p)),ZERO)

    def lift(y,edges):
        current,drop = y,ZERO
        for j,(a,b) in enumerate(zip(vertices,vertices[1:])):
            edges[a,b] = current
            drop += (tails[j]-tails[j+1])*current
            if b>=10:
                current = current+SOURCES[b-10]
        require(drop==y+offset and current==y+total,'Series voltage or current')
    return Link(total,offset,lift)


def arm(chains,layers,pos):
    (a,b,c,d),*rest = layers
    x,s,u = G[3*pos:3*pos+3]
    if rest:
        left = chain((b,c))
        right = arm(chains,rest,pos+1)
    else:
        left,right = (chain(path) for path in chains if (path[0],path[-1])==(b,c))
    total = left.total+right.total
    offset = x*(left.offset+right.offset)+s*total

    def lift(y,edges):
        v = y+left.offset+right.offset
        z = u*v-left.offset
        require(z+left.offset==u*v and y-z+right.offset==(1-u)*v,'Parallel voltage')
        require((1-x-s)*y+x*v+s*(y+total)==y+offset,'Lead voltages')
        edges[a,b] = y
        edges[c,d] = y+total
        left.lift(z,edges)
        right.lift(y-z,edges)
    return Link(total,offset,lift)


def tree_values(edges,inputs):
    """Tree flow on the tetrahedron by cutting each included edge in turn."""
    require(not sum(inputs.values()),'Reduced balance')
    for selected in combinations(range(6),3):
        incident = {v for e in selected for v in edges[e]}
        if len(incident)<4:
            continue
        flow = [ZERO]*6
        for j in selected:
            left = {edges[j][0]}
            for _ in range(2):
                for k in selected:
                    if j!=k and left.intersection(edges[k]):
                        left.update(edges[k])
            require(edges[j][1] not in left,'Cycle in a tree')
            flow[j] = sum((inputs[v] for v in left),ZERO)
        yield tuple(int(j not in selected) for j in range(6)),flow


@cache
def currents(index):
    """Map each tree-complement exponent to nineteen polynomials for one general component."""
    if index not in IDS:
        raise ValueError(index)
    chains = GRAPHS[index]['chains']
    vertices = (3,4,5,6) if index<11 else (2,5,6,7)
    terminals = list(combinations(vertices,2))
    rev = 2 if index<11 else 3
    terminals[rev] = terminals[rev][::-1]
    paths = []
    reduced = {v:ZERO for v in vertices}
    for a,b in terminals:
        if (a,b)==(6,3):
            block = arm(chains,((6,2,7,3),(2,8,1,7),(8,0,9,1)),0)
        elif (a,b)==(2,7):
            block = arm(chains,((2,8,1,7),(8,0,9,1)),0)
        elif (a,b)==(6,5) and index>=55:
            block = arm(chains,((6,3,4,5),),2)
        else:
            path, = (p for p in chains if (p[0],p[-1])==(a,b))
            block = chain(path)
        paths.append(block)
        reduced[a] = reduced[a]+block.offset
        reduced[b] = reduced[b]+block.total-block.offset
    original = [(a,b) for p in chains for a,b in zip(p,p[1:])]
    output = {}
    voltage = defaultdict(lambda:ZERO)
    for alpha,flow in tree_values(terminals,reduced):
        data = {}
        for block,c in zip(paths,flow):
            block.lift(c-block.offset,data)
        require(len(data)==19,'Edge lift')
        ordered = tuple(data[a,b] if (a,b) in data else -data[b,a] for a,b in original)
        for v in range(14):
            injection = sum((int(a==v)-int(b==v))*c for (a,b),c in zip(original,ordered))
            require(injection==(SOURCES[v-10] if v>=10 else ZERO),'Original current conservation')
        output[alpha] = ordered
        for triangle in combinations(vertices,3):
            for a,b in zip(triangle,triangle[1:]+triangle[:1]):
                forward = (a,b) in terminals
                j = terminals.index((a,b) if forward else (b,a))
                beta = list(alpha)
                beta[j] += 1
                voltage[triangle,tuple(beta)] += flow[j] if forward else -flow[j]
    require(len(output)==16 and not any(voltage.values()),'Tetrahedral voltage identities')
    return output


def rational(v):
    x = F(v)
    return fmpq(x.numerator,x.denominator)


def word_numerator(index,sources,word):
    """Coefficient map on the six core times. Divide by U_K4 to the word length."""
    if len(sources)!=4 or any(len(v)!=2 for v in sources) or any(map(sum,zip(*sources))):
        raise ValueError('Four balanced rational pairs are required.')
    product = {(0,)*6:ONE}
    for edge,component in word:
        if edge not in range(19) or component not in range(2):
            raise ValueError('Unknown edge or source coordinate.')
        substitution = {13+j:rational(sources[j][component]) for j in range(3)}
        factors = {a:p[edge].subs(substitution) for a,p in currents(index).items()}
        new = defaultdict(lambda:ZERO)
        for a,u in product.items():
            for b,v in factors.items():
                new[tuple(i+j for i,j in zip(a,b))] += u*v
        product = {a:x for a,x in new.items() if x}
    return product


def evaluated(polynomial,times,point):
    return sum(p(*point)*prod(t**i for t,i in zip(times,a)) for a,p in polynomial.items())


def verify():
    n = words = terms = 0
    for index in IDS:
        polys = currents(index)
        for times,arms,tails,sources in EXAMPLES:
            times = tuple(map(F,times))
            edges,t,_,_ = chart(index,times,arms,tails)
            net,_ = net_and_cycles(tuple(edges),14)
            direct = net.currents(t,[(0,0)]*10+list(sources[:3]))
            tt = tuple(map(rational,times))
            point = tuple(map(rational,sum(arms,())+tails))
            den = sum(prod(x**i for x,i in zip(tt,a)) for a in polys)
            for j in range(2):
                full = point+tuple(rational(v[j]) for v in sources[:3])
                for e in range(19):
                    total = evaluated({a:v[e] for a,v in polys.items()},tt,full)
                    require(total==den*rational(direct[e][j]),'Original Kirchhoff solve')
                    n += 1
            for word in (((0,0),(9,1),(17,1)),((15,1),(17,0),(15,1),(18,0))):
                num = word_numerator(index,sources,word)
                result = evaluated(num,tt,point+(0,0,0))
                require(result==den**len(word)*prod(rational(direct[e][j]) for e,j in word),
                        'Mixed word with repeated edge')
                words += 1
                terms += len(num)
    return dict(graphs=list(IDS),trees=16*len(IDS),polynomial_conservation=16*14*len(IDS),
                triangle_laws=4*len(IDS),grounded_current_checks=n,
                repeated_edge_checks=words,word_coefficient_slots=terms)


if __name__=='__main__':
    print(json.dumps(verify(),indent=2))
