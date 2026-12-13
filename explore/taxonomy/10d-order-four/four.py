"""Fourth order in bare ten-dimensional holomorphic Chern--Simons theory.

All graph labels refer to the four-loop census.  The derivative positions in
the normal symbol are left derivatives in the printed order.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb,factorial,prod
from pathlib import Path as File
import json
import sys

from path import Path,add,first,sample,units

HERE=File(__file__).resolve().parent
ROOT=HERE.parents[2]
sys.path[:0]=[str(HERE.parent/'10d-order-three'),
              str(ROOT/'explore/circuit-general/high-four/census')]
from matrix_cycle import Diagram,matching_words,Graph,wick,permutation_sign
from certificate import load,rooted
from htk import kernel_exact,spred


def maximal():
    """All ordered five-spoke operators, each up to rooted isomorphism."""
    for g in load(5):
        for r in g['roots']:
            if r['degree']==5:
                moved=rooted(5,g,r['vertex'])
                assert g['aut']==r['stabilizer']
                yield Diagram(4,g['index'],Graph(18,moved['edges']),g['aut'])


def words(tree,pattern):
    """Coefficient of one cyclic trace. Bindings and outputs use the D and S subsequences."""
    slots=tuple(i for i,x in enumerate(pattern) if x=='D')
    outputs=tuple(i for i,x in enumerate(pattern) if x=='S')
    assert (len(pattern),len(slots),len(outputs))==(19,5,14)
    branch=tree.rooted(('d',0))
    pattern=pattern.lower()
    for anchor in slots:
        shifted=pattern[anchor+1:]+pattern[:anchor]
        for colour,leaves in matching_words(branch,shifted):
            mapping={leaf:(anchor+j+1)%len(pattern) for j,leaf in enumerate(leaves)}
            mapping['d',0]=anchor
            binding=tuple(slots.index(mapping['d',j]) for j in range(5))
            output=tuple(outputs.index(mapping['s',j]) for j in tree.outputs)
            factor=tree.weight*colour*wick(tree.ga,5,binding)*permutation_sign(output)
            yield binding,output,factor


def directed(tree,pattern,p,jets=((),)*5):
    """One rooted graph's full directed coefficient. Inputs include no spectators."""
    assert len(jets)==5 and len(p)==14
    for binding,output,factor in words(tree,pattern):
        powers=Counter((e,i) for e,j in zip(tree.spokes,binding) for i in jets[j])
        sources={v:p[j] for (v,_),j in zip(tree.ga.outputs,output)}
        yield binding,output,factor,kernel_exact(tree.graph,sources,powers=powers,check=1)


def perturb(n,t):
    p=[units[0],*units[1:4]*n,units[4]]
    p[1]=(t,1,0,0,0)
    return tuple(p)


def base(a,k=0):
    """Order-a ordinary path mass at periodic sources, with k final D-slot derivatives."""
    return prod((Q(factorial(r)*24*factorial(r+k),factorial(r+4)*factorial(r+k+5))
                 for r in range(a)),start=Q(1))


def ordinary(n,k=0):
    return (-1)**(1+n*(n+1)//2)*base(n,k)


def ratio(a,j,k):
    if j==0:
        return Q(1)
    return Q(comb(a-j+4,4)*comb(j+k+4,4),comb(a+4,4)*comb(k+5,5))


def curvature(n,k=0,t=1):
    """Complete coefficient divided by N in the directed defining trace."""
    a=n-1
    sign=(-1)**(a*(a+1)//2)
    weight=base(a,k)*prod((Q(r+k,r+k+5) for r in range(1,a+1)),start=Q(1))
    R=sum((-1)**j*ratio(a,j,k) for j in range(a+1))
    return sign*weight*(R*((1+t)**(a+1)-t**(a+1))-3*t*((1+t)**a-t**a))/120


def check_symbols():
    plans=Counter()
    cases=[]
    p=sample(14)
    for tree in maximal():
        n=tree.graph.ne
        assert n==21 and len(tree.spokes)==5 and len(tree.outputs)==14
        plan=spred.plan_chain_moves(tree.graph,5)
        if plan is None:
            assert spred.plan_generic(tree.graph)
            plans['general']+=1
        else:
            plans['tight']+=1
        for b,o,f,k in directed(tree,'D'*5+'S'*14,p):
            cases.append(dict(index=tree.number,binding=b,output=o,sign=f,kernel=k))
    assert sum(plans.values())==255
    assert [(r['index'],r['sign'],r['kernel']) for r in cases]==[
        (9552,Q(1,2),Q(16438431257,15362887680000000))]*2
    return dict(plans=plans,tests=cases)


def check_signs():
    """Multiple-hit permutations in normal products, for each possible slot count."""
    tests=hits=0
    for a in range(5):
        b=4-a
        for so in range(2 if a else 1,a+2):
            for si in range(2 if b else 1,b+2):
                oi,oo=2*b+1+si,2*a+1+so
                internal=range(oi+si)
                external=range(oi+si,oi+si+oo+so)
                product_order=list(external)+list(internal)
                for k in range(1,min(oi,so)+1):
                    if so+si-k<1:
                        continue
                    for d,s in product(combinations(external[oo:],k),
                                       permutations(internal[:oi],k)):
                        join=[x for e in zip(d,s,strict=True) for x in e]
                        # Normal-order with output and derivative slots kept outer first.
                        rest=[x for x in [*external[:oo],*internal[:oi],*external[oo:],
                                         *internal[oi:]] if x not in join]
                        rearranged=join+rest
                        joined=permutation_sign(rearranged)
                        nested=permutation_sign([product_order.index(x) for x in rearranged])
                        assert nested==-joined
                        tests+=1
                        hits+=k
    return dict(test_permutations=tests,contracted_pairs=hits)


def check_periodic():
    ordinary_rows=[]
    heavy_rows=[]
    for n,k in product(range(1,5),(0,1,3)):
        v=Path(n,perturb(n,0)).matrix(((n,4),)*k)
        assert v==ordinary(n,k)
        ordinary_rows.append((n,k,v))
    for n,k,t in product(range(2,5),(0,1,3),(0,1,2)):
        a=n-1
        v=[Path(a,perturb(n,t),h).matrix(((a,4),)*k) for h in range(4*a+1)]
        assert sum(v)==curvature(n,k,t)
        scale=(-1)**(a*(a+1)//2)*base(a,k)*prod(Q(r+k,r+k+5) for r in range(1,a+1))/120
        assert v[0]==scale*(1+t)**a
        assert v[1]==-2*t*scale*((1+t)**a-t**a)
        assert all(not v[h] for h in range(2,4*a+1) if h%4)
        for j in range(1,a+1):
            assert v[4*j]==scale*(-1)**j*ratio(a,j,k)*((1+t)**(a+1)-t**(a+1))
        heavy_rows.append((n,k,t,sum(v)))
    for a,k in product(range(41),range(21)):
        R=sum((-1)**j*ratio(a,j,k) for j in range(a+1))
        assert R<1 if a else R==1
        if k==0:
            assert R==(0 if a%2 else Q(comb(a//2+4,4),comb(a+4,4)))
        assert (-1)**(a*(a+1)//2)*curvature(a+1,k)<0 if a else True
    return dict(ordinary_n_k=ordinary_rows,curvature_n_k_t=heavy_rows,
                exact_rational_checks=41*21)


def check_dense():
    p=sample(14)
    v,marked,size=first(Path(4,p))
    assert v==Q(16438431257,15362887680000000)
    assert all(sum(row[i] for row in marked)==v*sum(x[i] for x in p) for i in range(5))
    heavy=[Path(3,p,h).matrix() for h in range(13)]
    assert all(heavy) and sum(heavy)==Q(-1700922566543,2633637888000000)
    return dict(sources=p,bare=v,first=marked,monomials=size,heavy=heavy,curvature=sum(heavy))


if __name__=='__main__':
    print(json.dumps(dict(signs=check_signs(),periodic=check_periodic(),
                          operators=check_symbols(),dense=check_dense()),indent=2,default=str))
