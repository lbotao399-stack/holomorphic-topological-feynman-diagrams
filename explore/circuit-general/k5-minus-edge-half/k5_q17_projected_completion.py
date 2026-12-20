
"""Hook for the live q17 echelon: exact quotient certificate, no factorization.

Import this module after the large sparse row factor has returned. This file
alone runs only a tiny saturated-border fixture, never reconstructs the giant.
"""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
import numpy as np

import k5_q7 as base
from k5_q15_geometry import orbit,converges
from k5_q17_saturated_border import sat_labels
from k5_project_free import project,signed_sketch,pivot_witness


def marked_border_specs():
    specs=[]
    for a in sat_labels(8):
        e=max((j for j,x in enumerate(a) if x<8),key=lambda j:a[j])
        b=tuple(x-(x==8 or j==e) for j,x in enumerate(a))
        assert converges(b,15)
        canon=orbit(b)
        chosen=next(p for p in base.AUTOS if tuple(b[i] for i in p)==canon)
        mark=chosen.index(e)
        cnt=Counter()
        for C in base.COTREES:
            if mark in C:
                z=tuple(x+(j in C) for j,x in enumerate(canon))
                assert converges(z,17)
                cnt[orbit(z)]+=1
        assert sum(cnt.values())==75 and cnt[a]==1
        assert all(x.count(8)!=5 for x in cnt if x!=a)
        specs.append((a,canon,mark,F(2*canon[mark],15),cnt))
    assert len(specs)==26
    return specs


def literal_border(where,ix):
    specs=marked_border_specs()
    rows=[]
    satcols={ix[where[a]] for a,_,_,_,_ in specs}
    for a,b,mark,u,cnt in specs:
        row=tuple(sorted((ix[where[z]],c) for z,c in cnt.items() if where[z] in ix))
        assert tuple((j,c) for j,c in row if j in satcols)==((ix[where[a]],1),)
        rows.append(row)
    return rows,specs


def compact_digest(Y):
    return sha256(np.ascontiguousarray(Y,dtype="<i2").tobytes()).hexdigest()


def try_projected_border(echelon,left,where,ix,residual,p=1009,
                         seed=173, excess=128, tile=64, extra=()):
    """Use this before discarding the live factorization. No pivot inference.

    residual: canonically ordered iterable of sparse original position rows,
      reindexed to the post-peel coordinates left/ix.
    extra: optional iterable of other actual homogeneous quotient equations,
      such as lower-pole unmarked/marked shift rows with known two-channel RHS.
    """
    from itertools import chain
    n=len(left);k=n-len(echelon)
    border,specs=literal_border(where,ix)
    # The first block is a deterministic exact row combination, not an
    # assumption of full-rank random projection. The last rows are literal.
    candidates=signed_sketch(chain(residual,extra),k+excess,p,seed)
    free,Y=project(echelon,n,candidates+border,p,tile)
    cols={i:j for j,i in enumerate(free)}
    sat=[cols[ix[where[a]]] for a,_,_,_,_ in specs]
    assert (Y[:-26,sat]==0).all() if not extra else True
    assert (Y[-26:,sat]==np.eye(26)).all()
    rows,cs,det=pivot_witness(Y,p)
    print("quotient rows",Y.shape,"seed",seed,"tile",tile,"digest",compact_digest(Y),flush=True)
    print("exact projected rank",len(rows),"of",k,"determinant residue",det,flush=True)
    if len(rows)==k:
        print("GF_WITNESS_FULL",n,n,"projected",k,k,"row_indices",rows,"columns",cs,flush=True)
    return free,Y,(rows,cs,det),specs


if __name__=="__main__":
    z=marked_border_specs()
    targets=[a for a,b,m,f,c in z]
    vocab=sorted({u for a,b,m,f,c in z for u in c})
    iw={a:i for i,a in enumerate(vocab)}
    ix={iw[a]:i for i,a in enumerate(targets)}
    T,_=literal_border(iw,ix)
    assert T==[((i,1),) for i in range(26)]
    print("actual 26 q17 marked witnesses have exact identity on isolated columns")
