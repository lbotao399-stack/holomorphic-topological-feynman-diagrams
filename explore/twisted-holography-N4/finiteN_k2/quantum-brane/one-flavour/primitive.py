"""First moving contact for the β³ primitive in the one-flavour threshold lift."""
import sys
from pathlib import Path
from fractions import Fraction as F
from itertools import product
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent.parent/'threshold-quantum'))
import qn
S=qn.S
bx=S.Box((1,2,3,1,1))
def scaled(v,c):
    return {k:t*c for k,t in v.items() if t*c}
def add(*terms):
    out={}
    for t in terms:
        bx.add(out,t)
    return out
def pair(i,j):
    return scaled(bx.trace((S.BETA[i],S.GAMMA[j])),S.BETA_SIGN[i])
def q0(a): return S.Q0_poly(bx,a)
def q1(a): return qn.Qn(bx,a,1,maxm=0)

def gradient(f,jet):
    out={}
    for ell in bx.letters:
        i,j,ss=S.KEYS[ell]
        if i or j: continue
        g=S.KEYIDX[jet+(ss,)]
        for a in range(3):
            val=bx.deriv(f,ell,a)
            if val: bx.add(out,bx.mul(bx.monomial([(g,a)]),val))
    return out

def triangle(a,b):
    out={}
    for i,j,k in product(range(3),repeat=3):
        wt=S.tr(S.mm(qn.mcomm(S.DUAL[i],S.DUAL[j]), S.BASIS[k]))
        if not wt:continue
        da,db=S.func_deriv(bx,a,i),S.func_deriv(bx,b,j)
        for x,y,s in [((1,0),(0,1),1), ((0,1),(1,0),-1)]:
            term=bx.mul(S.superfield_comp(bx,x,k),bx.mul(gradient(da,y),db))
            bx.add(out,S.berezin(bx,term),wt*s)
    return out

def rank(cols, target=None):
    pivots={}
    for i,row in enumerate(cols):
        vec=dict(row)
        pre={i:F(1)}
        while vec:
            key=min(vec)
            if key not in pivots:
                c=F(1)/vec[key]
                pivots[key]=scaled(vec,c),scaled(pre,c)
                break
            a,b=pivots[key]
            c=-vec[key]
            bx.add(vec,a,c)
            bx.add(pre,b,c)
    if target is None:return len(pivots)
    v=dict(target)
    pre={}
    while v:
        key=min(v)
        a,b=pivots[key]
        c=v[key]
        bx.add(v,a,-c)
        bx.add(pre,b,c)
    return pre

def run():
    # Each pair is odd. The one-loop star coefficient is minus triangle here.
    d=add(pair(0,0),scaled(pair(1,1),-1))
    a,b,c=pair(0,2),pair(0,1),pair(1,2)
    ferm=scaled(bx.trace((S.BETA[1],S.BETA[0],S.BETA[0])),-1)
    tree=scaled(add(bx.mul(a,d), bx.mul(b,c)),-2)
    assert q0(ferm)==tree
    for g in (a,b,c,d):
        assert not q0(g) and not q1(g)
    count=nonzero=0
    for i,j,k,r in product(range(3),repeat=4):
        if i==j or k==r:
            continue
        g,h=pair(i,j),pair(k,r)
        lhs=q1(bx.mul(g,h))
        assert q0(triangle(g,h))==lhs
        count+=1
        nonzero+=bool(lhs)
    loop=scaled(add(triangle(a,d),triangle(b,c)),2)
    assert not q1(tree) and not q0(loop) and not q1(ferm)
    charge=(0,1,2,1,1)
    dims=[]
    for n in (4,3,2):
        words=[tuple(tuple(m[i] for i in p) for p in pairs)
               for m in S.multisets(charge,n) for pairs in S.pairings(list(range(n)))]
        dims.append([n,len(words),rank([bx.product(w) for w in words]),rank([bx.Q0(w) for w in words])])
    assert dims[1][2]==dims[1][3]+dims[2][3]
    witness={}
    for s,x,y in [(2,1,0),(-2,0,1)]:
        w=(S.L(x,y,(3,)),S.L(y,x,(2,3)))
        bx.add(witness,bx.trace(w),s)
    assert q0(witness)==loop
    return dict(pair_checks=count,nonzero=nonzero,
                dimensions=sorted(dims),triangle=len(loop),primitive=len(witness))

if __name__=='__main__':
    print(run())
