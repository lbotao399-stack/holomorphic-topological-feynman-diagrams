
"""Resolve the 4,086-orbit q13 residual by sparse position elimination.

The four q11 source rows are pinned to the independently replayed q11 TSV.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from heapq import heappop,heappush,heapify
from itertools import combinations
from math import gcd
import sys

import k5_q7 as base
from halfq import gamma
from odd_three_point import _position_integral
import k5_q13_affine_waves as waves

Q=F(13,2)
p=1009
# q11 TSV SHA256 c1374e033e27ff2e6d49e8f94f2791fdbcf83b970dc57e18cb02cad7c48fd53d
# The label multiplicities for these entries are 60,120,60,120 respectively.
SOURCES = {
    "1155515514": (-F(678049,203212800), F(5,13824)),
    "1155515523": (-F(7917599,1219276800), F(55,82944)),
    "1155525522": (-F(722149,180633600), F(5,12288)),
    "1155525531": (F(8071319,2438553600), -F(55,165888)),
}
BOUNDARIES=("0155555142","0155555151")
SHIFTS=(
    ("1155515514",None),("1155515514",0),
    ("1155515523",None),("1155515523",0),("1155515523",1),("1155515523",5),
    ("1155525531",None),("1155525531",0),("1155525522",None),
)


def make_residual(domain,rows,unknown,direct,solved):
    left=sorted(set(range(len(domain)))-direct-set(solved))
    assert len(left)==4086
    cols={i:k for k,i in enumerate(left)}
    residual={}
    for r,labelset in enumerate(unknown):
        if not labelset:continue
        row={i:c for i,c in rows[r] if i in labelset}
        g=gcd(*row.values())
        shape=tuple(sorted((cols[i],u//g) for i,u in row.items()))
        residual.setdefault(shape,(r,g))
    reps=sorted(residual,key=lambda s:(len(s),s))
    assert len(reps)==32149
    bit_piv={};basis=[]
    for n,R in enumerate(reps):
        x=sum(1<<i for i,c in R if c%2)
        while x:
            i=(x&-x).bit_length()-1
            if i in bit_piv:x^=bit_piv[i]
            else:bit_piv[i]=x;basis.append(n);break
    assert len(basis)==4075
    return left,cols,[(reps[j],residual[reps[j]]) for j in basis]


def modular_plan(basis):
    M={n:{i:c%p for i,c in shape if c%p} for n,(shape,_) in enumerate(basis)}
    C=defaultdict(set)
    for r,R in M.items():
        for i in R:C[i].add(r)
    queue=[(len(R),r) for r,R in M.items()]
    heapify(queue)
    out=[];width=0;updates=0
    while queue:
        cand=[]
        while queue and len(cand)<32:
            k,r=heappop(queue)
            if r in M and len(M[r])==k and k:cand.append((k,r))
        if not cand:break
        _,r,j=min((max(1,k-1)*(len(C[j])-1),r,j) for k,r in cand for j in M[r])
        for k,s in cand:
            if s!=r:heappush(queue,(k,s))
        U=M.pop(r);isc=pow(U.pop(j),-1,p)
        near=tuple(C[j]-{r})
        C[j].discard(r)
        for i in U:C[i].discard(r)
        out.append((r,j))
        width=max(width,len(U)+1)
        for n in near:
            R=M[n];x=R.pop(j)*isc%p
            C[j].discard(n);updates+=len(U)
            for i,c in U.items():
                v=(R.get(i,0)-x*c)%p
                if v:
                    if i not in R:C[i].add(n)
                    R[i]=v
                else:
                    R.pop(i,None);C[i].discard(n)
            if R:heappush(queue,(len(R),n))
            else:del M[n]
    assert len(out)==4075 and not M
    print("modular sparse plan",len(out),"max width",width,"updates",updates,file=sys.stderr,flush=True)
    return out


def rational_echelon(basis,plan,rows,unknown,val):
    M={r:{i:F(c) for i,c in shape} for r,(shape,_) in enumerate(basis)}
    R={}
    for r,(_, (o,g)) in enumerate(basis):
        known=[(val(i),c) for i,c in rows[o] if i not in unknown[o]]
        R[r]=tuple(-sum((c*x[k] for x,c in known),F(0))/g for k in range(2))
    C=defaultdict(set)
    for r,U in M.items():
        for i in U:C[i].add(r)
    E=[];max_width=0;max_bits=0;updates=0
    for rr,(r,j) in enumerate(plan,1):
        U=M.pop(r);diag=U.pop(j);right=R.pop(r)
        U={i:c/diag for i,c in U.items()}
        rhs=tuple(x/diag for x in right)
        near=tuple(C[j]-{r})
        C[j].discard(r)
        for i in U:C[i].discard(r)
        E.append((j,U,rhs))
        max_width=max(max_width,len(U)+1)
        max_bits=max([max_bits]+[max(c.numerator.bit_length(),c.denominator.bit_length()) for c in (*U.values(),*rhs)])
        for n in near:
            A=M[n];t=A.pop(j)
            C[j].discard(n);updates+=len(U)
            for i,c in U.items():
                x=A.get(i,F(0))-t*c
                if x:
                    if i not in A:C[i].add(n)
                    A[i]=x
                else:
                    A.pop(i,None);C[i].discard(n)
            R[n]=tuple(R[n][k]-t*rhs[k] for k in range(2))
        if rr%500==0:
            print("rational pivots",rr,"max width",max_width,"max bits",max_bits,"updates",updates,file=sys.stderr,flush=True)
    assert len(E)==4075 and not M and not R
    print("rational sparse echelon",len(E),"max width",max_width,"max bits",max_bits,
          "updates",updates,file=sys.stderr,flush=True)
    return E


def affine_coordinates(E,n):
    free=sorted(set(range(n))-{j for j,_,_ in E})
    assert len(free)==11
    image={i:({j:F(1)},(F(0),F(0))) for j,i in enumerate(free)}
    for i,U,rhs in reversed(E):
        coeff=Counter()
        terms=[]
        for j,c in U.items():
            v,x=image[j]
            for k,b in v.items():coeff[k]-=c*b
            terms.append((c,x))
        image[i]=({j:x for j,x in coeff.items() if x},
                  tuple(rhs[k]-sum((c*x[k] for c,x in terms),F(0)) for k in range(2)))
    assert len(image)==n and all(len(v)<=1 for v,x in image.values())
    return image,free


def upper_terms(a,mark,where):
    return Counter(where[base.orbit(tuple(x+(j in C) for j,x in enumerate(a)))]
                   for C in base.COTREES if mark is None or mark in C)


def contracted_value(a):
    q=Q-1
    pairs=[(a[i],a[i+3]) for i in range(1,4)]
    b=tuple(sum(pair)-q for pair in pairs)
    d=a[7:]
    assert base.conv(b+d,q,base.rules(tuple(combinations(range(4),2))))
    factor=F(1)/q
    for x,y in pairs:
        u,r=gamma(q-x);v,s=gamma(q-y);w,t=gamma(2*q-x-y)
        assert r+s-t==2
        factor*=u*v/w
    return tuple(factor*x for x in _position_integral((tuple(q-x for x in b),),tuple(q-x for x in d),q))


def solve_masters(image,cols,domain,val):
    where={a:i for i,a in enumerate(domain)}
    checks=[]
    expected=((F(25,202752),F(0)),(F(439,456192),F(1225,103809024)))
    for s,pair in zip(BOUNDARIES,expected):
        a=tuple(map(int,s))
        value=contracted_value(a)
        assert value==pair
        checks.append((upper_terms(a,0,where),value))
    for s,mark in SHIFTS:
        a=tuple(map(int,s));factor=F(1) if mark is None else F(a[mark],1)/(Q-1)
        checks.append((upper_terms(a,mark,where),tuple(factor*x for x in SOURCES[s])))
    A={}
    for row,b in checks:
        w=Counter()
        rem=list(b)
        for i,c in row.items():
            if i not in cols:
                for k,x in enumerate(val(i)):rem[k]-=c*x
            else:
                v,off=image[cols[i]]
                for j,d in v.items():w[j]+=c*d
                for k,x in enumerate(off):rem[k]-=c*x
        w={j:x for j,x in w.items() if x}
        while w:
            j=min(w);z=w.pop(j)
            if j not in A:
                A[j]=({i:c/z for i,c in w.items()},tuple(x/z for x in rem))
                break
            coeff,rr=A[j]
            for i,c in coeff.items():
                x=w.get(i,F(0))-z*c
                if x:w[i]=x
                else:w.pop(i,None)
            rem=[x-z*y for x,y in zip(rem,rr)]
        else:assert tuple(rem)==(F(0),F(0))
    assert set(A)==set(range(11)),set(A)
    output={}
    for j in range(10,-1,-1):
        U,b=A[j]
        output[j]=tuple(b[k]-sum((c*output[i][k] for i,c in U.items()),F(0)) for k in range(2))
    return output,checks


def main(export=False):
    domain,rows,unknown,direct,known,val=waves.main(return_state=True)
    left,cols,basis=make_residual(domain,rows,unknown,direct,known)
    plan=modular_plan(basis)
    E=rational_echelon(basis,plan,rows,unknown,val)
    image,free=affine_coordinates(E,len(left))
    print("free original labels",[domain[left[j]] for j in free],file=sys.stderr,flush=True)
    masters,checks=solve_masters(image,cols,domain,val)
    result={}
    for i in range(len(domain)):
        if i not in cols:
            result[i]=val(i)
        else:
            U,b=image[cols[i]]
            result[i]=tuple(b[k]+sum((c*masters[j][k] for j,c in U.items()),F(0)) for k in range(2))
    assert all(sum(c*result[i][k] for i,c in row)==0 for row in rows for k in range(2))
    assert all(sum(c*result[i][k] for i,c in row.items())==b[k] for row,b in checks for k in range(2))
    def atan(x):
        z=sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(20))
        return z,z+x**41/41
    a,b=atan(F(1,5));c,d=atan(F(1,239))
    lo,hi=(16*a-4*d)**2,(16*b-4*c)**2
    assert all(x+lo*y>0 and x+hi*y>0 for x,y in result.values())
    rec=["\t".join(map(str,("".join(map(str,domain[i])),*result[i]))) for i in range(len(domain))]
    data="\n".join(rec)+"\n"
    print("q13 full exact rational rows",len(result),"position checks",len(rows),
          "border checks",len(checks),"all Machin-positive",file=sys.stderr,flush=True)
    digest=sha256(data.encode()).hexdigest()
    assert digest=="e9e3b7b791f37d5ff3b2a4a4a5d581faca6ef25c88bf5097718316c88dca7067"
    print("q13 full data SHA256",digest,file=sys.stderr,flush=True)
    for i in free:
        print("FREE_MASTER","".join(map(str,domain[left[i]])),*result[left[i]],file=sys.stderr,flush=True)
    if export:print("orbit\tpi5\tpi7\n"+data,end="")


if __name__=="__main__":
    main("--tsv" in sys.argv)
