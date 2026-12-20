#!/usr/bin/env python3
"""Ordinary weight-10 MZV descent via the rational MZV Data Mine table."""
import bz2,re,hashlib,subprocess,sys
from concurrent.futures import ThreadPoolExecutor
from itertools import chain
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from period_six_star_logged_euler_word_replay import sh, exact_euler_words
URL='https://www.nikhef.nl/~form/datamine/alternating/rational/alldepth/alt10.prc.bz2'
SIZE=7685893

def download():
    def piece(i):
        end=min(i+999999,SIZE-1)
        for _ in range(3):
            p=subprocess.run(['curl','-fsSL','--max-time','50','-r',f'{i}-{end}',URL],capture_output=True)
            if p.returncode==0 and len(p.stdout)==end-i+1:return p.stdout
        raise RuntimeError(f'Failed range {i}-{end}: {p.stderr!r}, got {len(p.stdout)}')
    with ThreadPoolExecutor(max_workers=8) as pool:
        return b''.join(pool.map(piece,range(0,SIZE,1000000)))

def load_table(raw):
    assert len(raw)==SIZE
    digest=hashlib.sha256(raw).hexdigest()
    assert digest=='92e979783cb5b317e8fd2a7948672bd1beb5f9a76f0e7f6c4bb1de4b384e6423'
    print('alt10.prc.bz2 sha256:',digest,flush=True)
    src=bz2.decompress(raw)
    rows={}
    for m in re.finditer(rb'Fill alt10\(([^)]*)\)\s*=([^;]*);',src):
        w=tuple(map(int,m[1].split(b',')))
        rows[w]=None if m[2].strip()==b'0' else m[2].translate(None,b' \n\t\r')
    assert len(rows)==26244
    print('Finite table rows:',len(rows),flush=True)
    return rows

@lru_cache(None)
def regularize(w):
    # Remove tangential endpoint logs to match the finite-table convention.
    if not w:return {():F(1)}
    if w[0]==1:
        X=dict(sh((1,),w[1:]))
    elif w[-1]==0:
        X=dict(sh(w[:-1],(0,)))
    else:return {w:F(1)}
    n=X.pop(w)
    R=Counter()
    for v,c in X.items():
        for s,d in regularize(v).items():R[s]-=F(c,n)*d
    return {w:c for w,c in R.items() if c}

def parse(row):
    if row is None:return {}
    X=Counter()
    for sign,t in re.findall(rb'([+-]?)([^+-]+)',row):
        bits=t.split(b'*')
        k=F(bits.pop(0).decode()) if bits[0][0:1].isdigit() else F(1)
        X[tuple(sorted(bits))]+= -k if sign==b'-' else k
    return {w:c for w,c in X.items() if c}

def hvector(W,table):
    h=Counter()
    for w,c in W.items():
        for v,d in regularize(w).items():h[v]+=(-1)**v.count(1)*c*d
    v=Counter()
    for w,c in h.items():
        if c:
            for s,d in parse(table[w]).items():v[s]+=c*d
    return {w:c for w,c in v.items() if c}

def flatten(R):
    W=Counter()
    for (a,b),c in R.items():
        for w,d in sh(a,b).items():W[w]+=c*d
    return {w:c for w,c in W.items() if c}

def mzv(*indices):
    return {tuple(chain.from_iterable((0,)*(n-1)+(1,) for n in indices)):(-1)**len(indices)}
def polynomial(*vectors):
    V={():1}
    for P in vectors:
        W=Counter()
        for a,c in V.items():
            for b,d in P.items():
                for w,m in sh(a,b).items():W[w]+=c*d*m
        V={w:c for w,c in W.items() if c}
    return V

def coefficients(columns,target):
    # Column elimination; keep each residual column as a combination of inputs.
    C=[]
    P=[]
    for i,original in enumerate(columns):
        w=dict(original)
        u=[F(int(i==j)) for j in range(len(columns))]
        for k,v,y in P:
            a=w.get(k,0)/v[k]
            if a:
                for q,c in v.items():w[q]=w.get(q,0)-a*c
                u=[x-a*z for x,z in zip(u,y)]
        key=next(q for q,c in w.items() if c)
        P.append((key,w,u))
    w=dict(target)
    out=[F(0)]*len(columns)
    for k,v,u in P:
        a=w.get(k,0)/v[k]
        for q,c in v.items():w[q]=w.get(q,0)-a*c
        out=[x+a*y for x,y in zip(out,u)]
    assert all(c==0 for c in w.values()),{q:c for q,c in w.items() if c}
    return out

def main():
    tab=load_table(open(sys.argv[1],'rb').read() if len(sys.argv)>1 else download())
    names=['z10','z3*z7','z5^2','z2*z3*z5','z2^2*z3^2','z2*z53','z73']
    basis=[mzv(10),polynomial(mzv(3),mzv(7)),polynomial(mzv(5),mzv(5)),
           polynomial(mzv(2),mzv(3),mzv(5)),polynomial(mzv(2),mzv(2),mzv(3),mzv(3)),
           polynomial(mzv(2),mzv(5,3)),mzv(7,3)]
    assert coefficients([hvector(basis[0],tab)],hvector(polynomial(*[mzv(2)]*5),tab))==[F(385,32)]
    assert hvector(polynomial(mzv(3,1),mzv(6)),tab)=={q:c/4 for q,c in hvector(polynomial(mzv(4),mzv(6)),tab).items()}
    V=hvector(flatten(exact_euler_words()),tab)
    print('Number of nonzero Data Mine coordinates:',len(V),flush=True)
    c=coefficients([hvector(v,tab) for v in basis],V)
    assert c==[F(685152,7),F(-82296),F(13392,7),F(0),F(0),F(0),F(-81216,7)]
    print(list(zip(names,map(str,c))),flush=True)
    print('Independent rigorous interval:', interval())

def interval(N=1024,K=80):
    from math import comb
    from decimal import Decimal,localcontext
    def zeta(s):
        q=sum((sum((F((-1)**j*comb(k,j),(j+1)**s) for j in range(k+1)),F())/2**(k+1) for k in range(K)),F())
        a=1-F(1,2**(s-1))
        return q/a,(q+F(1,2**K))/a
    h=F(0); z73=F(0)
    for n in range(1,N+1):
        z73+=h/n**7
        h+=F(1,n**3)
    z73=(z73,z73+F(1,3*N**6))
    a,b=zeta(10); c,d=zeta(3); e,f=zeta(7); g,h=zeta(5)
    lo=F(685152,7)*a-82296*d*f+F(13392,7)*g*g-F(81216,7)*z73[1]
    hi=F(685152,7)*b-82296*c*e+F(13392,7)*h*h-F(81216,7)*z73[0]
    # Display outward decimal rounding, retaining exact rational endpoints internally.
    dec=19
    ilo=(lo.numerator*10**dec)//lo.denominator
    ihi=-((-hi.numerator*10**dec)//hi.denominator)
    with localcontext() as ctx:
        ctx.prec=40
        return str(Decimal(ilo).scaleb(-dec)),str(Decimal(ihi).scaleb(-dec))

if __name__=='__main__':
    main()
