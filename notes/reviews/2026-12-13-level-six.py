"""Full spin-six columns and filtered rank calculation in the unreduced jet basis."""
from collections import Counter
from pathlib import Path
import sys
import json

from flint import fmpq_poly as P, fmpq

ROOT = Path(__file__).resolve().parents[2]
DIR = ROOT/'explore'/'physics'/'3d-induced-level'
sys.path.insert(0, str(DIR))
import ilevel as I
from fourth import fourth, moments

Z = P([0,1])
ONE = P([1])


def matrices():
    kernels = I.load_K(4)
    weights = moments()

    def columns(second):
        th, gw = I.make(f"U1_1,{second}")
        alg = I.Alg(th, 24, gw)
        ops = I.Ops(alg, kernels)
        basis = [x for x in alg.letters if x!=("c",0,0)]
        words = I.enumerate_sectors(alg,basis)
        degrees = {m:(r//4,a) for (f,r,a),ws in words.items() if f==(0,0) for m in ws}

        target = tuple(alg.ix["c",0,i] for i in (1,2,3))
        data = {}
        for w, (r,a) in degrees.items():
            q4 = fourth(w,alg,ops,weights) if (r,a)==(2,4) else 0
            data[w]=[ops.q0(w),ops.q2(w),{target:q4} if q4 else {}]
        return degrees,data

    deg,A = columns(1)
    d,B = columns(-1)
    assert d == deg

    def cv(x):
        return P([fmpq(x.numerator,x.denominator)])

    def interpolate(x,y,n):
        return {k:(cv(x.get(k,0))*(ONE+Z**n)+cv(y.get(k,0))*(ONE-Z**n))/2 for k in x.keys()|y.keys()}

    C = {}
    for w,(r,a) in deg.items():
        C[w]=[interpolate(x,y,n) for x,y,n in zip(A[w],B[w],(1,3,5),strict=True)]
        for row,shift in zip(C[w],(0,2,4),strict=True):
            assert all(deg[k]==(r+1,a-shift) for k in row)
    return deg,C


def key(F):
    return ",".join(map(str,F.coeffs()))


def eliminate(deg,C,forms,modulus=None,reverse=False):
    """Ascending dual count, largest count as pivot. Log all possible rank jumps."""
    table={}
    factors=set()
    counts=Counter()
    def reduce(poly):
        return poly if modulus is None else poly%modulus

    def record(f):
        if modulus is None and f.degree():
            for g,j in f.factor()[1]:
                m=g/g.leading_coefficient()
                factors.add(key(m))

    order={w:i for i,w in enumerate(sorted(C, reverse=reverse))}
    for w in sorted(C,key=lambda w:(deg[w],order[w])):
        r,a=deg[w]
        v={k:reduce(f) for i in forms for k,f in C[w][i].items()}
        v={k:f for k,f in v.items() if f}
        while v:
            lead=max(v,key=lambda k:(deg[k][1],order[k]))
            if lead not in table:
                if modulus is None:
                    record(v[lead])
                else:
                    g,inv,_=v[lead].xgcd(modulus)
                    assert g==ONE
                    v={k:reduce(f*inv) for k,f in v.items()}
                table[lead]=v
                counts[r,a,a-deg[lead][1]]+=1
                break
            h=table[lead]
            x,y=h[lead],v[lead]
            u={}
            for k in v.keys()|h.keys():
                val=reduce(v.get(k,0)*x-h.get(k,0)*y)
                if val:
                    u[k]=val
            if u and modulus is None:
                fs=iter(u.values())
                g=next(fs)
                for f in fs:
                    if not g.degree():
                        break
                    g=g.gcd(f)
                if g.degree():
                    record(g)
                    u={k:f//g for k,f in u.items()}
                scale=next(iter(u.values())).leading_coefficient()
                u={k:f/scale for k,f in u.items()}
            v=u
    return counts,factors


def main():
    deg,C=matrices()
    m=[sum(r==i for r,a in deg.values()) for i in range(5)]
    assert m==[11,109,243,152,21]
    W=(0,1,2)
    rr,A=eliminate(deg,C,W)
    tt,B=eliminate(deg,C,W,reverse=True)
    profile=lambda c:{k:v for k,v in c.items() if k[2]<4 or k==(2,4,4)}
    assert profile(rr)==profile(tt)
    print("exceptional pivots",sorted(A&B),file=sys.stderr)
    expected=json.loads((DIR/"level_six.json").read_text())
    cases={u["factor"]:u for u in expected["cases"]}
    def check(name,Q):
        rec=cases.get(name,cases["generic"])
        h=Counter(deg.values())
        for (r,a,t),n in Q.items():
            if t < 4:
                h[r,a]-=n
                h[r+1,a-t]-=n
        assert all(v>=0 for v in h.values())
        assert {(r,a):v for (r,a),v in h.items() if v and a>=4} == ({} if name=="0,1" else {(2,4):1})
        def ranks(i):
            return [sum(n for (r,a,t),n in Q.items() if r==j and t==i and (i<4 or (r,a)==(2,4))) for j in range(5)]
        d,t,u=ranks(0),ranks(2),ranks(4)
        def series(*graphs):
            return [n-sum(g[i]+(g[i-1] if i else 0) for g in graphs) for i,n in enumerate(m)]+[0]
        assert series(d)==rec["H"]
        assert series(d,t)==rec["E3"]
        assert series(d,t,u)==rec["final"]
        assert sum(u)==rec["d4"]
        return dict(classical=d,second=t,fourth=u,last=series(d,t,u))
    cases_out={"generic":check("generic",rr)}
    assert set(cases)-{"generic"} <= A&B
    for f in sorted(A&B):
        modulus=P([fmpq(x) for x in f.split(',')])
        cases_out[f]=check(f,eliminate(deg,C,W,modulus)[0])
    print(json.dumps(dict(dims=m,pivot_factors=[len(A),len(B),len(A&B)],rows=cases_out),indent=2))


if __name__=="__main__":
    main()
