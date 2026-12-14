"""Independent spin 7,8 abelian Wick and filtered elimination audit."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import factorial, prod
from pathlib import Path
import json
import runpy
import sys

from flint import fmpq_poly as P, fmpq
from sympy.polys.rings import ring
from sympy.polys.domains import ZZ

ROOT = Path(__file__).resolve().parents[2]
DIR = ROOT / "explore" / "physics" / "3d-induced-level"
sys.path.insert(0,str(DIR))
import ilevel as I
from fanengine import fan_graph, tadpole_graph

old = runpy.run_path(str(Path(__file__).with_name("2026-12-13-d4lift.py")))
word, plus, classical, two = [old[k] for k in ("word","plus","classical","two")]
th, gw = I.make("U1_1,1")
engine = I.Engine(th, {}, M=0)
names = ("B","p0","p1","s0","s1","c")
Z = P([0,1])
one = P(1)


def basis(J):
    alg = I.Alg(th, 4*J, gw)
    basis = [x for x in alg.letters if x!=("c",0,0)]
    sectors = I.enumerate_sectors(alg,basis)
    def convert(m):
        return tuple(sorted((names.index(alg.letters[i][0]),alg.letters[i][2]) for i in m))
    return {convert(m):(r//4,a) for (f,r,a),ws in sectors.items() if f==(0,0) for m in ws}


def cycle():
    src = ROOT/"explore/taxonomy/higher-order-completion/tadpole_moments.json"
    tab = json.loads(src.read_text())
    assert [tuple(x) for x in tab["edges"]]==tadpole_graph(5)[0]
    spokes = [i for i,x in enumerate(tab["edges"]) if x[1]==5]
    return {tuple(row["edges"].count(i) for i in spokes):F(row["value"]["sqrtpi^4"])
            for row in tab["moments"] if set(row["edges"])<=set(spokes)}


tad = cycle()
assert len(tad)==15


@cache
def nodal(n):
    symbols = "a,b,"+",".join("u%d,v%d"%(i,i) for i in range(1,n+1))
    _,a,b,*uv = ring(symbols,ZZ)
    u,v = [1]+uv[::2], [1]+uv[1::2]
    prefix = [prod(u[:i+1])*a for i in range(n+1)]
    psi = (1-u[n])*prefix[n-1]+v[n]*b
    y = [prefix[n]+(1-v[n])*b]
    for i in range(n-1,0,-1):
        y.append(v[i]*psi)
        psi = (1-u[i])*prefix[i-1]+(1-v[i])*psi
    y.append(psi)
    assert sum(y)==a+b
    return tuple(reversed(y))


@cache
def average(exponents):
    n = len(exponents)//2
    def rising(k,j):
        return prod(k+2*r for r in range(j))
    def beta(k,l,j):
        return F(rising(k,j),rising(k+l,j))
    v = F(1)
    for i in range(1,n):
        du,dv = exponents[2*i-2:2*i]
        v *= beta(n+1-i,2,du)*beta(3,i,dv)
    du,dv = exponents[-2:]
    return v*beta(1,n+2,du)*beta(n,3+2*du,dv)


@cache
def fan(ds):
    n = len(ds)-1
    y = nodal(n)
    out = defaultdict(F)
    for e,c in prod(Y**d for Y,d in zip(y,ds)).items():
        out[(e[0]+n//2,)+(0,)*(n-1)+(e[1]+n//2,)] += int(c)*average(e[2:])
    scale = F(2**n,(n+1)*factorial(n)**2)
    assert 0<sum(out.values())<=2**sum(ds)
    return {k:v*scale for k,v in out.items() if v}


@cache
def contracted(w,n,h,is_cycle):
    # Exactly the chosen root letters. Both orientations, all labelled attachments.
    root = tuple((names[k],0,d) for k,d in w)
    vertex,coupling = th.I_list[h]
    edges,R = tadpole_graph(n+1) if is_cycle else fan_graph(n)
    mons = [vertex]*R + [root]
    out = {}
    for direction in (1,2):
        internal = {}
        available = [set(range(3)) for _ in range(R)]
        for i,j in edges:
            if j==R:
                continue
            p = direction if j==i+1 else 3-direction
            internal[i,j] = ((i,p),(j,3-p))
            available[i].remove(p)
            available[j].remove(3-p)
        spokes = [i for i,j in edges if j==R]
        choices = [[(r,k) for r,L in enumerate(root) for k in available[i] if th.eta(vertex[k],L)]
                   for i in spokes]
        if not all(choices):
            continue
        def assign(t,used,pairs,powers):
            if t<len(spokes):
                i=spokes[t]
                for r,k in choices[t]:
                    if r not in used:
                        pairs[i,R]=((i,k),(R,r))
                        assign(t+1,used|{r},pairs,powers+(root[r][2],))
                return
            if is_cycle:
                moments={(4+sum(powers),0,0,0,0):tad[powers]}
            else:
                moments=fan(powers)
            col=engine._term(mons,[coupling]*R,edges,[pairs[e] for e in edges],None,moments)
            for m,c in col.items():
                word(out,tuple((names.index(name),d) for name,_,d in m),c/2)
        assign(0,set(),internal.copy(),())
    return out


def cv(x):
    return P([fmpq(x.numerator,x.denominator)])


def high(w,n):
    out={}
    for is_cycle in ((True,False) if n==4 else (False,)):
        for idx in combinations(range(len(w)),n+1-is_cycle):
            part = tuple(w[i] for i in idx)
            if any(k==5 for k,d in part) or (is_cycle and any(k for k,d in part)):
                continue
            if is_cycle and sum(d for k,d in part)>2:
                assert sum(k>=3 for k,d in w)<=1
                continue
            rest = tuple(L for i,L in enumerate(w) if i not in idx)
            sign = (-1)**sum(w[i][0]>=3 and w[j][0]>=3
                            for i in idx for j in range(i) if j not in idx)
            for h in range(2):
                for m,c in contracted(part,n,h,is_cycle).items():
                    word(out,m+rest,sign*cv(c)*Z**((n+1)*h))
    return out


def low(w,n):
    op = classical if n==0 else two
    out = {}
    for t in (-1,1):
        for m,c in op(w,(1,t)).items():
            plus(out,{m:cv(c)*(one+t*Z**(n+1))/2})
    return out


def nonzero_level(w):
    # Extra B_j -> c_{j+1} in the full, unreduced monomial basis.
    out = {}
    for i,(k,d) in enumerate(w):
        if k==0:
            word(out,w[:i]+((5,d+1),)+w[i+1:],one)
    return out


def columns(deg):
    cols={}
    for w,(r,a) in deg.items():
        row=[low(w,0),low(w,2),{},{}]
        if a>=4 and r>=1:
            row[2]=high(w,4)
        if r==2 and a==6:
            row[3]=high(w,6)
        for i,c in enumerate(row):
            assert all(deg[x]==(r+1,a-2*i) for x in c)
        cols[w]=row
    return cols


def compose(cols,i,j,w):
    out={}
    for m,c in cols[w][j].items():
        plus(out,cols[m][i],c)
    return out


def nil(deg,cols):
    counts=[0,0,0]
    G=((5,1),(5,3),(5,4))
    six = {}
    for w,(r,a) in deg.items():
        if r and a>=4:
            out={}
            for i in (0,1,2):
                plus(out,compose(cols,i,2-i,w))
            assert not out,(w,out)
            counts[0]+=1
        if (r,a)==(1,6):
            out=compose(cols,3,0,w)
            counts[1]+=1
            if out:
                counts[2]+=1
                assert set(out)=={G}
                six[spell(w)]=str(out[G])
            plus(out,compose(cols,1,2,w))
            plus(out,compose(cols,2,1,w))
            assert not out,(w,out)
    return counts,dict(sorted(six.items()))


def powers(J):
    deg=basis(J)
    cols=columns(deg)
    counts,six=nil(deg,cols)
    if J==8:
        h=((0,0),)*5+((1,1),(3,0),(5,1))
        assert cols[h][3]=={((5,1),(5,3),(5,4)):one/1470}
        assert compose(cols,3,0,((0,0),)*5+((1,2),(3,0)))=={((5,1),(5,3),(5,4)):-one/735}
    return deg,cols,counts,six


def rank(deg,cols,f,level):
    # Echelon in a single increasing source filtration, maximal target count first.
    tab={}
    counts=Counter()
    for w in sorted(deg,key=lambda w:(deg[w],len(cols[w][0]),w)):
        r,a=deg[w]
        if level:
            v=plus(dict(cols[w][0]),nonzero_level(w))
        else:
            v={k:c for i,row in enumerate(cols[w]) if i<2 or (r==2 and a<=6)
               for k,c in row.items()}
        v={k:x for k,c in v.items() if (x:=c%f)}
        while v:
            lead=max(v,key=lambda k:(deg[k][1],k))
            if lead not in tab:
                g,inv,_=v[lead].xgcd(f)
                assert g==one
                tab[lead]={k:(c*inv)%f for k,c in v.items()}
                counts[r,a,a-deg[lead][1]]+=1
                break
            t=-v[lead]
            for k,c in tab[lead].items():
                y=(v.get(k,0)+c*t)%f
                if y:
                    v[k]=y
                elif k in v:
                    del v[k]
    return counts


def spell(w):
    return " ".join(names[k]+"_"+str(d) for k,d in w)


def replay(J,base,checked):
    deg,cols,counts,six=powers(J)
    assert counts==checked["nilpotency"]
    assert len(deg)=={7:1160,8:2412}[J]
    cases={c["factor"]:c for c in base["cases"]}
    size = Counter(deg.values())
    def survivor(numbers):
        h=size.copy()
        for (r,a,t),n in numbers.items():
            h[r,a]-=n
            h[r+1,a-t]-=n
        assert min(h.values())>=0
        return {k:n for k,n in sorted(h.items()) if n}
    def series(h):
        return [sum(n for (r,a),n in h.items() if r==j) for j in range(6)]
    factors={}
    for row in checked["results"]:
        label=row["factor"]
        lower=cases.get(label,cases["generic"])
        f=P(list(map(int,label.split(","))))
        q=rank(deg,cols,f,False)
        k=series(survivor(rank(deg,cols,f,True)))
        h=survivor({key:n for key,n in q.items() if key[2]<=2})
        assert series(h)==lower["E3"] and k==lower["K"]
        assert {(r,a):n for (r,a),n in h.items() if a>=4}=={
            tuple(map(int,key.split(","))):n for key,n in lower["high"].items()}
        def interval(a,b):
            return sum(n for (r,i,t),n in q.items()
                       if r==2 and i%2==a%2 and i<=a and i-t>=b)
        for key,n in row["ranks"].items():
            assert interval(*map(int,key.split(",")))==n
        jumps=[q[2,a,t] for a,t in ((4,4),(5,4),(6,4),(6,6))]
        assert jumps==[int(label=="-2,1"),0,0,0]
        assert list(row["d4"].values())+[row["d6"]]==jumps
        final=series(h)
        for r in (2,3):
            final[r]-=sum(jumps)
        assert final==row["Einf"] and final[2]-k[2]==final[3]-k[3]==row["defect"]
        factors[label]=dict(Einf=final,nonzero=k,direct_pivots=jumps,
                            interval_tests=len(row["ranks"]),defect=row["defect"])
    assert len(factors)==5
    answer=dict(spin=J,words=len(deg),nilpotency=counts,sixth_classical=six,fields=factors)
    if J==8:
        w=((0,0),)*5+((1,1),(3,0),(5,1))
        answer["direct_fourth"]={spell(k):str(c) for k,c in sorted(cols[w][2].items())}
    return answer


if __name__=="__main__":
    lowpages=json.loads((DIR/"level_eight.json").read_text())
    checked=json.loads((DIR/"special_fourth.json").read_text())["spins"]
    print(json.dumps([replay(a["J"],a,b) for a,b in zip(lowpages,checked,strict=True)],indent=2))
