"""Exact second-current controls on the six-loop subdivided bipartite core.

Run: python k34_second.py /path/to/pinned/checkout --quick
All scripts require Python standard library only. --quick evaluates the new
coalesced-source coefficient and the ten raw-integrand controls. With no mode
flag, evaluate all archived controls; --case N selects a single case.
Use --axis-even to reproduce the exact finite-source evaluation.
"""
from argparse import ArgumentParser
from hashlib import sha256
from functools import lru_cache
from pathlib import Path
from time import perf_counter

PIN = "a2a2f09724735498075b8050a9ec0b02d33f87c7"
FILES = {
    "code/htk/linalg.py": "c885562ac45d4aa00ea2d493fb18e2fb14bbfc1a14b950f47528ea7adbfc51f7",
    "code/htk/graph.py": "527bec2123e55ce9eaaab607ce8c4e1b3d8edc280cf6cc2cabea93fe1ca8bb03",
    "explore/circuit-general/cores/halfq.py": "02f4141c71ad71806477b10658d48cc3c756088c6603e34e8e4adfc52afbe645",
    "explore/circuit-general/cores/odd_three_point.py": "7b1d21d048f4b3dc5471498a3d61d52a3d4f801d3e7f127cb7abc94e6f45d16e",
    "explore/circuit-general/subdivided-bipartite/kernel.py": "2c2d9a2425f03c3eb6306779049556da8dff71d8eec9d739c22154a37b13908b",
}

def read_pinned(root, path):
    data = (root / path).read_bytes()
    require(sha256(data).hexdigest() == FILES[path],
            "source digest mismatch at " + path + " (expected " + PIN + ")")
    return data.decode("utf-8")

def require(condition, message):
    if not condition:
        raise ArithmeticError(message)

def bootstrap(root, source_reader=read_pinned):
    for i, path in enumerate(FILES):
        source=source_reader(root,path)
        if i==1:
            source=source.replace("from .linalg import det, perm_sign","")
        elif i==2:
            source=source.split("\ndef G2q")[0].replace("\nimport prop","")
        elif i==3:
            source=source.replace("from halfq import gamma","")
        elif i==4:
            bad=("from flint ","HERE =","sys.path[","from htk","from odd_three_point","CONTEXT =")
            source="\n".join(line for line in source.splitlines() if not line.startswith(bad))
            source=source.replace("int(fmpz_mat([[row[e] for e in cols] for row in cycles]).det())",
                                  "int(det([[row[e] for e in cols] for row in cycles]))")
            source=source.replace("return F(int(value.p), int(value.q))","return F(value)")
        exec(compile(source,path,"exec"),globals())
@lru_cache(maxsize=None)
def marked_local(pattern, degree, extra):
    """Conditional Gaussian at one satellite. Kinds 0,1,2 are real, holomorphic and source."""
    slots = tuple((kind,i) for i,kind in enumerate(pattern) if kind >= 0) + tuple((1,i) for i in extra) + ((2,None),)*degree
    terms = Counter()
    def expand(slots, powers, ell, projections, weight):
        if not slots:
            terms[powers,ell,projections] += weight
            return
        (kind,i), rest = slots[0],slots[1:]
        # A leg has mean sum_j g_j/G (X_i-X_j). A source has mean sum_j g_j X_j/G.
        for j in range(3):
            if j == i:
                continue
            p = add_at(powers,j)
            if i:
                expand(rest,p,ell+1,add_at(projections,2*kind+i-1),weight)
            if j:
                sign = 1 if kind == 2 else -1
                expand(rest,p,ell+1,add_at(projections,2*kind+j-1),sign*weight)
        for pos,(other,_) in enumerate(rest):
            if kind == other == 0:
                factor = F(1,2)
            elif {kind,other} == {1,2}:
                factor = -1
            else:
                continue
            expand(rest[:pos]+rest[pos+1:],powers,ell+1,projections,factor*weight)
    expand(slots,(0,0,0),0,(0,)*6,F(1,factorial(degree)))
    return {k:v for k,v in terms.items() if v}




from functools import lru_cache
from collections import Counter
def filt(d):
    return {k:v for k,v in d.items() if v}
def mul(a,b):
    out=Counter()
    for p,x in a.items():
        for q,y in b.items():
            out[tuple(i+j for i,j in zip(p,q))]+=x*y
    return filt(out)
@lru_cache(maxsize=None)
def added_star(pattern,degree,extra):
    out=Counter()
    for (powers,ell,projections),weight in marked_local(pattern,degree,extra).items():
        beta=tuple(F(1,2)+int(kind>=0)+extra.count(i)+p for i,(kind,p) in enumerate(zip(pattern,powers)))
        q=F(3,2)+ell
        assert max(beta)<q and sum(beta)>q, (beta,q)
        for side,v in star(beta,q).items():
            out[side+projections]+=weight*v
    return filt(out)
class Proxy(dict):
    def terms(self):
        return self.items()

from math import lcm
B=128
def enckey(k):
    return sum(x*B**i for i,x in enumerate(k))
def dekey(n):
    out=[]
    for i in range(10):
        a=(n+B//2)%B-B//2
        n=(n-a)//B
        out.append(a)
    assert n==0
    return tuple(out)
def intmul(a,b):
    c={}
    for p,x in a.items():
        if not x: continue
        for q,y in b.items():
            k=p+q
            c[k]=c.get(k,0)+x*y
    return filt(c)
@lru_cache(maxsize=128)
def intstar(p,d,e):
    a=added_star(p,d,e)
    D=lcm(*(x.denominator for x in a.values()))
    bounds=tuple(max((abs(k[i]) for k in a),default=0) for i in range(10))
    return {enckey(k):int(x*D) for k,x in a.items()},D,bounds

@lru_cache(maxsize=1)
def pattern_matrix():
    rows=[]
    for top,sign in tree_pairs(CORE):
        ps=tuple(tuple(-1 if i*4+j==0 else int(i*4+j not in top)
                       for i in range(3)) for j in range(4))
        rows.append((ps,sign))
    left=sorted({ps[:2] for ps,_ in rows})
    right=sorted({ps[2:] for ps,_ in rows})
    M=[[0]*len(right) for _ in left]
    for ps,sgn in rows:
        M[left.index(ps[:2])][right.index(ps[2:])]+=sgn
    cols=[]; row_index=[]; N=[]
    for i,col in enumerate(zip(*M)):
        if not cols:
            defect=col
        else:
            weights=solve(N,[[col[j]] for j in row_index])
            defect=[a-sum(M[j][k]*v[0] for k,v in zip(cols,weights))
                    for j,a in enumerate(col)]
        if any(defect):
            row_index.append(next(j for j,r in enumerate(defect) if r))
            cols.append(i)
            N=[[M[j][k] for k in cols] for j in row_index]
    F0=[[row[i] for i in cols] for row in M]
    G0=solve(N,[M[j] for j in row_index])
    require((len(rows),len(left),len(right),len(cols))==(108,15,30,6),
            "complementary tree contraction shape")
    require(matmul(F0,G0)==M,"rank-six contraction identity")
    vals=tuple(F(x) for row in G0 for x in row)
    D=lcm(*(v.denominator for v in vals))
    return left,right,F0,[[int(v*D) for v in row] for row in G0],D,rows

def star_integers(patterns,d,e):
    items={p:intstar(p,d,e) for p in patterns}
    common=lcm(*(c for _,c,_ in items.values()))
    bounds=tuple(max(bb[i] for _,_,bb in items.values()) for i in range(10))
    return {p:{k:v*(common//c) for k,v in a.items()} for p,(a,c,_) in items.items()},common,bounds

def lincomb(xs,coeffs):
    out=Counter()
    for x,v in zip(xs,coeffs):
        if not v: continue
        for k,a in x.items():
            out[k]+=a*v
    return filt(out)

def contractions(degrees,edges,literal=False):
    extras=[tuple(i for i,v in edges if v==j) for j in range(3,7)]
    left,right,F0,G0,scale,rows=pattern_matrix()
    k1,k2,*ds=degrees
    fixed=(0,)*8+(k1,k2)
    shifts=enckey(fixed)
    banks=[]; denominator=factorial(k1)*factorial(k2)
    bounds=list(fixed)
    for j,(d,e) in enumerate(zip(ds,extras)):
        bank,c,b=star_integers({ps[j] for ps,_ in rows},d,e)
        banks.append(bank); denominator*=c
        for i,v in enumerate(b):
            bounds[i]+=v
    require(max(bounds)<B//2,"packed exponent limit")
    out=Counter()
    if literal:
        for ps,sgn in rows:
            term={0:sgn}
            for j,p in enumerate(ps):
                term=intmul(term,banks[j][p])
            out.update(term)
    else:
        L=[intmul(banks[0][a],banks[1][b]) for a,b in left]
        R=[intmul(banks[2][c],banks[3][d]) for c,d in right]
        denominator*=scale
        for weights,row in zip(zip(*F0),G0):
            out.update(intmul(lincomb(L,weights),lincomb(R,row)))
    return {dekey(k+shifts):F(v,denominator) for k,v in out.items() if v}

def fast(degrees,edges):
    integ=contractions(degrees,edges)
    print('contracted',degrees,edges,len(integ),flush=True)
    groups=derivative_groups(Proxy(integ),(0,)*10)
    m0=reduced_moments(groups); m1=reduced_moments(groups,True)
    a=integrate_moments(m0)
    assert a==integrate_moments(m1)
    print(degrees,edges,'group_n',len(groups),'moments',len(m0),len(m1),'value',*[str(x) for x in a],flush=True)
    return a

def exact_time(seed,degrees,edges):
    times=tuple(F(e*seed+2,(e+seed)%4+1) for e in range(1,13))
    gs=[1/t for t in times]
    B=[[int(v==a)-int(v==b) for v in range(1,7)] for a,b in CORE]
    L=[[sum(g*r[i]*r[j] for g,r in zip(gs,B)) for i in range(6)] for j in range(6)]
    V=inverse(L)
    gv=[[g*sum(r[i]*V[i][j] for i in range(6)) for j in range(6)] for r,g in zip(B,gs)]
    cov=[[sum(gv[e][j]*B[f][j]*gs[f] for j in range(6))/2 for f in range(12)] for e in range(12)]
    @lru_cache(maxsize=None)
    def wick(ps):
        if not ps: return F(1)
        return sum(cov[ps[0]][e]*wick(ps[1:i]+ps[i+1:]) for i,e in enumerate(ps[1:],1))
    marks=tuple(CORE.index(e) for e in edges)
    coeff=F(0)
    def degree_of_product(es,d):
        p={(0,)*6:F(1)}
        for e in es:
            out=Counter()
            for key,x in p.items():
                for j,v in enumerate(key):
                    if v<d[j]: out[add_at(key,j)]+=x*gv[e][j]
            p=filt(out)
        return p.get(d,0)
    for top,sign in tree_pairs(CORE):
        hol=tuple(e for e in range(1,12) if e not in top)+marks
        coeff+=sign*wick(top)*degree_of_product(hol,degrees)
    G=[sum(gs[j::4]) for j in range(4)]
    sides=[sum(gs[4*((i+1)%3)+j]*gs[4*((i+2)%3)+j]/G[j] for j in range(4)) for i in range(3)]
    determinant=sides[0]*sides[1]+sides[0]*sides[2]+sides[1]*sides[2]
    @lru_cache(maxsize=None)
    def sat(j,pt,d,xs):
        out=Counter()
        for (powers,ell,proj),v in marked_local(pt,d,xs).items():
            out[proj]+=v*prod(g**k for g,k in zip(gs[j::4],powers))/G[j]**ell
        return filt(out)
    total=Counter()
    k1,k2,*ds=degrees
    for top,sign in tree_pairs(CORE):
        term={(0,)*4+(k1,k2):F(sign,factorial(k1)*factorial(k2))}
        for j,d in enumerate(ds):
            pt=tuple(-1 if i*4+j==0 else int(i*4+j not in top) for i in range(3))
            ex=tuple(i for i,b in edges if b==j+3)
            term=mul(term,sat(j,pt,d,ex))
        total.update(term)
    right=F(0)
    for proj,w in filt(total).items():
        right+=w*sum(c*prod(s**x for s,x in zip(sides,gp))/determinant**sum(gp)
                     for gp,c in terminal_wick(proj).items())
    right*=prod(gs[1:])*prod(gs[e] for e in marks)
    assert coeff==right and coeff
    print('independent grounded inverse exact',seed,degrees,edges, str(coeff),flush=True)


def character_checks():
    def trace(power,cycles):
        values=[1]+[0]*power
        for step in cycles:
            for p in range(step,power+1):
                values[p]+=values[p-step]
        return values[power]
    terms=[
        (1,(1,)*6,(1,)*6),(1,(1,1,1,1,2),(2,2,2)),
        (-3,(1,1,1,1,2),(1,1,2,2)),(-3,(1,1,2,2),(2,2,2)),
        (2,(1,1,1,3),(3,3)),(2,(1,2,3),(6,)),
    ]
    totals=[sum(k*trace(m+5,s)*trace(m,c) for k,s,c in terms)//12 for m in range(7)]
    require(totals==[8,166,1156,5440,19656,60158,162739],"Molien check")
    groups=[]
    for t in (0,1):
        for p in permutations((4,5,6)):
            groups.append(((0,1+t,2-t,3)+p,perm_sign(tuple(i-4 for i in p))))
    def compositions(n,d):
        if d==1:
            yield (n,)
        else:
            for a in range(n+1):
                for rest in compositions(n-a,d-1):
                    yield (a,)+rest
    ds=list(compositions(7,6))
    pair_reps=[((1,4),(1,4)),((1,4),(1,5)),((1,4),(2,4)),((1,4),(2,5))]
    reduced=[]
    for word in pair_reps:
        stab=[(p,sgn) for p,sgn in groups if tuple(sorted((p[i],p[j]) for i,j in word))==word]
        unseen=set(ds); count=0
        while unseen:
            d=min(unseen)
            orbit=[(tuple(d[p[j]-1] for j in range(1,7)),sgn) for p,sgn in stab]
            unseen.difference_update(q for q,_ in orbit)
            count+=not any(q==d and sgn<0 for q,sgn in orbit)
        reduced.append(count)
    require(reduced==[296,296,188,376],"explicit stabilizer check")
    print("two independent signed counts",totals,reduced)

def run(args, source_reader=read_pinned):
    bootstrap(args.root, source_reader)
    character_checks()
    mixed=((1,4),(2,5))
    cases=[
        ((1,1,0,0,1,2),(),("391/6237","-527/83160")),
        ((7,0,0,0,0,0),mixed,("53819/56133000","-118/1216215")),
        ((4,3,0,0,0,0),mixed,("-54878/91216125","1901/31135104")),
        ((5,0,0,0,0,2),((1,4),(1,4)),("-4778790221/40864824000","8199221/691891200")),
        ((6,0,0,0,1,0),((1,4),(1,5)),("6887581/10216206000","-426277/6227020800")),
        ((6,0,0,0,0,1),((1,4),(2,4)),("71578603/2128376250","-44203/12972960")),
        ((5,0,2,0,0,0),mixed,("227152993/9729720000","-4907633/2075673600")),
    ]
    require(__debug__,"run without -O")
    tick=perf_counter()
    if args.case is None:
        for seed in (1,3):
            for d,w,_ in cases[1:6]:
                exact_time(seed,d,w)
    indices=[args.case] if args.case is not None else ([1] if args.quick else list(range(len(cases))))
    for i in indices:
        d,w,expected=cases[i]
        start=perf_counter()
        answer=fast(d,w)
        require(answer==tuple(map(F,expected)),"integrated coefficient mismatch")
        print("checkpoint",i,"seconds",round(perf_counter()-start,3),flush=True)
    if args.quick:
        d,w,_=cases[1]
        require(contractions(d,w)==contractions(d,w,literal=True),"literal 108-term contraction disagreement")
        print("rank-six and literal contraction coefficientwise equal",flush=True)
    p,q=map(F,cases[1][2])
    require(p/(-q)>F(22,7)**2,"coalesced nonvanishing sign check")
    if args.axis_even:
        d4=((3,0,4,0,0,0),mixed,("87016373/1250964000","-23038121/3269185920"))
        d6=((1,0,6,0,0,0),mixed,("8753131/6254820000","-82741/583783200"))
        axis=[cases[1],cases[6],d4,d6]
        coeff=[]
        for j,(d,w,expected) in enumerate(axis):
            start=perf_counter()
            if j:
                for seed in (1,3):
                    exact_time(seed,d,w)
            result=fast(d,w)
            require(result==tuple(map(F,expected)),"axis integrated coefficient mismatch")
            coeff.append(result)
            print("axis checkpoint",2*j,"seconds",round(perf_counter()-start,3),flush=True)
        from math import comb
        weights=[sum(F(comb(m,k),k+1)*F(-1,2)**(m-k) for k in range(m+1)) for m in (0,2,4,6)]
        require(weights==[1,F(1,12),F(1,80),F(1,448)],"shift integration check")
        ans=tuple(sum(v[k]*weight for v,weight in zip(coeff,weights)) for k in range(2))
        require(ans==(F(1175947543,311351040000),-F(66683819,174356582400)),"finite-source result")
        # Machin's identity and the indicated alternating arctan bounds give pi < bound.
        bound=16*(F(1,5)-F(1,3*5**3)+F(1,5*5**5))-4*(F(1,239)-F(1,3*239**3))
        require(bound<F(1571,500) and ans[0]/(-ans[1])>F(1571,500)**2,"finite sign")
        print("finite sources (-3/2,1,0,-1/2,0,0,0,1); nonzero channels",*map(str,ans))
    print("total seconds",round(perf_counter()-tick,3),flush=True)

if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("--quick",action="store_true")
    parser.add_argument("--case",type=int,choices=range(7))
    parser.add_argument("--axis-even",action="store_true")
    run(parser.parse_args())
