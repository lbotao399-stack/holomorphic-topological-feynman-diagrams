"""Exact mixed second-current transfer from subdivided K3,4 to K3,5.

Put next to k34_second.py and run python -B k3m_probe.py /path/to/pinned/root.
The coefficient is [lambda1^8 mu03 mu04] of the original K3,5 kernel
with word y15*y26, in the split-segments-first oriented order.
"""
from pathlib import Path
from argparse import ArgumentParser
import k34_second as base

def use_base(root):
    base.bootstrap(root)
    names=("F det inverse Graph perm_sign combinations permutations product prod factorial lcm "
           "perf_counter Counter lru_cache matmul solve require marked_local star filt "
           "enckey B intmul lincomb dekey Proxy derivative_groups reduced_moments "
           "integrate_moments add_at").split()
    globals().update((name,getattr(base,name)) for name in names)

# Definitions below need the decorator before staged imports.
from functools import lru_cache

from itertools import combinations
@lru_cache(maxsize=2)
def table(m):
    core=tuple((i,j) for i in range(3) for j in range(3,3+m))
    split=tuple(range(m-3)); h0=split[0]; sr=split[1:]
    graph=Graph(m+3,core)
    n=graph.loops; C=graph.cycle_matrix()
    ordinary=tuple(e for e in range(len(core)) if e!=h0)
    cp={e:eidx+len(split) for eidx,e in enumerate(ordinary)}
    @lru_cache(maxsize=8192)
    def minor(w):
        return int(det([[row[e] for e in w] for row in C]))
    rows=[]
    pool=tuple(e for e in ordinary if e not in sr)
    for e_set in combinations(pool,n-len(sr)):
        top=tuple(sorted(e_set+sr))
        a=minor(top)
        if not a: continue
        tail=tuple(e for e in ordinary if e not in top)
        hol=split+tail
        b=minor(hol)
        if not b: continue
        order=tuple(cp[e] for e in top)+tuple(range(len(split)))+tuple(cp[e] for e in tail)
        sign=perm_sign(order)*a*b
        ps=tuple(tuple(-1 if i*m+j==h0 else int(i*m+j not in top) for i in range(3))
                 for j in range(m))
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
    require(matmul(F0,G0)==M,"rank contraction identity")
    print("table",m,len(rows),len(left),len(right),len(cols),flush=True)
    vals=tuple(F(x) for row in G0 for x in row)
    D=lcm(*(v.denominator for v in vals))
    return left,right,F0,[[int(v*D) for v in row] for row in G0],D,rows
@lru_cache(maxsize=128)
def starred(p,d,ex,virt_r):
    out=Counter()
    for (powers,ell,projections),weight in marked_local(p,d,ex).items():
        beta=tuple(F(1,2)+int(kind>=0)+ex.count(i)+k-int(i==virt_r)
                   for i,(kind,k) in enumerate(zip(p,powers)))
        q=F(3,2)+ell
        require(0<min(beta) and max(beta)<q and sum(beta)>q,"star domain")
        for side,v in star(beta,q).items():
            out[side+projections]+=weight*v
    out=filt(out)
    D=lcm(*(v.denominator for v in out.values()))
    bounds=tuple(max((abs(k[i]) for k in out),default=0) for i in range(10))
    return {enckey(k):int(x*D) for k,x in out.items()},D,bounds
def calc(m,mode):
    left,right,F0,G0,scale,rows=table(m)
    x=m-3; d=(m+3,0)+(0,)*m; start=perf_counter()
    marks=((1,m-3+3),(2,m-3+4))
    extras=[tuple(i for i,w in marks if w==j+3) for j in range(m)]
    fixed=(0,)*8+d[:2]; shift=enckey(fixed)
    banks=[]; denom=factorial(d[0])*factorial(d[1])
    bounds=list(fixed)
    for j in range(m):
        rowsj={ps[j]:starred(ps[j],d[j+2],extras[j],0 if 0<j<x else -1) for ps,_ in rows}
        scalej=lcm(*(v[1] for v in rowsj.values()))
        banks.append({p:{k:v*(scalej//scale0) for k,v in a.items()}
                      for p,(a,scale0,_) in rowsj.items()})
        denom*=scalej
        for i in range(10):
            bounds[i]+=max(b[i] for _,_,b in rowsj.values())
    require(max(bounds)<B//2,"packed exponent limit")
    def monomials(patterns,offset):
        term={0:1}
        for i,p in enumerate(patterns,offset):
            term=intmul(term,banks[i][p])
        return term
    def contract():
        ans=Counter()
        if mode=='literal':
            for p,sgn in rows:
                ans.update({k:sgn*v for k,v in monomials(p,0).items()})
        else:
            L=[monomials(p,0) for p in left]
            R=[monomials(p,2) for p in right]
            for weights,row in zip(zip(*F0),G0):
                ans.update(intmul(lincomb(L,weights),lincomb(R,row)))
        return ans
    out=contract()
    if mode!='literal':
        denom*=scale
    term={dekey(k+shift):F(v,denom) for k,v in out.items() if v}
    print('contraction',m,len(term),perf_counter()-start,flush=True)
    if mode=='polynomial':
        return term
    groups=derivative_groups(Proxy(term),(0,)*10)
    m0=reduced_moments(groups); m1=reduced_moments(groups,True)
    a=integrate_moments(m0); b=integrate_moments(m1)
    print('attempt',m,len(m0),len(m1),*map(str,a),*map(str,b),perf_counter()-start,flush=True)
    require(a==b,"dimension raise")
    return a



def ground_rational(edges,times):
    nv=max(max(p) for p in edges)+1
    B=[[int(v==a)-int(v==b) for v in range(1,nv)] for a,b in edges]
    gs=[1/t for t in times]
    L=[[sum(g*r[i]*r[j] for g,r in zip(gs,B)) for i in range(nv-1)] for j in range(nv-1)]
    V=inverse(L)
    gv=[[g*sum(r[i]*V[i][j] for i in range(nv-1)) for j in range(nv-1)] for r,g in zip(B,gs)]
    cov=[[sum(gv[e][j]*B[f][j]*gs[f] for j in range(nv-1))/2 for f in range(len(edges))]
         for e in range(len(edges))]
    @lru_cache(maxsize=None)
    def wick(ps):
        if not ps: return F(1)
        return sum(cov[ps[0]][e]*wick(ps[1:i]+ps[i+1:]) for i,e in enumerate(ps[1:],1))
    return gv,wick
def test_point(m,seed):
    core=tuple((i,j) for i in range(3) for j in range(3,3+m))
    x=m-3;spl=tuple(range(x)); n=Graph(m+3,core).loops
    times=tuple(F(i*seed+2,(i+seed)%4+1) for i in range(1,len(core)+1))
    times=(F(1),)+times[1:]
    marks=tuple(core.index(e) for e in ((1,m),(2,m+1)))
    C=Graph(m+3,core).cycle_matrix()
    @lru_cache(maxsize=None)
    def minor(cols):
        old=set(cols)
        if len(old)!=len(cols): return 0
        par=list(range(m+3))
        def get(i):
            while par[i]!=i:
                i=par[i]
            return i
        for e,(a,b) in enumerate(core):
            if e in old: continue
            a=get(a); b=get(b)
            if a==b: return 0
            par[a]=b
        return int(det([[row[e] for e in cols] for row in C]))

    def coefficient(indices,current,mon,cols):
        p={(0,)*len(mon):F(1)}
        for e in indices:
            out=Counter()
            for k,v in p.items():
                for j,a in enumerate(k):
                    if a<mon[j]: out[add_at(k,j)]+=v*current[e][cols[j]]
            p=filt(out)
        return p.get(mon,0)
    gv,wick=ground_rational(core,times)
    ordinary=tuple(e for e in range(len(core)) if e!=0)
    cp={e:i+x for i,e in enumerate(ordinary)}
    pool=tuple(e for e in ordinary if e not in spl)
    red=F(0)
    for es in combinations(pool,n-(x-1)):
        top=tuple(sorted(es+spl[1:]))
        a=minor(top)
        if not a: continue
        tail=tuple(e for e in ordinary if e not in top)
        b=minor(spl+tail)
        if not b: continue
        p=tuple(cp[e] for e in top)+tuple(range(x))+tuple(cp[e] for e in tail)
        factor=prod(gv[e][0] for e in tail+marks)
        red+=perm_sign(p)*a*b*wick(top)*factor
    portions=[F(seed+j+1,seed+j+3) for j in spl]
    split_edges=tuple(e for j in spl for e in ((0,m+3+j),(m+3+j,core[j][1])))
    orig=split_edges+tuple(e for j,e in enumerate(core) if j not in spl)
    lift=tuple(j for j in spl for _ in (0,1))+tuple(j for j in range(len(core)) if j not in spl)
    newtimes=tuple(t for j,a in enumerate(portions) for t in (times[j]*a,times[j]*(1-a)))+times[x:]
    gv0,wick0=ground_rational(orig,newtimes)
    marks0=tuple(orig.index(core[e]) for e in marks)
    val=F(0)
    for selected in product(*(range(2*j,2*j+2) for j in range(1,x))):
      for remaining in combinations((1,)+tuple(range(2*x,len(orig))),n-x+1):
        top=selected+remaining

        a=minor(tuple(lift[e] for e in top))
        if not a: continue
        hol=tuple(e for e in range(1,len(orig)) if e not in top)
        b=minor(tuple(lift[e] for e in hol))
        if not b: continue
        sg=perm_sign(tuple(e-1 for e in top+hol))
        factor=coefficient(hol+marks0,gv0,(m+3,)+(1,)*x,(0,)+tuple(m+2+j for j in spl))
        val+=sg*a*b*wick0(top)*factor
    print('raw ratio',m,seed,val/newtimes[0]/red if red else None,flush=True)
    require(val/newtimes[0]==(-1)**(x*(x-1)//2)*red and red,"original to virtual chart sign/scale")
    print("raw original split check",m,seed,"raw_chart",*[str(z) for z in (val,newtimes[0],red)],flush=True)


def replay():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("--literal",action="store_true")
    args=parser.parse_args()
    use_base(args.root)
    start=perf_counter()
    for m in (4,5):
        for seed in (1,3):
            test_point(m,seed)
        a=calc(m,"literal" if args.literal else "fast")
        split=m-3
        factor=(-1)**(split*(split-1)//2)
        physical=tuple(factor*v for v in a)
        expected=(("53819/56133000","-118/1216215") if m==4 else
                  ("3042336389/8249586345000","-14681/392837445"))
        require(physical==tuple(map(F,expected)),"integrated reference")
        print("original kernel coefficient",m,*map(str,physical),flush=True)
    print("complete in seconds",round(perf_counter()-start,3),flush=True)

if __name__=="__main__":
    replay()
