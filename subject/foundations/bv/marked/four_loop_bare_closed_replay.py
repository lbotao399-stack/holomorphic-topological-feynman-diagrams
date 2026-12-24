from itertools import combinations,permutations
from fractions import Fraction

def parity(p):
    return (-1)**sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p)))
def cycle_lengths(p):
    unseen=set(range(len(p))); out=[]
    while unseen:
        j=min(unseen); n=0
        while j in unseen:
            unseen.remove(j); n+=1; j=p[j]
        out.append(n)
    return out
def red_sym(cycles,d):
    a=[1]+[0]*d
    for c in cycles:
        for j in range(c,d+1): a[j]+=a[j-c]
    return a[d]-(a[d-1] if d else 0)
def enum(n):
    pairs=list(combinations(range(n),2))
    pos={e:i for i,e in enumerate(pairs)}
    maps=[(p,tuple(pos[tuple(sorted((p[u],p[v])))] for u,v in pairs)) for p in permutations(range(n))]
    subs=[(2*k-3,sum(1<<pos[e] for e in combinations(S,2)))
          for k in range(2,n) for S in combinations(range(n),k)]
    seen=set()
    out=[]
    for inds in combinations(range(len(pairs)),2*n-3):
        b=sum(1<<i for i in inds)
        if b in seen or any((b&mask).bit_count()>cap for cap,mask in subs): continue
        aut=[]
        for p,m in maps:
            mapped=tuple(m[j] for j in inds)
            bm=sum(1<<i for i in mapped)
            seen.add(bm)
            if bm==b:
                aut.append((parity(mapped),cycle_lengths(p)))
        d=n-2
        mult=Fraction(sum(s*red_sym(c,d) for s,c in aut),len(aut))
        assert mult.denominator==1 and mult>=0
        E=[pairs[j] for j in inds]
        deg=tuple(sorted(sum(j in e for e in E) for j in range(n)))
        out.append((len(aut),mult.numerator,E,deg))
    return sorted(out)

def cell_partition(n,E):
    adj=[set() for _ in range(n)]
    for a,b in E: adj[a].add(b); adj[b].add(a)
    c=tuple(map(len,adj))
    while True:
        sig=[(c[v],tuple(sorted(c[w] for w in adj[v]))) for v in range(n)]
        ids={key:i for i,key in enumerate(sorted(set(sig)))}
        d=tuple(ids[s] for s in sig)
        if d==c: break
        c=d
    return [tuple(v for v in range(n) if c[v]==i) for i in sorted(set(c))]
def canonical(n,E):
    E=tuple(sorted(tuple(sorted(e)) for e in E))
    cells=cell_partition(n,E)
    best=None
    for blocks in product(*(tuple(permutations(C)) for C in cells)):
        order=tuple(v for C in blocks for v in C)
        p=[0]*n
        for new,old in enumerate(order): p[old]=new
        mapped=tuple(sorted(tuple(sorted((p[x],p[y]))) for x,y in E))
        if best is None or mapped<best: best=mapped
    return best
def autmult(n,E):
    cells=cell_partition(n,E)
    pos={e:i for i,e in enumerate(E)}
    t=[]
    for blocks in product(*(tuple(permutations(C)) for C in cells)):
        p=list(range(n))
        for C,D in zip(cells,blocks):
            for u,v in zip(C,D): p[u]=v
        maps=[tuple(sorted((p[x],p[y]))) for x,y in E]
        if all(e in pos for e in maps):
            t.append((parity([pos[e] for e in maps]),cycle_lengths(p)))
    q=Fraction(sum(s*red_sym(c,n-2) for s,c in t),len(t))
    assert q.denominator==1 and q>=0
    return len(t),q.numerator
from itertools import product

import numpy as np, random
from itertools import combinations_with_replacement
P=1000003
from math import isqrt
assert all(P%j for j in range(2,isqrt(P)+1))
def canmap(n,E):
    E=tuple(sorted(tuple(sorted(e)) for e in E))
    cells=cell_partition(n,E)
    best=None
    for blocks in product(*(tuple(permutations(C)) for C in cells)):
        order=tuple(v for C in blocks for v in C)
        p=[0]*n
        for new,old in enumerate(order):p[old]=new
        mapped=tuple(sorted(tuple(sorted((p[x],p[y]))) for x,y in E))
        if best is None or mapped<best: best=mapped; bp=tuple(p)
    return best,bp
def grow(G,n):
    H=set();t=n-1
    for E in G:
        for a,b in combinations(range(t),2):H.add(canonical(n,(*E,(a,t),(b,t))))
        for a,b in E:
            F=tuple(e for e in E if e!=(a,b))
            for c in range(t):
                if c!=a and c!=b:H.add(canonical(n,(*F,(a,t),(b,t),(c,t))))
    return H
def autos(n,E):
    cells=cell_partition(n,E)
    pos={e:i for i,e in enumerate(E)}
    for blocks in product(*(tuple(permutations(C)) for C in cells)):
        p=list(range(n))
        for C,D in zip(cells,blocks):
            for u,v in zip(C,D):p[u]=v
        maps=[tuple(sorted((p[x],p[y]))) for x,y in E]
        if all(e in pos for e in maps): yield p,parity([pos[e] for e in maps])
def wedge_order(actual,desired):
    d={tuple(sorted(e)):i for i,e in enumerate(desired)}
    return parity([d[tuple(sorted(e))] for e in actual])
def multitheta_order(n,E):
    deg=[sum(v in e for e in E) for v in range(n)]
    highs=[v for v in range(n) if deg[v]==n-1]
    if len(highs)!=2:return None
    r,x=highs
    lows=[v for v in range(n) if v not in highs]
    order=[(x,r)]+[(u,v) for y in lows for u,v in ((y,r),(x,y))]
    return order,lows,wedge_order(E,order)
def quotient(n,E,S):
    S=set(S);r=min(S)
    ref=sorted(set(range(n))-S|{r})
    new={v:ref.index(v) for v in ref}
    q=tuple(new[r] if v in S else new[v] for v in range(n))
    ext=[(u,v) for u,v in E if not (u in S and v in S)]
    Q=[(q[u],q[v]) for u,v in ext]
    if len({tuple(sorted(e)) for e in Q})!=len(Q):return
    C=tuple(sorted(tuple(sorted(e)) for e in Q))
    class Holder:
      def __len__(self):return n-len(S)+1
    # sparse check directly
    N=n-len(S)+1
    if len(C)!=2*N-3:return
    for k in range(2,N):
        for W in combinations(range(N),k):
            W=set(W)
            if sum(u in W and v in W for u,v in C)>2*k-3:return
    return q,ext,Q,C
def ind_sign(E,S):
    idx=[j for j,(u,v) in enumerate(E) if u in S and v in S]
    return (-1)**sum(j-i for i,j in enumerate(idx))
def lamvec(lam,q):
    z=[0]*(max(q)+1)
    for i,j in enumerate(q):z[j]=(z[j]+lam[i])%P
    return z
def permsource(lam,p):
    z=[0]*len(lam)
    for i,j in enumerate(p):z[j]=lam[i]
    return z
def known(E,lam):
    data=multitheta_order(len(lam),E)
    if data is None:return None
    _,lows,sgn=data
    out=2*sgn*pow(len(lam)-1,-1,P)
    for v in lows:out=out*lam[v]%P
    return out%P
G={((0,1),)}
allG={2:G}
for n in range(3,8):
    G=grow(G,n);allG[n]=G
almost={}
for n in (5,7):
    H=set()
    for E in allG[n]:
        for j in range(len(E)):
            F=E[:j]+E[j+1:]
            if min(sum(v in e for e in F) for v in range(n))>=2:H.add(canonical(n,F))
    almost[n]=sorted(H)
    print("almost",n,len(H),flush=True)
def edges_terms(n,E):
    out=[]
    for S in E:
        ret=quotient(n,E,S)
        if ret is None:continue
        q,ext,Q,C=ret
        canon,p=canmap(n-1,C)
        ordered=[(p[u],p[v]) for u,v in Q]
        sgn=ind_sign(E,S)*wedge_order(ordered,canon)
        out.append((q,p,canon,2*sgn))
    return out
def diaterms(E):
    out=[]
    for S0 in combinations(range(7),4):
        S=set(S0)
        F0=[(u,v) for u,v in E if u in S and v in S]
        if len(F0)!=5:continue
        F=[(S0.index(u),S0.index(v)) for u,v in F0]
        ret=quotient(7,E,S)
        if ret is None:continue
        q,ext,Q,C=ret
        _,low,ds=multitheta_order(4,F)
        U=[S0[i] for i in low]
        ordQ,lowQ,dq=multitheta_order(4,Q)
        x=ordQ[0][0]
        sg=ind_sign(E,S)*ds*dq
        # orderQ = (central, first 1, second 1, first 2, second 2)
        Cidx={tuple(sorted(e)):j for j,e in enumerate(ordQ)}
        sensitivity=[]
        for u in U:
            cc=[0]*5
            for ab,ij in zip(ext,Q):
                fac=(int(u==ab[0])-int(u==ab[1]))
                j=Cidx[tuple(sorted(ij))]
                cc[j]+=fac*(1 if ij==ordQ[j] else -1)
            sensitivity.append(cc)
        out.append((q,U,lowQ,x,sg,sensitivity))
    return out
def dia_eval(data,lam):
    q,U,low,x,sg,sens=data
    H=lamvec(lam,q)
    l0=H[x]; l1,l2=[H[j] for j in low]
    half=pow(2,-1,P);third=pow(3,-1,P)
    def dot(u,v):
        return (u[0]*v[0]+half*(u[0]*(v[1]+v[2])+v[0]*(u[1]+u[2]))+third*(u[1]*v[1]+u[2]*v[2])+half*half*(u[1]*v[2]+u[2]*v[1]))%P
    A=[];C=[]
    for i,c in zip(U,sens):
        A.append((lam[i]-c[1]*l1-c[3]*l2,(c[1]+c[2])*l1,(c[3]+c[4])*l2))
        C.append((c[0],c[1]+c[2],c[3]+c[4]))
    aa=(3,1,1)
    hc=[sum(a*c for a,c in zip(aa,row))*pow(5,-1,P)%P for row in C]
    hcc=sum(C[0][i]*C[1][j]*aa[i]*(aa[j]+2*(i==j)) for i in range(3) for j in range(3))*pow(35,-1,P)%P
    L=(l0,l1,l2)
    return sg*4*pow(9,-1,P)*l1*l2*(dot(A[0],A[1])-hc[1]*dot(A[0],L)-hc[0]*dot(A[1],L)+hcc*dot(L,L))%P
rng=random.Random(51713)
for E in almost[5]:
    for _ in range(15):
        lam=[rng.randrange(P) for j in range(4)];lam.append(-sum(lam)%P)
        a=sum(s*known(C,permsource(lamvec(lam,q),p)) for q,p,C,s in edges_terms(5,E))%P
        assert a==0,(E,lam,a)
print("all n5 edge-sign chain equations passed",flush=True)
M=np.array(list(combinations_with_replacement(range(5),4)))
def prj(A,lam,mon=M):
    pp,ss=A
    L=np.asarray(lam,dtype=np.int64)[pp][:,:5]
    z=L[:,mon[:,0]]
    for j in range(1,4):z=z*L[:,mon[:,j]]%P
    return (np.sum(ss[:,None]*z,axis=0)%P)*pow(len(ss),-1,P)%P
def elim(row,B):
    row=row.copy()
    for k,v in sorted(B.items()):
        if row[k]:row=(row-row[k]*v)%P
    nz=np.flatnonzero(row)
    if len(nz):
        k=int(nz[0]);B[k]=row*pow(int(row[k]),-1,P)%P
        return k
G6=sorted(allG[6],key=lambda E: (all(sum(v in e for e in E)==3 for v in range(6)) and len(list(autos(6,E)))==12,E)); AUT={}; OFF={}; POS={}; off=0
for E in G6:
    if multitheta_order(6,E) is not None:continue
    p,s=zip(*autos(6,E))
    A=(np.asarray(p,dtype=np.int64),np.asarray(s,dtype=np.int64))
    B={}
    for _ in range(90):
        l=[rng.randrange(P) for j in range(5)];l.append(-sum(l)%P)
        elim(prj(A,l),B)
    ids=sorted(B)
    assert len(ids)==autmult(6,E)[1]
    if ids:
        AUT[E]=(A,M[ids]);OFF[E]=(off,len(ids));POS[E]=ids;off+=len(ids)
print("unknown projected variables",off,flush=True)
graphs=[(E,edges_terms(7,E),diaterms(E)) for E in almost[7]]
print("with diamond driving",sum(bool(d) for E,e,d in graphs),flush=True)
B={}
for round in range(15):
    for E,ed,dit in graphs:
        lam=[rng.randrange(P) for j in range(6)];lam.append(-sum(lam)%P)
        row=np.zeros(off+1,dtype=np.int64)
        rhs=sum(dia_eval(d,lam) for d in dit)%P
        for q,p,C,s in ed:
            l=permsource(lamvec(lam,q),p)
            val=known(C,l)
            if val is not None:rhs=(rhs+s*val)%P
            elif C in OFF:
                o,d=OFF[C];a,mon=AUT[C]
                row[o:o+d]=(row[o:o+d]+s*prj(a,l,mon))%P
        row[-1]=-rhs%P
        k=elim(row,B)
        if k==off:
            print("inconsistent",E,lam,ed,dit,flush=True)
            raise SystemExit(1)
    print("rank round",round,len(B),flush=True)
    if len(B)==off:break
free=set(range(off))-B.keys()
print("free",len(free),flush=True)
prism=next(E for E in G6 if OFF.get(E,(0,0))[1]==5 and all(sum(v in e for e in E)==3 for v in range(6)))
po,pd=OFF[prism]
print("prism",prism,"offset",po,"dims",pd,flush=True)
def evalsol(B,freeassign):
    z=np.zeros(off,dtype=np.int64)
    for j,x in freeassign.items(): z[j]=x
    for k in sorted(B,reverse=True):
        z[k]=(B[k][-1]-int(np.dot(B[k][k+1:off],z[k+1:])))%P
    return z
part=evalsol(B,{})
active=[]
for j in free:
    x=evalsol(B,{j:1}); dv=(x[po:po+pd]-part[po:po+pd])%P
    if np.any(dv): active.append(dv)
print("free generators with nonzero prism",len(active),flush=True)
if not active: print("prism solved mod prime",part[po:po+pd],"mon exponents",M[POS[prism]],flush=True)


def rational(x,p):
    a,b=p,int(x); s,t=0,1; L=int((p//2)**0.5)
    while b>L:
        q=a//b;a,b=b,a-q*b;s,t=t,s-q*t
    if abs(t)>L or (b-x*t)%p:return None
    return Fraction(b,t)
F=sorted(free)
print("free actual",F,"prism range",list(range(po,po+pd)),flush=True)

solutions=[part]+[(evalsol(B,{j:1})-part)%P for j in F]
R=[[rational(x,P) for x in s] for s in solutions]
for i,r in enumerate(R):
 print(i,"unknown",sum(x is None for x in r),"denoms",sorted(set(x.denominator for x in r if x is not None)),"maxnum",max(abs(x.numerator) for x in r if x is not None),flush=True)

assert all(x is not None for r in R for x in r)
import functools
@functools.lru_cache(None)
def mulmono(MON,L):
    W={():1}
    for j in MON:
        Z={}
        for u,a in W.items():
            for i,b in L[j]:
                pos=tuple(sorted(u+(i,)));Z[pos]=Z.get(pos,0)+a*b
        W={k:v for k,v in Z.items() if v}
    return W
def variables(n):
    return tuple(((i,1),) if i<n-1 else tuple((j,-1) for j in range(n-1)) for i in range(n))
def put(out,d,c=1):
    if not c:return out
    for k,v in d.items():
        z=out.get(k,0)+c*v
        if z:out[k]=z
        elif k in out:del out[k]
    return out
def times(a,b):
    out={}
    for x,u in a.items():
        for y,v in b.items():
            mon=tuple(sorted(x+y));out[mon]=out.get(mon,0)+u*v
    return {k:v for k,v in out.items() if v}
def smul(c,a): return {k:c*v for k,v in a.items() if c*v}
def addpoly(*args):
    x={}
    for a in args:put(x,a)
    return x
def linpack(vec,m):
    d={}
    for j in vec:
        for i,c in variables(m)[j]:d[i]=d.get(i,0)+c
    return tuple(sorted((j,v) for j,v in d.items() if v))
def canon_poly(E,ind):
    if E not in OFF:
        if multitheta_order(6,E) is None or ind:return {}
        _,lows,sg=multitheta_order(6,E)
        return smul(Fraction(2*sg,5),mulmono(tuple(lows),variables(6)))
    (o,d)=OFF[E]
    pn,sel=AUT[E]
    autosP,sgns=pn
    out={}
    for co,mon in zip(R[ind][o:o+d],sel):
        if co==0:continue
        for p,s in zip(autosP,sgns):
            exp=tuple(int(p[j]) for j in mon)
            put(out,mulmono(exp,variables(6)),co*Fraction(int(s),len(sgns)))
    return out
POL=[{E:canon_poly(E,i) for E in G6} for i in range(len(R))]
def subst(poly,forms,ans,sg):
    for j,v in poly.items():put(ans,mulmono(j,forms),v*sg)
def dia_poly(data):
    q,U,lo,x,sg,ss=data
    LQ=[dict(((j,),v) for j,v in linpack(tuple(j for j,a in enumerate(q) if a==i),7)) for i in range(4)]
    ll,yy,zz=LQ[x],LQ[lo[0]],LQ[lo[1]]
    VV=[dict(((j,),v) for j,v in t) for t in variables(7)]
    L=(ll,yy,zz)
    def dot(A,B):
        # E[(A0 + A1 alpha1 + A2 alpha2)(B0 + B1 alpha1 + B2 alpha2)]
        mu=[[1,Fraction(1,2),Fraction(1,2)],[Fraction(1,2),Fraction(1,3),Fraction(1,4)],
          [Fraction(1,2),Fraction(1,4),Fraction(1,3)]]
        out={}
        for i in range(3):
            for j in range(3):put(out,times(A[i],B[j]),mu[i][j])
        return out
    A=[];C=[]
    for i,c in zip(U,ss):
        A.append((addpoly(VV[i],smul(-c[1],yy),smul(-c[3],zz)),smul(c[1]+c[2],yy),smul(c[3]+c[4],zz)))
        C.append((c[0],c[1]+c[2],c[3]+c[4]))
    aa=(3,1,1)
    hc=[Fraction(sum(a*c for a,c in zip(aa,row)),5) for row in C]
    hcc=Fraction(sum(C[0][i]*C[1][j]*aa[i]*(aa[j]+2*(i==j)) for i in range(3) for j in range(3)),35)
    v=addpoly(dot(A[0],A[1]),smul(-hc[1],dot(A[0],L)),smul(-hc[0],dot(A[1],L)),smul(hcc,dot(L,L)))
    return smul(Fraction(4*sg,9),times(times(yy,zz),v))
checked=0
for E,ed,dit in graphs:
    rhs=addpoly(*(dia_poly(z) for z in dit))
    for i,Pg in enumerate(POL):
        out=rhs.copy() if not i else {}
        for q,p,C,sg in ed:
            forms=tuple(linpack(tuple(j for j,v in enumerate(q) if p[v]==w),7) for w in range(5))
            subst(Pg[C],forms,out,sg)
        assert not out,(E,i,out)
        checked+=1
print("exact coefficientwise polynomial identity checks:",checked,flush=True)
import sympy as sy
X=sy.symbols("x0:5")
for E in G6:
    if any(Pol[E] for Pol in POL[1:]):
        continue
    pp=POL[0][E]
    fact=sy.factor(sum((sy.Rational(v.numerator,v.denominator)*sy.prod(X[j] for j in mon) for mon,v in pp.items()),sy.Integer(0)))
    print("exact determined",E,"degree",tuple(sum(v in e for e in E) for v in range(6)),fact,flush=True)

print("exact free coordinates:",[(E,tuple(M[POS[E][j-off]])) for j in F for E,(off,d) in OFF.items() if off<=j<off+d],flush=True)
print("exact nonzero prism directions:",[i for i,Pg in enumerate(POL[1:],1) if Pg[prism]],flush=True)
assert [i for i,Pg in enumerate(POL[1:],1) if Pg[prism]]==[4,5]

cross=next(E for E,(o,d) in OFF.items() if min(F) in range(o,o+d))
jets=[(cross,(0,1,2,2)),(cross,(0,1,2,3)),(cross,(0,1,4,4)),(prism,(0,0,0,1)),(prism,(0,0,3,4))]
J=sy.Matrix([[sy.Rational(p[E].get(e,0)) for p in POL] for E,e in jets])
assert J[:,1:].det()!=0
print("ordinary master jets",jets,flush=True)
print("particular and null jet matrix",J.tolist(),flush=True)

Pq=[(0,1),(0,2),(1,2),(0,3),(1,4),(2,5),(3,4),(3,5),(4,5)]
PC,pm=canmap(6,Pq)
assert PC==prism
pord=[(pm[u],pm[v]) for u,v in Pq]
sg=wedge_order(pord,PC)
invp=tuple(pm.index(i) for i in range(6))
forms=tuple(variables(6)[invp[j]] for j in range(5))
old=[]
for ind in (0,4,5):
    out={}
    subst(POL[ind][prism],forms,out,sg)
    old.append(out)
pv=[(0,0,0,1),(0,0,0,4),(0,0,1,3),(0,0,1,4),(0,0,3,4)]
Z=sy.Matrix([[sy.Rational(o.get(x,0)) for o in old] for x in pv])
assert Z[:,1:].rank()==2 and Z.rank()==3
print("prism old jet affine matrix:",Z.tolist(),flush=True)
for v in Z[:,1:].T.nullspace():
    a=(v.T*Z[:,0])[0]
    if a:
        print("nonzero affine prism identity coefficients, RHS:",list(v),a,flush=True)

import hashlib,json
vA=sy.Matrix([-sy.Rational(62,315),-sy.Rational(4,15),sy.Rational(2,21),sy.Rational(2,63),-sy.Rational(58,63)])
vB=sy.Matrix([sy.Rational(2,105),sy.Rational(2,105),0,sy.Rational(1,560),sy.Rational(17,180)])
A=J[:,1:].inv()*(vA-J[:,0])
B=J[:,1:].inv()*vB
print("NULLEVAL",list(A),list(B),flush=True)
def assess(P,i):
    return {E:addpoly((P[0][E] if i==0 else {}),*[smul(Fraction(r),pg[E]) for r,pg in zip(A if i==0 else B,P[1:])]) for E in G6}
D=[assess(POL,i) for i in (0,1)]
for c in (0,1):
 for E,ed,dit in graphs:
    rhs=addpoly(*(dia_poly(z) for z in dit))
    out=rhs.copy() if c==0 else {}
    for q,p,C,sg in ed:
       forms=tuple(linpack(tuple(j for j,v in enumerate(q) if p[v]==w),7) for w in range(5))
       subst(D[c][C],forms,out,sg)
    assert not out,(E,c,out)
for i,(E,e) in enumerate(jets):
 assert D[0][E].get(e,0)==vA[i] and D[1][E].get(e,0)==vB[i]
object_data={}
for E in sorted(G6):
    p={}
    for mon in sorted(set(D[0][E])|set(D[1][E])):
       pair=[Fraction(D[i][E].get(mon,0)) for i in (0,1)]
       p["".join(map(str,mon))]=[str(v) for v in pair]
    object_data[",".join(str(i)+str(j) for i,j in E)]=p
data=json.dumps(object_data,separators=(",",":"),sort_keys=True)
print("TABLE DIGEST",hashlib.sha256(data.encode()).hexdigest(),"graphs",len(object_data),"nonzero",sum(bool(v) for v in object_data.values()),"monomials",sum(map(len,object_data.values())),flush=True)
print("TABLE",data,flush=True)
