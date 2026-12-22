"""Portable full-T H2 moving-edge witness; reads only a literal TSV."""
import hashlib,sys
from functools import lru_cache
from math import comb
from collections import Counter,defaultdict
from sympy.polys.domains import QQ_I as G
from pathlib import Path
@lru_cache(None)
def ipow(j):
 if j==1:return (),G.one
 if j<=0:return tuple((G(comb(-j,h),0)/(2*h+1),-h,0) for h in range(-j+1)),G.zero
 a,b=ipow(j-1);r=j-1
 return ((G(1,0)/(2*r),r,-r),*((G(2*j-3,0)/(2*j-2)*x,i,m) for x,i,m in a)),G(2*j-3,0)/(2*j-2)*b
@lru_cache(None)
def ch(k,l,A,B):
 T=A+B+A*B;BB=1+B;CC=1+A
 al=G(3,0)/2+k;be=1/al
 for h in range(1,6-k):be*=h/(al+h)
 M,N=k+1,l+1
 a=b=G.zero
 for h in range(7-N):
  z0=2*be*comb(6-N,h)*(-1)**h
  for j in range(N+h+1):
   u,v=ipow(7-M-j);c=z0*comb(N+h,j)*(-1)**(N+h-j);q=k+l+h
   for x,i,m in u:a+=c*x*T**(q+i)*BB**(l-k+5+m)*CC**(5+m)
   if v:b+=c*v*T**q*BB**(l-k+5)*CC**5
 return a,b

from sympy.polys.rings import ring
R,s,W,r=ring('s,W,r',G); I=G(0,1)
a=2*I;b=G(-6,-3)/5;t=G.one/3;C=G(3,0);T=-I
q=(1+s)/2; z=(1-s)/2
X=r*q; Z=r*z
# V = T +(a-T)y + terms from x,z; construct its h-independent linear coefficient.
def form(x,y,z):return a*b*x*y+a*x*z+b*y*z
Vbase=form(1-X,1-t,1-Z)
v0=R.from_dict({(i,j,0):c for (i,j,k),c in Vbase.items() if k==1})
h=(W-v0)/(I*C);Y=t+r*h
U=form(X,Y,Z);V=form(1-X,1-Y,1-Z)
def cut(P,m):return R.from_dict({e:c for e,c in P.items() if e[2]<=m})
def cf(P,m):return R.from_dict({(i,j,0):c for (i,j,k),c in P.items() if k==m})
assert cf(V,1)==W
u1,u2=cf(U,1),cf(U,2); v2=cf(V,2)
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='9b59041716ee799325247f7e348585701ac9048d8d49357ddce509d3879bab75'
rows=[tuple(map(int,l.split())) for l in raw.decode().splitlines()[1:]]
terms=[a*q,b*Y,z,a*(1-X),b*(1-Y),1-Z,u1+r*u2,W+r*v2]
pw={}
def power(j,k):
 key=(j,k)
 if key not in pw:pw[key]=R.one if k==0 else cut(terms[j]*power(j,k-1),2)
 return pw[key]
Ns=[[R.zero]*3 for _ in range(2)]
for i,j,k,l,m,n,p,q,r0,s0,coef in rows:
 d=i+k+p+q
 if d>8:continue
 M=R.one
 for jj,kk in enumerate((i,j,k,l,m,n,p,q)):M=cut(M*power(jj,kk),8-d)
 for A,chan in zip(ch(r0,s0,a,b),Ns):
  for idx in range(d,9):chan[idx-6]+=coef*A*cf(M,idx-d)
B=G(11,0)/2
import json
from collections import Counter
from sympy import I as symI,sqrt
from sympy.polys.domains import QQ

assert a==2*I and b==G(-6,-3)/5 and C==G(3,0)
assert len(rows)==15842
assert min(i+k+p for i,j,k,l,m,n,p,q,r0,s0,coef in rows)==5
assert Counter(i+k+p+q for i,j,k,l,m,n,p,q,r0,s0,coef in rows if i+k+p+q<=8)=={6:48,7:455,8:1482}
assert u1==(b/6)*((1+a)+(a-1)*s)
assert v0==G(-4,3)/5*s-I
Fs={}
for name,(N6,N7,N8) in zip(("rational","master"),Ns):
 F=N8*u1**2*W**2-B*N7*(u2*u1*W**2+v2*u1**2*W)
 F+=N6*(G(143,0)/8*(u2**2*W**2+v2**2*u1**2)+B**2*u2*v2*u1*W)
 assert all(n+k<=12 and k<=5 and j==0 for n,k,j in F)
 Fs[name]=F

K=QQ.algebraic_field(symI,sqrt(2))
ii=K.from_sympy(symI); rt2=K.from_sympy(sqrt(2))
one,zero=K.one,K.zero
S,z=ring("t",K)
def lift(c):
    return K.convert(c.x)+ii*K.convert(c.y)
def solve_rect(A,b):
    M=[list(a)+[v] for a,v in zip(A,b)]
    nr=len(M); nc=len(M[0])-1
    assert nr>=nc
    for col in range(nc):
        pivot=next(r for r in range(col,nr) if M[r][col]!=zero)
        M[col],M[pivot]=M[pivot],M[col]
        p=M[col][col]; M[col]=[v/p for v in M[col]]
        for r in range(nr):
            if r==col or M[r][col]==zero:continue
            c=M[r][col]
            M[r]=[x-c*y for x,y in zip(M[r],M[col])]
    assert all(all(x==zero for x in row) for row in M[nc:])
    return [row[-1] for row in M[:nc]]
def atom(x): return str(K.to_sympy(x))
def encode(P): return [[i,atom(c)] for (i,),c in sorted(P.items(),reverse=True)]
P=(2*ii-1)*z**2+(2+4*ii)*z+1-2*ii
assert P.gcd(P.diff(z))==S.one and P.get((0,),zero)!=zero
out={}
for e in (1,-1):
    L=(-4*one+3*ii)/5
    Q=(L+3*e*one/rt2)*z**2-2*ii*z-L+3*e*one/rt2
    assert Q.gcd(Q.diff(z))==S.one and P.gcd(Q)==S.one and Q.get((0,),zero)!=zero
    D=P*Q; den=P**7*Q**6
    alpha=D.get((3,),zero)/(2*D.get((4,),zero))
    op=lambda X: D*X.diff(z)+(D.diff(z)/2-7*P.diff(z)*Q-6*P*Q.diff(z))*X
    columns=[op(z**j) for j in range(26)]+[den,(z**2+alpha*z)*den]
    assert max(col.degree() for col in columns)<=28
    mat=[[col.get((i,),zero) for col in columns] for i in range(29)]
    chans={}
    for name,Fpoly in Fs.items():
        H=S.zero
        for (n,k,j),coef in Fpoly.items():
            mu=K.convert(k)-13*one/2
            c=lift(coef)*K.convert(2)**(6-k)/(mu*K.convert(2)**(n+1))
            H+=c*z**(12-n-k)*(z*z-1)**n*(z*z+1)*Q**k
        assert H.degree()<=26
        sol=solve_rect(mat,[H.get((i,),zero) for i in range(29)])
        X=S.from_dict({(i,):sol[i] for i in range(26) if sol[i]!=zero})
        c0,c2=sol[26:]
        rem=c0+c2*(z**2+alpha*z)
        assert op(X)+rem*den==H
        assert rem.get((1,),zero)==alpha*rem.get((2,),zero)
        chans[name]={"H":encode(H),"X":encode(X),"c0":atom(c0),"c2":atom(c2),
                     "nonzero_class":c0!=zero or c2!=zero}
    out[str(e)]={"Q":encode(Q),"alpha":atom(alpha),"channels":chans}
print(json.dumps({"format":"ht-h2-A2-E1-derham-v1","signed_rows_sha256":hashlib.sha256(raw).hexdigest(),
                  "P":encode(P),"sides":out},sort_keys=True,separators=(",",":")))
