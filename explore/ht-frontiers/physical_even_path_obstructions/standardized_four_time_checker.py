import sys
from itertools import product
from functools import lru_cache
from math import comb
import sympy as S

def audit(E,cut,active,weights,p,nonneg_boundary=False):
 nv=max(max(e) for e in E)+1
 E=tuple(E); ne=len(E); assert len(weights)==ne
 if not (all(u!=v for u,v in E) and ne==2*nv-3 and len(set(active))==4):return "graph input outside test"
 # The graph may have repeated endpoint pairs if edges are properly indexed.
 weights=list(map(S.Rational,weights))
 if not all(t>=0 if nonneg_boundary else t>0 for t in weights):return "nonpositive width"
 active=tuple(active)
 if not all(weights[e]>0 for e in active):return "nonpositive active scale"
 # Integrating x,y over the full positive rays is invariant up to constant
 # Jacobian under rescaling. Here require rational sqrt to use stated scales.
 sx,sy,sz,sw=[weights[e] for e in active]
 xy=S.sqrt(sx*sy)
 if not xy.is_Rational:
  weights[active[0]]=weights[active[1]]=S.Integer(1)
  xy=S.Integer(1)
 intE=[i for i,(u,v) in enumerate(E) if (u in cut)==(v in cut)]
 crsE=[i for i in range(ne) if i not in intE]
 if not all(e in intE for e in active):return "vary internal edges only"
 B=S.zeros(ne,nv-1)
 for e,(u,v) in enumerate(E):
  if u<nv-1:B[e,u]+=1
  if v<nv-1:B[e,v]-=1
 J=B[crsE,:]
 if J.rows!=nv-1 or J.det() not in (-1,1):return "crossing set not a tree"
 n=len(intE);h=n//2
 if n%2:return "exact centered odd zero in this channel"
 if not S.isprime(p) or p<=8*h+30 or any(int(t.q)%p==0 for t in weights):return 'bad prime'
 # Vertex-set certificate implies all nonempty edge-set strict cuts, by components.
 for mask in range(1,1<<nv):
  k=mask.bit_count()
  if k>=2 and sum(1 for u,v in E if (mask>>u)&(mask>>v)&1)>2*k-3:
   return "strict sparsity failed"
 C=S.zeros(n,ne)
 U=-B[intE,:]*J.inv()
 for i,e in enumerate(intE):
  C[i,e]=1
  for j,f in enumerate(crsE):C[i,f]=U[i,j]
 assert C*B==S.zeros(n,nv-1)
 M0=C*S.diag(*[t if e not in active else 0 for e,t in enumerate(weights)])*C.T
 Q=[weights[e]*C[:,e]*C[:,e].T for e in active]
 if M0.det()<=0:return "nonpositive zero-variable corner"
 bits=list(product(range(2),repeat=4))
 M={k:M0+sum((Q[i] for i,j in enumerate(k) if j),S.zeros(n)) for k in bits}
 determinants={k:A.det() for k,A in M.items()}
 cof={k:A.inv()*determinants[k] for k,A in M.items()}
 def cube(table):
  return {b:sum(((-1)**sum(x-y for x,y in zip(b,k))*table[k] for k in bits if all(y<=x for x,y in zip(b,k))),S.zeros(n) if isinstance(table[bits[0]],S.MatrixBase) else 0) for b in bits}
 CAdj=cube(cof)
 def detforms(k,l):
  a=determinants[(0,0,k,l)]
  b=determinants[(1,0,k,l)]-a
  c=determinants[(0,1,k,l)]-a
  d=determinants[(1,1,k,l)]-a-b-c
  L=xy*(C[:,active[0]].T*cof[(0,0,k,l)]*C[:,active[1]])[0]
  assert b*c-a*d==L**2
  return a,b,c,d,L
 A=detforms(0,0)
 Z=tuple(x-y for x,y in zip(detforms(1,0),A))
 W=tuple(x-y for x,y in zip(detforms(0,1),A))
 V=tuple(d-a-b-c for a,b,c,d in zip(A,Z,W,detforms(1,1)))
 def add(x,y):return tuple(a+b for a,b in zip(x,y))
 def at(w):return [(a+w*c,b+w*d) for a,b,c,d in zip(A,Z,W,V)]
 a,b,c,d,L=S.symbols('a b c d L');z,w=S.symbols('z w')
 form=[a+b*z+c*w+d*z*w for a,b,c,d in zip(A,Z,W,V)]
 assert S.expand(form[1]*form[2]-form[0]*form[3]-form[4]**2)==0
 if not (A[1]>0>A[4] and all(a>0 and b>0 for a,b in zip(W,V))):return "upper-germ signs failed"
 wb=-A[1]/W[1]; ws=-A[4]/W[4]
 def row(w):return [(S.sign(a),S.sign(b)) for a,b in at(w)]
 if row(wb)!=[(-1,-1),(0,1),(-1,1),(1,1),(-1,-1)]:return "first contour signs failed"
 if row(ws)!=[(1,1),(1,1),(1,1),(1,1),(0,1)]:return "second contour signs failed"
 htab=at(ws);zb=-htab[1][0]/htab[1][1]
 ratio=(htab[3][0]+htab[3][1]*zb)/htab[3][0]
 if not 0<ratio<1:return "second endpoint collision or sheet test failed"
 L0=A[4]+W[4]*w;L1=Z[4]+V[4]*w
 g=S.expand((A[3]+W[3]*w)*L1-(Z[3]+V[3]*w)*L0)
 q=S.Poly(g*L1,w)
 if q.degree()!=3 or S.gcd(q,q.diff()).degree()!=0:return "elliptic curve degenerate"
 def rat(v):
  v=S.Rational(v);return int(v.p)*pow(int(v.q),-1,p)%p
 try:qmod=S.Poly(sum(rat(q.nth(i))*w**i for i in range(4)),w,modulus=p)
 except ValueError:return "bad prime for precision"
 if qmod.degree()!=3 or S.gcd(qmod,qmod.diff()).degree()!=0:return "bad prime for elliptic curve"
 # Every physical internal edge has its own oriented column; C_int=identity.
 @lru_cache(None)
 def haf(I):
  if not I:return {(0,0,0,0):1}
  i,*R=I;out={}
  for l,j in enumerate(R):
   T=haf(tuple(R[:l]+R[l+1:]))
   for k in bits:
    c=CAdj[k][i,j]
    if not c:continue
    for v,d in T.items():
     u=tuple(x+y for x,y in zip(k,v));out[u]=out.get(u,0)+c*d
  return {s:v for s,v in out.items() if v}
 H=haf(tuple(range(n)))
 if not H:return "exact signed numerator zero"
 assert all(max(k)<=h-1 for k in H)
 hm={k:rat(v) for k,v in H.items()}
 A,Z,W,V=[[rat(x) for x in T] for T in [A,Z,W,V]]
 nu=S.Rational(2*h+3,2);eL=2*h-1;eg=3*h-2;deg=eL+2*eg
 order=2*h
 cb={}
 for i,j in product(range(h),repeat=2):
  beta=S.factorial(j)/S.prod(nu-k for k in range(1,j+2))
  for k in range(min(i,j)+1):
   cb[i,j,k]=rat(beta*comb(i,k)*S.binomial(j+1-nu,j-k)*(-1)**k)
 db={(i+j,k):rat(S.binomial(nu-2-i-j,k)) for i,j in product(range(h),repeat=2) for k in range(order+1)}
 def lin(n,a,b,k):return comb(n,k)*pow(a,n-k,p)*pow(b,k,p)%p if k<=n else 0
 def conv(*F):
  G=[1]+[0]*order
  for Y in F:G=[sum(G[j]*Y[i-j] for j in range(i+1))%p for i in range(order+1)]
  return G
 def matrixrow(ww):
  U=[(a+ww*b)%p for a,b in zip(A,W)];Y=[(a+ww*b)%p for a,b in zip(Z,V)]
  L=Y[4]
  if not L:return
  z=-U[4]*pow(L,-1,p)%p
  d=(U[3]+Y[3]*z)%p;b=(U[1]+Y[1]*z)%p;c=(U[2]+Y[2]*z)%p
  if not d:return
  g=d*L%p;q=g*L%p
  gp=(W[3]*L+V[4]*U[3]-V[3]*U[4]-W[4]*Y[3])%p
  lp=V[4];qp=(gp*L+g*lp)%p
  hh={}
  for (i,j,k,l),t in hm.items():
   D=hh.setdefault((i,j),[0]*h);D[k]=(D[k]+t*pow(ww,l,p))%p
  f=0
  for (i,j),D in hh.items():
   hs=[sum(D[k]*comb(k,r)*pow(z,k-r,p) for k in range(r,h))%p for r in range(order+1)]
   for k in range(min(i,j)+1):
    B0=[lin(j-k,b,Y[1],r) for r in range(order+1)]
    C0=[lin(i-k,-c,-Y[2],r) for r in range(order+1)]
    D0=[db[i+j,r]*pow(d,h-1-i-j-r,p)*pow(Y[3],r,p)%p for r in range(order+1)]
    f=(f+conv(hs,B0,C0,D0)[order-2*k]*cb[i,j,k]*pow(L,2*k-order-1,p))%p
  inv=pow(pow(L,eL,p)*pow(g,eg,p)%p,-1,p)
  DL=(eL*lp*pow(L,-1,p)+eg*gp*pow(g,-1,p))%p
  return [inv*(q*k*pow(ww,k-1,p)+pow(ww,k,p)*(qp*pow(2,-1,p)-q*DL))%p for k in range(deg)]+[1,ww%p,f*g%p]
 rows=[]
 for i in range(1,deg+12):
  R=matrixrow(i)
  if R is not None:rows.append(R)
  if len(rows)==deg+5:break
 k=0
 for j in range(deg+2):
  ii=next((i for i in range(k,len(rows)) if rows[i][j]),None)
  if ii is None:return "bad reduction pivot"
  rows[k],rows[ii]=rows[ii],rows[k]
  a=pow(rows[k][j],-1,p);rows[k]=[a*b%p for b in rows[k]]
  for i in range(len(rows)):
   if i!=k and rows[i][j]:
    a=rows[i][j];rows[i]=[(x-a*y)%p for x,y in zip(rows[i],rows[k])]
  k+=1
 assert not any(any(row) for row in rows[k:])
 pair=tuple(row[-1] for row in rows[k-2:k])
 return ('nonzero mod p' if any(pair) else 'zero mod p: inconclusive',n,len(H),p,k,pair,wb,ws,ratio)

def fixtures(name,p):
 E=sorted({(0,1),(1,2),(2,3),(3,4),(0,4),(5,6),(6,7),(1,5),(3,5),(0,6),(2,6),(1,7),(4,7),(0,8),(8,9),(1,9),(5,8),(4,9)}-{(0,1),(3,4)})+[(3,4)]
 cut={0,1,2,3,8,9}
 return_groups={'single_return_n10':[(0,4)]*2, 'single_return_n12':[(0,4)]*4, 'two_return_n12':[(0,4)]*2+[(1,7)]*2}
 pairs=return_groups.get(name,[])
 E+= [(u,k+10) for k,pair in enumerate(pairs) for u in pair]
 active=tuple(E.index(e) for e in ((0,8),(1,2),(2,3),(5,6)))
 T=[]
 for i,(u,v) in enumerate(E):
  if pairs:
   T.append(1000000001 if i in (18+2*k for k in range(len(pairs))) else 1 if (u,v) in pairs else 10**6 if (u in cut)==(v in cut) or i==16 else 1000)
  else:T.append(1000 if (u in cut)==(v in cut) or i==16 else 1)
 r=audit(E,cut,active,T,p)
 print(r)
 target={
 ('n8',1000003):(841091,228911),('n8',1000033):(830726,681570),
 ('two_return_n12',1000003):(336673,466242),('two_return_n12',1000033):(520146,177744),
 ('single_return_n10',1000003):(606410,458907),('single_return_n10',1000033):(725755,610294),
 ('single_return_n12',1000003):(468997,495373),('single_return_n12',1000033):(414573,566045)}
 assert isinstance(r,tuple) and r[0]=='nonzero mod p' and r[5]==target[name,p]
if __name__=='__main__':
 fixtures(sys.argv[1],int(sys.argv[2]))
