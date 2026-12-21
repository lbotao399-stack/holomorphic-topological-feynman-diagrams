"""Independent exact partial-fraction summation of a reconstructed physical W5 mode."""
import json,sys
from fractions import Fraction as F
from math import factorial,prod
import sympy as S
from hepp_w5_full_mode_certificate import reconstruct, reconstruct_with_infinity, sum_from_reconstructed

def linear_principal_parts(p,d):
 """Independent n-coordinate truncated division; avoid a large symbolic apart."""
 from math import comb,isqrt
 X=p.gens[0]
 D0=480*prod(range(1,16,2))**5*2**14*factorial(14)
 f=d
 split={}
 for a in range(15):
  m=0;g=S.Poly(X-a*a,X)
  while f.degree()>0:
   q,r=f.div(g)
   if not r.is_zero:break
   f=q;m+=1
  if not m:continue
  if a:split[F(-15-a,2)]=m;split[F(-15+a,2)]=m
  else:split[F(-15,2)]=2*m
 assert f.degree()==0 and f.LC()==1 and sum(split.values())==2*d.degree()
 assert p.degree()<d.degree()
 def mul(A,B,k):
  T=[F(0)]*k
  for i,v in enumerate(A):
   for j,w in enumerate(B[:k-i]):
    if v and w:T[i+j]+=v*w
  return T
 for z,k in split.items():
  q=2*z+15
  term=[q*q,4*q,F(4)]
  top=[F(0)]*k
  for v in p.all_coeffs():
   top=mul(top,term,k);top[0]+=F(v)
  den=[F(4)**d.degree()*D0]
  for zz,m in split.items():
   if zz==z:continue
   w=z-zz
   den=mul(den,[comb(m,j)*w**(m-j) for j in range(min(k-1,m)+1)],k)
  Q=[]
  for i,c in enumerate(top):
   Q.append((c-sum(den[j]*Q[i-j] for j in range(1,i+1)))/den[0])
  for j,c in enumerate(Q):
   if c:yield -z,k-j,c

def check(v,A=None,B=None,pole_nodes=None,endpoint_derivative=None):
 if A is None:p,d,Z,G=reconstruct(v)
 else:
  p,d,N=reconstruct_with_infinity(v,A,B,pole_nodes=pole_nodes,endpoint_derivative=endpoint_derivative)
  assert len(v)>N, 'require at least one independently measured held-out mode'
  Z,G=sum_from_reconstructed(p,d)
  assert Z[3]==0, 'one-contour W5 pole theorem excludes zeta(6)'
  print('reconstructed with',N,'mode values and held out',len(v)-N,'independent exact mode indices',sorted(v)[N:],flush=True)
  print('exact W5 difference in pi^3*(1,zeta2,zeta4,zeta6)',list(map(str,Z)),flush=True)
  print('exact full original in pi^3*(1,zeta2,zeta4,zeta6)',list(map(str,G)),flush=True)
 h=F(0);log=F(0);c=[F(0)]*4;odd={}
 for z,k,A in linear_principal_parts(p,d):
  assert z>0 and z.denominator in (1,2)
  c[0]-=A*sum(1/(F(1,2)+j)**k for j in range(int(z-F(1,2)))) if z.denominator==2 else A*sum(F(1,j**k) for j in range(1,int(z)))
  if k==1:
   h+=A
   if z.denominator==2:log+=2*A
  else:
   if k%2:
    # Keep an independent dictionary of odd coefficient cancellations.
    odd[k]=odd.get(k,F(0))+A*(2**k-1 if z.denominator==2 else 1)
   else:
    assert k in (2,4,6)
    c[k//2]+=A*(2**k-1 if z.denominator==2 else 1)
 assert not h and not log and not any(odd.values())
 assert c==Z,(c,Z)
 print('exact independent pole sum agrees in all four channels',tuple(map(str,c)))
if __name__=='__main__':
 v={int(k):F(z) for k,z in json.loads(sys.argv[1] if len(sys.argv)>1 else sys.stdin.read()).items()}
 A,B=([*map(F,sys.argv[2:4]),None,None])[:2]
 T={int(k):int(w) for k,w in json.loads(sys.argv[4]).items()} if len(sys.argv)>4 else None
 J=int(sys.argv[5]) if len(sys.argv)>5 else None
 check(v,A,B,T,J)
