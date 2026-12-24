#!/usr/bin/env python3
"""
Independent n10 analytic/normalization replay; does not evaluate the signed
four-dimensional numerical tensor. Usage: python check.py ARTIFACT_DIRECTORY.
"""
import sys,json,hashlib,math,itertools as I
from pathlib import Path
from fractions import Fraction as F
import sympy as S
CINPUT="{\"edges\":[[0,4],[0,6],[0,8],[1,2],[1,5],[1,7],[1,9],[2,3],[2,6],[3,5],[4,7],[4,9],[5,6],[5,8],[6,7],[8,9],[3,4]],\"C\":[[0,0,0,-1,1,0,0,-1,0,-1,0,0,0,0,0,0,0],[1,-1,0,1,0,-1,0,0,1,0,1,0,0,0,0,0,0],[1,-1,0,1,0,0,-1,0,1,0,0,1,0,0,0,0,0],[0,0,0,-1,1,0,0,0,-1,0,0,0,1,0,0,0,0],[0,1,-1,-1,1,0,0,0,-1,0,0,0,0,1,0,0,0],[0,0,0,1,0,-1,0,0,1,0,0,0,0,0,1,0,0],[0,-1,1,1,0,0,-1,0,1,0,0,0,0,0,0,1,0],[-1,1,0,0,0,0,0,1,-1,0,0,0,0,0,0,0,1]],\"I\":[2,3,6,7,10,12,14,15]}"
D=json.loads(CINPUT)
p=Path(sys.argv[1]) if len(sys.argv)>1 else Path('.')
def load(f,sha):
 b=(p/f).read_bytes(); assert hashlib.sha256(b).hexdigest()==sha
 return json.loads(b)
Q=load('compact_controls.json','a5580eacd5f69c5252fc8b561deb796687f25faa45dae49cfa0eee469bc2abb0')
G=load('jacobi_nodes.json','f4a0d14cbc0d8afc69901518c329405ca1548379effb87e3b73e8bf11576b4cb')
R=load('gauss_receipt.json','3760bde259f2f4659646089058a9f4b27f802be02696b948a715ab02e643f31c')
C=S.Matrix(D["C"]);E=D["edges"]; idx=[E.index(list(e)) for e in [(0,8),(1,2),(2,3),(5,6),(0,4)]]
A=S.zeros(8)
for j in range(17):
 if j not in idx:
  w=C[:,j];A+=(1000 if j in D["I"] or j==16 else 1)*w*w.T
assert A.is_positive_definite
V=[C[:,i]*C[:,i].T for i in idx]
old={}
bits=list(I.product((0,1),repeat=4))
for q in bits:
 M=A+sum((v*V[i] for i,v in enumerate(q)),S.zeros(8))
 a=M.det();d=(M+V[-1]).det()-a
 old[q]=[a,d]
controls=[[int(9**sum(q)*sum((-1)**(sum(q)-sum(v))*old[v][k] for v in bits if all(t<=u for t,u in zip(v,q)))) for q in bits] for k in [0,1]]
assert controls==[list(map(int,Q["A0"])),list(map(int,Q["D1"]))]
assert [controls[0][0],controls[1][0]]==[int(Q["a0"]),int(Q["d0"])]
assert all(i>0 for v in controls for i in v)
L=[45,39,39,29]; rho=[F(4,3),F(21,16),F(21,16),F(51,40)]; N=[74,79,79,90]
ratios=[23,27,27,35]; Cabs=F(2374,10**11);eta=[];E=[]
for j in range(4):
 rr=[]
 for xs in controls:
  scaled=[F(x)*math.prod(F(t,9)**k for k,t in zip(q,L)) for x,q in zip(xs,bits)]
  for i,q in enumerate(bits):
   if not q[j]:
    r=scaled[i+(1<<(3-j))]/scaled[i];rr.append(max(r,1/r))
  assert max(rr)<ratios[j]
 e0=(rho[j]+1/rho[j]-2)/4
 et=(1-e0*(ratios[j]-1))/(1+e0*(ratios[j]+1));eta.append(et)
 E.append(F(8,3)*Cabs*L[j]*6**3*et**(-16)*rho[j]**(1-2*N[j])/(rho[j]-1))
assert E==list(map(F,R['analytic_errors']))
u0=F(1,1<<53)
rnd=4096*u0/(1-4096*u0)*Cabs*6**4+F(1,10**100)
assert rnd==F(R['rounding'])
ex=F(R["tensor"]);low=ex-sum(E)-rnd;high=ex+sum(E)+rnd
assert low==F(R["lower"]) and high==F(R["upper"]) and high<0
# Independent shifted-Jacobi norm/leading coefficient and CD weight checks.
def Poly(n):
 return [F((-1)**(n+j)*math.comb(n,j))*math.prod(F(2*n+3+2*k,2) for k in range(j))/math.factorial(j) for j in range(n+1)]
def ev(c,x):
 v=F(0)
 for z in c[::-1]:v=v*x+z
 return v
def deriv(c):return [j*c[j] for j in range(1,len(c))]
def encl(c,lo,hi):
 mid=(lo+hi)/2;v=ev(c,mid);w=(hi-lo)/2*sum(j*abs(z) for j,z in enumerate(c))
 return v-w,v+w
def times(a,b):
 z=[x*y for x in a for y in b]
 return min(z),max(z)
br=1<<400
for n in sorted(set(N)):
 Pn=Poly(n);Pm=Poly(n-1);D=deriv(Pn);rows=G[str(n)]
 assert len(rows)==n
 prev=F(0)
 for row in rows:
  lo,hi=F(int(row['lo']),br),F(int(row['hi']),br)
  assert prev<lo<hi<1 and hi-lo==F(3,br)
  assert ev(Pn,lo)*ev(Pn,hi)<0
  prev=hi
 for k in [0,n//2,n-1]:
  row=rows[k];lo,hi=F(int(row['lo']),br),F(int(row['hi']),br)
  den=times(encl(D,lo,hi),encl(Pm,lo,hi))
  hp=F(2,4*(n-1)+3);num=hp*Pn[-1]/Pm[-1]
  assert den[0]>0
  loW,hiW=num/den[1],num/den[0]
  w=F(row["w"]); rel=2*u0
  assert hiW*(1-rel)<=w<=loW*(1+rel)
print(json.dumps(dict(eta=list(map(str,eta)),analytic=list(map(float,E)),rounding=float(rnd),lower=float(low),upper=float(high),checkedRootBrackets=sum(set(N)),independentCDWeights=9)))
