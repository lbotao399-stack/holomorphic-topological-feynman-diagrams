# Uniform physical perturbation tube around the entire equilateral radius range

Goal: same radius tolerance for every equilateral template r∈(0,1), not just sign continuity. All conclusions refer only to this fixed-shape full Haar mode-one signed observable. At a given template divide by its original common positive beta and remove its phase. Decompose normalized signed mass as A−E, where A/E are integrals of the positive row magnitudes. Under independent true hyperbolic shifts of the three points by ≤ε, each original Poisson row factor changes by e^(±10ε) uniformly over all Haar placements; each physical opposite side length changes by ≤2ε, hence beta ratios obey the derivative estimates already proved. Restore new positive phase at end.

## Two analytic endpoint pieces

- Low r≤.36: cosh D_eq=1+6r²/(1−r²)²≤the value at 9/25, which is smaller than the degree-six cosh lower at 4/3 by exact rational check, so D_eq<4/3. Under ε=1/480, D_new≤4/3+2ε, spread Δ_new≤4ε. Hence physical Wmax/Wmin≤exp(D_new/2+2Δ_new)≤exp(2/3+9ε)<exp(103/150)<2. The 2:1 score theorem proves pointwise nonpositive and strictly negative full Haar for every nonconstant perturbed source. All-coincident triples in a very small-radius source ball are expressly excluded.
- Far r≥.99: analytic nearest-sheet proof bounds A/E<.010916/(18/1024)<5/8 uniformly (both sides include the same positive prefactor and δ^-6). Under ε≤1/64, A′≤e^(14ε)A,E′≥e^(−14ε)E, and (5/8)e^(28/64)≤(5/8)(39/25)<1, using exp x≤(1+x/2)/(1−x/2). Thus a much bigger far physical radius is available; in particular 1/480 is allowed.

## Middle intervals and quantitative margin method

For r≥.36, D_eq>13/10 because cosh D(.36)>2>cosh(13/10), the latter from a cosh Taylor upper. With ε≤1/480 all deformed opposite lengths exceed 5/4. The exact beta upper derivative log beta≤(1/2)coth D and e^(5/2)>11 give log-beta perturb ≤(6/5)ε. Every row's relative change is therefore ≤e^((56/5)ε)−1. At ε=1/480 this is bounded by 7/293<3/125. It suffices to certify
    −(A−E)/(A+E) >3/125
over [9/25,99/100]. Constants common to signed and absolute integrals cancel (no division by an interval crossing zero); one computes directed signed upper U<0 and positive absolute upper L, and certifies −U>(3/125)L. These are complete integrals of original marked rows, not integral of absolute already-summed signed density. Under perturbation, |Δ(A−E)|≤(e^((56/5)ε)−1)(A+E), implying negative sign.

Low-mid [.36,.58] signed/L1 directed 2D verifier evaluates each mark absolute sum cosh X cosh Y+cosh(3Y/2), multiplied by the same positive base and domain weight as signed. It has exact equilateral reduction; P5 factor is eliminated in both signed and abs-row sums by linearity and common column degree. High-mid [.57,.64] and [.64,.99] use separable signed Fourier atlas, but absolute rows are bounded by replacing f≤6/5 and taking products of scalar DC moments of both one-dimensional profiles, all three sheets. Adjacent slab overlap is intentional [.57,.58] and boundary .64, not an added integral. Exact slab ledgers and frozen scripts follow in companion notes.

## Intrinsic uniform side cube, with no shrinking shape tolerance at large R

For r≥1/3, fix 120° rays of the original circumcenter and vary true radial locations R_i=R+u_i. Side map f=(D_23,D_13,D_12), cosh D_ij=cosh R_i cosh R_j+(1/2)sinh R_i sinh R_j. At u=0 its Jacobian A=c (ones−I) with c=(√3/2)cosh R/sqrt(1+(3/4)sinh²R)∈[√3/2,1]. Thus ||A^−1||∞≤√3<2. In |u|∞≤ε≤.01, side distances >1 and each first partial in [0,1] (distance metric radial Lipschitz and positive derivative). For F=coshD, F_ii=F and 0≤F_ij≤F for nonnegative radii, so every |D_Hessian entry|≤coth D<2. Then Jacobian drift in ∞ norm ≤8||u||∞, Taylor remainder ≤4||u||∞². Banach map u=A^−1(Δside−remainder) maps ε-box to itself for |Δside|∞≤ε/3: 2(ε/3+4ε²)<ε, contraction Lipschitz≤16ε<1. Therefore all independent side-length shifts of size ≤ε/3 are realizable with exactly these radial shifts. Side triples determine hyperbolic triangle up to isometry/reflection, and sign is invariant under simultaneous placement and reflection exchanging axial anchors. For r<1/3, direct low-endpoint ratio criterion applies even to given valid side triples: D′≤D+ε/3, spread≤2ε/3, easier than source-movement bounds. Exclude all-coincident. This gives an intrinsic side cube of radius 1/1440 with the all-passed exact middle checks below; no uniform degeneration assumption at large D.

## Exact completed all-radius ledger and replay hashes

Author passes EXIT0: low-mid [9/25,29/50]=[.36,.58], 22 slabs width .01, 64×72 angular cells, minimum −U/L=65343260402740725722580810/2615383800356297797637175823. Middle [.57,.64], 14 slabs width .005 with 128 subdivisions per dyadic block, min 1078797039823077983891149054858/14738004012907348100310239081931. Middle [.64,.99], 70 slabs width .005 with 48 subdivisions/block, min 485632160319372425576360927992325704297/9871405473102515854960852496762080778858. Each exact fraction >3/125. Both overlap [.57,.58] and shared boundary .64 may be used to choose either cert at that radius; no integration over source radius is being performed. Low analytic r≤.36 and far analytic r≥.99 close both ends.

Replay Python code only (including final newline), no environment dependencies:
- `lowmid.py` below SHA-256 7a9c59c897f69e001c41a5f89d66ea1fc5ee36315249fa9da76dc85ab1887050
- `middle.py` below SHA-256 452bd066a6a9e14346e129fca9bdb9366e3bd2993afa5b5f59139d9ec828b2ae

Rational audit of refined beta endpoint: cosh D_eq(.36)>2 and cosh(13/10)<2 (sum through n=3 plus geometric bound for positive tail), giving D_new>13/10−2/480>5/4. e^(5/2)>11 from degree-five positive Taylor sum, hence coth(5/4)<6/5. The exp perturb factor minus one <7/293<3/125. Therefore the resulting true source-movement radius 1/480 and intrinsic side-length cube 1/1440 are certified uniformly over the entire equilateral range (exclude all-coincident perturbed triple). All phase factors are newly restored positive quantities; no sign for arbitrary triangles farther from this tube.


## Standalone exact replay

Save each Python block including the final newline. Both programs use only the Python standard library. Independent executions reproduced all signed-to-absolute margins on the stated intervals.

### `lowmid.py`

```python
from fractions import Fraction as F
from math import isqrt
from itertools import product
import sys
B=1<<96
def up(n,d):return -((-n)//d)
def Q(q):
 q=F(q);return q.numerator*B//q.denominator,up(q.numerator*B,q.denominator)
def I(a,b):return Q(a)[0],Q(b)[1]
Z=Q(0);O=Q(1)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[1],-a[0]
def sub(a,b):return add(a,neg(b))
def mul(a,b):
 z=[i*j for i in a for j in b];return min(z)//B,up(max(z),B)
def sq(a):
 q=[x*x for x in a];return (0 if a[0]<=0<=a[1] else min(q)//B),up(max(q),B)
def inv(a):
 assert a[0]>0
 return B*B//a[1],up(B*B,a[0])
def sqrt(a):
 assert a[0]>=0
 p=isqrt(a[1]*B);return isqrt(a[0]*B),p+(p*p<a[1]*B)
def sc(a,q):return mul(a,Q(q))
def P(a,n):
 if n==0:return O
 if n==1:return a
 b=P(sq(a),n//2);return b if n%2==0 else mul(b,a)
def fourth(a):return sqrt(sqrt(a))
def rootpower(a,n):return mul(P(a,n//4),P(fourth(a),n%4))
def cmul(a,b):return sub(mul(a[0],b[0]),mul(a[1],b[1])),add(mul(a[0],b[1]),mul(a[1],b[0]))
def at(x):
 p=sum(F((-1)**j)*x**(2*j+1)/(2*j+1) for j in range(50));q=p+x**101/101;return I(p,q)
pi=sub(sc(at(F(1,5)),16),sc(at(F(1,239)),4))
r3=sc(sqrt(Q(3)),F(1,4));src=[(Q(F(-1,2)),Z),(Q(F(1,4)),r3),(Q(F(1,4)),neg(r3))]
c45=sqrt(Q(F(1,2)));CV=[O,c45,Z,neg(c45),neg(O),neg(c45),Z,c45];SV=[Z,c45,O,c45,Z,neg(c45),neg(O),neg(c45)]
def region(Rl,Rh,nx,nt):
 rr=I(Rl,Rh);a=add(O,sq(rr));b=sc(rr,2);end=inv(sqrt(Q(3)));total=Z;mass=Z
 C=((O,Z),(Q(F(-1,2)),sc(sqrt(Q(3)),F(1,2))),(Q(F(-1,2)),sc(sqrt(Q(3)),F(-1,2))))
 step=sc(end,F(1,nt))
 coeff=[[0,0,8,16,18,10,2],[0,8,44,84,88,46,9],[8,44,130,210,205,104,20],[16,84,210,320,300,148,28],[18,88,205,300,270,129,24],[10,46,104,148,129,60,11],[2,9,20,28,24,26,11,2]]
 coeff[6][4]=24
 for k in range(nt):
  t=(sc(step,k)[0],sc(step,k+1)[1]); E=inv(add(O,sq(t))); T=mul(sub(O,sq(t)),E),sc(mul(t,E),2)
  cs,ss=zip(*(cmul(T,z) for z in C))
  for j in range(nx):
   x=I(F(j,nx),F(j+1,nx));s0=sqrt(sub(O,sq(x)))
   X=[];Y=[]
   lo=(1-Rh)**2; hi=(1+Rh)**2
   for c,s in zip(cs,ss):
    D=sub(a,mul(b,sub(mul(x,c),mul(s0,s))))
    H=sub(a,mul(b,add(mul(x,c),mul(s0,s))))
    X.append((max(Q(lo)[0],D[0]),min(Q(hi)[1],D[1])))
    Y.append((max(Q(lo)[0],H[0]),min(Q(hi)[1],H[1])))
   R=[mul(X[i],inv(Y[i])) for i in range(3)]
   W=[fourth(mul(X[i],Y[i])) for i in range(3)]
   common=O
   for i in range(3):
    common=mul(common,inv(mul(mul(X[i],Y[i]),W[i])))
   S=[]; G=Z; ab=Z
   for m in range(3):
    j0,k0=[i for i in range(3) if i!=m]
    U=fourth(mul(sq(R[m]),inv(mul(R[j0],R[k0]))))
    V=fourth(mul(R[j0],inv(R[k0])))
    cY=sc(add(sq(V),inv(sq(V))),F(1,2));p0=Z
    for l in range(5):p0=add(p0,P(V,l))
    g=sc(sub(mul(mul(sq(sub(U,O)),inv(U)),cY),mul(mul(sq(sub(V,O)),p0),inv(P(V,3)))),F(1,2))
    S.append(g);G=add(G,mul(W[m],g))
    ab=add(ab,mul(W[m],sc(add(mul(add(U,inv(U)),cY),add(P(V,3),inv(P(V,3)))),F(1,2))))
   wlo=min(w[0] for w in W);whi=max(w[1] for w in W)
   cent=Z
   for w,z in zip(W,S):cent=add(cent,mul(sub(w,(wlo,wlo)),z))
   best=None
   for i,j1,k1 in __import__('itertools').permutations(range(3)):
    if R[i][0]>R[j1][1] or R[j1][0]>R[k1][1] or R[i][0]>R[k1][1]:continue
    T0=fourth(mul(R[j1],inv(R[i])));T1=fourth(mul(R[k1],inv(R[j1])))
    if T0[1]<B or T1[1]<B:continue
    T0=(max(B,T0[0]),T0[1]);T1=(max(B,T1[0]),T1[1])
    xx=sub(T0,O); yy=sub(T1,O);xp=[P(xx,i)[0] for i in range(7)];yp=[P(yy,i)[0] for i in range(7)]
    poly=sum(coeff[ii][jj]*xp[ii]*yp[jj]//B for ii,jj in product(range(7),repeat=2))
    ub=neg(mul((poly,poly),inv(sc(mul(P(T0,3),P(T1,3)),4))))[1]
    best=ub if best is None else max(best,ub)
   assert best is not None
   G=(G[0],min(G[1],add(mul((wlo,wlo),(best,best)),cent)[1]))
   ratio=F(whi,wlo)
   if ratio<=2:
    rlo=F(max(q[0] for q in R),min(q[1] for q in R));xlo=max(F(0),(rlo-1)/(rlo+1))
    spread=sum(xlo**(2*z+1)/(2*z+1) for z in range(6))
    Neg=(spread+spread**3/6)*(spread/2+(spread/2)**3/6)
    G=(G[0],min(G[1],sc((wlo,wlo),-(1-ratio/2)*Neg)[1]))
   assert G[0]<=G[1]
   wt=mul(sub(O,sq(x)),add(O,sc(sq(x),2)))
   total=add(total,sc(mul(mul(mul(mul(common,G),E),wt),step),F(1,nx)))
   mass=add(mass,sc(mul(mul(mul(mul(common,ab),E),wt),step),F(1,nx)))
 print('radius',Rl,Rh,'EX',total,'/',B,[float(F(z,B)) for z in total],flush=True)
 print('L1',Rl,Rh,total[1],mass[1],flush=True); return total[1],mass[1]
allq=[]
for i in range(36,58):
 q=region(F(i,100),F(i+1,100),64,72)
 assert q[0]<0 and q[1]>0 and F(-q[0],q[1])>F(3,125)
 allq.append(F(-q[0],q[1]))
assert len(allq)==22 and min(allq)==F(65343260402740725722580810,2615383800356297797637175823)
print('LOWMID L1 MARGIN ALL PASS',min(allq))
```

### `middle.py`

```python
from fractions import Fraction as F
from itertools import product
from math import isqrt
import sys
S=1<<96
def ud(n,d): return -((-n)//d)
def Q(x):
 x=F(x);return x.numerator*S//x.denominator,ud(x.numerator*S,x.denominator)
O=Q(1);Z=Q(0)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[1],-a[0]
def sub(a,b):return add(a,neg(b))
def mul(a,b):
 q=[x*y for x in a for y in b];return min(q)//S,ud(max(q),S)
def sc(a,b): return mul(a,Q(b))
def sq(a):
 q=[a[0]**2,a[1]**2];return (0 if a[0]<=0<=a[1] else min(q)//S),ud(max(q),S)
def iv(a):
 assert a[0]>0,a
 return S*S//a[1],ud(S*S,a[0])
def rt(a):
 assert a[0]>=0
 j=isqrt(a[1]*S);return isqrt(a[0]*S),j+(j*j<a[1]*S)
def hp(a,e):
 t=O
 for _ in range(e//2):t=mul(t,a)
 return mul(t,rt(a)) if e%2 else t
def cp(a,b):
 return sub(mul(a[0],b[0]),mul(a[1],b[1])),add(mul(a[0],b[1]),mul(a[1],b[0]))
def ca(a,b):return add(a[0],b[0]),add(a[1],b[1])
def cb(a):return a[0],neg(a[1])
one=(O,Z);zero=(Z,Z)
rs=rt(Q(3));ed=iv(rs); cs=[O,Q(F(-1,2)),Q(F(-1,2))]; sn=[Z,sc(rs,F(1,2)),sc(rs,F(-1,2))]
phase=(Q(F(1,2)),sc(rs,F(1,2)))
phaseP=[one]
for _ in range(10):phaseP.append(cp(phaseP[-1],phase))
wgt=[F(1),F(-1,8),F(-1,8)]
def rows():
 out=[]
 for i in range(3):
  j,k=[l for l in range(3) if l!=i]
  a=[5]*3;a[i]=4
  for raw,c in [((2*x,-x+2*y,-x-2*y),F(1,4)) for x,y in product((-1,1),repeat=2)]+[((0,3*z,-3*z),F(-1,2)) for z in (-1,1)]:
   b=[0]*3;b[i],b[j],b[k]=raw
   plus=tuple((a0+b0)//2 for a0,b0 in zip(a,b));minus=tuple((a0-b0)//2 for a0,b0 in zip(a,b))
   out.append((plus,minus,c))
 return out
rows0=rows()
def shift(v,k):return tuple(v[(j+k)%3] for j in range(3))
profiles=list(set([a for a,b,c in rows0]+[shift(b,k) for a,b,c in rows0 for k in range(3)]))
def fn(lo,hi,n):
 R=(Q(lo)[0],Q(hi)[1]);delta=F(1)-hi
 cuts=[Z];q=delta
 while q<F(ed[0],S):cuts.append(Q(q));q*=2
 cuts.append(ed)
 cut=[neg(x) for x in cuts[::-1]]+cuts[1:]
 total={P:[zero,zero,zero] for P in profiles};dc={P:Z for P in profiles};blocks=[]
 for a,b in zip(cut,cut[1:]):
  for j in range(n):
   ll=add(a,sc(sub(b,a),F(j,n)));rr=add(a,sc(sub(b,a),F(j+1,n)));x=(ll[0],rr[1]); dx=sc(sub(b,a),F(1,n));x2=sq(x);invD=iv(add(O,x2))
   wt=mul(sc(dx,2),invD);cos=mul(sub(O,x2),invD);sin=mul(sc(x,2),invD)
   d=[mul(add(sq(sub(O,R)),mul(sq(add(O,R)),x2)),invD)]
   for k in (1,2):
    t=sub(add(O,sq(R)),sc(mul(R,sub(mul(cs[k],cos),mul(sn[k],sin))),2))
    d.append((max(t[0],Q(lo)[0]),t[1]))
   ps=[[hp(iv(z),j0) for j0 in range(5)] for z in d]
   co=rt(invD);e=(co,mul(x,co))
   e2=cp(e,e);e3=cp(e2,e);e5=cp(e3,e2);ez=(e,e3,e5)
   box={}
   for P in profiles:
    f=mul(mul(mul(ps[0][P[0]],ps[1][P[1]]),ps[2][P[2]]),wt)
    t=[(mul(f,z[0]),mul(f,z[1])) for z in ez]
    box[P]=(t,f)
    dc[P]=add(dc[P],f)
    total[P]=[ca(x0,y0) for x0,y0 in zip(total[P],t)]
   blocks.append((dx,box))
 # Orthogonal angular sheets with distinct nearest vertices
 ans=[]
 for k in (1,2):
  s=Z
  for plus,minus,c in rows0:
   minus=shift(minus,k);q=Z
   for l in range(3):
    z=cp(phaseP[k*(2*l+1)],cp(total[plus][l],cb(total[minus][l])))
    q=add(q,sc(z[1],wgt[l]))
   s=add(s,sc(q,c))
  ans.append(s)
 # Same-vertex sheet. Tilt negation allows factor two on the cross-cell
 # triangle u>w; the opposite triangle is exactly equal after the row sum.
 hold={P:[zero,zero,zero] for P in profiles}
 tot=Z
 for dx,box in blocks:
  t=Z
  for a,b,c in rows0:
   q=Z
   for j in range(3):q=add(q,sc(cp(box[a][0][j],cb(hold[b][j]))[1],wgt[j]))
   # Bound this row on the diagonal whole cell square (not doubled below).
   ep=sc(mul(mul(mul(dx,sq(dx)),box[a][1]),box[b][1]),3)[1]
   t=add(t,add(sc(q,2*c),sc((0,ep),c)))
  tot=add(tot,t)
  for P in profiles:hold[P]=[ca(x,z) for x,z in zip(hold[P],box[P][0])]
 ans.append(tot)
 S0=add(add(ans[0],ans[1]),ans[2])
 print(lo,hi,S0,[float(F(t,S)) for t in S0],flush=True)
 mass=Z
 for k in range(3):
  for a,b,c in rows0:mass=add(mass,sc(mul(dc[a],dc[shift(b,k)]),F(6,5)*abs(c)))
 print('L1',lo,hi,S0[1],mass[1],flush=True);return S0[1],mass[1]
for a,b,n,expected in [(114,128,128,F(1078797039823077983891149054858,14738004012907348100310239081931)),(128,198,48,F(485632160319372425576360927992325704297,9871405473102515854960852496762080778858))]:
 allq=[]
 for i in range(a,b):
  q=fn(F(i,200),F(i+1,200),n)
  assert q[0]<0 and q[1]>0 and F(-q[0],q[1])>F(3,125)
  allq.append(F(-q[0],q[1]))
 assert len(allq)==b-a and min(allq)==expected
 print('MIDDLE L1 MARGIN ALL PASS',min(allq))
```
