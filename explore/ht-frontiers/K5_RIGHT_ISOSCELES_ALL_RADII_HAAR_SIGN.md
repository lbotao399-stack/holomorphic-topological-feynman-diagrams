# Full mode-one K5 Haar negativity for every right-isosceles radius

For the same signed, fixed-shape radial Haar observable as in the [right and scalene analysis](K5_RIGHT_AND_SCALENE_FAR_HAAR_SIGNS.md), take the disk source triple
`(0, r exp(iπ/4), r exp(−iπ/4))`, with `0<r<1`.
The full Haar average is **strictly negative for every such radius**. This is an angular-integrated, fixed-shape sign; neither the placement integrand nor arbitrary K5 source shapes acquire a sign from it. The physical mark weights are retained. Positive common normalization factors can be stripped.

## Atlas and replay

| Closed radius interval | Method | Cells | Replay |
| --- | --- | ---: | --- |
| `(0,0.30]` | analytic side-weight comparison | — | earlier right-and-scalene analysis |
| `[0.30,0.57]` | directed angular boxes | 27 | boxes030057.py |
| `[0.57,0.58]` | Fourier DFT and interpolation | 4 | dft057058.py |
| `[0.58,0.90]` | Fourier DFT and interpolation | 92 | dft058090.py |
| `[0.90,0.97]` | Fourier DFT and interpolation | 77 | dft090097.py |
| `[0.97,0.99]` | Fourier DFT and interpolation | 35 | dft097099.py |
| `[0.99,0.999]` | tangent angular charts, Gauss-8 and interpolation | 73 | tan0990999.py |
| `[0.999,a]` | Gauss-16 and interval ratio | 23 | ratio_mid_prefix.py |
| `[a,0.999999]` | Gauss-16 and interval ratio | 5 | ratio_mid_finish.py |
| `[0.999999,b]` | Gauss-16 and interval ratio | 10 | ratio_far_prefix.py |
| `[b,1−2^−27]` | Gauss-16 and interval ratio | 3 | ratio_far_finish.py |
| `[1−2^−27,1)` | analytic negative resonance | — | proof below |

Here `a=1−10^−3(7/8)^8(5/6)^9(4/5)^6` and `b=1−10^−6(3/4)^10`. All seams agree in exact rational arithmetic. Every one of the **349** numerical cells passed an independent run of the pinned directed checkers. Save the ten Python blocks under their displayed names (including the final newline) and run each with Python 3 and no arguments. The numerical proof uses exact integer/dyadic/fraction arithmetic and finite error bounds, not floats printed for inspection. Near zero the true leg length is `R=2 artanh r` and the hypotenuse length is `H` with `cosh H=cosh² R`. For `r≤0.30`, `e^H<5/2` and `sinh H/sinh R=√(1+cosh² R)<8/5`, so the original strict side-weight test applies.

## Angular and radial error control

The positive kernel for the remaining angular pair is
`[F0(2+cos(u−w))−2F1(cos u+cos w)+F2 cos(u+w)]/8`,
with the three coefficients from the previous right-shape reduction. Before the residual sine weight the axial rows separate in `u,w`. The Fourier coefficients of `|sin((u−w)/2)|^3` are `12/[π(1−4n²)(9−4n²)]`. For truncation after `N≥2`, the uniform error is at most `128/(105πN³)`. Each finite checker multiplies the bound by the appropriate unsigned pre-sine mass. The DFT check bounds alias tails on an annulus where every linear factor stays nonzero. The interpolation steps use strict bounds on the second radial derivative of each unsigned row, including the beta markers; agreement at endpoints alone is not used.

The real tangent coordinate near either angular pole has hot numerator `δ²+(1+r)²t²`, and cold numerator `δ²(1+t²)+2r(t−1)²`, with `δ=1−r`. The code encloses Legendre nodes and weights rationally and bounds its Taylor remainder using disks separated from all polynomial roots. Degree 15 (Gauss-8) or 31 (Gauss-16) is integrated exactly before the remainder bound. In the final ratio leaves the elementary transfer `D(r')/D(r) ∈ [q²,r'/r]`, `q=(1−r')/(1−r)`, moves the positive and negative mass separately; the changed marker weights are included.

## Analytic endpoint proof

Put δ=1−r and assume initially δ≤1/100. Use the two-angle reduced integral in the scalene far note, normalize dα dθ/(2π²), and put u=θ+α and w=θ−α modulo 2π; these are independent circular variables with normalized measure. The sine weight is |sin((u−w)/2)|³. Each variable is assigned its nearest of the two sites ±π/4, with local distances t and s in [−π,π]. At a nonnearest site the angular distance is at least π/4, so its denominator D=δ²+4r sin²(distance/2)≥r(2−√2)>1/2. At a nearest site D(t)≥δ²+t²/3 (since 4r/π²>1/3). Each outer label has axial total exponent 5/2 or 2; mark has total 2. Thus cold factors contribute at most 32. For the A rows, each individual exponent is in {1/2,1,3/2,2}, and at most one outer label on distinct sites can be hot at power 2: the mark exponents are 1±1/2, and the two nonmark labels in an A row have respective tilts of moduli 1/2 and 3/2. Same-site hot powers total at most 5/2.

P5 kernel K: its two poles b_j modulo π are separated by π/4. Assign each b its nearest pole, so other reciprocal denominator ≤2. The product of numerator sine-squares at b is bounded by 2 sin²(b−b_j)+2 min(sin²((u+φ_j)/2),sin²((w+φ_j)/2)). This follows by applying sine addition and (a+b)²≤2a²+2b² separately to both factors, each other factor ≤1. Extending each bounding integrand over the full b circle and using the normalized Poisson integral 1/(1−r²), obtain K≤3+(4/δ) times the sum of the two minima, i.e. K≤3+(t²+s²)/δ on a distinct-site sector, and K≤9/δ everywhere. Also K≥1/128 everywhere: denominators ≤4 and normalized sine-square product average is (2+cos2α)/8≥1/8.

Write p'=max(p,1) for hot powers. D^-p≤2D^-p' because D≤4. With normalized circular measure, ∫D^-p' ≤δ^(1−2p') for p'=1,3/2,2, by running the standard (1+x²)^−p' integral over the real line and bounding it above by π. Also ∫t²D^-p'/δ≤3δ^(1−2p') in all three cases, using t²≤3D; p'=1 gives 3/δ, p'=3/2 uses D^−1/2≤1/δ, p'=2 uses the prior p'=1 moment. For the same-site chart ∫|t|³D^-p'≤10 if p'=1, and ≤10/δ if p'=3/2 or 2, using |t|≤π and t²≤3D. The cold factor 32 and integrating over the full independent circles overbound every assigned sector.

Distinct-site A row after upgrade p'+q'≤7/2. Its angular mass ≤32·36 δ^−5 on each such sector, since (3+3+3)·2²=36. Same-site A row has pairs after upgrade only (2,1), (3/2,1), (1,3/2), (1,2), or a lesser pair. Sine weight ≤(|t|³+|s|³)/2. Given those pairs the product moment with cubic weighting is at most 40δ^−3 including the two upgrade factors. Thus each of the two same-site sectors contributes at most 32·9·40δ^−4. Per row all four sectors total ≤(2304+23040/100)δ^−5<3000δ^−5. Positive row coefficient sum is 3 (four rows of weight 1/4 for each mark).

For true marker weights B, let R denote the right leg and H the hypotenuse. B_leg/B_apex≤ (3/2)e^((R−H)/2)/sqrt(1−r²)≤3/(1+r)≤3, since cosh H=cosh² R and hence e^H≥e^(2R)/4. The ratio of the J1 factors is less than 3/2, from 2/15≤J1(m)≤π/16. Therefore all positive A contributions are at most 27000 B_apex δ^−5.

For the negative side retain only the apex E row with hot powers (2,2) at one distinct-site pair. Other axle denominators each have power 1/2, thus their factors multiply to ≥1/4. In its box |t|,|s|≤δ, sine weight ≥1/8, K≥1/128, and two hot factors are ≥(2δ²)^−4. The box has normalized measure δ²/π² and row weight magnitude 1/2, giving negative magnitude ≥ B_apex δ^−6/(131072π²)> B_apex δ^−6/1310720. Finally 27000·1310720=35389440000<2^36. The bounds imply strict overall negativity, restoring all positive prefactors if desired.


For the strengthened quantitative bound, define `A0=2+cos(u−w)`, `C0=cos u+cos w`, and `E0=cos(u+w)`. Then `A0−√2 C0=(√2 cos α−cos θ)^2+sin² θ≥0`, and the exact reduced kernel is this nonnegative term divided by `8(1−r²)), plus
`[√2 C0/(1+r)+r²(A0+E0)/(1+r⁴)−√2 r(1+r²)C0/(1+r⁴)]/8`.
In the next paragraph these three harmonics are denoted `A,C,E`; the final mass inequality uses `E` for the negative row mass as in the preceding calculation.

## Improved explicit threshold δ≤2^−27

Keep the same positive side bound 27000 B_apex δ^−5. On each of the two distinct resonant boxes |t|,|s|≤δ≤1/100, sine-cubed weight ≥1/4, and the two cold E denominators are each ≤2+2δ<9/4, hence product with powers 1/2 ≥4/9. In the sum-of-squares form of K above, C∈[√2−2δ,√2+2δ], A≥2−2δ, E≥1−2δ². The regular bracket is at least 1−√2δ+(49/100)(3−2δ−2δ²)−(2+2√2δ)>2/5 using r²/(1+r⁴)≥49/100 and r(1+r²)/(1+r⁴)≤1. Hence K≥1/20. Each two independent hot factors of power 2 integrates after scaling as (δ^−3/(2π))∫_{−1}^1(1+x²)^−2 dx, with lower 5δ^−3/(8π) since exact integral is 1/2+π/4>5/4. Combining the two distinct boxes and row weight 1/2 gives E>B_apex δ^−6/4608, via π²<10. Since 27000·4608=124416000<2^27, strict full physical negativity holds for 1−2^−27≤r<1. This supersedes the earlier threshold but not the independent compact certificates.


## Pinned scripts

### `boxes030057.py`

SHA-256: `45f776c86abd7ecca6093de45d26622cacb8782b9a2c58a93fbd265b201d481d`.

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
from math import comb
def cat(j):return F(comb(2*j,j),j+1)
def beta(C):
 z=sub(Q(C),sqrt(Q(C*C-1))); m=sq(z);out=Q(F(1,16));cc=F(1,2);L=24
 for j in range(1,L+1):
  out=sub(out,sc(P(m,j),cc*cat(j+1)/4**(j+2)))
  cc*=F(2*j-1,2*j+2)
 tail=sc(P(m,L+1),cat(L+2)/4**(L+3));out=(out[0]-tail[1],out[1])
 return mul(out,inv(sqrt(z)))
c45=sqrt(Q(F(1,2)));DIR=[(O,Z),(c45,c45),(c45,neg(c45))]
def region(hem,nx,nt,lo,hi):
 r=I(lo,hi);r2=sq(r);d=sub(O,r2);q=add(O,sq(r2));f0=add(inv(d),mul(r2,inv(q)));f1=mul(mul(r,c45),add(inv(d),mul(add(O,r2),inv(q))));f2=mul(r2,inv(q))
 L=(1+lo*lo)/(1-lo*lo);H=(1+hi*hi)/(1-hi*hi)
 bl=(beta(L)[0],beta(H)[1]);bh=(beta(L*L)[0],beta(H*H)[1]);bp=mul(bl,inv(sqrt(d)));nF=[bh,bp,bp];R0=[Z,r,r]
 dlo=Q((1-hi)**2)[0];dhi=Q((1+hi)**2)[1]
 total=Z
 coeff=[[0,0,8,16,18,10,2],[0,8,44,84,88,46,9],[8,44,130,210,205,104,20],[16,84,210,320,300,148,28],[18,88,205,300,270,129,24],[10,46,104,148,129,60,11],[2,9,20,28,24,11,2]]
 for k in range(nt):
  t=I(F(k,nt),F(k+1,nt));E=inv(add(O,sq(t)));T=sc(mul(sub(O,sq(t)),E),hem),sc(mul(t,E),2)
  cs,ss=zip(*(cmul(T,z) for z in DIR))
  for j in range(nx):
   x=I(F(j,nx),F(j+1,nx));s0=sqrt(sub(O,sq(x)))
   X=[];Y=[]
   for R,c,s in zip(R0,cs,ss):
    D=sub(add(O,sq(R)),sc(mul(R,sub(mul(x,c),mul(s0,s))),2))
    H=sub(add(O,sq(R)),sc(mul(R,add(mul(x,c),mul(s0,s))),2))
    X.append((max(dlo,D[0]),min(dhi,D[1])));Y.append((max(dlo,H[0]),min(dhi,H[1])))
   R=[mul(X[i],inv(Y[i])) for i in range(3)];W=[mul(nF[i],fourth(mul(X[i],Y[i]))) for i in range(3)]
   common=O
   for i in range(3):common=mul(common,inv(mul(mul(X[i],Y[i]),fourth(mul(X[i],Y[i])))))
   S=[]; G=Z
   for m in range(3):
    j0,k0=[i for i in range(3) if i!=m]
    U=fourth(mul(sq(R[m]),inv(mul(R[j0],R[k0]))));V=fourth(mul(R[j0],inv(R[k0])))
    cY=sc(add(sq(V),inv(sq(V))),F(1,2));p0=Z
    for l in range(5):p0=add(p0,P(V,l))
    g=sc(sub(mul(mul(sq(sub(U,O)),inv(U)),cY),mul(mul(sq(sub(V,O)),p0),inv(P(V,3)))),F(1,2))
    S.append(g);G=add(G,mul(W[m],g))
   wlo=min(w[0] for w in W);whi=max(w[1] for w in W);cent=Z
   for w,z in zip(W,S):cent=add(cent,mul(sub(w,(wlo,wlo)),z))
   best=None
   for i,j1,k1 in __import__('itertools').permutations(range(3)):
    if R[i][0]>R[j1][1] or R[j1][0]>R[k1][1] or R[i][0]>R[k1][1]:continue
    U=fourth(mul(R[j1],inv(R[i])));V=fourth(mul(R[k1],inv(R[j1])))
    if U[1]<B or V[1]<B:continue
    U=(max(B,U[0]),U[1]);V=(max(B,V[0]),V[1])
    xx=sub(U,O);yy=sub(V,O);xp=[P(xx,i)[0] for i in range(7)];yp=[P(yy,i)[0] for i in range(7)]
    poly=sum(coeff[ii][jj]*xp[ii]*yp[jj]//B for ii,jj in product(range(7),repeat=2))
    ub=neg(mul((poly,poly),inv(sc(mul(P(U,3),P(V,3)),4))))[1]
    best=ub if best is None else max(best,ub)
   assert best is not None
   G=(G[0],min(G[1],add(mul((wlo,wlo),(best,best)),cent)[1]))
   ratio=F(whi,wlo)
   if ratio<=2:
    rl=F(max(q[0] for q in R),min(q[1] for q in R));zlo=max(F(0),(rl-1)/(rl+1));spread=sum(zlo**(2*z+1)/(2*z+1) for z in range(6))
    Neg=(spread+spread**3/6)*(spread/2+(spread/2)**3/6)
    G=(G[0],min(G[1],sc((wlo,wlo),-(1-ratio/2)*Neg)[1]))
   assert G[0]<=G[1]
   K=add(sub(sc(mul(f0,add(O,sc(sq(x),2))),F(1,8)),sc(mul(f1,mul(T[0],x)),F(1,2))),sc(mul(f2,sub(sc(sq(T[0]),2),O)),F(1,8)))
   K=(max(K[0],Q(F(1,8)/(1+hi)**4)[0]),K[1]);assert K[0]<=K[1]
   g=mul(mul(mul(mul(common,G),E),sub(O,sq(x))),K)
   total=add(total,sc(g,F(1,nx*nt)))
 print('RIGHT',lo,hi,hem,total,B,[float(F(z,B)) for z in total])
 return total
for j in range(30,57):
 lo,hi=F(j,100),F(j+1,100)
 z=[region(k,40,44,lo,hi) for k in (1,-1)]
 assert sum(q[1] for q in z)<0
print('RIGHT FAMILY ALL 27 PASS')
```

### `dft057058.py`

SHA-256: `d4ddf5adb6094bca8334141c4f690eb9cccf7b83638f9094a44a8177dca4c310`.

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
from math import comb
def cat(j):return F(comb(2*j,j),j+1)
def beta(C):
 z=sub(Q(C),sqrt(Q(C*C-1))); m=sq(z);out=Q(F(1,16));cc=F(1,2);L=24
 for j in range(1,L+1):
  out=sub(out,sc(P(m,j),cc*cat(j+1)/4**(j+2)))
  cc*=F(2*j-1,2*j+2)
 tail=sc(P(m,L+1),cat(L+2)/4**(L+3));out=(out[0]-tail[1],out[1])
 return mul(out,inv(sqrt(z)))
c45=sqrt(Q(F(1,2)));DIR=[(O,Z),(c45,c45),(c45,neg(c45))]

N=16; L=128
cos=Z
for i in range(5):cos=sqrt(sc(add(O,cos),F(1,2)))
# cos(pi/64): starting pi/2; 5 halvings.
sin=sqrt(sub(O,sq(cos)))
R=[(O,Z)]
for i in range(L-1):R.append(cmul(R[-1],(cos,sin)))
assert R[32][0][0]<=0<=R[32][0][1] and R[32][1][0]<=B<=R[32][1][1]
AX=[]
for m in range(3):
 j,k=[i for i in range(3) if i!=m]
 for x,y in product((-1,1),repeat=2):
  t=[None]*3;t[m]=2*x;t[j]=-x+2*y;t[k]=-x-2*y
  p=tuple((4 if i==m else 5)+t[i] for i in [1,2])
  q=tuple((4 if i==m else 5)-t[i] for i in [1,2])
  AX.append((m,p,q,F(1,4)))
 for y in (-1,1):
  t=[None]*3;t[m]=0;t[j]=3*y;t[k]=-3*y
  p=tuple((4 if i==m else 5)+t[i] for i in [1,2])
  q=tuple((4 if i==m else 5)-t[i] for i in [1,2])
  AX.append((m,p,q,F(-1,2)))
PATS=sorted(set(p for m,p,q,w in AX)|set(q for m,p,q,w in AX))
cplus=(c45,c45);cminus=(c45,neg(c45))
def four(r):
 ri=Q(r);r2=sq(ri);d=sub(O,r2);q=add(O,sq(r2))
 f0=add(inv(d),mul(r2,inv(q)));f1=mul(mul(ri,c45),add(inv(d),mul(add(O,r2),inv(q))));f2=mul(r2,inv(q))
 K={(0,0):sc(f0,F(1,4)),(1,-1):sc(f0,F(1,16)),(-1,1):sc(f0,F(1,16)),(1,1):sc(f2,F(1,16)),(-1,-1):sc(f2,F(1,16))}
 for k in [(0,1),(0,-1),(1,0),(-1,0)]:K[k]=sc(f1,F(-1,8))
 C=(1+r*r)/(1-r*r);b1=mul(beta(C),inv(sqrt(d)));MB=[beta(C*C),b1,b1]
 cs = {n: sc(inv(pi),F(12,(1-4*n*n)*(9-4*n*n))) for n in range(N+1)}
 raw={p:[] for p in PATS}
 for z in R:
  di=[inv(sub(add(O,r2),sc(mul(ri,cmul(z,a)[0]),2))) for a in (cplus,cminus)]
  dr=[[rootpower(h,i) for i in range(9)] for h in di]
  for p in PATS: raw[p].append(mul(dr[0][p[0]],dr[1][p[1]]))
 def fcoef(p,n):
  vals=raw[p]; a=b=Z
  for j,v in enumerate(vals):
   w=R[j*n % L];a=add(a,mul(v,w[0]));b=add(b,mul(v,w[1]))
  # D analytic on [4/5,5/4], each linear factor modulus >=1/4, sum p+q<=4.
  alias=2*4**8*F(4,5)**(L-n)/(1-F(4,5)**L)
  A=I(-alias,alias)
  return add(sc(a,F(1,L)),A),add(sc(b,F(1,L)),A)
 co={(p,n):fcoef(p,n) for p in PATS for n in range(N+2)}
 def ff(p,n):
  a,b=co[p,abs(n)]
  return (a,b) if n>=0 else (a,neg(b))
 def ip(p,q,n):
  x=Z
  for (k,l),c in K.items(): x=add(x,mul(c,cmul(ff(p,n+k),ff(q,-n+l))[0]))
  return x
 S=A=Z
 for m,p,q,w in AX:
  dc=ip(p,q,0);tot=mul(cs[0],dc)
  assert dc[0]>0
  for n in range(1,N+1):tot=add(tot,sc(mul(cs[n],ip(p,q,n)),2))
  S=add(S,sc(mul(MB[m],tot),w))
  A=add(A,sc(mul(MB[m],dc),abs(w)))
 tail=mul(A,sc(inv(pi),F(128,105*N**3)))
 S=add(S,(-tail[1],tail[1]))
 print('FOURIER',r,S,A,B,[float(F(i,B)) for i in (*S,*A)],flush=True)
 return S,A
cells=[]
for j in range(5):cells.append(four(F(57,100)+F(j,400)))
for j,(a,b) in enumerate(zip(cells,cells[1:])):
 U=max(a[0][1],b[0][1])+up(3500*max(a[1][1],b[1][1]),8*400**2)
 print('LINEAR',j,U,B,flush=True)
 assert U<0
print('RIGHT [.57,.58] FOURIER PILOT PASS')
```

### `dft058090.py`

SHA-256: `e7b538d3071941fd957095e94674443deadb30113f31275d5c9c1a98ce678bb0`.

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
from math import comb
def cat(j):return F(comb(2*j,j),j+1)
def beta(C):
 z=sub(Q(C),sqrt(Q(C*C-1))); m=sq(z);out=Q(F(1,16));cc=F(1,2);L=24
 for j in range(1,L+1):
  out=sub(out,sc(P(m,j),cc*cat(j+1)/4**(j+2)))
  cc*=F(2*j-1,2*j+2)
 tail=sc(P(m,L+1),cat(L+2)/4**(L+3));out=(out[0]-tail[1],out[1])
 return mul(out,inv(sqrt(z)))
c45=sqrt(Q(F(1,2)));DIR=[(O,Z),(c45,c45),(c45,neg(c45))]

N=16
from functools import lru_cache
@lru_cache(None)
def roots(L):
 cos=Z
 for i in range(L.bit_length()-3):cos=sqrt(sc(add(O,cos),F(1,2)))
 sin=sqrt(sub(O,sq(cos)))
 R=[(O,Z)]
 for i in range(L-1):R.append(cmul(R[-1],(cos,sin)))
 assert R[L//4][0][0]<=0<=R[L//4][0][1] and R[L//4][1][0]<=B<=R[L//4][1][1]
 return R
AX=[]
for m in range(3):
 j,k=[i for i in range(3) if i!=m]
 for x,y in product((-1,1),repeat=2):
  t=[None]*3;t[m]=2*x;t[j]=-x+2*y;t[k]=-x-2*y
  p=tuple((4 if i==m else 5)+t[i] for i in [1,2])
  q=tuple((4 if i==m else 5)-t[i] for i in [1,2])
  AX.append((m,p,q,F(1,4)))
 for y in (-1,1):
  t=[None]*3;t[m]=0;t[j]=3*y;t[k]=-3*y
  p=tuple((4 if i==m else 5)+t[i] for i in [1,2])
  q=tuple((4 if i==m else 5)-t[i] for i in [1,2])
  AX.append((m,p,q,F(-1,2)))
PATS=sorted(set(p for m,p,q,w in AX)|set(q for m,p,q,w in AX))
cplus=(c45,c45);cminus=(c45,neg(c45))
def four(r):
 d0=F(1,2)
 while d0>1-r:d0/=2
 RR=1-d0/2
 L=64
 def err(L,n):return 2*(2/d0)**8*RR**(L-n)/(1-RR**L)
 while err(L,N+1)>F(1,1<<32):L*=2
 R=roots(L)
 alias=err(L,N+1);Aalias=I(-alias,alias)
 ri=Q(r);r2=sq(ri);d=sub(O,r2);q=add(O,sq(r2))
 f0=add(inv(d),mul(r2,inv(q)));f1=mul(mul(ri,c45),add(inv(d),mul(add(O,r2),inv(q))));f2=mul(r2,inv(q))
 K={(0,0):sc(f0,F(1,4)),(1,-1):sc(f0,F(1,16)),(-1,1):sc(f0,F(1,16)),(1,1):sc(f2,F(1,16)),(-1,-1):sc(f2,F(1,16))}
 for k in [(0,1),(0,-1),(1,0),(-1,0)]:K[k]=sc(f1,F(-1,8))
 C=(1+r*r)/(1-r*r);b1=mul(beta(C),inv(sqrt(d)));MB=[beta(C*C),b1,b1]
 cs = {n: sc(inv(pi),F(12,(1-4*n*n)*(9-4*n*n))) for n in range(N+1)}
 raw={p:[] for p in PATS}
 for z in R:
  di=[inv(sub(add(O,r2),sc(mul(ri,cmul(z,a)[0]),2))) for a in (cplus,cminus)]
  dr=[[rootpower(h,i) for i in range(9)] for h in di]
  for p in PATS:
   if p[0]>p[1]:continue
   raw[p].append(mul(dr[0][p[0]],dr[1][p[1]]))
 def fcoef(p,n):
  vals=raw[p]; a=b=Z
  for j,v in enumerate(vals):
   w=R[j*n % L];a=add(a,mul(v,w[0]));b=add(b,mul(v,w[1]))
  # D analytic on [4/5,5/4], each linear factor modulus >=1/4, sum p+q<=4.
  return add(sc(a,F(1,L)),Aalias),add(sc(b,F(1,L)),Aalias)
 co={(p,n):fcoef(p,n) for p in PATS if p[0]<=p[1] for n in range(N+2)}
 def ff(p,n):
  if p[0]>p[1]:p=p[::-1];n=-n
  a,b=co[p,abs(n)]
  return (a,b) if n>=0 else (a,neg(b))
 def ip(p,q,n):
  x=Z
  for (k,l),c in K.items(): x=add(x,mul(c,cmul(ff(p,n+k),ff(q,-n+l))[0]))
  return x
 S=A=Z
 for m,p,q,w in AX:
  dc=ip(p,q,0);tot=mul(cs[0],dc)
  assert dc[0]>0
  for n in range(1,N+1):tot=add(tot,sc(mul(cs[n],ip(p,q,n)),2))
  S=add(S,sc(mul(MB[m],tot),w))
  A=add(A,sc(mul(MB[m],dc),abs(w)))
 tail=mul(A,sc(inv(pi),F(128,105*N**3)))
 S=add(S,(-tail[1],tail[1]))
 return S,A
lo=F(58,100); end=F(9,10)
i=0
a=four(lo)
worst=None
while lo<end:
 hi=min(end,lo+(1-lo)/64)
 b=four(hi)
 C=F(675,8)*(hi-lo)**2/(1-hi)**2
 M=max(a[1][1],b[1][1])
 U=max(a[0][1],b[0][1])+up(M*C.numerator,C.denominator)
 print('CONTIG',i,lo,hi,U,B,flush=True)
 assert U<0
 worst=U if worst is None else max(worst,U)
 lo,a=hi,b;i+=1
print('RIGHT FOURIER CONTIG PASS',i,worst,B)
```

### `dft090097.py`

SHA-256: `1665c19a4a19cc5d3ae538855f953eeca9ef50167cff8ac772b9b6a1c427fc72`.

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
from math import comb
def cat(j):return F(comb(2*j,j),j+1)
def beta(C):
 z=sub(Q(C),sqrt(Q(C*C-1))); m=sq(z);out=Q(F(1,16));cc=F(1,2);L=24
 for j in range(1,L+1):
  out=sub(out,sc(P(m,j),cc*cat(j+1)/4**(j+2)))
  cc*=F(2*j-1,2*j+2)
 tail=sc(P(m,L+1),cat(L+2)/4**(L+3));out=(out[0]-tail[1],out[1])
 return mul(out,inv(sqrt(z)))
c45=sqrt(Q(F(1,2)));DIR=[(O,Z),(c45,c45),(c45,neg(c45))]

N=16
from functools import lru_cache
@lru_cache(None)
def roots(L):
 cos=Z
 for i in range(L.bit_length()-3):cos=sqrt(sc(add(O,cos),F(1,2)))
 sin=sqrt(sub(O,sq(cos)))
 R=[(O,Z)]
 for i in range(L-1):R.append(cmul(R[-1],(cos,sin)))
 assert R[L//4][0][0]<=0<=R[L//4][0][1] and R[L//4][1][0]<=B<=R[L//4][1][1]
 return R
AX=[]
for m in range(3):
 j,k=[i for i in range(3) if i!=m]
 for x,y in product((-1,1),repeat=2):
  t=[None]*3;t[m]=2*x;t[j]=-x+2*y;t[k]=-x-2*y
  p=tuple((4 if i==m else 5)+t[i] for i in [1,2])
  q=tuple((4 if i==m else 5)-t[i] for i in [1,2])
  AX.append((m,p,q,F(1,4)))
 for y in (-1,1):
  t=[None]*3;t[m]=0;t[j]=3*y;t[k]=-3*y
  p=tuple((4 if i==m else 5)+t[i] for i in [1,2])
  q=tuple((4 if i==m else 5)-t[i] for i in [1,2])
  AX.append((m,p,q,F(-1,2)))
PATS=sorted(set(p for m,p,q,w in AX)|set(q for m,p,q,w in AX))
cplus=(c45,c45);cminus=(c45,neg(c45))
def four(r):
 d0=F(1,2)
 while d0>1-r:d0/=2
 RR=1-d0/2
 L=64
 def err(L,n):return 2*(2/d0)**8*RR**(L-n)/(1-RR**L)
 while err(L,N+1)>F(1,1<<32):L*=2
 R=roots(L)
 alias=err(L,N+1);Aalias=I(-alias,alias)
 ri=Q(r);r2=sq(ri);d=sub(O,r2);q=add(O,sq(r2))
 f0=add(inv(d),mul(r2,inv(q)));f1=mul(mul(ri,c45),add(inv(d),mul(add(O,r2),inv(q))));f2=mul(r2,inv(q))
 K={(0,0):sc(f0,F(1,4)),(1,-1):sc(f0,F(1,16)),(-1,1):sc(f0,F(1,16)),(1,1):sc(f2,F(1,16)),(-1,-1):sc(f2,F(1,16))}
 for k in [(0,1),(0,-1),(1,0),(-1,0)]:K[k]=sc(f1,F(-1,8))
 C=(1+r*r)/(1-r*r);b1=mul(beta(C),inv(sqrt(d)));MB=[beta(C*C),b1,b1]
 cs = {n: sc(inv(pi),F(12,(1-4*n*n)*(9-4*n*n))) for n in range(N+1)}
 raw={p:[] for p in PATS}
 for z in R:
  di=[inv(sub(add(O,r2),sc(mul(ri,cmul(z,a)[0]),2))) for a in (cplus,cminus)]
  dr=[[rootpower(h,i) for i in range(9)] for h in di]
  for p in PATS:
   if p[0]>p[1]:continue
   raw[p].append(mul(dr[0][p[0]],dr[1][p[1]]))
 def fcoef(p,n):
  vals=raw[p]; a=b=Z
  for j,v in enumerate(vals):
   w=R[j*n % L];a=add(a,mul(v,w[0]));b=add(b,mul(v,w[1]))
  # D analytic on [4/5,5/4], each linear factor modulus >=1/4, sum p+q<=4.
  return add(sc(a,F(1,L)),Aalias),add(sc(b,F(1,L)),Aalias)
 co={(p,n):fcoef(p,n) for p in PATS if p[0]<=p[1] for n in range(N+2)}
 def ff(p,n):
  if p[0]>p[1]:p=p[::-1];n=-n
  a,b=co[p,abs(n)]
  return (a,b) if n>=0 else (a,neg(b))
 def ip(p,q,n):
  x=Z
  for (k,l),c in K.items(): x=add(x,mul(c,cmul(ff(p,n+k),ff(q,-n+l))[0]))
  return x
 S=A=Z
 for m,p,q,w in AX:
  dc=ip(p,q,0);tot=mul(cs[0],dc)
  assert dc[0]>0
  for n in range(1,N+1):tot=add(tot,sc(mul(cs[n],ip(p,q,n)),2))
  S=add(S,sc(mul(MB[m],tot),w))
  A=add(A,sc(mul(MB[m],dc),abs(w)))
 tail=mul(A,sc(inv(pi),F(128,105*N**3)))
 S=add(S,(-tail[1],tail[1]))
 return S,A
lo=F(9,10); end=F(97,100)
i=0
a=four(lo)
worst=None
while lo<end:
 hi=min(end,lo+(1-lo)/64)
 b=four(hi)
 C=F(675,8)*(hi-lo)**2/(1-hi)**2
 M=max(a[1][1],b[1][1])
 U=max(a[0][1],b[0][1])+up(M*C.numerator,C.denominator)
 if i%5==0:print('CONTIG',i,float(lo),float(hi),U,B,flush=True)
 assert U<0
 worst=U if worst is None else max(worst,U)
 lo,a=hi,b;i+=1
print('RIGHT FOURIER CONTIG PASS',i,worst,B)
```

### `dft097099.py`

SHA-256: `51e46ccac5ee0c1e977ae126587fd2bed05676780cb370ce79bee4b4ef7bea1b`.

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
from math import comb
def cat(j):return F(comb(2*j,j),j+1)
def beta(C):
 z=sub(Q(C),sqrt(Q(C*C-1))); m=sq(z);out=Q(F(1,16));cc=F(1,2);L=24
 for j in range(1,L+1):
  out=sub(out,sc(P(m,j),cc*cat(j+1)/4**(j+2)))
  cc*=F(2*j-1,2*j+2)
 tail=sc(P(m,L+1),cat(L+2)/4**(L+3));out=(out[0]-tail[1],out[1])
 return mul(out,inv(sqrt(z)))
c45=sqrt(Q(F(1,2)));DIR=[(O,Z),(c45,c45),(c45,neg(c45))]

N=16
from functools import lru_cache
@lru_cache(None)
def roots(L):
 cos=Z
 for i in range(L.bit_length()-3):cos=sqrt(sc(add(O,cos),F(1,2)))
 sin=sqrt(sub(O,sq(cos)))
 R=[(O,Z)]
 for i in range(L-1):R.append(cmul(R[-1],(cos,sin)))
 assert R[L//4][0][0]<=0<=R[L//4][0][1] and R[L//4][1][0]<=B<=R[L//4][1][1]
 return R
AX=[]
for m in range(3):
 j,k=[i for i in range(3) if i!=m]
 for x,y in product((-1,1),repeat=2):
  t=[None]*3;t[m]=2*x;t[j]=-x+2*y;t[k]=-x-2*y
  p=tuple((4 if i==m else 5)+t[i] for i in [1,2])
  q=tuple((4 if i==m else 5)-t[i] for i in [1,2])
  AX.append((m,p,q,F(1,4)))
 for y in (-1,1):
  t=[None]*3;t[m]=0;t[j]=3*y;t[k]=-3*y
  p=tuple((4 if i==m else 5)+t[i] for i in [1,2])
  q=tuple((4 if i==m else 5)-t[i] for i in [1,2])
  AX.append((m,p,q,F(-1,2)))
PATS=sorted(set(p for m,p,q,w in AX)|set(q for m,p,q,w in AX))
cplus=(c45,c45);cminus=(c45,neg(c45))
def four(r):
 d0=F(1,2)
 while d0>1-r:d0/=2
 RR=1-d0/2
 L=64
 def err(L,n):return 2*(2/d0)**8*RR**(L-n)/(1-RR**L)
 while err(L,N+1)>F(1,1<<32):L*=2
 R=roots(L)
 alias=err(L,N+1);Aalias=I(-alias,alias)
 ri=Q(r);r2=sq(ri);d=sub(O,r2);q=add(O,sq(r2))
 f0=add(inv(d),mul(r2,inv(q)));f1=mul(mul(ri,c45),add(inv(d),mul(add(O,r2),inv(q))));f2=mul(r2,inv(q))
 K={(0,0):sc(f0,F(1,4)),(1,-1):sc(f0,F(1,16)),(-1,1):sc(f0,F(1,16)),(1,1):sc(f2,F(1,16)),(-1,-1):sc(f2,F(1,16))}
 for k in [(0,1),(0,-1),(1,0),(-1,0)]:K[k]=sc(f1,F(-1,8))
 C=(1+r*r)/(1-r*r);b1=mul(beta(C),inv(sqrt(d)));MB=[beta(C*C),b1,b1]
 cs = {n: sc(inv(pi),F(12,(1-4*n*n)*(9-4*n*n))) for n in range(N+1)}
 raw={p:[] for p in PATS}
 for z in R:
  di=[inv(sub(add(O,r2),sc(mul(ri,cmul(z,a)[0]),2))) for a in (cplus,cminus)]
  dr=[[rootpower(h,i) for i in range(9)] for h in di]
  for p in PATS:
   if p[0]>p[1]:continue
   raw[p].append(mul(dr[0][p[0]],dr[1][p[1]]))
 def fcoef(p,n):
  vals=raw[p]; a=b=Z
  for j,v in enumerate(vals):
   w=R[j*n % L];a=add(a,mul(v,w[0]));b=add(b,mul(v,w[1]))
  # D analytic on [4/5,5/4], each linear factor modulus >=1/4, sum p+q<=4.
  return add(sc(a,F(1,L)),Aalias),add(sc(b,F(1,L)),Aalias)
 co={(p,n):fcoef(p,n) for p in PATS if p[0]<=p[1] for n in range(N+2)}
 def ff(p,n):
  if p[0]>p[1]:p=p[::-1];n=-n
  a,b=co[p,abs(n)]
  return (a,b) if n>=0 else (a,neg(b))
 def ip(p,q,n):
  x=Z
  for (k,l),c in K.items(): x=add(x,mul(c,cmul(ff(p,n+k),ff(q,-n+l))[0]))
  return x
 S=A=Z
 for m,p,q,w in AX:
  dc=ip(p,q,0);tot=mul(cs[0],dc)
  assert dc[0]>0
  for n in range(1,N+1):tot=add(tot,sc(mul(cs[n],ip(p,q,n)),2))
  S=add(S,sc(mul(MB[m],tot),w))
  A=add(A,sc(mul(MB[m],dc),abs(w)))
 tail=mul(A,sc(inv(pi),F(128,105*N**3)))
 S=add(S,(-tail[1],tail[1]))
 return S,A
lo=F(97,100); end=F(99,100)
i=0
a=four(lo)
worst=None
while lo<end:
 hi=min(end,lo+(1-lo)/32)
 b=four(hi)
 C=F(900,8)*(hi-lo)**2/(1-hi)**2
 M=max(a[1][1],b[1][1])
 U=max(a[0][1],b[0][1])+up(M*C.numerator,C.denominator)
 if i%5==0:print('CONTIG',i,float(lo),float(hi),U,B,flush=True)
 assert U<0
 worst=U if worst is None else max(worst,U)
 lo,a=hi,b;i+=1
print('RIGHT FOURIER CONTIG PASS',i,worst,B)
```

### `tan0990999.py`

SHA-256: `63dd2277f82fea1c2516ea161d6b5cb819f64a07b13f4eaf2e6ae984ae891f31`.

```python
from fractions import Fraction as F
from math import isqrt
from itertools import product
import sys
B=1<<160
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
from math import comb
def cat(j):return F(comb(2*j,j),j+1)
def beta(C):
 z=sub(Q(C),sqrt(Q(C*C-1))); m=sq(z);out=Q(F(1,16));cc=F(1,2);L=24
 for j in range(1,L+1):
  out=sub(out,sc(P(m,j),cc*cat(j+1)/4**(j+2)))
  cc*=F(2*j-1,2*j+2)
 tail=sc(P(m,L+1),cat(L+2)/4**(L+3));out=(out[0]-tail[1],out[1])
 return mul(out,inv(sqrt(z)))
c45=sqrt(Q(F(1,2)));DIR=[(O,Z),(c45,c45),(c45,neg(c45))]

N=16
from functools import lru_cache
@lru_cache(None)
def roots(L):
 cos=Z
 for i in range(L.bit_length()-3):cos=sqrt(sc(add(O,cos),F(1,2)))
 sin=sqrt(sub(O,sq(cos)))
 R=[(O,Z)]
 for i in range(L-1):R.append(cmul(R[-1],(cos,sin)))
 assert R[L//4][0][0]<=0<=R[L//4][0][1] and R[L//4][1][0]<=B<=R[L//4][1][1]
 return R
AX=[]
for m in range(3):
 j,k=[i for i in range(3) if i!=m]
 for x,y in product((-1,1),repeat=2):
  t=[None]*3;t[m]=2*x;t[j]=-x+2*y;t[k]=-x-2*y
  p=tuple((4 if i==m else 5)+t[i] for i in [1,2])
  q=tuple((4 if i==m else 5)-t[i] for i in [1,2])
  AX.append((m,p,q,F(1,4)))
 for y in (-1,1):
  t=[None]*3;t[m]=0;t[j]=3*y;t[k]=-3*y
  p=tuple((4 if i==m else 5)+t[i] for i in [1,2])
  q=tuple((4 if i==m else 5)-t[i] for i in [1,2])
  AX.append((m,p,q,F(-1,2)))
PATS=sorted(set(p for m,p,q,w in AX)|set(q for m,p,q,w in AX))
cplus=(c45,c45);cminus=(c45,neg(c45))

def leg(n,x):
 a,b=F(1),x
 for k in range(2,n+1):a,b=b,((2*k-1)*x*b-(k-1)*a)/k
 return b
def legI(n,x):
 a,b=O,x
 for k in range(2,n+1):a,b=b,sc(sub(sc(mul(x,b),2*k-1),sc(a,k-1)),F(1,k))
 return b
G=[]
for a,b in [(18,19),(52,53),(79,80),(96,97)]:
 l,h=F(a,100),F(b,100); s0=leg(8,l)
 assert s0*leg(8,h)<0
 for _ in range(100):
  c=(l+h)/2
  if leg(8,c)*s0>0:l=c
  else:h=c
 x=I(l,h);w=mul(sub(O,sq(x)),inv(sc(sq(legI(7,x)),32)))
 G.extend([(x,w),(neg(x),w)])
weights=Z
for x,w in G:weights=add(weights,w)
assert weights[0]<=2*B<=weights[1]
def chartmom(r,ri,r2):
 eta=(1-r)/(1+r)
 P0=sorted(set(p for m,p,q,w in AX)|set(q for m,p,q,w in AX)|set(p[::-1] for m,p,q,w in AX)|set(q[::-1] for m,p,q,w in AX))
 M={(p,n):(Z,Z) for p in P0 for n in range(N+2)}
 total={p:Z for p in P0}
 u=sqrt(Q(2))
 def values(t):
  t2=sq(t);E=inv(add(t2,O));J=mul(E,inv(pi))
  hot=inv(mul(add(sc(O,(1-r)**2),sc(t2,(1+r)**2)),E))
  cold=inv(add(Q((1-r)**2),sc(mul(sq(sub(t,O)),E),2*r)))
  wp=[rootpower(hot,i) for i in range(9)]
  wq=[rootpower(cold,i) for i in range(9)]
  V={p:mul(J,mul(wp[p[0]],wq[p[1]])) for p in P0}
  angle=cmul((mul(sub(O,t2),E),sc(mul(t,E),2)),(c45,neg(c45)))
  return V,angle
 count=0
 for T in (sub(u,O),neg(add(O,u))):
  todo=[(F(0),F(1))]
  while todo:
   l,h=todo.pop();m=(l+h)/2
   C=abs(F(min(abs(T[0]),abs(T[1])),B))*m; A=F(max(abs(T[0]),abs(T[1])),B)*(h-l)/2
   if A>min(F(1,64),max(C,eta)/16):
    todo.extend(((l,m),(m,h)));continue
   count+=1
   c=sc(T,m);H=sc(T,(h-l)/2)
   if H[1]<0:H0=neg(H)
   else:H0=H
   cv,_=values(c)
   for p in P0:total[p]=add(total[p],sc(mul(H0,cv[p]),F(1,5_000_000)))
   for x,w in G:
    v,ang=values(add(c,mul(H,x)));W=mul(w,H0)
    powers=[(O,Z)]
    for _ in range(N+1):powers.append(cmul(powers[-1],ang))
    for p in P0:
     cW=mul(W,v[p])
     for n,(a,b) in enumerate(powers):
      A0,B0=M[p,n];M[p,n]=add(A0,mul(cW,a)),add(B0,mul(cW,b))
 co={}
 for p in PATS:
  for n in range(N+2):
   a,b=M[p,n];c,d=M[p[::-1],n];e=add(total[p],total[p[::-1]])[1]
   co[p,n]=add(add(a,c),(-e,e)),add(sub(b,d),(-e,e))
 print('CHART count',float(r),count,flush=True)
 return co
def four(r):
 ri=Q(r);r2=sq(ri);d=sub(O,r2);q=add(O,sq(r2))
 f0=add(inv(d),mul(r2,inv(q)));f1=mul(mul(ri,c45),add(inv(d),mul(add(O,r2),inv(q))));f2=mul(r2,inv(q))
 K={(0,0):sc(f0,F(1,4)),(1,-1):sc(f0,F(1,16)),(-1,1):sc(f0,F(1,16)),(1,1):sc(f2,F(1,16)),(-1,-1):sc(f2,F(1,16))}
 for k in [(0,1),(0,-1),(1,0),(-1,0)]:K[k]=sc(f1,F(-1,8))
 C=(1+r*r)/(1-r*r);b1=mul(beta(C),inv(sqrt(d)));MB=[beta(C*C),b1,b1]
 cs = {n: sc(inv(pi),F(12,(1-4*n*n)*(9-4*n*n))) for n in range(N+1)}
 co=chartmom(r,ri,r2)
 def ff(p,n):
  a,b=co[p,abs(n)]
  return (a,b) if n>=0 else (a,neg(b))
 def ip(p,q,n):
  x=Z
  for (k,l),c in K.items(): x=add(x,mul(c,cmul(ff(p,n+k),ff(q,-n+l))[0]))
  return x
 S=A=Z
 for m,p,q,w in AX:
  dc=ip(p,q,0);tot=mul(cs[0],dc)
  assert dc[0]>0
  for n in range(1,N+1):tot=add(tot,sc(mul(cs[n],ip(p,q,n)),2))
  S=add(S,sc(mul(MB[m],tot),w))
  A=add(A,sc(mul(MB[m],dc),abs(w)))
 tail=mul(A,sc(inv(pi),F(128,105*N**3)))
 S=add(S,(-tail[1],tail[1]))
 return S,A
lo=F(99,100); end=F(999,1000)
i=0
a=four(lo)
worst=None
while lo<end:
 hi=min(end,lo+(1-lo)/32)
 b=four(hi)
 C=F(900,8)*(hi-lo)**2/(1-hi)**2
 M=max(a[1][1],b[1][1])
 U=max(a[0][1],b[0][1])+up(M*C.numerator,C.denominator)
 if i%5==0:print('CONTIG',i,float(lo),float(hi),U,B,flush=True)
 assert U<0
 worst=U if worst is None else max(worst,U)
 lo,a=hi,b;i+=1
print('RIGHT FOURIER CONTIG PASS',i,worst,B)
```

### `ratio_mid_prefix.py`

SHA-256: `df6812178a6f1fe21403e97f64f66742eb3488c2d3eb56af5ba65198d12b7d91`.

```python
from fractions import Fraction as F
from math import isqrt
from itertools import product
import sys
B=1<<160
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
from math import comb
def cat(j):return F(comb(2*j,j),j+1)
def beta(C):
 z=sub(Q(C),sqrt(Q(C*C-1))); m=sq(z);out=Q(F(1,16));cc=F(1,2);L=24
 for j in range(1,L+1):
  out=sub(out,sc(P(m,j),cc*cat(j+1)/4**(j+2)))
  cc*=F(2*j-1,2*j+2)
 tail=sc(P(m,L+1),cat(L+2)/4**(L+3));out=(out[0]-tail[1],out[1])
 return mul(out,inv(sqrt(z)))
c45=sqrt(Q(F(1,2)));DIR=[(O,Z),(c45,c45),(c45,neg(c45))]

N=16
from functools import lru_cache
@lru_cache(None)
def roots(L):
 cos=Z
 for i in range(L.bit_length()-3):cos=sqrt(sc(add(O,cos),F(1,2)))
 sin=sqrt(sub(O,sq(cos)))
 R=[(O,Z)]
 for i in range(L-1):R.append(cmul(R[-1],(cos,sin)))
 assert R[L//4][0][0]<=0<=R[L//4][0][1] and R[L//4][1][0]<=B<=R[L//4][1][1]
 return R
AX=[]
for m in range(3):
 j,k=[i for i in range(3) if i!=m]
 for x,y in product((-1,1),repeat=2):
  t=[None]*3;t[m]=2*x;t[j]=-x+2*y;t[k]=-x-2*y
  p=tuple((4 if i==m else 5)+t[i] for i in [1,2])
  q=tuple((4 if i==m else 5)-t[i] for i in [1,2])
  AX.append((m,p,q,F(1,4)))
 for y in (-1,1):
  t=[None]*3;t[m]=0;t[j]=3*y;t[k]=-3*y
  p=tuple((4 if i==m else 5)+t[i] for i in [1,2])
  q=tuple((4 if i==m else 5)-t[i] for i in [1,2])
  AX.append((m,p,q,F(-1,2)))
PATS=sorted(set(p for m,p,q,w in AX)|set(q for m,p,q,w in AX))
cplus=(c45,c45);cminus=(c45,neg(c45))

def leg(n,x):
 a,b=F(1),x
 for k in range(2,n+1):a,b=b,((2*k-1)*x*b-(k-1)*a)/k
 return b
def legI(n,x):
 a,b=O,x
 for k in range(2,n+1):a,b=b,sc(sub(sc(mul(x,b),2*k-1),sc(a,k-1)),F(1,k))
 return b
G=[]
for a,b in [(95,96),(281,282),(458,459),(617,618),(755,756),(865,866),(944,945),(989,990)]:
 l,h=F(a,1000),F(b,1000); s0=leg(16,l)
 assert s0*leg(16,h)<0
 for _ in range(100):
  c=(l+h)/2
  if leg(16,c)*s0>0:l=c
  else:h=c
 x=I(l,h);w=mul(sub(O,sq(x)),inv(sc(sq(legI(15,x)),128)))
 G.extend([(x,w),(neg(x),w)])
weights=Z
for x,w in G:weights=add(weights,w)
assert weights[0]<=2*B<=weights[1]
def chartmom(r,ri,r2):
 eta=(1-r)/(1+r)
 P0=sorted(set(p for m,p,q,w in AX)|set(q for m,p,q,w in AX)|set(p[::-1] for m,p,q,w in AX)|set(q[::-1] for m,p,q,w in AX))
 M={(p,n):(Z,Z) for p in P0 for n in range(N+2)}
 total={p:Z for p in P0}
 u=sqrt(Q(2))
 def values(t):
  t2=sq(t);E=inv(add(t2,O));J=mul(E,inv(pi))
  hot=inv(mul(add(sc(O,(1-r)**2),sc(t2,(1+r)**2)),E))
  cold=inv(add(Q((1-r)**2),sc(mul(sq(sub(t,O)),E),2*r)))
  wp=[rootpower(hot,i) for i in range(9)]
  wq=[rootpower(cold,i) for i in range(9)]
  V={p:mul(J,mul(wp[p[0]],wq[p[1]])) for p in P0}
  angle=cmul((mul(sub(O,t2),E),sc(mul(t,E),2)),(c45,neg(c45)))
  return V,angle
 count=0
 for T in (sub(u,O),neg(add(O,u))):
  todo=[(F(0),F(1))]
  while todo:
   l,h=todo.pop();m=(l+h)/2
   C=abs(F(min(abs(T[0]),abs(T[1])),B))*m; A=F(max(abs(T[0]),abs(T[1])),B)*(h-l)/2
   if A>min(F(1,64),max(C,eta)/16):
    todo.extend(((l,m),(m,h)));continue
   count+=1
   c=sc(T,m);H=sc(T,(h-l)/2)
   if H[1]<0:H0=neg(H)
   else:H0=H
   cv,_=values(c)
   for p in P0:total[p]=add(total[p],sc(mul(H0,cv[p]),F(2,10**16)))
   for x,w in G:
    v,ang=values(add(c,mul(H,x)));W=mul(w,H0)
    powers=[(O,Z)]
    for _ in range(N+1):powers.append(cmul(powers[-1],ang))
    for p in P0:
     cW=mul(W,v[p])
     for n,(a,b) in enumerate(powers):
      A0,B0=M[p,n];M[p,n]=add(A0,mul(cW,a)),add(B0,mul(cW,b))
 co={}
 for p in PATS:
  for n in range(N+2):
   a,b=M[p,n];c,d=M[p[::-1],n];e=add(total[p],total[p[::-1]])[1]
   co[p,n]=add(add(a,c),(-e,e)),add(sub(b,d),(-e,e))
 print('CHART count',float(r),count,flush=True)
 return co
def four(r):
 ri=Q(r);r2=sq(ri);d=sub(O,r2);q=add(O,sq(r2))
 f0=add(inv(d),mul(r2,inv(q)));f1=mul(mul(ri,c45),add(inv(d),mul(add(O,r2),inv(q))));f2=mul(r2,inv(q))
 K={(0,0):sc(f0,F(1,4)),(1,-1):sc(f0,F(1,16)),(-1,1):sc(f0,F(1,16)),(1,1):sc(f2,F(1,16)),(-1,-1):sc(f2,F(1,16))}
 for k in [(0,1),(0,-1),(1,0),(-1,0)]:K[k]=sc(f1,F(-1,8))
 C=(1+r*r)/(1-r*r);b1=mul(beta(C),inv(sqrt(d)));MB=[beta(C*C),b1,b1]
 cs = {n: sc(inv(pi),F(12,(1-4*n*n)*(9-4*n*n))) for n in range(N+1)}
 co=chartmom(r,ri,r2)
 def ff(p,n):
  a,b=co[p,abs(n)]
  return (a,b) if n>=0 else (a,neg(b))
 def ip(p,q,n):
  x=Z
  for (k,l),c in K.items(): x=add(x,mul(c,cmul(ff(p,n+k),ff(q,-n+l))[0]))
  return x
 S=A=Z;sep=[Z,Z];dcsep=[Z,Z]
 for m,p,q,w in AX:
  dc=ip(p,q,0);tot=mul(cs[0],dc)
  assert dc[0]>0
  for n in range(1,N+1):tot=add(tot,sc(mul(cs[n],ip(p,q,n)),2))
  S=add(S,sc(mul(MB[m],tot),w))
  A=add(A,sc(mul(MB[m],dc),abs(w)))
  ix=int(w<0);sep[ix]=add(sep[ix],sc(mul(MB[m],tot),abs(w)));dcsep[ix]=add(dcsep[ix],sc(mul(MB[m],dc),abs(w)))
 tail=mul(A,sc(inv(pi),F(128,105*N**3)))
 S=add(S,(-tail[1],tail[1]))
 ta,tb=[mul(z,sc(inv(pi),F(128,105*N**3)))[1] for z in dcsep]
 return sep[0][1]+ta,sep[1][0]-tb
lo=F(999,1000);end=1-F(1,1000)*F(7,8)**8*F(5,6)**9*F(4,5)**6
seen=0;ratio_max=F(0)
while lo<end:
 Ap,Em=four(lo)
 assert Em>0 and Ap>0
 R=F(Ap,Em)
 for q in map(F,('1/2','2/3','3/4','4/5','5/6','7/8','9/10','15/16','31/32','63/64')):
  hi=min(end,1-(1-lo)*q);Qq=(1-hi)/(1-lo)
  if R<Qq**40:break
 else: raise RuntimeError(('no ratio cell',float(lo),float(R)))
 print('RATIO',seen,float(lo),float(hi),float(R),float(R/Qq**40),flush=True)
 ratio_max=max(ratio_max,R/Qq**40)
 lo=hi;seen+=1
print('RATIO PASS',seen,ratio_max)
```

### `ratio_mid_finish.py`

SHA-256: `de818784fe74eb433edcf666d8570ac68766ec4daa6b6c1246dcc7ed68c4aa6f`.

```python
from fractions import Fraction as F
from math import isqrt
from itertools import product
import sys
B=1<<160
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
from math import comb
def cat(j):return F(comb(2*j,j),j+1)
def beta(C):
 z=sub(Q(C),sqrt(Q(C*C-1))); m=sq(z);out=Q(F(1,16));cc=F(1,2);L=24
 for j in range(1,L+1):
  out=sub(out,sc(P(m,j),cc*cat(j+1)/4**(j+2)))
  cc*=F(2*j-1,2*j+2)
 tail=sc(P(m,L+1),cat(L+2)/4**(L+3));out=(out[0]-tail[1],out[1])
 return mul(out,inv(sqrt(z)))
c45=sqrt(Q(F(1,2)));DIR=[(O,Z),(c45,c45),(c45,neg(c45))]

N=16
from functools import lru_cache
@lru_cache(None)
def roots(L):
 cos=Z
 for i in range(L.bit_length()-3):cos=sqrt(sc(add(O,cos),F(1,2)))
 sin=sqrt(sub(O,sq(cos)))
 R=[(O,Z)]
 for i in range(L-1):R.append(cmul(R[-1],(cos,sin)))
 assert R[L//4][0][0]<=0<=R[L//4][0][1] and R[L//4][1][0]<=B<=R[L//4][1][1]
 return R
AX=[]
for m in range(3):
 j,k=[i for i in range(3) if i!=m]
 for x,y in product((-1,1),repeat=2):
  t=[None]*3;t[m]=2*x;t[j]=-x+2*y;t[k]=-x-2*y
  p=tuple((4 if i==m else 5)+t[i] for i in [1,2])
  q=tuple((4 if i==m else 5)-t[i] for i in [1,2])
  AX.append((m,p,q,F(1,4)))
 for y in (-1,1):
  t=[None]*3;t[m]=0;t[j]=3*y;t[k]=-3*y
  p=tuple((4 if i==m else 5)+t[i] for i in [1,2])
  q=tuple((4 if i==m else 5)-t[i] for i in [1,2])
  AX.append((m,p,q,F(-1,2)))
PATS=sorted(set(p for m,p,q,w in AX)|set(q for m,p,q,w in AX))
cplus=(c45,c45);cminus=(c45,neg(c45))

def leg(n,x):
 a,b=F(1),x
 for k in range(2,n+1):a,b=b,((2*k-1)*x*b-(k-1)*a)/k
 return b
def legI(n,x):
 a,b=O,x
 for k in range(2,n+1):a,b=b,sc(sub(sc(mul(x,b),2*k-1),sc(a,k-1)),F(1,k))
 return b
G=[]
for a,b in [(95,96),(281,282),(458,459),(617,618),(755,756),(865,866),(944,945),(989,990)]:
 l,h=F(a,1000),F(b,1000); s0=leg(16,l)
 assert s0*leg(16,h)<0
 for _ in range(100):
  c=(l+h)/2
  if leg(16,c)*s0>0:l=c
  else:h=c
 x=I(l,h);w=mul(sub(O,sq(x)),inv(sc(sq(legI(15,x)),128)))
 G.extend([(x,w),(neg(x),w)])
weights=Z
for x,w in G:weights=add(weights,w)
assert weights[0]<=2*B<=weights[1]
def chartmom(r,ri,r2):
 eta=(1-r)/(1+r)
 P0=sorted(set(p for m,p,q,w in AX)|set(q for m,p,q,w in AX)|set(p[::-1] for m,p,q,w in AX)|set(q[::-1] for m,p,q,w in AX))
 M={(p,n):(Z,Z) for p in P0 for n in range(N+2)}
 total={p:Z for p in P0}
 u=sqrt(Q(2))
 def values(t):
  t2=sq(t);E=inv(add(t2,O));J=mul(E,inv(pi))
  hot=inv(mul(add(sc(O,(1-r)**2),sc(t2,(1+r)**2)),E))
  cold=inv(add(Q((1-r)**2),sc(mul(sq(sub(t,O)),E),2*r)))
  wp=[rootpower(hot,i) for i in range(9)]
  wq=[rootpower(cold,i) for i in range(9)]
  V={p:mul(J,mul(wp[p[0]],wq[p[1]])) for p in P0}
  angle=cmul((mul(sub(O,t2),E),sc(mul(t,E),2)),(c45,neg(c45)))
  return V,angle
 count=0
 for T in (sub(u,O),neg(add(O,u))):
  todo=[(F(0),F(1))]
  while todo:
   l,h=todo.pop();m=(l+h)/2
   C=abs(F(min(abs(T[0]),abs(T[1])),B))*m; A=F(max(abs(T[0]),abs(T[1])),B)*(h-l)/2
   if A>min(F(1,64),max(C,eta)/16):
    todo.extend(((l,m),(m,h)));continue
   count+=1
   c=sc(T,m);H=sc(T,(h-l)/2)
   if H[1]<0:H0=neg(H)
   else:H0=H
   cv,_=values(c)
   for p in P0:total[p]=add(total[p],sc(mul(H0,cv[p]),F(2,10**16)))
   for x,w in G:
    v,ang=values(add(c,mul(H,x)));W=mul(w,H0)
    powers=[(O,Z)]
    for _ in range(N+1):powers.append(cmul(powers[-1],ang))
    for p in P0:
     cW=mul(W,v[p])
     for n,(a,b) in enumerate(powers):
      A0,B0=M[p,n];M[p,n]=add(A0,mul(cW,a)),add(B0,mul(cW,b))
 co={}
 for p in PATS:
  for n in range(N+2):
   a,b=M[p,n];c,d=M[p[::-1],n];e=add(total[p],total[p[::-1]])[1]
   co[p,n]=add(add(a,c),(-e,e)),add(sub(b,d),(-e,e))
 print('CHART count',float(r),count,flush=True)
 return co
def four(r):
 ri=Q(r);r2=sq(ri);d=sub(O,r2);q=add(O,sq(r2))
 f0=add(inv(d),mul(r2,inv(q)));f1=mul(mul(ri,c45),add(inv(d),mul(add(O,r2),inv(q))));f2=mul(r2,inv(q))
 K={(0,0):sc(f0,F(1,4)),(1,-1):sc(f0,F(1,16)),(-1,1):sc(f0,F(1,16)),(1,1):sc(f2,F(1,16)),(-1,-1):sc(f2,F(1,16))}
 for k in [(0,1),(0,-1),(1,0),(-1,0)]:K[k]=sc(f1,F(-1,8))
 C=(1+r*r)/(1-r*r);b1=mul(beta(C),inv(sqrt(d)));MB=[beta(C*C),b1,b1]
 cs = {n: sc(inv(pi),F(12,(1-4*n*n)*(9-4*n*n))) for n in range(N+1)}
 co=chartmom(r,ri,r2)
 def ff(p,n):
  a,b=co[p,abs(n)]
  return (a,b) if n>=0 else (a,neg(b))
 def ip(p,q,n):
  x=Z
  for (k,l),c in K.items(): x=add(x,mul(c,cmul(ff(p,n+k),ff(q,-n+l))[0]))
  return x
 S=A=Z;sep=[Z,Z];dcsep=[Z,Z]
 for m,p,q,w in AX:
  dc=ip(p,q,0);tot=mul(cs[0],dc)
  assert dc[0]>0
  for n in range(1,N+1):tot=add(tot,sc(mul(cs[n],ip(p,q,n)),2))
  S=add(S,sc(mul(MB[m],tot),w))
  A=add(A,sc(mul(MB[m],dc),abs(w)))
  ix=int(w<0);sep[ix]=add(sep[ix],sc(mul(MB[m],tot),abs(w)));dcsep[ix]=add(dcsep[ix],sc(mul(MB[m],dc),abs(w)))
 tail=mul(A,sc(inv(pi),F(128,105*N**3)))
 S=add(S,(-tail[1],tail[1]))
 ta,tb=[mul(z,sc(inv(pi),F(128,105*N**3)))[1] for z in dcsep]
 return sep[0][1]+ta,sep[1][0]-tb
lo=1-F(1,1000)*F(7,8)**8*F(5,6)**9*F(4,5)**6;end=F(999999,1000000)
seen=0;ratio_max=F(0)
while lo<end:
 Ap,Em=four(lo)
 assert Em>0 and Ap>0
 R=F(Ap,Em)
 for q in map(F,('1/2','2/3','3/4','4/5','5/6','7/8','9/10','15/16','31/32','63/64')):
  hi=min(end,1-(1-lo)*q);Qq=(1-hi)/(1-lo)
  if F(101,100)*R<Qq**16:break
 else: raise RuntimeError(('no ratio cell',float(lo),float(R)))
 print('RATIO',seen,float(lo),float(hi),float(R),float(F(101,100)*R/Qq**16),flush=True)
 ratio_max=max(ratio_max,F(101,100)*R/Qq**16)
 lo=hi;seen+=1
print('RATIO PASS',seen,ratio_max)
```

### `ratio_far_prefix.py`

SHA-256: `d45215b3fc56d1067ea2e31c4d19d5034ee5c8fba56dfd5b79101bd89b2db457`.

```python
from fractions import Fraction as F
from math import isqrt
from itertools import product
import sys
B=1<<160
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
from math import comb
def cat(j):return F(comb(2*j,j),j+1)
def beta(C):
 z=sub(Q(C),sqrt(Q(C*C-1))); m=sq(z);out=Q(F(1,16));cc=F(1,2);L=24
 for j in range(1,L+1):
  out=sub(out,sc(P(m,j),cc*cat(j+1)/4**(j+2)))
  cc*=F(2*j-1,2*j+2)
 tail=sc(P(m,L+1),cat(L+2)/4**(L+3));out=(out[0]-tail[1],out[1])
 return mul(out,inv(sqrt(z)))
c45=sqrt(Q(F(1,2)));DIR=[(O,Z),(c45,c45),(c45,neg(c45))]

N=16
from functools import lru_cache
@lru_cache(None)
def roots(L):
 cos=Z
 for i in range(L.bit_length()-3):cos=sqrt(sc(add(O,cos),F(1,2)))
 sin=sqrt(sub(O,sq(cos)))
 R=[(O,Z)]
 for i in range(L-1):R.append(cmul(R[-1],(cos,sin)))
 assert R[L//4][0][0]<=0<=R[L//4][0][1] and R[L//4][1][0]<=B<=R[L//4][1][1]
 return R
AX=[]
for m in range(3):
 j,k=[i for i in range(3) if i!=m]
 for x,y in product((-1,1),repeat=2):
  t=[None]*3;t[m]=2*x;t[j]=-x+2*y;t[k]=-x-2*y
  p=tuple((4 if i==m else 5)+t[i] for i in [1,2])
  q=tuple((4 if i==m else 5)-t[i] for i in [1,2])
  AX.append((m,p,q,F(1,4)))
 for y in (-1,1):
  t=[None]*3;t[m]=0;t[j]=3*y;t[k]=-3*y
  p=tuple((4 if i==m else 5)+t[i] for i in [1,2])
  q=tuple((4 if i==m else 5)-t[i] for i in [1,2])
  AX.append((m,p,q,F(-1,2)))
PATS=sorted(set(p for m,p,q,w in AX)|set(q for m,p,q,w in AX))
cplus=(c45,c45);cminus=(c45,neg(c45))

def leg(n,x):
 a,b=F(1),x
 for k in range(2,n+1):a,b=b,((2*k-1)*x*b-(k-1)*a)/k
 return b
def legI(n,x):
 a,b=O,x
 for k in range(2,n+1):a,b=b,sc(sub(sc(mul(x,b),2*k-1),sc(a,k-1)),F(1,k))
 return b
G=[]
for a,b in [(95,96),(281,282),(458,459),(617,618),(755,756),(865,866),(944,945),(989,990)]:
 l,h=F(a,1000),F(b,1000); s0=leg(16,l)
 assert s0*leg(16,h)<0
 for _ in range(100):
  c=(l+h)/2
  if leg(16,c)*s0>0:l=c
  else:h=c
 x=I(l,h);w=mul(sub(O,sq(x)),inv(sc(sq(legI(15,x)),128)))
 G.extend([(x,w),(neg(x),w)])
weights=Z
for x,w in G:weights=add(weights,w)
assert weights[0]<=2*B<=weights[1]
def chartmom(r,ri,r2):
 eta=(1-r)/(1+r)
 P0=sorted(set(p for m,p,q,w in AX)|set(q for m,p,q,w in AX)|set(p[::-1] for m,p,q,w in AX)|set(q[::-1] for m,p,q,w in AX))
 M={(p,n):(Z,Z) for p in P0 for n in range(N+2)}
 total={p:Z for p in P0}
 u=sqrt(Q(2))
 def values(t):
  t2=sq(t);E=inv(add(t2,O));J=mul(E,inv(pi))
  hot=inv(mul(add(sc(O,(1-r)**2),sc(t2,(1+r)**2)),E))
  cold=inv(add(Q((1-r)**2),sc(mul(sq(sub(t,O)),E),2*r)))
  wp=[rootpower(hot,i) for i in range(9)]
  wq=[rootpower(cold,i) for i in range(9)]
  V={p:mul(J,mul(wp[p[0]],wq[p[1]])) for p in P0}
  angle=cmul((mul(sub(O,t2),E),sc(mul(t,E),2)),(c45,neg(c45)))
  return V,angle
 count=0
 for T in (sub(u,O),neg(add(O,u))):
  todo=[(F(0),F(1))]
  while todo:
   l,h=todo.pop();m=(l+h)/2
   C=abs(F(min(abs(T[0]),abs(T[1])),B))*m; A=F(max(abs(T[0]),abs(T[1])),B)*(h-l)/2
   if A>min(F(1,64),max(C,eta)/16):
    todo.extend(((l,m),(m,h)));continue
   count+=1
   c=sc(T,m);H=sc(T,(h-l)/2)
   if H[1]<0:H0=neg(H)
   else:H0=H
   cv,_=values(c)
   for p in P0:total[p]=add(total[p],sc(mul(H0,cv[p]),F(2,10**16)))
   for x,w in G:
    v,ang=values(add(c,mul(H,x)));W=mul(w,H0)
    powers=[(O,Z)]
    for _ in range(N+1):powers.append(cmul(powers[-1],ang))
    for p in P0:
     cW=mul(W,v[p])
     for n,(a,b) in enumerate(powers):
      A0,B0=M[p,n];M[p,n]=add(A0,mul(cW,a)),add(B0,mul(cW,b))
 co={}
 for p in PATS:
  for n in range(N+2):
   a,b=M[p,n];c,d=M[p[::-1],n];e=add(total[p],total[p[::-1]])[1]
   co[p,n]=add(add(a,c),(-e,e)),add(sub(b,d),(-e,e))
 print('CHART count',float(r),count,flush=True)
 return co
def four(r):
 ri=Q(r);r2=sq(ri);d=sub(O,r2);q=add(O,sq(r2))
 f0=add(inv(d),mul(r2,inv(q)));f1=mul(mul(ri,c45),add(inv(d),mul(add(O,r2),inv(q))));f2=mul(r2,inv(q))
 K={(0,0):sc(f0,F(1,4)),(1,-1):sc(f0,F(1,16)),(-1,1):sc(f0,F(1,16)),(1,1):sc(f2,F(1,16)),(-1,-1):sc(f2,F(1,16))}
 for k in [(0,1),(0,-1),(1,0),(-1,0)]:K[k]=sc(f1,F(-1,8))
 C=(1+r*r)/(1-r*r);b1=mul(beta(C),inv(sqrt(d)));MB=[beta(C*C),b1,b1]
 cs = {n: sc(inv(pi),F(12,(1-4*n*n)*(9-4*n*n))) for n in range(N+1)}
 co=chartmom(r,ri,r2)
 def ff(p,n):
  a,b=co[p,abs(n)]
  return (a,b) if n>=0 else (a,neg(b))
 def ip(p,q,n):
  x=Z
  for (k,l),c in K.items(): x=add(x,mul(c,cmul(ff(p,n+k),ff(q,-n+l))[0]))
  return x
 S=A=Z;sep=[Z,Z];dcsep=[Z,Z]
 for m,p,q,w in AX:
  dc=ip(p,q,0);tot=mul(cs[0],dc)
  assert dc[0]>0
  for n in range(1,N+1):tot=add(tot,sc(mul(cs[n],ip(p,q,n)),2))
  S=add(S,sc(mul(MB[m],tot),w))
  A=add(A,sc(mul(MB[m],dc),abs(w)))
  ix=int(w<0);sep[ix]=add(sep[ix],sc(mul(MB[m],tot),abs(w)));dcsep[ix]=add(dcsep[ix],sc(mul(MB[m],dc),abs(w)))
 tail=mul(A,sc(inv(pi),F(128,105*N**3)))
 S=add(S,(-tail[1],tail[1]))
 ta,tb=[mul(z,sc(inv(pi),F(128,105*N**3)))[1] for z in dcsep]
 return sep[0][1]+ta,sep[1][0]-tb
lo=F(999999,1000000);end=1-F(1,10**6)*F(3,4)**10
seen=0;ratio_max=F(0)
while lo<end:
 Ap,Em=four(lo)
 assert Em>0 and Ap>0
 R=F(Ap,Em)
 for q in map(F,('1/2','2/3','3/4','4/5','5/6','7/8','9/10','15/16','31/32','63/64')):
  hi=min(end,1-(1-lo)*q);Qq=(1-hi)/(1-lo)
  if R<Qq**40:break
 else: raise RuntimeError(('no ratio cell',float(lo),float(R)))
 print('RATIO',seen,float(lo),float(hi),float(R),float(R/Qq**40),flush=True)
 ratio_max=max(ratio_max,R/Qq**40)
 lo=hi;seen+=1
print('RATIO PASS',seen,ratio_max)
```

### `ratio_far_finish.py`

SHA-256: `1ae9687f21ecf9d60433cdde99181f6af5a796cdcdf54d83ed07c79154c8a555`.

```python
from fractions import Fraction as F
from math import isqrt
from itertools import product
import sys
B=1<<160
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
from math import comb
def cat(j):return F(comb(2*j,j),j+1)
def beta(C):
 z=sub(Q(C),sqrt(Q(C*C-1))); m=sq(z);out=Q(F(1,16));cc=F(1,2);L=24
 for j in range(1,L+1):
  out=sub(out,sc(P(m,j),cc*cat(j+1)/4**(j+2)))
  cc*=F(2*j-1,2*j+2)
 tail=sc(P(m,L+1),cat(L+2)/4**(L+3));out=(out[0]-tail[1],out[1])
 return mul(out,inv(sqrt(z)))
c45=sqrt(Q(F(1,2)));DIR=[(O,Z),(c45,c45),(c45,neg(c45))]

N=16
from functools import lru_cache
@lru_cache(None)
def roots(L):
 cos=Z
 for i in range(L.bit_length()-3):cos=sqrt(sc(add(O,cos),F(1,2)))
 sin=sqrt(sub(O,sq(cos)))
 R=[(O,Z)]
 for i in range(L-1):R.append(cmul(R[-1],(cos,sin)))
 assert R[L//4][0][0]<=0<=R[L//4][0][1] and R[L//4][1][0]<=B<=R[L//4][1][1]
 return R
AX=[]
for m in range(3):
 j,k=[i for i in range(3) if i!=m]
 for x,y in product((-1,1),repeat=2):
  t=[None]*3;t[m]=2*x;t[j]=-x+2*y;t[k]=-x-2*y
  p=tuple((4 if i==m else 5)+t[i] for i in [1,2])
  q=tuple((4 if i==m else 5)-t[i] for i in [1,2])
  AX.append((m,p,q,F(1,4)))
 for y in (-1,1):
  t=[None]*3;t[m]=0;t[j]=3*y;t[k]=-3*y
  p=tuple((4 if i==m else 5)+t[i] for i in [1,2])
  q=tuple((4 if i==m else 5)-t[i] for i in [1,2])
  AX.append((m,p,q,F(-1,2)))
PATS=sorted(set(p for m,p,q,w in AX)|set(q for m,p,q,w in AX))
cplus=(c45,c45);cminus=(c45,neg(c45))

def leg(n,x):
 a,b=F(1),x
 for k in range(2,n+1):a,b=b,((2*k-1)*x*b-(k-1)*a)/k
 return b
def legI(n,x):
 a,b=O,x
 for k in range(2,n+1):a,b=b,sc(sub(sc(mul(x,b),2*k-1),sc(a,k-1)),F(1,k))
 return b
G=[]
for a,b in [(95,96),(281,282),(458,459),(617,618),(755,756),(865,866),(944,945),(989,990)]:
 l,h=F(a,1000),F(b,1000); s0=leg(16,l)
 assert s0*leg(16,h)<0
 for _ in range(100):
  c=(l+h)/2
  if leg(16,c)*s0>0:l=c
  else:h=c
 x=I(l,h);w=mul(sub(O,sq(x)),inv(sc(sq(legI(15,x)),128)))
 G.extend([(x,w),(neg(x),w)])
weights=Z
for x,w in G:weights=add(weights,w)
assert weights[0]<=2*B<=weights[1]
def chartmom(r,ri,r2):
 eta=(1-r)/(1+r)
 P0=sorted(set(p for m,p,q,w in AX)|set(q for m,p,q,w in AX)|set(p[::-1] for m,p,q,w in AX)|set(q[::-1] for m,p,q,w in AX))
 M={(p,n):(Z,Z) for p in P0 for n in range(N+2)}
 total={p:Z for p in P0}
 u=sqrt(Q(2))
 def values(t):
  t2=sq(t);E=inv(add(t2,O));J=mul(E,inv(pi))
  hot=inv(mul(add(sc(O,(1-r)**2),sc(t2,(1+r)**2)),E))
  cold=inv(add(Q((1-r)**2),sc(mul(sq(sub(t,O)),E),2*r)))
  wp=[rootpower(hot,i) for i in range(9)]
  wq=[rootpower(cold,i) for i in range(9)]
  V={p:mul(J,mul(wp[p[0]],wq[p[1]])) for p in P0}
  angle=cmul((mul(sub(O,t2),E),sc(mul(t,E),2)),(c45,neg(c45)))
  return V,angle
 count=0
 for T in (sub(u,O),neg(add(O,u))):
  todo=[(F(0),F(1))]
  while todo:
   l,h=todo.pop();m=(l+h)/2
   C=abs(F(min(abs(T[0]),abs(T[1])),B))*m; A=F(max(abs(T[0]),abs(T[1])),B)*(h-l)/2
   if A>min(F(1,64),max(C,eta)/16):
    todo.extend(((l,m),(m,h)));continue
   count+=1
   c=sc(T,m);H=sc(T,(h-l)/2)
   if H[1]<0:H0=neg(H)
   else:H0=H
   cv,_=values(c)
   for p in P0:total[p]=add(total[p],sc(mul(H0,cv[p]),F(2,10**16)))
   for x,w in G:
    v,ang=values(add(c,mul(H,x)));W=mul(w,H0)
    powers=[(O,Z)]
    for _ in range(N+1):powers.append(cmul(powers[-1],ang))
    for p in P0:
     cW=mul(W,v[p])
     for n,(a,b) in enumerate(powers):
      A0,B0=M[p,n];M[p,n]=add(A0,mul(cW,a)),add(B0,mul(cW,b))
 co={}
 for p in PATS:
  for n in range(N+2):
   a,b=M[p,n];c,d=M[p[::-1],n];e=add(total[p],total[p[::-1]])[1]
   co[p,n]=add(add(a,c),(-e,e)),add(sub(b,d),(-e,e))
 print('CHART count',float(r),count,flush=True)
 return co
def four(r):
 ri=Q(r);r2=sq(ri);d=sub(O,r2);q=add(O,sq(r2))
 f0=add(inv(d),mul(r2,inv(q)));f1=mul(mul(ri,c45),add(inv(d),mul(add(O,r2),inv(q))));f2=mul(r2,inv(q))
 K={(0,0):sc(f0,F(1,4)),(1,-1):sc(f0,F(1,16)),(-1,1):sc(f0,F(1,16)),(1,1):sc(f2,F(1,16)),(-1,-1):sc(f2,F(1,16))}
 for k in [(0,1),(0,-1),(1,0),(-1,0)]:K[k]=sc(f1,F(-1,8))
 C=(1+r*r)/(1-r*r);b1=mul(beta(C),inv(sqrt(d)));MB=[beta(C*C),b1,b1]
 cs = {n: sc(inv(pi),F(12,(1-4*n*n)*(9-4*n*n))) for n in range(N+1)}
 co=chartmom(r,ri,r2)
 def ff(p,n):
  a,b=co[p,abs(n)]
  return (a,b) if n>=0 else (a,neg(b))
 def ip(p,q,n):
  x=Z
  for (k,l),c in K.items(): x=add(x,mul(c,cmul(ff(p,n+k),ff(q,-n+l))[0]))
  return x
 S=A=Z;sep=[Z,Z];dcsep=[Z,Z]
 for m,p,q,w in AX:
  dc=ip(p,q,0);tot=mul(cs[0],dc)
  assert dc[0]>0
  for n in range(1,N+1):tot=add(tot,sc(mul(cs[n],ip(p,q,n)),2))
  S=add(S,sc(mul(MB[m],tot),w))
  A=add(A,sc(mul(MB[m],dc),abs(w)))
  ix=int(w<0);sep[ix]=add(sep[ix],sc(mul(MB[m],tot),abs(w)));dcsep[ix]=add(dcsep[ix],sc(mul(MB[m],dc),abs(w)))
 tail=mul(A,sc(inv(pi),F(128,105*N**3)))
 S=add(S,(-tail[1],tail[1]))
 ta,tb=[mul(z,sc(inv(pi),F(128,105*N**3)))[1] for z in dcsep]
 return sep[0][1]+ta,sep[1][0]-tb
lo=1-F(1,10**6)*F(3,4)**10;end=1-F(1,2**27)
seen=0;ratio_max=F(0)
while lo<end:
 Ap,Em=four(lo)
 assert Em>0 and Ap>0
 R=F(Ap,Em)
 for q in map(F,('1/2','2/3','3/4','4/5','5/6','7/8','9/10','15/16','31/32','63/64')):
  hi=min(end,1-(1-lo)*q);Qq=(1-hi)/(1-lo)
  if F(101,100)*R<Qq**16:break
 else: raise RuntimeError(('no ratio cell',float(lo),float(R)))
 print('RATIO',seen,float(lo),float(hi),float(R),float(F(101,100)*R/Qq**16),flush=True)
 ratio_max=max(ratio_max,F(101,100)*R/Qq**16)
 lo=hi;seen+=1
print('RATIO PASS',seen,ratio_max)
```

