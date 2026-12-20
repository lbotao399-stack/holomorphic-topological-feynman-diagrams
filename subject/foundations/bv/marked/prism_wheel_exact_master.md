# Exact triangular-prism master combination via a four-rim wheel

> The [independent dual-period calculation](prism_q_exact_and_four_loop_bare_closure.md) now fixes the second master and closes the full bare four-loop table. This note retains the independently useful one-combination calculation.

Pinned canonical prism edge order 01,02,03,12,14,25,34,35,45, vertex 5 anchored, normalized by iπ^(19/2). Let p,q be the affine master coefficients from the four-loop reduction. The tested master combination is
  J = 26/45 − 12p − q = 352/315 − 73π²/630.
Equivalently 12p+q=−34/63+73π²/630. Numerically J=−0.026160509967497109801456894… . This fixes only one linear combination; q remains unresolved by this method alone. In particular all audited normalized bare connected four-loop coefficients now lie in Q + Qζ(2) + Qq. See the [paired Ward-obstruction derivation](prism_conformal_pair_defect.md) for the exact conformal, distributional and cutoff reduction (do not substitute a naive anomaly-free Ward). The following gives the lower-dimensional evaluation, independent sign/finite-band checks, and Abel justification.

## A. Pair contraction to a wheel; signs and constants
Use the top Vandermonde S=(z₀−z₁)(z₀−z₂)(z₁−z₂), so (K+W)S=6d_z S and C((K+W)S)=−6J. The fixed-mark Ward identity in the prior note gives the signed pair anomalies. Top pair defects are killed by S. The normal pair residue is d'F=−4π δ³ dbar(z)∧du (equivalently ∮F∧dz=8πi with real orientation). At the selected heat radial endpoint, keep all terms with the same pair f together. Let Q=G/f with inherited order, E the anti Euler vector (2bar(z_v),u_v) at each quotient site, and V_Q=∑_e (−1)^index(e) g_e ∧_{k≠e}F_k, g_e=(u_i+u_j)/(2r_e). Define the quotient top anti-form T_Q by ι_E T_Q=V_Q (unique off the origin). Every F annihilates E. In the order with marked edge m first, Euler contraction of H₀∧V_{Q excluding m}+|c|²du_mid∧U_{Q excluding m} is exactly |c|³ V_Q, since ι_E H₀=−|c|³F_m and ι_E du_mid=|c|g_m. Radial heat integration gives 1/(4π|c|³) and replaces 2a G by the angular |c|² moment multiplier, so the |c| powers cancel.

For clarity on absolute limits: with compact radial cutoff, the mismatch of the two radial moments is an integral of −2a r G_a(rc)χ'(r), by ∂_r(r G)=G−r²|c|²G/(2a). On its shell aG≤C/|c|, and its quotient with seven P factors is strictly subcritical: bottom triangle has at most degree five in codimension six; bottom+one top four-set either has lower edge count or is at degree nine with a top pair factor; top four-sets gain the full Vandermonde. The mismatch vanishes by dominated convergence. The unified T_Q has only two potentially logarithmic cluster types: bottom triangle, and bottom triangle plus one top. The root-containing cluster angular characters at leading order are −1 and −2+1 respectively, the second including the internal top factor of S. Axial rotation thus removes the logs, with nested projections and smooth exterior Taylor remainders exactly as in the Ward note. Mixed side triangles contain a top pair and are strict. If changing anchor or radial norm alters the shell cutoff, its leading exterior Taylor coefficient is frozen independently of the inner cluster rotation; its variation gains a radial ratio. Thus the projected residue is independent of radial norm and can be evaluated in hub coordinates.

For independent sign bookkeeping let h=index(m), B=ordered original edges with m deleted, i(f)=index of f in B, N=−1/(65536 iπ⁴) the eight-F and marked-heat coefficient after normalizing and before holomorphic/anti volume pairing. In the natural-slot Stokes form the unmarked sum has factor +16πN(−1)^{h+pre_e+pre_f}, where pre_e/pre_f count the prefix degrees with e replaced by a scalar and m of degree two. The marked sum has factor +32π a N(−1)^{index(f)}, with the one-form primitive in its original marked slot. Moving the relative f delta and the marker to the front reorganizes these into −16πN(−1)^{h+i(f)} times the bracket above. Moving m back into inherited Q order cancels the minus into +16πN(−1)^index(f). The removed relative holomorphic/anti volume gives −2i, the normalized radial Gaussian gives 1/(4π), the remaining four holomorphic/anti pairs give (−2i)^4=16. Exact overall scalar for −6J is therefore +1/(512π⁴) times sum over f of (−1)^index(f)∫ S_f[T_Q]dσ. Equivalently calibrate the pair normalization with the one-edge original contact (normalized pairing +2); it yields the same −4π bare pair residue and −2i volume.

Bottom pair contractions produce V_Q=0, since coincident parallel F and equal g cancel. The three surviving rung quotients are wheels W₄ with hub at the fused site. Their **signed** terms coincide by cyclic relabeling (top S has even permutation sign). Anchor independence is pointwise: adding c to u_mid adds c/r_e to g; 1/r_e=ι_L F_e for L=Σ(u_v∂bar z_v−z_v∂u_v/2), so this changes V_Q by ι_L of the vanishing overfull wedge. For f=25 the inherited rungs index is 5, so J=(1/(1024π⁴))∫ S[T_W]dσ.

## B. Wheel numerator
Use rim order (0,1),(1,4),(4,3),(3,0) with hub anchored. Let C_{ij}=u_i bar(z_j)−u_j bar(z_i), D_{ij}=u_i z_j−u_j z_i, Z_{ij}=z_i−z_j; top S=z₀z₁(z₀−z₁). Subtract the contraction ι_M of the zero overfull product with M=Σ(u_v²∂bar z_v/2−z_vu_v∂u_v/4). This kills g on every spoke and replaces each rim g by −bar(Z_{ij})D_{ij}/(2r_{ij}³). The spoke α_i=F_{i,hub} and dual β_i (with β_i(E_i)=1) satisfy α_i∧β_i=r_i⁻³ dbar(z_i)∧du_i; modulo spokes each rim F_{ij}=(2C_{ij}/r_{ij}³)(β_i−β_j). Cycle-incidence minors all have the same sign after alternating insertion. Grouping spokes in the **same cyclic order as rim sites** and then rims has even edge parity relative to f=25 inherited order. Thus
  [T_W] = −4 [Σ_j bar(Z_j)D_j∏_{k≠j} C_k] / [∏_sites r_i³ ∏_rimEdges r_e³].
Independent natural-slot determinants at 90 configurations, five contracted edges and three marker choices agree with the unified wheel formula (max scaled discrepancy 7.4e−15); cyclic relabeling plus changed anchor also agrees (max scaled 5.2e−13). Independent explicit cycle numerator versus full determinant on 91 random inputs agrees to 5.5e−15 absolute.

## C. Spherical harmonic and radial series
Let ρ_i be the four site radii. The spoke factors reduce d³x_i/r_i³ to dρ_i/ρ_i dΩ_i. On each oriented rim, C_ij/r³=A_i(1/r_ij), D_ij/r³=bar(A_i)(1/r_ij), with A=2u∂z−bar(z)∂u=−L₋, bar(A)=L₊. With unnormalized harmonics U_{ℓm}=P_ℓ^m(cosθ)e^(imφ), the Coulomb coefficient is R_ℓ=(ρ</ρ>)^ℓ/ρ> times (ℓ−m)!/(ℓ+m)!. A lowers m with coefficient −(ℓ+m)(ℓ−m+1), bar(A) raises it with coefficient 1. Multiplication by n_+=sinθ e^(iφ) gives [U_{ℓ−1,m+1}−U_{ℓ+1,m+1}]/(2ℓ+1). Multiplication by n_- gives [−(ℓ+m)(ℓ+m−1)U_{ℓ−1,m−1}+(ℓ−m+1)(ℓ−m+2)U_{ℓ+1,m−1}]/(2ℓ+1). The incoming overlap norm 4π/(2ℓ+1)·(ℓ+m)!/(ℓ−m)! cancels the factorial from its edge. Each of the 4 polynomial multiplications independently changes ℓ by ±1, and cycling requires two ups/two downs. The angular calculation has 4 distinguished rims ×2 bar(Z) endpoints ×2 top monomials ×6 shift paths =96 paths. Joint m bounds are the intersection of finite intervals, and the m numerator is of degree at most 8.

Every radial order yields a product of inverse Γ factors by setting largest radius to 1 projectively and integrating successive ratios. For each proper initial subset S_r of the order,
  Γ(S_r) = ∑_{i in S_r}d_i + ∑_{rim edges crossing S_r}ℓ_e − #rim edges internal to S_r.
Here d_i counts its polynomial multiplications. All Γ are strictly positive: every rim ℓ≥1 because it is differentiated, and the three-site subset always contains at least one top source coordinate. There is no projective volume factor from radial quotient: evaluate any scale-invariant integrand with cutoff −R χ'(R) and integrate dR/R, integral one, then choose maximum radius as R. The factor −4 from the wheel density and (4π)^4 from angular overlaps cancel the 1/(1024π⁴) exactly and leave J=minus the remaining series.

To justify exchange insert s^{ℓ_e}, 0<s<1, on each rim. The differentiated damped kernel for fixed t=ρ</ρ>, x=cos angle is the bare differentiated kernel times s[(1−2tx+t²)/(1−2stx+s²t²)]^(3/2), bounded uniformly for s≥1/2. On a rotated inner cluster its internal factors are rotation invariant apart from the original character, and on cross-scale edges this ratio is uniformly smooth as the inner radius goes to zero. The same angular subtractions and joint ratio remainder bound therefore apply uniformly; dominated convergence recovers the undamped projected integral as s→1. For s<1 polynomial coefficient bounds and positive Γ give absolute termwise harmonic/radial integration. Grouping paths by sum of ℓ shifts, each shift group's rational function is O(1/ℓ); grouped undamped R(ℓ)=O(ℓ⁻⁴). Different s^shift factors change the Abel limit by at most O((1−s)log(1−s)) and cannot give a hidden constant. Thus the ordinary grouped rational series gives J.

## D. Exact summation and independent check
Finite contribution from base ℓ<4 is 15753193/588305025 before the overall minus; the grouped tail apart is printed by the exact script. Its simple integer/odd-denominator poles telescope, cubic poles telescope in equal congruence classes, and square poles give ζ(2) and elementary rational subtractions. Half-integer square sums reduce to π²/2 minus a finite sum, yielding J=352/315−73π²/630. A completely different finite-band angular check uses the derivative P_ℓ′(x) at Legendre quadrature nodes and a trace of four angular kernel matrices; at ℓ≤4 it independently matches all 128 nonzero recurrence coefficients (6.95e−17 max discrepancy) and verifies exact finite-band radial J=−20059778/756392175. This is not a numerical-Fit identification.

### Rational evaluator
```python
import sympy as s
from itertools import permutations, combinations, product
from fractions import Fraction as F
from collections import Counter,defaultdict
l,m=s.symbols('l m',integer=True)
cyc=((0,1),(1,2),(2,3),(3,0))
paths=[]
for e,end,sm,up in product(range(4),range(2),range(2),combinations(range(4),2)):
    plus=[2-sm,1+sm,0,0]
    endvertex=(e+end)%4
    minus=[int(i==endvertex) for i in range(4)]
    d=[a+b for a,b in zip(plus,minus)]
    sign=(-1)**(end+sm)
    L=M=0
    jop=0
    LL=[None]*4;MM=[None]*4
    lo=-10**9;hi=10**9
    def rangeupdate(L,M):
        return -L-M,L-M
    coeff=s.Integer(sign);den=[]
    def update(L,M):
        global lo,hi
        a,b=rangeupdate(L,M);lo=max(a,lo);hi=min(b,hi)
    for j in (0,3,2,1):
        LL[j]=L; MM[j]=M
        update(L,M)
        if j==e:M+=1
        else:
            coeff*=-(l+L+m+M)*(l+L-(m+M)+1)
            M-=1
        update(L,M)
        for pm in [1]*plus[j]+[-1]*minus[j]:
            DL=1 if jop in up else -1;jop+=1
            den.append((2,2*L+1))
            if pm==1:coeff*= -DL
            else:
                if DL==-1:coeff*= -(l+L+m+M)*(l+L+m+M-1)
                else:coeff*=(l+L-(m+M)+1)*(l+L-(m+M)+2)
            L+=DL;M+=pm;update(L,M)
    assert L==M==0 and jop==4
    den.extend((2,2*L+1) for L in LL)
    loL=max(1-min(LL), (lo-hi+1)//2)
    P=s.Poly(coeff,m)
    ar=0
    for (j,),c in P.terms():
        ar+=c*(s.bernoulli(j+1,l+hi+1)-s.bernoulli(j+1,-l+lo))/(j+1)
    ar=s.Poly(ar,l,domain=s.QQ)
    if ar.is_zero:continue
    paths.append((LL,d,loL,ar,den,e,end,sm,up,MM,lo,hi))
print('paths',len(paths),'global lower',max(v[2] for v in paths),flush=True)
def calc_rim_rad(LL,d,perm):
    factors=[]
    S=set()
    for i in perm[:3]:
        S.add(i)
        cross=[j for j,(a,b) in enumerate(cyc) if (a in S)!=(b in S)]
        inside=sum(a in S and b in S for a,b in cyc)
        factors.append((len(cross),sum(d[i] for i in S)+sum(LL[j] for j in cross)-inside))
    return factors
pack=defaultdict(lambda:s.Poly(0,l,domain=s.QQ))
Lmin=max(v[2] for v in paths)
finite=0
for LL,d,loL,ar,den,*etc in paths:
    for perm in permutations(range(4)):
        denom=den+calc_rim_rad(LL,d,perm)
        scales=1;factors=[]
        for mult,off in denom:
            scales*=mult
            factors.append(F(off,mult))
        key=tuple(sorted(factors))
        pack[key]=pack[key]+ar/scales if False else pack[key]+ar.mul_ground(1/s.Integer(scales))
        for ell in range(loL,Lmin):
            dv=s.prod(a*ell+b for a,b in denom)
            assert dv!=0,(LL,d,loL,ell,denom)
            finite+=ar.eval(ell)/dv
pack={a:b for a,b in pack.items() if not b.is_zero}
print('finite',finite,'groups',len(pack),flush=True)
cm=Counter()
for k in pack:
    for a,b in Counter(k).items():cm[a]=max(cm[a],b)
fac=lambda f:s.Poly(l+s.Rational(f.numerator,f.denominator),l,domain=s.QQ)
total=s.Poly(0,l,domain=s.QQ)
for key,val in pack.items():
    mul=s.Poly(1,l,domain=s.QQ)
    for a,b in (cm-Counter(key)).items():mul*=fac(a)**b
    total+=val*mul
D=s.Poly(1,l,domain=s.QQ)
for a,b in cm.items():D*=fac(a)**b
rg=s.cancel(total.as_expr()/D.as_expr())
print('R=',s.factor(rg),flush=True)
print('apart=',s.apart(rg,l),flush=True)
print('asymptotics',s.series(rg,l,s.oo,4),flush=True)

z=s.symbols('z')
apart=s.apart(rg,l)
ev=0
for term in s.Add.make_args(apart):
 coeff,rest=term.as_coeff_Mul()
 base,k=rest.as_base_exp()
 assert k<0
 a=s.diff(base,l); b=base.subs(l,0)
 at=s.Integer(Lmin)+b/a
 if k==-1:ev+=-coeff/a*s.polygamma(0,at)
 else:ev+=coeff/a**(-k)*s.zeta(-k,at)
J=s.simplify(s.expand_func(-finite-ev))
replace={}
for term in J.atoms(s.zeta):
    order,arg=term.args
    start=s.Rational(1,2) if arg.q==2 else s.S.One
    base=((2**order-1) if start.q==2 else 1)*s.zeta(order)
    replace[term]=base-sum((start+k)**(-order) for k in range(int(arg-start)))
J=s.simplify(J.xreplace(replace))
assert J==s.Rational(352,315)-s.Rational(73,630)*s.pi**2
print("J exact",J,"numeric",J.evalf(25),flush=True)


```
In the final printed expression replace half-integer Hurwitz sums by ζ(2,h+1/2)=π²/2−∑_{k=0}^{h−1}(k+1/2)^−2 and the cubic Hurwitz difference by its finite telescoping pair. This reduces it to the boxed formula above.

### Independent finite-band calculation
```python
import sympy as s
from itertools import permutations, combinations, product
from fractions import Fraction as F
from collections import Counter,defaultdict
l,m=s.symbols('l m',integer=True)
cyc=((0,1),(1,2),(2,3),(3,0))
paths=[]
for e,end,sm,up in product(range(4),range(2),range(2),combinations(range(4),2)):
    plus=[2-sm,1+sm,0,0]
    endvertex=(e+end)%4
    minus=[int(i==endvertex) for i in range(4)]
    d=[a+b for a,b in zip(plus,minus)]
    sign=(-1)**(end+sm)
    L=M=0
    jop=0
    LL=[None]*4;MM=[None]*4
    lo=-10**9;hi=10**9
    def rangeupdate(L,M):
        return -L-M,L-M
    coeff=s.Integer(sign);den=[]
    def update(L,M):
        global lo,hi
        a,b=rangeupdate(L,M);lo=max(a,lo);hi=min(b,hi)
    for j in (0,3,2,1):
        LL[j]=L; MM[j]=M
        update(L,M)
        if j==e:M+=1
        else:
            coeff*=-(l+L+m+M)*(l+L-(m+M)+1)
            M-=1
        update(L,M)
        for pm in [1]*plus[j]+[-1]*minus[j]:
            DL=1 if jop in up else -1;jop+=1
            den.append((2,2*L+1))
            if pm==1:coeff*= -DL
            else:
                if DL==-1:coeff*= -(l+L+m+M)*(l+L+m+M-1)
                else:coeff*=(l+L-(m+M)+1)*(l+L-(m+M)+2)
            L+=DL;M+=pm;update(L,M)
    assert L==M==0 and jop==4
    den.extend((2,2*L+1) for L in LL)
    loL=max(1-min(LL), (lo-hi+1)//2)
    P=s.Poly(coeff,m)
    ar=0
    for (j,),c in P.terms():
        ar+=c*(s.bernoulli(j+1,l+hi+1)-s.bernoulli(j+1,-l+lo))/(j+1)
    ar=s.Poly(ar,l,domain=s.QQ)
    if ar.is_zero:continue
    paths.append((LL,d,loL,ar,den,e,end,sm,up,MM,lo,hi))
print('paths',len(paths),'global lower',max(v[2] for v in paths),flush=True)
def calc_rim_rad(LL,d,perm):
    factors=[]
    S=set()
    for i in perm[:3]:
        S.add(i)
        cross=[j for j,(a,b) in enumerate(cyc) if (a in S)!=(b in S)]
        inside=sum(a in S and b in S for a,b in cyc)
        factors.append((len(cross),sum(d[i] for i in S)+sum(LL[j] for j in cross)-inside))
    return factors

import numpy as np
from numpy.polynomial.legendre import leggauss,Legendre
from math import pi
Lband=4
rads=np.array([.34,.59,.78,1.09])
ss=.69
cs,ws=leggauss(Lband+3)
Nphi=2*(Lband+3)+1
phi=np.arange(Nphi)*2*pi/Nphi
rr=np.sqrt(1-cs*cs)
U=np.stack(np.broadcast_arrays(rr[:,None]*np.cos(phi),rr[:,None]*np.sin(phi),cs[:,None]*np.ones(Nphi)),axis=-1).reshape((-1,3))
w=np.broadcast_to(ws[:,None]/(2*Nphi),(len(ws),Nphi)).reshape(-1)
zz=U[:,0]+1j*U[:,1];uu=U[:,2]
DD=uu[:,None]*zz[None,:]-zz[:,None]*uu[None,:]
PP={j:Legendre.basis(j).deriv()(U@U.T) for j in range(1,Lband+1)}
def fixed_power_coeff(e,end,sm,LL):
    dplus=[2-sm,1+sm,0,0]; dminus=[0]*4;dminus[(e+end)%4]=1
    mats=[]
    for j in range(4):
        vert=w*zz**dplus[j]*np.conj(zz)**dminus[j]
        mats.append(vert[:,None]*PP[LL[j]]*(DD if j==e else np.conj(DD)))
    return (-1)**(end+sm)*np.trace(mats[0]@mats[1]@mats[2]@mats[3])
fixed={}
largest=0
for e,end,sm in product(range(4),range(2),range(2)):
  for LL in product(range(1,Lband+1),repeat=4):
    coeff=fixed_power_coeff(e,end,sm,LL)
    if abs(coeff)<1e-13:continue
    fixed[(e,end,sm,LL)]=coeff
recur=defaultdict(float)
for LL,d,loL,ar,den,e,end,sm,*_ in paths:
 for b0 in range(loL,Lband+1):
  j=tuple(b0+k for k in LL)
  if max(j)>Lband:continue
  recur[(e,end,sm,j)]+=float(ar.eval(b0)/s.prod(a*b0+b for a,b in den))
err=max(abs(fixed.get(k,0)-recur.get(k,0)) for k in set(fixed)|set(recur))
print("exact finite-band direct sphere quadrature comparison: band",Lband,"nonzero coefficients",len(fixed),"largest difference",err,flush=True)
assert err<8e-13
# Independent radial sum, with angular coefficients supplied only by direct quadrature.
def gamma_rad(LL,d,S):
 return sum(d[j] for j in S)+sum(LL[j] for j,(a,b) in enumerate(cyc) if (a in S)!=(b in S))-sum(a in S and b in S for a,b in cyc)
radial=0j; independent_fixed=0j
for (e,end,sm,LL),coeff in fixed.items():
 d=[2-sm,1+sm,0,0];d[(e+end)%4]+=1
 radial+=coeff*sum(1/np.prod([gamma_rad(LL,d,set(perm[:k])) for k in (1,2,3)]) for perm in permutations(range(4)))
 independent_fixed+=coeff*(np.prod(rads**d))*np.prod([(ss*min(rads[a],rads[b])/max(rads[a],rads[b]))**j/max(rads[a],rads[b]) for (a,b),j in zip(cyc,LL)])
rec_radial=0
for LL,d,loL,ar,den,*_ in paths:
 for b0 in range(loL,Lband+1):
  if max(b0+k for k in LL)>Lband: continue
  rec_radial+=sum(ar.eval(b0)/s.prod(a*b0+b for a,b in den+calc_rim_rad(LL,d,p)) for p in permutations(range(4)))
print("independent finite-band radial J", -radial,"exact recurrence",-rec_radial,flush=True)
print("independent fixed-radius angular contraction",independent_fixed,flush=True)
assert abs(radial-float(rec_radial))<8e-13

```

### Independent sign, anchor and cycle checks
```python
import numpy as np
from numpy.polynomial.legendre import leggauss
from math import pi,gamma
E=[(0,1),(0,2),(0,3),(1,2),(1,4),(2,5),(3,4),(3,5),(4,5)]
def chart(f):
    root=0 if 5 in f else 5 # use the inherited anchor x5=0 after contraction below
    rep=lambda i: (5 if 5 in f else f[0]) if i in f else i
    names=sorted(set(rep(j) for j in range(6)))
    names.remove(5); names+=[5]
    get=lambda i:names.index(rep(i))
    Q=[(get(a),get(b)) for a,b in E if (a,b)!=f]
    return Q,[get(i) for i in (0,1,2)]
def density(X,f):
    Q,top=chart(f);n=len(X);X=np.concatenate((X,np.zeros((n,1,3))),axis=1)
    z=X[:,:,0]+1j*X[:,:,1];u=X[:,:,2]
    den=np.sum(X**2,axis=(1,2));eta=np.zeros((n,8),complex)
    eta[:,::2]=z[:,:4]/(2*den[:,None]);eta[:,1::2]=u[:,:4]/den[:,None]
    A=np.zeros((n,8,8),complex)
    for i,(a,b) in enumerate(Q):
        d=X[:,a]-X[:,b]; r2=np.sum(d*d,axis=1)
        ff=np.stack((d[:,2],-2*(d[:,0]-1j*d[:,1])),axis=1)
        if a<4:A[:,i,2*a:2*a+2]+=ff
        if b<4:A[:,i,2*b:2*b+2]-=ff
        A[:,i]+=((u[:,a]+u[:,b])*r2/2)[:,None]*eta
        A[:,i]/=r2[:,None]**1.5
    s=(z[:,top[0]]-z[:,top[1]])*(z[:,top[0]]-z[:,top[2]])*(z[:,top[1]]-z[:,top[2]])
    return np.linalg.det(A)*s

def direct_slots(X,f,m):
    Q,top=chart(f); positions=[e for e in E if e!=f]; n=len(X)
    X=np.concatenate((X,np.zeros((n,1,3))),axis=1)
    z=X[:,:,0]+1j*X[:,:,1];u=X[:,:,2]
    fs={};gs={};rs={};dbar={};du={}
    for e,(a,b) in zip(positions,Q):
        y=X[:,a]-X[:,b]; rr=np.linalg.norm(y,axis=1); rs[e]=rr
        gs[e]=(u[:,a]+u[:,b])/(2*rr)
        a1=np.zeros((n,8));a2=np.zeros((n,8))
        if a<4:a1[:,2*a]=a2[:,2*a+1]=1
        if b<4:a1[:,2*b]=a2[:,2*b+1]=-1
        dbar[e]=a1;du[e]=a2
        fs[e]=(y[:,2,None]*a1-2*(y[:,0]-1j*y[:,1])[:,None]*a2)/rr[:,None]**3
    pre=lambda x,e:E.index(x)+int(E.index(m)<E.index(x))-int(E.index(e)<E.index(x))
    h=E.index(m); jf=E.index(f)
    D=0.
    for e in positions:
        if e==m:continue
        # pre_e: original slot e has degree zero (including itself cannot affect prefix)
        ep=E.index(e)+int(h<E.index(e))
        fp=pre(f,e)
        rows=[]
        for o in positions:
            if o==e:continue
            if o==m:rows.extend((dbar[m],du[m]))
            else:rows.append(fs[o])
        D+=(-1)**(h+ep+fp)*gs[e]*np.linalg.det(np.stack(rows,axis=1))
    a,b=Q[positions.index(m)]
    um=np.zeros((n,8))
    if a<4:um[:,2*a+1]+=.5
    if b<4:um[:,2*b+1]+=.5
    rows=[um if e==m else fs[e] for e in positions]
    D+=(-1)**jf*rs[m]**2*np.linalg.det(np.stack(rows,axis=1))
    S=(z[:,top[0]]-z[:,top[1]])*(z[:,top[0]]-z[:,top[2]])*(z[:,top[1]]-z[:,top[2]])
    return D*S/rs[m]**3
X=np.random.default_rng(96).normal(size=(90,4,3))
for f in [(0,3),(1,4),(2,5),(3,5),(4,5)]:
 for m in [(3,4),(0,1),(0,2)]:
  a=direct_slots(X,f,m);b=(-1)**E.index(f)*density(X,f)
  err=np.max(abs(a-b)/(1+abs(b)))
  print(f,m,err,flush=True)
  assert err<2e-13

p=(1,2,0,4,5,3)
def inds(f):
 rep=lambda i:(5 if 5 in f else f[0]) if i in f else i
 names=sorted(set(rep(j) for j in range(6)))
 names.remove(5);names+=[5]
 return [names.index(rep(i)) for i in range(6)]
for f in [(0,3),(1,4),(2,5)]:
 g=tuple(sorted(p[i] for i in f))
 xp=np.concatenate((X,np.zeros((len(X),1,3))),axis=1)[:,inds(f),:]
 yp=xp[:,np.argsort(p),:].copy()
 yp-=yp[:,5:6,:]
 gmap=inds(g);sel=[gmap.index(k) for k in range(4)]
 yp=yp[:,sel,:]
 a=(-1)**E.index(f)*density(X,f)
 b=(-1)**E.index(g)*density(yp,g)
 err=np.max(abs(a-b)/(1+abs(a)))
 print("rung relabel + anchor",f,g,err)
 assert err<2e-11

```
```python
import numpy as np
from numpy.polynomial.legendre import leggauss
from math import pi,gamma
E=[(0,1),(0,2),(0,3),(1,2),(1,4),(2,5),(3,4),(3,5),(4,5)]
def chart(f):
    root=0 if 5 in f else 5 # use the inherited anchor x5=0 after contraction below
    rep=lambda i: (5 if 5 in f else f[0]) if i in f else i
    names=sorted(set(rep(j) for j in range(6)))
    names.remove(5); names+=[5]
    get=lambda i:names.index(rep(i))
    Q=[(get(a),get(b)) for a,b in E if (a,b)!=f]
    return Q,[get(i) for i in (0,1,2)]
def density(X,f):
    Q,top=chart(f);n=len(X);X=np.concatenate((X,np.zeros((n,1,3))),axis=1)
    z=X[:,:,0]+1j*X[:,:,1];u=X[:,:,2]
    den=np.sum(X**2,axis=(1,2));eta=np.zeros((n,8),complex)
    eta[:,::2]=z[:,:4]/(2*den[:,None]);eta[:,1::2]=u[:,:4]/den[:,None]
    A=np.zeros((n,8,8),complex)
    for i,(a,b) in enumerate(Q):
        d=X[:,a]-X[:,b]; r2=np.sum(d*d,axis=1)
        ff=np.stack((d[:,2],-2*(d[:,0]-1j*d[:,1])),axis=1)
        if a<4:A[:,i,2*a:2*a+2]+=ff
        if b<4:A[:,i,2*b:2*b+2]-=ff
        A[:,i]+=((u[:,a]+u[:,b])*r2/2)[:,None]*eta
        A[:,i]/=r2[:,None]**1.5
    s=(z[:,top[0]]-z[:,top[1]])*(z[:,top[0]]-z[:,top[2]])*(z[:,top[1]]-z[:,top[2]])
    return np.linalg.det(A)*s
cs,ws=leggauss(8)
rows=[];wt=[]
for q,w in zip(cs,ws):
    s=np.sqrt(1-q*q)
    for ph in np.arange(15)*2*pi/15:
        u,v=np.cos(ph),np.sin(ph)
        rows.append([[q*u,-v,s*u],[q*v,u,s*v],[-s,0,q]]);wt.append(w/30)
rot=np.array(rows);wt=np.array(wt)
def av(X,f,size=512):
    outs=[]
    for low in range(0,len(X),size):
        xp=np.einsum("bvi,rij->brvj",X[low:low+size],rot).reshape((-1,4,3))
        a=density(xp,f).reshape((-1,len(wt)))@wt
        outs.append(a.real)
    return np.concatenate(outs)

def wheel(X):
    rim=((0,1),(1,3),(3,2),(2,0))
    z=X[:,:,0]+1j*X[:,:,1];u=X[:,:,2]
    C=[];D=[];Z=[];R=np.prod(np.linalg.norm(X,axis=2)**3,axis=1)
    for i,j in rim:
        D.append(u[:,i]*z[:,j]-u[:,j]*z[:,i])
        C.append(np.conj(D[-1]))
        Z.append(z[:,i]-z[:,j])
        R*=np.linalg.norm(X[:,i]-X[:,j],axis=1)**3
    P=-4*sum(np.conj(Z[j])*D[j]*np.prod([C[k] for k in range(4) if k!=j],axis=0) for j in range(4))
    return P*z[:,0]*z[:,1]*(z[:,0]-z[:,1])/R
X=np.random.default_rng(122).normal(size=(91,4,3))
A=density(X,(2,5));B=wheel(X)
print("wheel numerator agreement",np.max(abs(A-B)),np.max(abs(A-B)/(1+abs(A))))
assert np.max(abs(A-B)/(1+abs(A)))<1e-12

```

### Abel shift discharge
```python
import sympy as s
from itertools import permutations, combinations, product
from fractions import Fraction as F
from collections import Counter,defaultdict
l,m=s.symbols('l m',integer=True)
cyc=((0,1),(1,2),(2,3),(3,0))
paths=[]
for e,end,sm,up in product(range(4),range(2),range(2),combinations(range(4),2)):
    plus=[2-sm,1+sm,0,0]
    endvertex=(e+end)%4
    minus=[int(i==endvertex) for i in range(4)]
    d=[a+b for a,b in zip(plus,minus)]
    sign=(-1)**(end+sm)
    L=M=0
    jop=0
    LL=[None]*4;MM=[None]*4
    lo=-10**9;hi=10**9
    def rangeupdate(L,M):
        return -L-M,L-M
    coeff=s.Integer(sign);den=[]
    def update(L,M):
        global lo,hi
        a,b=rangeupdate(L,M);lo=max(a,lo);hi=min(b,hi)
    for j in (0,3,2,1):
        LL[j]=L; MM[j]=M
        update(L,M)
        if j==e:M+=1
        else:
            coeff*=-(l+L+m+M)*(l+L-(m+M)+1)
            M-=1
        update(L,M)
        for pm in [1]*plus[j]+[-1]*minus[j]:
            DL=1 if jop in up else -1;jop+=1
            den.append((2,2*L+1))
            if pm==1:coeff*= -DL
            else:
                if DL==-1:coeff*= -(l+L+m+M)*(l+L+m+M-1)
                else:coeff*=(l+L-(m+M)+1)*(l+L-(m+M)+2)
            L+=DL;M+=pm;update(L,M)
    assert L==M==0 and jop==4
    den.extend((2,2*L+1) for L in LL)
    loL=max(1-min(LL), (lo-hi+1)//2)
    P=s.Poly(coeff,m)
    ar=0
    for (j,),c in P.terms():
        ar+=c*(s.bernoulli(j+1,l+hi+1)-s.bernoulli(j+1,-l+lo))/(j+1)
    ar=s.Poly(ar,l,domain=s.QQ)
    if ar.is_zero:continue
    paths.append((LL,d,loL,ar,den,e,end,sm,up,MM,lo,hi))
print('paths',len(paths),'global lower',max(v[2] for v in paths),flush=True)
def calc_rim_rad(LL,d,perm):
    factors=[]
    S=set()
    for i in perm[:3]:
        S.add(i)
        cross=[j for j,(a,b) in enumerate(cyc) if (a in S)!=(b in S)]
        inside=sum(a in S and b in S for a,b in cyc)
        factors.append((len(cross),sum(d[i] for i in S)+sum(LL[j] for j in cross)-inside))
    return factors

groups={}
minL=max(v[2] for v in paths)
for LL,d,loL,ar,den,*_ in paths:
   shift=sum(LL)
   if shift not in groups:
       groups[shift] = {}
   pd=groups[shift]
   for perm in permutations(range(4)):
      denom=den+calc_rim_rad(LL,d,perm)
      scales=s.prod(a for a,b in denom); key=tuple(sorted(F(b,a) for a,b in denom))
      pd[key]=pd.get(key,s.Poly(0,l,domain=s.QQ))+ar.mul_ground(1/scales)
def rat(pd):
 pd={a:b for a,b in pd.items() if not b.is_zero}
 cm=Counter()
 for k in pd:
    for a,b in Counter(k).items():cm[a]=max(cm[a],b)
 fac=lambda f:s.Poly(l+s.Rational(f.numerator,f.denominator),l,domain=s.QQ)
 num=s.Poly(0,l,domain=s.QQ); den=s.Poly(1,l,domain=s.QQ)
 for k,v in pd.items():
    q=s.Poly(1,l,domain=s.QQ)
    for a,b in(cm-Counter(k)).items():q*=fac(a)**b
    num+=v*q
 for a,b in cm.items():den*=fac(a)**b
 return s.cancel(num.as_expr()/den.as_expr())
for sh,pd in sorted(groups.items()):
 rg=rat(pd)
 print("SHIFT",sh,s.series(rg,l,s.oo,1),flush=True)

```
