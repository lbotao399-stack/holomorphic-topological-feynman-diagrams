# Actual finite-spectral continuation and positive first drift of the N4 monodromy-odd fold

## Exact physical source and common coefficient normalization

Public source ref 5c4d24f, under `explore/ht-frontiers/odd_antipodal_cubic_optimal_moments/` in the HT repo:
- [EVEN_INTERIOR_CANCELLATION.md](../../odd_antipodal_cubic_optimal_moments/EVEN_INTERIOR_CANCELLATION.md): exact Euler-reduced channels, analytic/noninteger decomposition, and physical height restoration.
- [EVEN_ACTUAL_THREE_HALVES_BRANCH.md](../../odd_antipodal_cubic_optimal_moments/EVEN_ACTUAL_THREE_HALVES_BRANCH.md): analytic finite-part constant and derivative from the upper cutoff branch.
- [FULL_ANGLE_ANALYTICITY_AND_MODEL_OBSTRUCTION.md](../../odd_antipodal_cubic_optimal_moments/FULL_ANGLE_ANALYTICITY_AND_MODEL_OBSTRUCTION.md): independently available analytic simplex clipping argument for parameter regularity.

With ε=1+σ, ℓ=1−ε, T=|Z|²=1−Q using Q for the radial variable (not the aspect q), D=T+ε(1−T), the two N=4 signed reduced channels together have radial density kernel, after division by Γ(3/2)/4,

(9−D) D^(−5/2) + ε(−15+9D) D^(−7/2).

Indeed k=2 gives c_1=3/2,c_0=1 and K_0/Γ(3/2)=9/4,K_1/Γ(3/2)=−15/4. The degree-one Euler factors are L_0(D)=1−D/9 and L_1(D)=1−3D/5. Thus both channel factors are fixed together (not separate G and F scaling choices). If J is the mass-free integral convention the exchange with normalized Dirichlet density introduces only a fixed positive common mass factor, and all following F/G ratios are unchanged. Nonzero common external chord/normalization factors, if kept, have no effect on the joint zero-plus-q-derivative equations.

Let A(ε;c,q) be the analytic part of the normalized cut and B the coefficient of its ε^−1/2 part. There is one common positive factor κ (Γ(3/2)/4 times any fixed mass conversion), and
A(0)=κ F,  A_ε(0)=κ G/2.
The exact A_ε kernel before multiplying by κ is the sum
(1−T)[(−45/2)T^(−7/2)+(3/2)T^(−5/2)]−15 T^(−7/2)+9 T^(−5/2)
= [−75 T^(−7/2)+66 T^(−5/2)−3 T^(−3/2)]/2.
The A_ε/A derivative relation is exact at all geometries in this origin-interior neighborhood.

## Joint analyticity in ε and actual angular parameters

The certified small neighborhood has one fixed positive lower bound on the three origin barycentric shares; all pins are distinct, nonantipodal and the origin is interior. In Cartesian Z the triangular density is a fixed angle-dependent nonzero affine Jacobian times W(Z)=(t_+(Z)t_−(Z)/t_r(Z))^(1/2) and is jointly holomorphic near Z=0 and the geometry by positive real-center shares. Its angular average yields a radial density f(T;c,q) holomorphic on a common small complex T disk: the angular average of each odd homogeneous degree in Z vanishes, so the Z power series becomes an absolutely locally uniformly convergent integer series in T, with analytic shape coefficients.

Choose a fixed positive δ so four times δ is less than this T radius, and such that δ is smaller than the minimum edge norm squared on all real edge rays in the reference geometry. Split the integral at T=δ. For the exterior use actual triangular origin fans with T=λ²D_edge(u;c,q). The lower radial parameter λ0(u)=sqrt(δ/D_edge(u)) is jointly holomorphic in the shape near the reference real branch and stays in a uniform compact subinterval of (0,1) on real reference rays. Parameterize λ=λ0+(1−λ0)v, v∈[0,1]. Then t_j=(1−v)(1−λ0)t_j^0+[v+(1−v)λ0]e_j(u). The ratios of these terms' complex analytic coefficients to their positive real-reference coefficients are uniformly close to one. Each t_j/t_j^reference is therefore a uniformly close-to-one convex combination at points with positive reference weights. The fixed measure zero vanishing loci need no division. This bounds the deformed half-integer weight by a common integrable reference fan weight, even at simplex corners. The spectral D is positive bounded away from zero at real reference exterior and ε=0, hence the compact parameterized exterior, with its analytic affine Jacobian, is jointly holomorphic in ε,c,q.

For the local T interval, each D^(−β) term, β a strictly positive half-integer here, has exact change u=D. Then the density f((u−ε)/(1−ε);c,q)/(1−ε) is jointly holomorphic in a common u disk containing both endpoint contours for |ε| sufficiently smaller than δ, and has a normally convergent u-power series. Integrate its terms using u^(n+1−β)/(n+1−β); no denominator vanishes. At the upper endpoint U=ε+(1−ε)δ this gives a single-valued joint analytic germ; at the lower endpoint u=ε it gives ε^(1−β) times a joint analytic germ. The prefactor ε of the second channel is explicit. The finitely many divergent lower terms cancel as in the cited exact N=2k theorem, or for k=2 explicitly as the f0 row below. This proves a joint analytic A and B, not just shape analyticity of each of the first coefficients or a formal asymptotic expansion.

For clarity, the finite-part identification of the first coefficients is direct on each density monomial T^n:
∫_0^δ T^n D^(−β) dT = (1−ε)^(−n−1) Σ_{j=0}^n binom(n,j)(−ε)^(n−j) [U^(j+1−β)−ε^(j+1−β)]/(j+1−β).
The A sector uses only upper endpoints and the exterior. At order zero the upper term is δ^(n+1−β)/(n+1−β); at order one its derivative is −β δ^(n−β)/(n−β)+β δ^(n+1−β)/(n+1−β). These are exactly the nonresonant finite parts of the original kernel and its ε derivative. The local analytic density series gives normal convergence at δ and allows these operations jointly in geometry.

## Exact actual monodromy-odd fold and drift

Under physical restoration ±ℓ sqrt(ε), the full restored cut becomes a fixed nonzero common factor times ℓ[B(ε;c,q)+sqrt(ε) A(ε;c,q)] on the local square-root cover. Its monodromy-odd part divided by sqrt(ε) is exactly the analytic function ℓ A (times the fixed common nonzero convention). Thus its zeros and stationary shape points are the exact equations A=A_q=0 for every sufficiently small ε, not the formal proxy F+tG. The continuation applies to this exact odd part, not to zeros of the full cut.

At the certified stationary root of [the repaired fold certificate](README.md), the shape Jacobian of (A,A_q) has determinant κ² F_c F_qq>0. The joint analytic implicit-function theorem gives a unique local actual analytic continuation (c*(ε),q*(ε)) with A=A_q=0. The positive derivative and convexity persist, so it is still a strict nondegenerate local maximum of c as a function of q. Differentiating the first equation at zero yields the exact physical drift
c*′(0) = −G/(2 F_c).
Using the certified directed bounds G in (−1.36920,−1.32366) and F_c in (.60570,.60573), the drift is in (1.092,1.131), strictly positive. This geometric shape drift is toward larger c for positive physical ε, sufficiently small; no explicit nonzero ε horizon or q* drift sign is asserted.

## Distinction strengthened: exact nonzero full restored cut near the fold

Write f(T)=f_0+f_1 T+… for the local radial density. The leading ε^−3/2 row from f_0 cancels exactly between 9*(2/3)=6 and −15*(2/5)=−6. The surviving ε^−1/2 f_0 row gives −2+6=4 in the Γ(3/2)/4 units; the f_1 row gives 9*(4/3)−15*(4/15)=8. These values follow from the lower endpoint monomial primitive just displayed. Therefore B(0)=Γ(3/2)(f_0+2f_1), times the same common density mass convention. The affine determinant is constant in Z, so f_1/f_0=ΔW(0)/(4W(0)). With u_j=∇t_j, w_j=u_j/t_j^0, the exact sign factor is
(f_0+2f_1)/f_0 = 1 + |w_++w_−−w_r|²/8 − (|w_+|²+|w_−|²−|w_r|²)/4.
The center gradients follow directly by solving t_r=(c−X)/(c+cos φ), t_+−t_−=(Y−sin φ t_r)/sqrt(1−c²), φ=q arccos c. In particular w_r=(−1/c,0). Directed rational bounds on the enclosing rectangle c∈[.185,.186], q∈[.846,.847] give the above factor in (11,14), so B(0)>0 in this signed density convention. With a nonzero external common prefactor, the full restored cut is therefore *nonzero* on some neighborhood of the fold at ε=0 on the local square-root cover. A positive odd-sector fold drift should not be confused with an exact full-cut zero.

## Tiny exact replay

The following standalone Node code checks the shape interval and drift endpoints; source SHA-256 c22c542707209ec29e6468eb4bc7e84d06d13ace9c57df3882e684859013af66. Full-cut factor exact directed numerators over 2^96 are 880178006318668493467717798653 and 1098889172725734919269126280856. The display below is for orientation only; the dyadic inequalities prove the listed rational strict bounds.

```javascript
const text=console.log;
const Q=1n<<96n, abs=x=>x<0n?-x:x, fl=(a,b)=>b<0n?fl(-a,-b):a<0n?-((-a+b-1n)/b):a/b, min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y);
const F=(a,b=1)=>[fl(BigInt(a)*Q,BigInt(b)),-fl(-BigInt(a)*Q,BigInt(b))], add=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[1],-a[0]], sub=(a,b)=>add(a,neg(b)), mul=(a,b)=>{let p=a.flatMap(x=>b.map(y=>x*y));return [fl(min(p),Q),-fl(-max(p),Q)]}, div=(a,b)=>{if(b[0]<=0n&&b[1]>=0n)throw "div";let p=a.flatMap(x=>b.map(y=>fl(x*Q,y))),q=a.flatMap(x=>b.map(y=>-fl(-x*Q,y)));return [min(p),max(q)]}, isq=n=>{if(n<0n)throw "sqrt";if(n===0n)return n;let x=1n<<BigInt((n.toString(2).length+1)>>1);while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}, sq=a=>[isq(a[0]*Q),1n+isq(a[1]*Q)], pw=(a,n)=>{let r=F(1);while(n--)r=mul(r,a);return r}, show=a=>a.map(x=>Number(x)/Number(Q));



const pI=(a,n)=>{let v=F(1);while(n--)v=mul(v,a);return v;};
function tc(a,sine){let z=F(0),k=sine?1:0;for(let j=0;j<=8;j++){let n=2*j+k,f=1n;for(let m=2n;m<=n;m++)f*=m;z=add(z,mul(F(j%2?-1:1,f),pI(a,n)));}
 let n=18+k,f=1n;for(let m=2n;m<=n;m++)f*=m;let E=div(pI(a,n),F(f))[1];return [z[0]-E,z[1]+E];}

const hull=(a,b)=>[a[0],b[1]], C=hull(F(185,1000),F(186,1000)),Qas=hull(F(846,1000),F(847,1000)),th=hull(F(1383,1000),F(1386,1000));
if(tc(F(1383,1000),false)[0]<=C[1]||tc(F(1386,1000),false)[1]>=C[0])throw "theta bounds";
const phi=mul(Qas,th), cs=hull(tc([phi[1],phi[1]],false),tc([phi[0],phi[0]],false)),sn=hull(tc([phi[0],phi[0]],true),tc([phi[1],phi[1]],true));
const d=sq(sub(F(1),pI(C,2))),A=add(C,cs),b=div(C,A),R=div(sn,d),z=mul(b,R),tp=div(sub(sub(F(1),b),z),F(2)),tm=div(add(sub(F(1),b),z),F(2));
if(tp[0]<=0n||tm[0]<=0n||b[0]<=0n)throw "origin exterior";
const WP=[div(add(F(1),R),mul(mul(F(2),A),tp)),div(F(1),mul(mul(F(2),d),tp))];
const WM=[div(sub(F(1),R),mul(mul(F(2),A),tm)),neg(div(F(1),mul(mul(F(2),d),tm)))];
const WR=[neg(div(F(1),C)),F(0)];
const norm=v=>add(pI(v[0],2),pI(v[1],2)),S=[sub(add(WP[0],WM[0]),WR[0]),sub(add(WP[1],WM[1]),WR[1])];
const Rphys=sub(add(F(1),div(norm(S),F(8))),div(sub(add(norm(WP),norm(WM)),norm(WR)),F(4)));
if(Rphys[0]<=0n)throw "even physical constant not separated";
const drift=div(hull(F(132366,100000),F(136920,100000)),mul(F(2),hull(F(60570,100000),F(60573,100000))));
if(drift[0]<=F(1092,1000)[1]||drift[1]>=F(1131,1000)[0])throw "drift endpoint";
const out={origin:[tp,tm,b].map(show),positiveFullCutFactor:show(Rphys),drift:show(drift),positiveFactorNumerators:Rphys.map(String)};
text(out);out;

```

The independent integer replay also checked the two numerators against 11·2^96 and 14·2^96, not merely against zero; both strict signs passed.
