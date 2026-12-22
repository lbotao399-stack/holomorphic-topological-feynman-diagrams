# A zero-cycle HT tree with an irreducible rank-seven height cut

This note concerns the physical leading two-source coefficient in the graph below. All six original Schwinger widths are integrated; the external pins are fixed except for the real height of s. It is not a statement about an individual fixed numerical value or about all HT trees.

    x ──┐
        A ── B_r ── r
    y ──┘ ╲─ B_s ── s

At the explicit scalene circle geometry below, the stripped cut has minimal scalar differential order seven, with connected monodromy SO(7); its full definite amplitude has minimal homogeneous order eight. The companion one-cycle fan has cut orders 3, 5 and 7 for the equilateral, right and stated scalene shapes, respectively. The finite-field calculations certify only the dynamic reduction pivots and cyclic determinants; the characteristic-zero monodromy conclusion uses the compact K3 Hodge argument explained below.


## Graph, normalization, and honest physical parameter

Use four fixed terminal pins. Put x,y,r at real topological coordinate u=0 and holomorphic positions on the unit circle centered at zero; put s at holomorphic zero and topological coordinate H. With internal integrated A,B_r,B_s take the six edges x–A,y–A,A–B_r,B_r–r,A–B_s,B_s–s. The graph is connected with seven total vertices and six edges; cycle number zero. Work in the time-first and component-grouped fibre normalization of MIXED_THREE_TERMINAL_FAN_TAYLOR.md, with each two-edge path oriented outward A to the corresponding pin. The result is the coefficient of one source λ at each path internal vertex. It vanishes at H=0 by Wick parity, but the physically varied height H is not fixed zero.

Rescale the real direction by 1/2 in angular brackets. The path angular block [A−P,B_P−P] contracts conditionally to −(u_A−u_P)λ_P/(2τ), since only the antiholomorphic coordinate receives conditional source shift λ_P/τ and the block is linear in B_P. The two direct rows give −(xbar−ybar)u_A/2. Their product and time-first/grouping sign ε₂=+1 give fixed source-monomial factor −(xbar−ybar)/8, multiplying u_A²(u_A−H). The path inverse widths reduce with measure g^−1/2 dg dv, as in the published two-edge Gaussian block; each parameter v integral contributes 1 at this source order and there is no multiple-path beta factor here. Total gamma shape is 3/2+3/2+1/2+1/2=4. The final Gaussian central normalization gives radial prepower ρ^(3/2). If η is conductance share of s, central real mean is ηH and variance 1/(2ρ), hence
\[
\mathbb E[u_A^2(u_A-H)]=-\eta^2(1-\eta)H^3+(3\eta-1)H/(2\rho).
\]
Integrate ρ using Γ(5/2) and Γ(3/2). Write ℓ=1/(1+H²). The actual physical coefficient is
\[
-\frac{\sqrt\pi(\bar x-\bar y)}{32}\,H\ell^{3/2}\,J_{\rm tree}(\ell)
\]
in this normalization. The stripped factor is algebraic in ℓ and nonzero away from its isolated degeneracies; it cannot erase differential rank after finite algebraic cover.

## Exact inner integral and its compact cut

Let the relative shares of x,y,r be t in the unit simplex, W=√(t_x t_y/t_r), Q=|x-y|²t_xt_y+|x-r|²t_xt_r+|y-r|²t_yt_r, A=(1−η)²Q, B=η(1−η). Including the η Jacobian and radial moments gives exactly
\[
 J_{\rm tree}(\ell)=\int W\,\eta^{-1/2}(1-\eta)^{5/2}
 \left[\frac{3\eta-1}{(\ell A+B)^{3/2}}
 -\frac{3\eta^2(1-\eta)(1-\ell)}{(\ell A+B)^{5/2}}\right]\,d\eta\,dt .
\]
This follows with Γ(5/2)/(Γ(3/2)/2)=3. All Euclidean real H have ℓ∈(0,1]. For q=Q>0 set h=η/[(1−η)q], then h=ℓw²/(1−w²). The resulting t-fibre integral is
\[
 J_q(\ell)=\frac2L\int_0^1
   \frac{P(w^2)}{[1-(1-L)w^2]^2}\,dw,\quad
 L=\ell q,\qquad P(u)=(1-u)[-1+(1+2L)u-3L(1-\ell)u^2].
\]
The changes are exact for ℓ>0; their holomorphic formula selects continuation from that interval.

Let k=1−L. Polynomial division in d=1−ku gives coefficients c_(−2)=P(1/k), c_(−1)=−P′(1/k)/k and a polynomial tail of degree at most one in d. Direct integration yields ∫dw/(1−kw²)^2=1/[2(1−k)]+(1/2)∫dw/(1−kw²) (limits 0,1). Thus the remaining logarithmic coefficient before 2/L is c=c_(−1)+c_(−2)/2. The exact division identity, verifiable by the two indicated polynomial evaluations, is
\[
 \frac{2c}{L}
 =R_q(\ell)=\frac{-L^2+9L\ell-16L+6\ell+2}{(1-L)^3}.
\]
All other parts are rational in ℓ,q. Compact Stieltjes confirmation fixes the sign: K(qℓ)=atanh√(1−qℓ)/√(1−qℓ)=∫₀∞ dh/[2√(1+qh)(h+ℓ)], so upper minus lower on ℓ=−h is −2πi/[2√(1+qh)]. Therefore
\[
\operatorname{Disc}J_{\rm tree}(-h)=-2\pi i C_{\rm tree}(h),\qquad
 C_{\rm tree}(h)=\int W\frac{2-6h+16hQ+h^2(9Q-Q^2)}{2(1+hQ)^{7/2}}\,dt .
\]
This is nonzero near h=0: C_tree(0⁺)=∫W=2π/15. Its exact normalized compact sector is the double of the simplex on the same resolved K3 branch sextic t_x t_y t_r Σ(Σ²+hQ) as the one-loop height fan. The meromorphic two-form is an anti-invariant rational multiple of the canonical form with poles only on the conic and its exceptional leaves; it therefore lies in compact anti H². No additional graph cycles are counted from the resolution.

## Exact full dispersion and orders

At fixed q, write J_q=A_q+R_q K with A_q rational. The difference quotient [R_q(ℓ)−R_q(−h)]/(h+ℓ) in the Cauchy transform gives rational partial fractions in ℓ, with poles possible only at ℓ=1/q and coefficients convergent moments in h. Thus J_q−S[C_q] is rational, poles possible only at 0 and 1/q, C_q=R_q(−h)/(2√(1+qh)). The positive value 1/q is regular for both original integral and S, so no pole there. At fixed q as ℓ→∞ along the positive axis, D_w=1+(L−1)w² bounds the rational w-integral by O_q(1/L), and S→0. Hence no polynomial piece. As ℓ↓0, P/D_w²→−1 for w<1 and remains bounded: D_w=(1−w²)+Lw² and each numerator term is bounded by a fixed multiple of D_w². Hence ℓJ_q→−2/q, while S=O_q(|log ℓ|). This fixes the only pole and proves J_q=−2/(qℓ)+S[C_q] exactly. Integrate over t: W/Q is integrable at all corners and |C_tree(h)| is bounded by O(h)∫W(1+hQ)^−5/2=O(h^−1) at infinity, giving absolute Fubini. Consequently
\[
 J_{\rm tree}(\ell)=-\frac{2}{\ell}\int W/Q\,dt+\int_0^\infty C_{\rm tree}(h)/(h+\ell)\,dh .
\]

At the named actual scalene circle pins x=1,y=(-3+4i)/5,r=(-5−12i)/13, the compact anti K3 monodromy is the same proven connected SO7 as for the cycle-one height fan; it concerns the surface/ray, independent of the actual rational numerator. The tree period is nonzero, so the map from this irreducible compact local system to analytic cut germs is injective. Hence the tree cut has exact order seven even after finite algebraic covers, and cannot come from algebraic elliptic tensor constructions at the local-system level. The same Stieltjes companion conversion gives full J_tree minimal inhomogeneous order seven with rational forcing, and homogeneous order eight: the cut has finite local monodromy at h=0 by the shared D4/A1 potential-good-reduction model, while the definite dispersion has nonzero log coefficient −C_tree(−ℓ), so its branch span strictly contains the seven-dimensional cut. With algebraic prefactor restored, the same exact homogeneous rank holds over any field where that factor is algebraic-single-valued. No fixed-value arithmetic claim and no assertion about the globally smallest numbers of vertices or edges; the graph itself is a connected zero-cycle tree.
---

## Exact scalene rank-seven certificate for the actual signed height cut

Use the prior physical four-terminal height construction and normalized cut formulas at x=1,y=(-3+4i)/5,r=(-5-12i)/13. Thus (a,b,c)=(16/5,36/13,196/65), Q=aXY+bXR+cYR, Σ=X+Y+R, D=Σ²+hQ. On the smooth projective resolution S of the double plane, the anti-invariant compact H² has rank 7: deck fixed locus = five rational branch components, Euler characteristic 10, so invariant rank 15. All A1 exceptional classes are invariant. Let Ω/Y be the holomorphic canonical two-form on the resolution (Y here means the double-cover coordinate in this expression, not the homogeneous second coordinate). Forms used in the geometric cut are anti-invariant rational multiples with poles over D only. The removed curves on the resolution are the rational conic transform and eight disjoint rational leaves meeting it, a tree. By the Gysin weight spectral sequence the complement has no new anti H² (weight 3 vanishes by H¹ of components, weight 4 by incidence tree, and quotient divisor classes are invariant).

Spanning justification: contract the remaining six exceptional curves not over D to the six A1 quotient nodes of the original double plane. Equivalently keep these points as smooth canonical orbifold charts [A²/(±1)] for algebraic de Rham calculations. The contracted open double plane is affine (complement of pullback of an ample conic); the smooth orbifold stack has affine coarse space and tame finite stabilizers, so coherent higher cohomology vanishes via exact coarse pushforward. Smooth algebraic de Rham of this orbifold computes its comparison/Borel rational cohomology, which equals coarse rational cohomology because finite stabilizers have no rational higher cohomology. Resolving those isolated quotient nodes only restores invariant exceptional classes. Thus every anti H² class is represented by a global anti top form on this affine orbifold. Its canonical trivialization Ω/Y is nonvanishing in the A1 quotient charts, and anti top forms are Ω/Y multiplied by a deck-invariant function on the affine complement, i.e. homogeneous P/D^n, deg P=2n, pulled from the plane. This makes the log reduction span the entire seven-dimensional compact anti H², not merely a selected rational subspace.

Reduction: V_ij=X_iX_j(∂i−∂j) preserve all coordinate divisors and Σ. In chart Σ=1, the exact contraction of (A V_ij)Ω/Y divided by D^(n−1) has numerator D[V_ij(A)+(X_j−X_i)A/2]−(n−1/2)A V_ij(D) over D^n. This follows from ordinary divergence minus one-half the logarithmic derivative of each of the four branch lines and D. At degree six, the ideal generated by D,V_ij(D) has full rank28 at the pinned h=1 and prime 1,000,003; multiplying degree-six reductions by higher monomials treats all n≥3. At degree four rank14, with complement R⁴, and at degree two use all monomials except R² and reduce its coefficient using D. The resulting seven forms span, hence form a genuine basis. All rank checks are exact modulo that prime and have lifting denominators invertible there.

The script constructs the true cut derivative rows of orders 0..6 directly in this basis. In chart Σ=1 its integrand divided by W equals 3F_t/4+(1+h)G2t′/2+(1+h)^2(h²F_t)″, F_t=(1+hQ)^−5/2 and G2t=Q^−1(1+hQ)^−1/2−6h F_t; the 'cell' table is exactly this expression expanded in powers of D and Q (the common factor W contributes XY). At h=1 the determinant of actual cut derivative rows is 771881 mod p. Independently the holomorphic volume's derivative rows (simple rising-falling factor times Q^j over D^j) have determinant 917393. Both controls (right and equilateral ray) give determinant zero for the seven rows. No finite-series inference is used.

Geometric monodromy: the holomorphic cyclic determinant excludes any nonzero flat rational anti class staying (1,1) over an open set, because it would pair to zero with all seven spanning derivatives. By countably many rational classes, at very general h the anti rank7 is exactly the transcendental rational Hodge structure. Zarhin, Hodge groups of K3 surfaces (1983), https://doi.org/10.1515/crll.1983.341.193, gives endomorphism field totally real or CM; degree divides 7. Degree 7 cannot be CM and for a real embedding the eigenspace would have complex dimension one, yet must contain both conjugate H²,⁰ and H⁰,². Thus endomorphism field Q and derived generic Mumford–Tate group SO7. André, Mumford–Tate groups of mixed Hodge structures and the theorem of the fixed part (1992), https://www.numdam.org/item/CM_1992__82_1_1_0/, gives connected geometric monodromy normal in this generic derived group. Monodromy cannot be finite by fixed part and the varying degree-two quasipolarized K3 pencil. Thus connected monodromy is SO7. Standard seven-dimensional module is irreducible and remains so under finite algebraic pullback. The actual cut is nonzero near h=0 by the independently proven Wick/Stieltjes formula. The scalar map from compact-cycle local system to its analytic period germs is equivariant and nonzero, hence injective. Therefore the actual physical cut has minimal order seven even after finite algebraic base change; it is not constructed from elliptic tensor local systems. This is a local-system result, not a fixed-value arithmetic claim. The cyclic determinant for the actual cut independently certifies cyclicity at the differential-module level.

Runnable pure JS. Define text(x)=console.log(JSON.stringify(x)) in a normal JS host.

```javascript
const P=1000003, md=x=>((x%P)+P)%P;
const pow=(x,n)=>{let r=1;x=md(x);while(n){if(n&1)r=md(r*x);x=md(x*x);n>>=1}return r};
const inv=x=>pow(x,P-2), f=(x,y)=>md(md(x)*inv(y));
const key=(i,j,k)=>i+64*j+4096*k, unm=m=>[m%64,Math.floor(m/64)%64,Math.floor(m/4096)];
const mon=(i,j,k,a=1)=>new Map([[key(i,j,k),md(a)]]);
const add=(a,b,c=1)=>{const v=new Map(a);for(const [m,z] of b){const w=md((v.get(m)||0)+c*z);if(w)v.set(m,w);else v.delete(m)}return v};
const scale=(a,c)=>add(new Map(),a,c);
const mult=(a,b)=>{let v=new Map();for(const [i,x]of a)for(const [j,y]of b){const w=md((v.get(i+j)||0)+x*y);if(w)v.set(i+j,w);else v.delete(i+j)}return v};
const deriv=(a,i)=>{const e=64**i,v=new Map();for(const [m,x]of a){const n=unm(m)[i];if(n)v.set(m-e,md(n*x))}return v};
const xp=(a,n)=>{let v=mon(0,0,0);for(let i=0;i<n;i++)v=mult(v,a);return v};
const X=[mon(1,0,0),mon(0,1,0),mon(0,0,1)];
const sum=X.reduce((a,b)=>add(a,b),new Map());
const pairs=[[0,1],[0,2],[1,2]], V=(a,p)=>mult(mult(X[p[0]],X[p[1]]),add(deriv(a,p[0]),deriv(a,p[1]),-1));
const div=(a,p)=>add(V(a,p),mult(a,add(X[p[1]],X[p[0]],-1)),f(1,2));
const mons=n=>{const a=[];for(let i=0;i<=n;i++)for(let j=0;j<=n-i;j++)a.push(mon(i,j,n-i-j));return a};
const ids=n=>mons(n).map(x=>[...x.keys()][0]);
const mat=(columns,deg)=>{
 const keys=ids(deg),B=[];
 for(let c=0;c<columns.length;c++){
  const v=keys.map(k=>columns[c].get(k)||0),u=columns.map((_,j)=>+(j===c));
  for(let i=0;i<keys.length;i++)if(v[i]){
   if(B[i]){const t=v[i];for(let j=i;j<v.length;j++)v[j]=md(v[j]-t*B[i].v[j]);for(let j=0;j<u.length;j++)u[j]=md(u[j]-t*B[i].u[j]);}
   else {const t=inv(v[i]); for(let j=i;j<v.length;j++)v[j]=md(v[j]*t);for(let j=0;j<u.length;j++)u[j]=md(u[j]*t); B[i]={v,u};break;}
  }
 }
 return {rank:B.filter(Boolean).length,solve(a){
  const v=keys.map(k=>a.get(k)||0),u=columns.map(()=>0);
  for(let i=0;i<v.length;i++)if(v[i]){
   if(!B[i])throw new Error('unsolved '+deg+' '+i);
   const t=v[i];for(let j=i;j<v.length;j++)v[j]=md(v[j]-t*B[i].v[j]);for(let j=0;j<u.length;j++)u[j]=md(u[j]+t*B[i].u[j]);
  } return u;
 }};
};
function calc(a,b,c,h,holomorphic=false){
const Q=add(add(mon(1,1,0,a),mon(1,0,1,b)),mon(0,1,1,c));
const D=add(xp(sum,2),Q,h), VD=pairs.map(p=>V(D,p));
function build(n){
 const src=[...mons(n-2).map(a=>[a,-1]),...pairs.flatMap((_,j)=>mons(n-3).map(a=>[a,j]))];
 const cols=src.map(([a,j])=>mult(a,j===-1?D:VD[j]));
 const rank=mat(cols,n).rank,cx=cols.length;
 for(const a of mons(n))if(mat(cols,n).rank<ids(n).length)if(mat([...cols,a],n).rank>mat(cols,n).rank){cols.push(a);src.push([a,-2]);}
 return{src,rank,cx,mat:mat(cols,n)};
}
const d4=build(4),d6=build(6);if(d4.rank!==14||d6.rank!==28)throw new Error('bad anchor degree ranks '+d4.rank+' '+d6.rank);
const b2=mons(2).filter(a=>!a.has(key(0,0,2)));
const d2=mat([D,...b2],2);
const split6=new Map();for(const a of mons(6))split6.set([...a.keys()][0],d6.mat.solve(a));
function low(n,a){
 if(n===0)return [a.get(0)||0,0,0,0,0,0,0];
 if(n===1){const z=d2.solve(a);return [...z,0];}
 let w=new Map(), out=Array(7).fill(0);
 function accum(ext,src,u){
  for(let i=0;i<src.length;i++)if(u[i]){
   let [a,j]=src[i];a=mult(a,ext);
   if(j===-1)w=add(w,a,u[i]);
   else if(j===-2)out[6]=md(out[6]+u[i]);
   else w=add(w,div(a,pairs[j]),md(u[i]*f(2,2*n-1)));
  }
 }
 if(n===2)accum(mon(0,0,0),d4.src,d4.mat.solve(a));
 else for(const [m,v] of a){
  let [i,j,k]=unm(m),I=Math.min(i,6),J=Math.min(j,6-I),K=6-I-J;if(K>k)throw new Error('not divisible');
  accum(mon(i-I,j-J,k-K,v),d6.src,split6.get(key(I,J,K)));
 }
 const z=low(n-1,w);return z.map((x,i)=>md(x+out[i]));
}
const XY=mon(1,1,0);
const cell=[
 [2,0,[f(3,4),0,0]],
 [1,0,[f(-1,4),f(-1,4),0]],
 [2,0,[-3,-3,0]],
 [3,1,[0,f(15,2),f(15,2)]],
 [2,0,[2,4,2]],
 [3,1,[0,-10,-20,-10]],
 [4,2,[0,0,f(35,4),f(35,2),f(35,4)]]
];
const choose=(n,k)=>{let a=1;for(let i=1;i<=k;i++)a=a*(n+1-i)/i;return a};
const evder=(cs,d)=>{let a=0;for(let k=d;k<cs.length;k++){let f=1;for(let l=0;l<d;l++)f*=k-l;a=md(a+md(cs[k])*md(f*pow(h,k-d)))}return a;};
let rows=[];
for(let l=0;l<=6;l++){
 let forms=new Map();
 for(const [n,k,c] of cell)for(let j=0;j<=l;j++){
  let coef=md(choose(l,j)*evder(c,l-j));for(let m=0;m<j;m++)coef=md(coef*f(-2*n-2*m-1,2));
  const t=n+j,b=mult(mult(XY,xp(Q,k+j)),xp(sum,2*(n-k-1)));
  forms.set(t,add(forms.get(t)||new Map(),b,coef));
 }
 if(holomorphic) forms=new Map([[l,scale(xp(Q,l),Array.from({length:l},(_,j)=>f(-2*j-1,2)).reduce((a,b)=>md(a*b),1))]]);
 const r=Array(7).fill(0);
 for(const [n,a]of forms){const z=low(n,a);for(let j=0;j<7;j++)r[j]=md(r[j]+z[j]);}
 rows.push(r)
}
const det=a=>{a=a.map(r=>r.slice());let d=1;for(let i=0;i<a.length;i++){let j=i;while(j<a.length&&!a[j][i])j++;if(j===a.length)return 0;if(i!==j){[a[i],a[j]]=[a[j],a[i]];d=md(-d)}let p=a[i][i];d=md(d*p);for(let k=i+1;k<a.length;k++){let w=md(a[k][i]*inv(p));for(let l=i;l<a.length;l++)a[k][l]=md(a[k][l]-w*a[i][l]);}}return d};
return {d4:d4.rank,d6:d6.rank,det:det(rows),rows,complement:d4.src.filter(x=>x[1]===-2).map(x=>unm([...x[0].keys()][0]))};
}
for(const x of [[f(16,5),f(36,13),f(196,65),1],[4,2,2,1],[3,3,3,1]])text([x,calc(...x),calc(...x,true)]);
```

### Ordinary smooth affine comparison, eliminating stack prerequisites

A concrete replacement for the canonical-stack step uses the smooth quadric S0={w₄²=w₁²+w₂²+w₃²} in projective three-space mapping finitely to the plane by [X:Y:R]=[w₁²:w₂²:w₃²], with Σ=w₄². Remove the pullback quartic D=0, giving smooth affine S0°. On it take the finite étale double cover V by v²=D(w₁²,w₂²,w₃²), with v the O(2)-coordinate; v never vanishes there. Hence V is smooth affine. The sign group (the four w signs modulo global negation, together with the v sign) has order 16. Its index-two subgroup K where the product of the five signs is positive fixes the coordinate w₁w₂w₃w₄v, whose square is the double sextic product. It gives precisely the nodal double-plane complement as quotient: this follows by the generic sign degree and finiteness plus normality. Along a single wi=0 the candidate reflection cannot fix v and lie in K, so K has no codimension-one fixed locus. Thus the pullback Ω/Ycov trivializes the canonical bundle on V: this is true where the quotient map is étale, and a rational section of a line bundle with no codimension-one zeros or poles extends and stays nowhere zero on the smooth source. The ordinary algebraic de Rham theorem for the smooth affine V represents H² by regular top forms. Rational cohomology of a finite quotient equals invariant rational cohomology (quotient pullback / transfer, with finite stabilizers harmless over Q), and averaging selects K-invariant anti forms. Dividing such a top form by Ω/Ycov leaves a function invariant under all signs, hence regular on P²\D and homogeneous P/D^n. This proves the spanning step entirely through ordinary smooth affine schemes and finite quotients; the same compact-complement Gysin argument then proves dimension seven.
---

## Full definite scalene physical height amplitude: exact dispersion and orders seven/eight

For the actual signed four-terminal height graph, write A(ℓ) for the scalar after dividing by the nonzero orientation factor −π(xbar−ybar)/16 and by ℓ=1/(1+H²). Let F,V and C_H denote the cut functions of the existing height derivation:
\[
 F=\int W(1+hQ)^{-5/2}dt,\qquad
 V=\int W[Q^{-1}(1+hQ)^{-1/2}-6h(1+hQ)^{-5/2}]dt,\quad
 C_H=3F/4+(1+h)V'/2+(1+h)^2(h^2F)'' .
\]
Here W=√(t_x t_y/t_r), and Q is the positive triangle quadratic for unit-circle pins. Write S_k[f]=∫₀∞ f(h)/(h+ℓ)^k dh, S=S₁ and S₀[f]=S[f](ℓ)−S[f](1) when only the difference is convergent. The full exact radial height formula is
\[
 A(\ell)=3S[F]/4+(1-\ell)S_2[V]/2+2(1-\ell)^2S_3[h^2F].
\]

## Once-subtracted dispersion identity

At infinity F=O(h^−2) and h^j F^(j)=O(h^−2) for each fixed j. To check this, off triangle vertices Q is bounded below; near each vertex Q is comparable to the radial distance in the projective triangle. The angular factors of W at the x,y corners are powers ±1/2, locally integrable, and its radial degree is zero; at r the radial degree is one. Hence the radial density is O(r) times an integrable angular factor at the worst corners. Scaling r by h in ∫r(1+hr)^−5/2dr proves the stated bound; differentiated integrands differ by bounded hQ/(1+hQ) multipliers. Also V′=O(h^−3/2), using integrability of WQ^−3/2 and hF estimates; in particular with f=h²F one has f bounded, f′=O(h^−1), f″=O(h^−2). At zero all functions needed are analytic, f(0)=f′(0)=0, and C_H(0)=−π/15.

Integrating by parts S₂[V]=S[V′]+V(0)/ℓ and 2S₃[f]=S[f″]. At ℓ=1 the last two terms of A vanish. In the difference of Cauchy kernels, moving the linear coefficient inside leaves no residue, while moving the quadratic (1−ℓ)² leaves (ℓ−1)∫f″=0. Consequently
\[
 A(\ell)=A(1)+S_0[C_H](\ell)+\frac{1-\ell}{2\ell}V(0).
\]
The subtracted integral converges absolutely since C_H=O(1). The upper-minus-lower discontinuity on ℓ=−h remains −2πi C_H(h); the rational terms have none for h>0.

## Full minimal inhomogeneous order seven

Use a fixed doubled-triangle compact class and the seven rational basis forms from the independent scalene certificate, of denominators D^n, n≤2, and write its seven values Π(h). The real half-triangle integral of each basis form is bounded for h≥0, and so is θ_hΠ, since 1+hQ≥1 and hQ/(1+hQ)≤1. Let θ_hΠ=M(h)Π and C_H=L(h)Π be the rational Gauss–Manin connection and row output. Define Z=S₀[Π]. Integration by parts gives S₀[θ_hΠ]=θ_ℓ Z+B with B=∫₀∞Π(h)/(h+1)^2dh. Let A_mat=M(−ℓ). The system θ_ℓ Z=A_mat Z+g(ℓ) has rational forcing. To justify this without divergent moments, choose a polynomial clearing M(−ℓ). After multiplication, the integrand (M(h)−M(−ℓ))Π(h)[1/(h+ℓ)−1/(h+1)] is polynomial in ℓ, since its numerator at each h vanishes at ℓ=−h. Interpolate its coefficients from finitely many distinct regular positive ℓ_i; each sampled coefficient integral converges absolutely because Π and M(h)Π=θ_hΠ are bounded (even if the matrix alone has apparent poles). This proves rational g. Exactly the same argument converts S₀[C_H] to L(−ℓ)Z plus a rational function. Include the rational pole and base constant of the dispersion formula.

Cyclic elimination with the seven rows L(−ℓ), θ_ℓ L(−ℓ)+L(−ℓ) A_mat, and their successors, gives a scalar seventh-order inhomogeneous rational equation (cyclic determinant independently nonzero, and h→−ℓ preserves the Euler derivative). It cannot have lower inhomogeneous order with rational forcing, since a branch difference satisfies the homogeneous equation and the actual cut has irreducible rank seven.

## Exact homogeneous order eight

The compact cut has finite local monodromy at h=0 by potentially good reduction. Explicitly set h=δ⁴ and Σ=δ²T, use X,Y,T as projective coordinates with R=δ²T−X−Y, and rescale the double-coordinate by δ³. The branch double equation transforms for δ≠0 into
\[
 \mathcal W^2=XY(\delta^2T-X-Y)T\,\big[T^2+Q(X,Y,\delta^2T-X-Y)\big].
\]
At δ=0, the three lines X,Y,−X−Y concur at [0:0:1], giving an ordinary triple point of the branch sextic and a D4 rational double point of the double cover. The fourth line T=0 misses that point. The conic is smooth because Q restricted to Σ=0 is a binary quadratic of discriminant −abc≠0. It intersects each line in two distinct transverse points away from any line crossing: Q restricted to Σ=0 does not vanish where one coordinate vanishes (the other two have opposite nonzero values). Thus all other singularities of the special double cover are ordinary A1 nodes. The family of rational double points has simultaneous resolution after an additional finite base change (standard ADE simultaneous resolution, allowing algebraic spaces if necessary), yielding a smooth proper K3 degeneration. Therefore the original compact local system has finite local monodromy around zero, and so does its rank-seven cut branch space.

In contrast, split the subtracted dispersion at a small positive h₀, subtract C_H(−ℓ) in the segment near zero and integrate the remaining constant numerator. The result is exactly −C_H(−ℓ)log ℓ plus a single-valued meromorphic germ at zero. Its logarithmic coefficient is nonzero. Thus the full definite function is not in the rank-seven cut branch span; the span of its continuations contains the cut span plus at least one independent branch. This proves homogeneous order ≥8. The seventh-order inhomogeneous rational equation implies homogeneous order ≤8 by one more first-order operator annihilating the nonzero rational forcing. Both bounds persist after finite algebraic covers: a power of the small loop still has a nonzero logarithmic translation, while connected SO7 cut monodromy stays irreducible. Multiplying by the original rational ℓ and nonzero fixed pin factor does not change any scalar order. This theorem concerns the normalized physical leading-source amplitude as a function, not arbitrary source terms or fixed-value arithmetic.

## Generic shapes

The degree-4/6 pivots and two cyclic determinants of the scalene certificate are rational functions in (a,b,c,h). Their nonzero values at the pinned scalene example and h=1 give a nonempty Zariski-open set of unit-circle length triples on the physical surface 2(ab+ac+bc)−(a²+b²+c²)=abc. On its positive physical locus with distinct simple branch incidences, repeat the cyclic holomorphic-volume argument (no persistent rational anti (1,1) class), Zarhin degree-7 argument, and André normality to obtain the same SO7 and rank-seven cut. Potential good reduction uses only abc≠0 and the incidence conditions; the same full rank-eight proof follows. Equilateral and right-triangle counterpoints are lower-rank exceptional shapes, not contradictions.

Simultaneous resolution reference: [M. Artin, Algebraic construction of Brieskorn's resolutions](https://doi.org/10.1016/0021-8693(74)90102-1).
