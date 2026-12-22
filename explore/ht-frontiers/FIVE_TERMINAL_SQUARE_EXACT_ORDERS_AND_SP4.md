# Square five-terminal height graph: cut order five, definite order six

The graph has two direct terminals x,y attached to A and three terminal paths A–B_P–P for P=r,t,s. Choose the four unmoved holomorphic positions x=1, y=i, r=−1, t=−i (the two direct terminals are adjacent), with equal real coordinate zero. The moving terminal s has holomorphic position zero and real height H. The coefficient is at one power of each outward path source. Thus this is an actual signed physical graph coefficient of a connected tree, not a general statement about all square link assignments or all amplitudes.

The actual cut has minimum scalar order **five** over the rational height-cut variable, with an absolutely irreducible standard **Sp(4)** rank-four constituent. The normalized full definite function has minimum homogeneous scalar order **six** over the rational physical height variable, and an order-five rational-forced equation. Neither conclusion asserts that the entire mixed cut is a pure compact H³ period or a fixed-height numerical transcendence result. For the graph's common conventions and basic density use the [distinct-pin cut certificate](FIVE_TERMINAL_HEIGHT_CUT_NONVANISHING.md).

## Local logarithm at the square diamond

Scope: this proves a local analytic branch of the actual signed spectral period and infinite local monodromy. It does not assume cancellation of global polar residues or claim a scalar rank.

Use square coordinates u=X−R,v=Y−T,m=X+R and nonnegative a=|u|,b=|v|. The symmetric W-pushforward is one-fourth \(J(a,b)\,du\,dv\), where
\[
 J(a,b)=\int_0^1 f_a(m) f_b(1-m)\,dm,\qquad
 f_a(m)=1_{m>a}\frac{m}{\sqrt{m^2-a^2}}.
\]
For a=0 interpret this as 1 for m∈(0,1). Define δ_a=f_a−1. The one-variable integrals are \(J(a,0)=\sqrt{1-a^2}\), similarly for b. Thus the mixed defect is \(\int_0^1\delta_a(m)\delta_b(1-m)dm\).

## Uniform endpoint expansion, including axes

Fix a small constant d∈(0,1/3), and take 0≤a,b<d/2. Near m=0 write
\[
 \delta_b(1-m)=b^2/2+O(b^4)+[b^2+O(b^4)]m+O(b^2m^2)
\]
uniformly up to d (Taylor derivative bounds follow from the explicit inverse square root and 1−m≥1−d). Direct primitives give
\[
 \int_0^d\delta_a\,dm=\sqrt{d^2-a^2}-d=O(a^2),
\]
\[
 \int_0^d m\delta_a\,dm
 =\tfrac12\!\left[d\sqrt{d^2-a^2}+a^2\log((d+\sqrt{d^2-a^2})/a)-d^2\right]
 =\tfrac12a^2\log(1/a)+O(a^2).
\]
Also \(\int_0^d m^2|\delta_a|dm=O(a^2)\): below a use δ_a=−1, just above a use the integrable square-root bound after m/a rescaling, and for m≥2a use δ_a=O(a²/m²). Thus the left endpoint contributes \(\frac12a^2b^2\log(1/a)+O(a^2b^2)+O(a^2b^4|\log a|)\). The right endpoint is symmetric; the central interval contributes O(a²b²). Interpret a²log a=0 at a=0. With r²=a²+b² the two logarithmic-error terms are O(r⁶|log r|) uniformly in angle even arbitrarily near either axis, by monotonicity of z²|log z| for sufficiently small z. Consequently the radial angular mean has expansion
\[
 \overline J(r)=1-\tfrac12r^2-\tfrac1{16}r^4\log(r^2)+O(r^4).
\]
Indeed the homogeneous log radial contribution comes from a²b² log(1/r), angular average a²b²=r⁴/8; the angular logs are bounded after multiplication by \(\cos^2\phi\sin^2\phi\). The remainder is uniformly bounded after division by r⁴. With T=r² and the measure du dv/4, the density is w₀[1−T/2−T² log T/16+O(T²)]dT, where w₀=π/4.



## Transfer to the actual CY3 height-cut combination

Near h=−1 let ε=1+h, so Q=1−T and \(D=\epsilon+(1-\epsilon)T\). Outside a fixed sufficiently small disk in (u,v), Q≤1−d² and all terms are analytic in ε. Inside that disk the spectral functions use \(g=\int W Q^{-1/2}D^{-5/2}\), \(g_q=\int W Q^{1/2}D^{-5/2}\). Their local radial densities differ by factor 1−T and hence have the same T² log T coefficient, −w₀/16. For complex ν near the nonnegative integers, the singular part of the elementary cutoff integral is
\[
 \int_0^{d^2} T^\nu [\epsilon+(1-\epsilon)T]^{-5/2}\,dT
 \;\equiv\; \epsilon^{\nu-3/2}(1-\epsilon)^{-\nu-1} B(\nu+1,3/2-\nu)
\]
modulo analytic terms in ε. This follows by rescaling T, subtracting the convergent large-argument binomial tail, and analytic continuation in ν. Differentiating ν at 2 gives the log transfer: B(3,−1/2)=−16/3, so both g and g_q have ε^½ log ε coefficient w₀/3. The bounded O(T²) remainder contributes analytic constant plus O(|ε|^½); its ε derivatives of orders 1,2 are O(|ε|^(1/2−j)), uniformly on any closed sector |arg ε|≤π−δ. These bounds follow by splitting at T=|ε| and differentiating the denominator; they cannot alter the respective leading log coefficients. Higher-order expansions of (1−ε) factors similarly do not change the ε^½ log coefficient.

The actual normalized spectral combination, after multiplying by a consistent analytic branch of h^½ near −1, is
\[
 h^{1/2} C=\tfrac34g+\tfrac\epsilon2 h^{1/2}\partial_\epsilon[3h^{1/2}(h g_q-g)]
             +\epsilon^2 h^{1/2}\partial_\epsilon^2[-h^{5/2} g_q].
\]
The log transfer multiplies the common coefficient w₀/3 by 2: the g term contributes 3/4, the first derivative of the leading h=−1 prefactors contributes 3/2, and the second derivative contributes −1/4 (using ∂ε ε^½ log ε→ε^−½ log ε/2 and ∂ε²→−ε^−3/2 log ε/4). Hence the exact leading logarithmic coefficient in h^½ C is \(2w_0/3=\pi/6\):
\[
 h^{1/2}C= \text{analytic germ} + (\pi/6)\,\epsilon^{1/2}\log\epsilon+O(|\epsilon|^{1/2})
\]
on the chosen sector, with the ε^−3/2 and ε^−1/2 nonanalytic powers canceling as in the general coarea calculation. In particular this is a genuine nontrivial logarithmic branch of the signed actual cut. Algebraic (relative) period functions have regular-singular expansions; finite local monodromy would give Puiseux expansions after a finite cover and cannot give this term. This conclusion does not identify the whole cut with a pure compact H³ period and does not require asserting a finite or infinite rank of any individual polar quotient.

## Derivation from exact square moments

This section constructs the auxiliary order-six operator. The next sections compute the physical scalar order.

After square symmetrization, let R=1−Q. The normalized probability distribution has \(R=m^2 U+(1-m)^2V\), where m~Beta(2,2) and U,V are independent arcsine Beta(1/2,1/2), independent of m. This follows by square Gaussian/Dirichlet grouping into the two antipodal pair masses and by averaging the face numerator. Therefore, with \(r_n=E[R^n]\),
\[
\sum_{n\ge0}\frac{(2n+3)!}{6\,4^n n!}\,r_n z^n
=\left[{}_2F_0(1/2,3/2;;z)\right]^2
\]
as a formal series, by the ordinary binomial and beta integral with duplication. Put θ=z∂z. The formal Gauss factor satisfies θ−z(θ+1/2)(θ+3/2); its symmetric square annihilates the right side with operator
\[
 2\theta-z(3\theta^2+7\theta+3)+z^2(\theta+1)(\theta+2)(\theta+3).
\]
After coefficient scaling this yields \((2n+3)(n+1)(2n+1)r_n-(3n^2+n-1)(2n+1)r_{n-1}+2(n-1)^2(n+1)r_{n-2}=0\), n≥1, with the negative n index term zero.

## Actual moments with the Q^-1/2 factor

Set m_n=E[Q^(n−1/2)]. Define \(P_2(w)=(2w+7)(w+3)(2w+5)\), \(P_1(w)=-(3w^2+13w+13)(2w+5)\), and \(P_0(w)=2(w+1)^2(w+3)\). The r recurrence says \(E[\mathscr L\phi(Q)]=0\) for polynomials, with \(T=(q-1)\partial_q,\ \mathscr L=(1-q)^2P_2(T)+(1-q)P_1(T)+P_0(T)\). It extends to smooth tests by C³ polynomial approximation (approximate the third derivative uniformly and integrate three times). Take φ=q^s, s=n−1/2, using a smooth local cutoff at q=ε. The coefficient of third derivative in \(\mathscr L\) vanishes linearly at q=0; the other derivative coefficients are bounded. Since \(\mu(Q<\epsilon)=O(\epsilon^{5/2})\), cutoff derivative errors are \(O(\epsilon^n)\), and the surviving integral converges for n≥1. Expanding the five coefficients exactly gives \(\sum_{j=-2}^2 p_j(s)m_{n+j}=0\), in particular valid for n≥2, where
\[
\begin{array}{ll}
p_2=(s+3)(2s+5)(2s+7),&p_1=-(2s+5)(7s^2+28s+29),\\
p_0=18s^3+73s^2+100s+46,&p_{-1}=-s(10s^2+17s+8),\\
p_{-2}=s(s-1)(2s+1).&
\end{array}
\]

## Sixth-order state plus a primitive

Define \(g(h)=E[Q^{-1/2}(1+hQ)^{-5/2}]\), \(v(h)=E[Q^{1/2}(1+hQ)^{-5/2}]\), and θ=h∂h. The coefficients of v are \((-1)^n(5/2)_n m_{n+1}/n!\). Substitute the recurrence, with s shifted by one compared with g. After clearing rising/falling factorials and canceling the common linear factor in the coefficient index, the following homogeneous operator \(L_6=\sum h^j P_j(\theta)\) annihilates v exactly:
\[
\begin{array}{ll}
P_0=4w(w-3)(w-2)(w-1)(w+1)(w+2),\\
P_1=w(w-2)(w-1)(w+2)(28w^2+84w+67)/2,\\
P_2=w(w-1)(2w+5)(36w^3+200w^2+373w+233)/4,\\
P_3=w(2w+3)(2w+5)(2w+7)(10w^2+47w+56)/8,\\
P_4=(w+3)(2w+3)(2w+5)^2(2w+7)(2w+9)/16 .
\end{array}
\]
The first four Taylor equations vanish identically by the displayed factors, so there is no initial-data error or polynomial forcing. One may verify the shift directly at coefficient N≥4 by using s=N−3/2 in the moment relation, multiplying the j-th coefficient by \((-1)^j (N+5/2-j)_j\,N^{\underline4}/N^{\underline j}\), dividing all by (2N+3)/2, and replacing N by w+j. Also \(hv'+(5/2)v=-g'\) identically by differentiating under the integral. The actual spectral cut, up to the positive Dirichlet mass and the finite rank-one square-root twist, is
\[
 h^{1/2}C=h[-6(h+1)v+(6h^2-6)g'+4h(h+1)^2g''-3g]/4 .
\]
Thus a rational system of dimension at most 7 suffices: use v through its fifth derivative and the one primitive g. Any exact scalar minimum requires further module and moment analysis; in fact L₆ is reducible. Its unnormalized formal adjoint (\(\theta^*=-\theta-1\)) has two exact solutions \(h^{-4}(h^2+8h/5+8/15)\) and \(h^{-4}(1+h)^{7/2}\). Direct substitution in \(\sum h^j P_j(-\theta-j-1)\) verifies both, giving an order-two adjoint right factor and hence an order-four right factor of L₆. This does not on its own assert that the actual v belongs to that homogeneous right factor, nor split the physical mixed extension.

## Quartic factor and exhaustive rational-factor exclusion

The rank-four constituent is certified over characteristic zero by exhaustive regular-singular factor bounds and two exact modular replays.

## Rational quartic factor

Use the exact order-six auxiliary v(h)=E[Q^(1/2)(1+hQ)^(-5/2)] operator from the companion note. Formal adjoint is with respect to dh; on θ=h∂h use θ*=−θ−1. Its two exact adjoint solutions are h^−4(h²+8h/5+8/15) and h^−4(1+h)^(7/2), verified by direct substitution. Let B₂ be their monic θ-annihilator (via dual Wronskian). Right-division of L₆* by B₂ is exact; adjointing gives L₆=B₂*Q₄. With d=45h²+60h+8, the θ-coefficients of d·Q₄ from order zero through four are:
\[
\begin{split}
&225h^2(h+1)(105h^3+210h^2+56h-48)/8,\\
&(h+1)(5175h^5+12825h^4+8460h^3+202h^2-520h-64),\\
&(h+1)(6570h^5+20670h^4+21019h^3+6380h^2-456h-64)/2,\\
&4(h+1)^2(225h^4+690h^3+618h^2+148h+16),\\
&2(h+1)^3(h+2)d.
\end{split}
\]
For a standalone check before multiplying by d, \(B_2=\theta^2+a\theta+b\) with \(a=(225h^3+870h^2+792h+112)/(2(h+1)d)\), \(b=(45h^3+270h^2+496h+96)/((h+1)d)\); verify product in skew ring with θh=h(θ+1). The L₆ quotient of the rank-four solution module has local monodromy at h=−1 dual to the two displayed solutions: simple eigenvalues 1,−1 (the negative eigenspace is semisimple). Adding the primitive g introduces another 1, not another −1.

## Exhaustive factor test over C(h)

The ordinary monic Q₄ exponents are 0:{−2,−1,0,1}; −1:{−3/2,0,1/2,1}; −2:{−1,0,1,2}; each of the two d-roots:{0,1,2,4}; and infinity:{3/2,5/2,5/2,7/2}. These are exact indicial calculations from displayed polynomials, including d-root ordinary residue −1. For the monic adjoint use 3−r at finite points and −3−r at infinity.

If order-one or order-two factor exists, its exterior horizontal generator has scalar local monodromy. In regular singular jet gauge \( (h-t)^i\partial_h^i\), each local residue eigenvalue is an indicial root, and for exterior r=1,2 it is a sum of r roots with distinct indices. For any residue class mod integers, use the minimum such sum σ_t. In an ordinary exterior derivative coordinate of total order d_i, finite valuation is at least σ_t−d_i and infinity valuation at least σ_∞+d_i. An eigensection for scalar monodromy has no logarithms regardless of resonant logs in other solutions; applying its inverse character via \(\prod (h-t)^{d_i-\sigma_t}\) leaves a single-valued polynomial of degree at most \(4d_i-\sum_\text{all}\sigma\). This is exhaustive for complex factor coefficients: ordinary points analytic, local types cover every fractional character, and total exponent sum integral is necessary. At degree r there is only one allowed congruence tuple for L and one for adjoint, since the d-roots and 0,−2 are integral; only −1 and infinity can contribute half shifts. Use all Taylor equations beyond each degree bound up to order 42 at regular h=1.

The two d-roots belong to \(\mathbb Q(\sqrt{15})\). At split primes 1000003, 1000037 with sqrt representatives 420807,302186, all denominators used and basepoint linear solves are integral away from the prime. A nonzero char-zero kernel vector can be taken over the local number field because coefficients are algebraic, scaled to an integral primitive vector, and reduced to nonzero mod p; thus any full modular rank excludes complex kernels. For the exterior-square case coefficient rank is 5 of 6 at both primes, so in characteristic zero there can be at most one candidate line. A decomposable char-zero line would reduce (after primitive scaling) to a nonzero decomposable modular line: Plücker relations are polynomial. Below the two modular candidates have nonzero Pfaffian, so cannot arise from an order-two factor. Rank-one primal and adjoint tests are full; adjoint also excludes an order-three factor. Exact Q₄ irreducible over C(h).

Replay results, p=1000003 and p=1000037 respectively: primal rank-one 4/4, adjoint rank-one 4/4; primal exterior-square Pfaffian 406925,104113; adjoint exterior-square Pfaffian 862859,723136 (each rank5/6). Jets at h=1 use a Taylor coefficient basis; this is an invertible diagonal gauge versus initial derivatives and preserves decomposability.

## Rank inference for actual cut

The 7-state exact upper system consists of L₆(v)=0 and g′=−hv′−(5/2)v, with explicit order-zero rational output h^(1/2)C from the companion note. This module has Q₄ as its irreducible rank-four constituent; quotient is built from the two B₂* eigenlines and the additional trivial primitive line. At h=−1 the quotient has **only one** eigenline with eigenvalue −1, even if its two +1 factors form an extension. The already verified actual epsilon^(1/2) log epsilon coefficient is nonzero (epsilon=1+h). Therefore a scalar subquotient excluding Q₄ is impossible: it would have a semisimple generalized −1 eigenspace of dimension at most one. This works without requiring the entire quotient extension split. Thus actual period contains the irreducible Q₄ constituent, order≥4.

A fifth constituent is forced by infinity. At a direct pin vertex, ordinary Dirichlet pushforward density of q has leading c_i q^(3/2), \(c_i=\Gamma(4)\prod_{j\ne i}L_{ij}^{-\alpha_j}/[\Gamma(\alpha_i)\Gamma(4-\alpha_i)]=2/\pi\); paths have higher q order. Thus density c q^(3/2)+O(q^(5/2)), c=4/π. Scaling q=y/h in the convergent beta integrals gives \(g\sim(4c/3)h^{-2}, g'\sim-(8c/3)h^{-3}, g''\sim 8c h^{-4}\), while \(v=O(h^{-5/2})\) (E q^-2 finite). In the exact physical output row h[(6h²−6)g′+4h(h+1)²g″−6(h+1)v−3g]/4, the limit is 4c before restoring total Dirichlet mass π²/24, i.e. 2π/3 after restoration. A regular-singular germ whose monodromy contains only eigenvalue −1 cannot have a finite nonzero limit, since all its powers are half-integers and logarithms cannot turn them into a constant. All infinity exponents of Q₄ are odd halves. Hence the actual scalar module needs at least one additional eigenvalue-one rank-one constituent: proven bounds five through seven. The upper bound is tightened to match this lower bound in the primitive section below.

Standalone replay below; provide text(x)=console.log(JSON.stringify(x)) in ordinary Node. To replay at the second prime replace 1000003→1000037 and 420807→302186. 

```javascript

const prime=1000003, P=prime;
const mod=x=>((x%P)+P)%P, mul=(x,y)=>mod(x*y);
const pow=(x,n)=>{let r=1;while(n){if(n&1)r=mul(r,x);x=mul(x,x);n>>=1;}return r;};
const inv=x=>pow(mod(x),P-2);
const frac=(x,y)=>mul(mod(x),inv(y));
const N=62;
const seq=(fn,n=N)=>Array.from({length:n},(_,i)=>fn(i));
const add=(a,b)=>seq(i=>mod((a[i]??0)+(b[i]??0)));
const scale=(a,k)=>seq(i=>mul(a[i]??0,k));
const prod=(a,b)=>{let out=seq(()=>0);for(let i=0;i<Math.min(a.length,N);i++)if(a[i])for(let j=0;j<Math.min(b.length,N-i);j++)if(b[j])out[i+j]=mod(out[i+j]+a[i]*b[j]);return out;};
const der=(a,k=1)=>{for(let j=0;j<k;j++)a=seq(i=>mul(i+1,a[i+1]??0));return a;};
const exp=(c,r)=>{const z=seq(()=>0);z[0]=1;for(let i=1;i<N;i++)z[i]=mul(z[i-1],mul(mod(r-i+1),frac(1,i*c)));return z;};
const polyAtOne=(pv)=>pv.reduce((t,c,j)=>add(t,scale(exp(1,j),c)),seq(()=>0));
const pinv=(a)=>{const z=seq(()=>0),v=inv(a[0]);z[0]=v;for(let i=1;i<N;i++){let t=0;for(let j=1;j<=i;j++)t=mod(t+a[j]*z[i-j]);z[i]=mul(mod(-t),v);}return z;};

const d=4, denp=[8,60,45];
const ptheta=[
 scale(prod(prod([0,0,1],[1,1]),[-48,56,210,105]),frac(225,8)),
 prod([1,1],[-64,-520,202,8460,12825,5175]),
 scale(prod([1,1],[-64,-456,6380,21019,20670,6570]),frac(1,2)),
 scale(prod(prod([1,1],[1,1]),[16,148,618,690,225]),4),
 scale(prod(prod(prod(prod([1,1],[1,1]),[1,1]),[2,1]),denp),2)
];
const pp=ptheta;
const stir=seq(()=>seq(()=>0,d+1),d+1);stir[0][0]=1;for(let n=1;n<=d;n++)for(let k=1;k<=n;k++)stir[n][k]=stir[n-1][k-1]+k*stir[n-1][k];
const p=pp.map(polyAtOne), den=pinv(prod(p[d],exp(1,d)));
const ord=seq(k=>prod(prod(seq(j=>j<k?null:scale(p[j],stir[j][k]),d+1).filter(Boolean).reduce(add,seq(()=>0)),exp(1,k)),den),d+1);
const bin=(n,k)=>{let z=1;for(let i=1;i<=k;i++)z=z*(n-i+1)/i;return z;};
const adj=seq(k=>seq(j=>j<k?null:scale(der(ord[j],j-k),mod((-1)**(j+d)*bin(j,k))),d+1).filter(Boolean).reduce(add,seq(()=>0)),d+1);

const h0=[-4,-2,0,2], h1=[-3,0,1,2], h2=[-2,0,2,4], ha=[0,2,4,8], hi=[3,5,5,7];
const Lrange=[h0,h1,h2,ha,ha,hi];
const Arange=Lrange.map((r,i)=>r.map(x=>i<5?6-x:-6-x));
const pts=[0,-1,-2,frac(-60+12*420807,90),frac(-60-12*420807,90)];
const cs=(n,k,start=0)=>k===0?[[]]:Array.from({length:n-start},(_,i)=>i+start).flatMap(i=>cs(n,k-1,i+1).map(J=>[i,...J]));
const solve=L=>seq(iv=>{const y=seq(i=>+(i===iv));for(let n=0;n<N-d;n++){let sum=0;for(let k=0;k<d;k++)for(let l=0;l<=n;l++){let f=1;for(let a=1;a<=k;a++)f=mul(f,n-l+a);sum=mod(sum+mul(mul(L[k][l],f),y[n-l+k]));};let f=1;for(let a=1;a<=d;a++)f=mul(f,n+a);y[n+d]=mul(mod(-sum),inv(f));}return seq(k=>der(y,k),d);},d);
const detP=M=>M.length===1?M[0][0]:M[0].map((a,j)=>scale(prod(a,detP(M.slice(1).map(r=>r.filter((_,k)=>k!==j)))),j%2?P-1:1)).reduce(add,seq(()=>0));
const byres=(a,k)=>{const c=new Map();for(const J of cs(d,k)){const s=J.reduce((z,i)=>z+a[i],0),r=((s%2)+2)%2;c.set(r, Math.min(s,c.get(r)??Infinity));}return [...c.values()];};
const cart=arr=>arr.reduce((p,ys)=>p.flatMap(xs=>ys.map(y=>[...xs,y])),[[]]);
const rank=(rows,width)=>{let R=[];for(let x of rows){x=x.slice();for(let j=0;j<width;j++){if(!x[j])continue;if(R[j]){const f=x[j];for(let l=j;l<width;l++)x[l]=mod(x[l]-f*R[j][l]);} else {const u=inv(x[j]); for(let l=j;l<width;l++)x[l]=mul(x[l],u);R[j]=x; break;}}}const rank=R.filter(Boolean).length;if(width===6 && rank===5){const K=Array(width).fill(0),f=Array.from({length:width},(_,j)=>j).find(j=>!R[j]);K[f]=1;for(let j=width-1;j>=0;j--)if(R[j]){let t=0;for(let k=j+1;k<width;k++)t=mod(t+R[j][k]*K[k]);K[j]=mod(-t);}text({K,pf:mod(K[0]*K[5]-K[1]*K[4]+K[2]*K[3])});}return rank;};
const test=(L,H,k)=>{
 const sol=solve(L), mix=cs(d,k);
 const U=mix.map(I=>mix.map(J=>detP(I.map(i=>J.map(j=>sol[j][i])))));
 let cnt=0,bad=[],min=99;
 for(const c of cart(H.map(a=>byres(a,k)))){
  const sum=c.reduce((x,y)=>x+y,0);if(sum%2)continue;cnt++;
  let rows=[];
  for(let i=0;i<mix.length;i++){
   const di=mix[i].reduce((x,y)=>x+y,0), deg=4*di-sum/2;
   let gauge=exp(1,0);
   for(let t=0;t<5;t++)gauge=prod(gauge,exp(mod(1-pts[t]),frac(2*di-c[t],2)));
   const Y=U[i].map(u=>prod(gauge,u));
   for(let n=Math.max(0,deg+1);n<43;n++)rows.push(Y.map(y=>y[n]));
  }
  const r=rank(rows,mix.length);min=Math.min(min,r);if(r!==mix.length)bad.push([c,r]);
 }
 return {cnt,min,bad};
};
for(let j=0;j<2;j++)for(let k=1;k<=2;k++)text([j,k,test(j?adj:ord,j?Arange:Lrange,k)]);

```

## Connected monodromy of the rank-four constituent

Use the independently certified simple rational quartic Q₄ from the companion rank lower note. The actual scalar module contains this irreducible constituent by its nontrivial ε^(1/2) log ε and the fact that the other three state factors have simple generalized eigenvalue −1 at h=−1. This establishes the monodromy of a contributor to the actual spectral density, not purity of the full mixed period.

## Exact horizontal alternating invariant

For ordinary monic Q₄=∂⁴+a₃∂³+a₂∂²+a₁∂+a₀, use jet order (y,y′,y″,y‴). A rational horizontal exterior-square solution, with slots (01,02,03,12,13,23), is
\[
\begin{split}
 W_{01}&=(3h^2+6h+7)/[3h^3(h+1)^2(h+2)^2],\\
 W_{02}&=-(15h^4+63h^3+127h^2+129h+42)/[3h^4(h+1)^3(h+2)^3],\\
 W_{03}&=(315h^6+2034h^5+6278h^4+11288h^3+11563h^2+6070h+1344)/[12h^5(h+1)^4(h+2)^4],\\
 W_{12}&=(45h^4+180h^3+450h^2+580h+277)/[12h^4(h+1)^4(h+2)^3],\\
 W_{13}&=-(315h^6+1935h^5+6570h^4+13810h^3+16447h^2+9851h+2216)/[12h^5(h+1)^5(h+2)^4],\\
 W_{23}&=(1575h^6+9450h^5+36225h^4+87500h^3+120137h^2+85210h+24163)/[48h^5(h+1)^6(h+2)^4].
\end{split}
\]
Check by rational substitution: W01′=W02, W02′=W12+W03, W03′=W13−a1 W01−a2 W02−a3 W03, W12′=W13, W13′=W23+a0 W01−a2 W12−a3 W13, W23′=a0 W02+a1 W12−a3 W23. These identities were also derived by setting u=W01, z=W03, r=W13, s=W23. Then r=(u‴+a1u+a2u′+a3z)/2, z′=(u‴−a1u−a2u′−a3z)/2, s=r′−a0u+a2(u″−z)+a3r; the last companion equation determines the displayed z and exactly verifies its stated z′. Pfaffian is (45h²+60h+8)/[12h^8(h+1)^6(h+2)^4]≠0. Thus the group preserves a nondegenerate alternating pairing (equivalently invert the alternating bivector).

## Connected irreducibility and full group

The only peripheral matrix with distinct eigenvalues is at h=−1. Exponents there are {−3/2,0,1/2,1}. In local ordinary Frobenius recurrence for the denominator-cleared quartic, the obstruction from 0 to 1 is exactly zero, so the +1 summand is semisimple. For the −3/2 exponent, at n=1 the forcing and coefficient are each 21/2, so first coefficient is −1; at n=2 resonance forcing is 54−115/2=−7/2≠0. Thus −1 has a single size-two Jordan block while +1 has two eigenlines. At 0,−2 and both apparent singularities all eigenvalues are +1, and at infinity all are −1.

The connected Zariski closure is reductive because the full representation is irreducible (normal characteristic unipotent radical would fix a nonzero subspace). If connected restriction were reducible, Clifford isotypic alternatives in dimension four are:
- scalar identity component (finite projective image), or a transitive monomial arrangement of four lines: either impossible by the nonsemisimple local matrix;
- two nonisomorphic irreducible two-spaces permuted: swapping them requires identical Jordan spectra under eigenvalue sign reversal (off-diagonal block matrix). No local generator can swap: at the only mixed spectrum h=−1 the Jordan types disagree, and elsewhere a single nonzero eigenvalue precludes swapping. Therefore no transitive permutation;
- one irreducible two-dimensional type with multiplicity two: the connected derived group on that type is SL2 and its automorphisms are inner. Every normalizing full-group element is a tensor of its factor action and an operator on the multiplicity space. A tensor of two 2×2 matrices cannot have a size-two Jordan block in one sign-eigenvalue sector and semisimple in the other: if exactly one tensor factor is nonsemisimple, two eigenvalue sectors have matching Jordan blocks; if both are nonsemisimple only one eigenvalue is present; if neither, the tensor is diagonalizable. Contradiction again.

Thus connected closure is irreducible in Sp4. Connected reductive irreducible subgroup has trivial connected center by Schur. Classification in ranks ≤2 leaves Sp4 itself or A1 acting by Sym³: A2 has no 4D irrep, G2 is too large, A1×A1 tensor of defining representations has a symmetric (not alternating) pairing. Projective Sym³(PGL2) is self-normalizing (automorphisms of PGL2 are inner, projective centralizer trivial by Schur). But an element in a projective symmetric cube is either diagonalizable or has all eigenvalues equal; it cannot equal the verified h=−1 matrix. Therefore connected closure is full standard Sp4. Absolute irreducibility follows on every finite algebraic cover. The irreducible spectral constituent cannot arise from elliptic tensor local systems (whose connected simple factors can only be A1). This is a monodromy/differential obstruction, not fixed-value arithmetic, and not a claim that the full mixed spectral period is pure.

## Exact order five by a rational primitive

This is for the actual signed spectral density with square unmoved pins, after multiplication by the rank-one factor h^(1/2) as in the moment notes. It distinguishes the full order-five scalar period from its irreducible rank-four Sp4 constituent; it makes no claim that the whole period is pure compact CY3, nor a fixed-value arithmetic claim.

Use the prior normalized moments (unit mass; the fixed actual mass does not affect order):
\(g=E[Q^{-1/2}(1+hQ)^{-5/2}]\), \(v=E[Q^{1/2}(1+hQ)^{-5/2}]\), θ=h∂h. The verified auxiliary order-six operator factors \(L_6=B_2^*Q_4\), where star denotes formal adjoint for dh. Its two adjoint solutions used to define \(B_2\) are
\(f_1=h^{-4}(h^2+8h/5+8/15)\), \(f_2=h^{-4}(h+1)^{7/2}\).
Define \(W_\theta=f_1\theta f_2-f_2\theta f_1\). A basis of solutions for \(B_2^*\) is \(u_i=f_i/[h W_\theta]\) (ordinary adjoint is h inverse times Euler adjoint for dh/h times h). In particular
\[
 u_2=\frac{30h^2(h+1)}{D},\qquad D=45h^2+60h+8.
\]
At h=−1, ε=1+h, u1 behaves as nonzero multiple of ε^(−5/2), while u2 has a simple zero. The actual v from the square diamond density has singular expansion \(a\epsilon^{-3/2}+b\epsilon^{-1/2}+O(1)+O(\epsilon^{1/2}\log\epsilon)\) and NO \(\epsilon^{-3/2}\log\epsilon\) term, by the frozen radial endpoint proof. In Q4's action, the lowest local exponent shift is −1 (leading derivative order four with coefficient vanishing to order three, and Fuchsian lower coefficients), and −3/2 is an indicial root. Thus \(Q_4v\) has no \(\epsilon^{-5/2}\) term: leading power coefficient cancels, analytic terms cannot have half-integral exponent, and differentiated remainder has strictly higher powers. It follows that \(Q_4v=b_0u_2\), for a constant \(b_0\). Thus \(L_5 v=0\) where
\[
L_5=(\theta-r)Q_4,\qquad r=\theta u_2/u_2.
\]

## Exact rational primitive and integration constant

Use dagger for formal adjoint with respect to dh/h, so \(\theta^\dagger=-\theta\). Direct polynomial/rational differentiation with the displayed Q4 coefficients in the prior note gives
\[
 (D Q_4)^\dagger\!\left[\frac{16/3+8h}{h(h+1)D^2}\right]=h.
\]
This identity can be checked without division or integration: write DQ4=\(\sum p_k(h)\theta^k\), apply \(\sum(-\theta)^k[p_k(h)(16/3+8h)/(h(h+1)D^2)]\), and clear denominators. Hence \(Q_4^\dagger G=h\) with \(G=(16/3+8h)/(h(h+1)D)\). Set \(F=4/[45h^2(h+1)]\). Because \(u_2F=8/(3D)\) and \(\partial_h(u_2F)=-u_2G/h=-80(3h+2)/D^2\), one has \((-\theta-r)F=G\), and thus \(L_5^\dagger F=h\).

For explicit rational primitive write \(L_5=\sum_{k=0}^5 \ell_k(h)\theta^k\) in left coefficient convention. Define
\[
\boxed{P(v)=-\sum_{k=1}^5\sum_{j=0}^{k-1}(-1)^j
 [\theta^j(F\ell_k)]\,[\theta^{k-1-j}v] .}
\]
The telescoping Green identity
\[
 F L_5v-vL_5^\dagger F=\theta\!\left[\sum_{k=1}^5\sum_{j=0}^{k-1}
 (-1)^j\theta^j(F\ell_k)\theta^{k-1-j}v\right]
\]
gives \(\theta P(v)=h v\), i.e. \(P'=v\). This is an exact rational differential expression and not an indefinite integral with unfixed normalization.

Since \(g'= -h v'-(5/2)v\), \(g=-hv-(3/2)P(v)+\text{constant}\). The constant is zero: as h→+∞ each fixed Euler derivative \(\theta^j v=O(h^{-5/2})\), since its integrand differs in absolute value from v by a bounded factor built from hQ/(1+hQ), and \(E Q^{-2}<\infty\). Every coefficient \(\ell_k=O(h^4)\) and \(F=O(h^{-3})\); their fixed Euler derivatives obey the same bounds (rational functions), so \(P(v)=O(h^{-3/2})\). Also \(hv=O(h^{-3/2})\), and \(g=O(h^{-2})\) by the direct-corner beta estimate. Taking h→∞ fixes the constant exactly.

Thus substitute \(g=-hv-3P(v)/2,\ g'=-hv'-5v/2,\ g''=-hv''-7v'/2\) in the previous exact actual output
\[
 h^{1/2}C=h[(6h^2-6)g'+4h(h+1)^2g''-6(h+1)v-3g]/4
\]
(up to the fixed positive Dirichlet mass). It is a rational row of the five-dimensional companion system L5, giving order at most five. The independently certified nonsemisimple half-integral log forces the irreducible quartic constituent, and the nonzero constant limit at infinity forces an additional constituent beyond its half-integral spectrum. Thus precise scalar order five over C(h); no pure compact identification of the whole function.



## The full definite amplitude: exact order six

This statement is for the normalized scalar physical graph A(ℓ) over C(ℓ), using the independently proved exact cut order five. The actual physical coefficient is a fixed nonzero orientation factor times ℓA, a rational gauge. It does not assert a fixed-height arithmetic value.

## Endpoint bounds for the whole five-component companion

Let C(h) be the actual (unmultiplied by √h) spectral density. Its first five Euler jets \(\Pi=(C,\theta_h C,\ldots,\theta_h^4 C)^T\), as well as their Euler derivatives, are O(h^1/2) near zero and O(h^−1/2) near infinity. At zero use the exact cut formula C=√h times analytic expectation with integrable W Q^−1/2. At infinity use \(C=3F_1/4+(1+h)F_2'/2+(1+h)^2F_3''\). For every fixed Euler derivative, F₁=O(h^−5/2) by the corner integral \(W Q^{-1/2}d^{-5/2}\) with d=1+hQ; F₂=O(h^−1) since \(|hQ-1|d^{-5/2}\le d^{-3/2}\) and \(W Q^{-2}\) is integrable. For F₃ use
\[
F_3=-\int W Q^{-2}\left(\frac{hQ}{1+hQ}\right)^{5/2}.
\]
Every positive Euler derivative introduces at least one factor bounded by constant/d: for y=hQ, \(\theta_y(y/(1+y))^{5/2}=\frac{5}{2}(y/(1+y))^{5/2}/(1+y)\), and iterate. Hence \(\theta_h^j F_3=O(h^{-1/2})\) for j≥1 by splitting the corner integral of \(WQ^{-2}/(1+hQ)\), whose radial measure worst degree is −1/2. The prefactors (1+h)/h and (1+h)²/h² are bounded with all fixed Euler derivatives at infinity. This proves the uniform bounds needed for all jets, with no hidden divergent raw moment.

## Rational Stieltjes companion conversion (no endpoint subtractions needed for this vector)

Write \(\theta_h\Pi=M(h)\Pi\) using the rational scalar order-five companion. The first four rows are the usual constant shifts. Define \(Z(\ell)=\int_0^\infty\Pi(h)/(h+\ell)\,dh\), absolutely convergent by these endpoint bounds; differentiation under the integral is valid away from the spectral cut. Integrating by parts gives \(\theta_\ell Z=S[\theta_h\Pi]\): the endpoint term \([h\Pi/(h+\ell)]_0^\infty\) is zero at both ends, for every jet component. Therefore
\[
 \theta_\ell Z=M(-\ell)Z+g(\ell),\qquad
 g(\ell)=\int_0^\infty
       \frac{[M(h)-M(-\ell)]\Pi(h)}{h+\ell}\,dh .
\]
To certify rationality even at positive apparent singularities of the matrix, choose a polynomial P(ℓ) clearing M(−ℓ). At each h outside finitely many poles,
\(P(\ell)[M(h)-M(-\ell)]/(h+\ell)\) is polynomial in ℓ of uniformly bounded degree: its numerator polynomial vanishes at ℓ=−h. Its coefficients times \(\Pi(h)\) are absolutely integrable by Lagrange interpolation from finitely many distinct regular ℓ_j>0: each sampled integrand is bounded in the interior because M(h)Π(h)=θ_hΠ(h) is analytic, and its endpoints obey the established bounds. Thus Pg polynomial, not a regularized or divergent moment. First four forcing rows vanish identically, so this is directly an order-five rational-forced scalar equation for Z₀, with no extra elimination. The actual dispersion identity is \(A(\ell)=Z_0(\ell)-\int W/Q^2\). The second term is a finite constant, which changes only rational forcing. A first-order operator annihilating that rational forcing gives homogeneous order at most six. Inhomogeneous order five is minimal because a branch difference is the exact order-five cut.

## Exact lower bound via universal constant and half-integral cut

In the notation of the sign note,
\(C/\sqrt h=-\frac14\int W\,P(h,q)/[\sqrt q(1+hq)^{9/2}]dt\), q=Q. At each q, integrate C/h via the four beta integrals \(q^{-k-1/2}B(k+1/2,4-k)\), k=0,…,3, with the coefficients of P. The exact result is \(W(q^{-2}+10/3)\) integrated in t. Fubini is absolute even termwise since W q^-2 is integrable at all vertices. Thus \(A(0)=(10/3)\int W=5\pi^2/36\), nonzero. This finite endpoint constant in fact applies to all noncoincident circle pins of the five-terminal height tree by the same dispersion identity, regardless of unknown generic rank.

The normalized square \(\widetilde C=h^{1/2}C\) is on the order-five module with quartic Q4 integer exponents at h=0 and its rational quotient. Therefore every C branch in its five-dimensional span has only half-integral powers at h=0 (log factors do not convert these to a nonzero constant); rational output preserves exponent classes. A is independent of this span by its exact nonzero constant limit. Branch differences of A contain the cut span, so homogeneous order ≥6. Combined with the explicit upper bound, the full exact order is 6 over C(ℓ).

