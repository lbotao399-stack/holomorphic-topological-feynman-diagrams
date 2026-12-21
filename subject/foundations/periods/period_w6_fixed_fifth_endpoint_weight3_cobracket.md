# Fixed fifth W6 endpoint: nonzero indecomposable weight-three boundary projection

Scope: complete fixed five-edge slice x=t02,y=t12,z=t23,t=t03,u=t34 all integrated over the positive ray, with all other physical resistances one except t06=2 and mark01 fixed. Normalized actual signed six-factor numerator, r=t04=1. This computes an exact nonzero **formal indecomposable weight-three boundary projection at the completed fifth endpoint**, not only the variable-cutoff primitive. It does not provide decimal evaluation or expanded lower-weight coefficients of the fifth slice and does not imply arithmetic independence of trilogarithm values.

## Exact top-weight endpoint reduction before taking the boundary projection

Use g=18+32u, b=g+2, f=g+19, 32a=21g+38; h=2,j=19,c=21,d=32. The completed t endpoint has an at-most-weight-two part carried by the three rational prefactors ρ_i(u), residues of the exact G_i at L=b+dt=0 as in period_w6_four_edge_exact_endpoint_and_nonzero_weight2_symbol.md. The other t residue in each channel is its negative. Higher t poles and rational endpoint contributions add at most weight one. Importantly, the **full** three weight-two functions, including endpoint log products, can be chosen as
```
Φ₁ = Li₂(−4/(21g+38))
Φ₃ = Li₂(−g²/(21g+38))
Φ₂ = −Li₂(g²/(bf)) − Li₂(4/(21b)) + Li₂(g/f)
      + Li₂(2/21) − Li₂(2g/(21g+38))
      − log(21f/(21g+38)) log(19b/(21g+38)).
```
For Φ₁,Φ₃ the log-square endpoint pieces combine with the complementary dilog by Li₂(1−x)+Li₂(1−1/x)=−½log²x (positive x). For Φ₂ the fixed t kernel −½log²a−Li₂(1−b_end/a) and the t-log constant give exactly the product displayed. Hence dropping products of logarithms *before* taking the next fixed endpoint would not be justified; they are included here.

On this pinned outside slice the only u poles of ρ₁ are at b=0; of ρ₂ at g=0; and of ρ₃ at b=0 or g=0. Indeed the t prefactor G₁ has poles only in t,L, with constants h,d from the W=−ht residue, giving b=0 after its t residue. For G₂ the powers are only those of J,L, and J at L=0 equals h g/d. For G₃ the W=gt evaluation adds powers of g to the t,L poles. All h,j,d are fixed nonzero, so no other u poles of these prefactors. Decompose each rational ρ_i du into its simple residues r_(i,d) dlog d plus an exact rational differential, d=b or g. Integration by parts of the exact differential against Φ_i lowers interior weight to at most two, and its endpoint is rational times Φ_i of weight at most two. Likewise the at-most-weight-one remainder of the fourth endpoint contributes at most weight two after integrating u. Thus **the complete top fifth endpoint** is the linear combination of exactly four kernels
r_(1,b) FP∫Φ₁ dlog b,
r_(2,g) FP∫Φ₂ dlog g,
r_(3,b) FP∫Φ₃ dlog b,
r_(3,g) FP∫Φ₃ dlog g.
The lower-weight terms have the exact ordinary rational/hyperlog integration recipe using the affine fifth alphabet in period_w6_fifth_edge_affine_map_and_weight3_target.md, with the rational parts from the prior third/fourth endpoint formulas. They are not expanded here.

These are standard directed finite parts at the common physical cutoff; the actual slice converges. To justify fixed positive outside data pointwise, use polynomial evaluation control as in the fourth note: on a compact positive outside box each U is uniformly comparable to its value at the chosen base by monomial positivity, r bounded below, and finite-dimensional polynomial L² control bounds the square of F at the center by a fixed multiple of its outside squared average, pointwise in all five integrated resistances. The full positive period convergence then bounds the fixed slice. Thus finite parts of separated components are taken only after assembly and recover the actual convergent endpoint.

## Exact log/trilog word recipe and boundary-pair projection

Compactify dlog g by v=18/g and dlog b by v=20/b. The physical interval becomes 0<v<1 and the oriented kernels above are integrals dv/v. For any factor g−r, write it as constant×(1−v/λ)/v with λ=18/r for the former coordinate, λ=20/(r+2) for the latter. If the denominator vanishes that finite letter is absent. Thus a rational argument R(g), factored in a,b,f,g, gives dlog R=Σ m_x dv/(v−x) including x=0. Its complement gives coefficients n_y. A Li₂(R) contributes height-two words **−Σ m_x n_y G(x,y;v)** and lower words/constant products; a log-product contributes the actual shuffle G(x,y)+G(y,x), with its indicated sign. Integrating dv/v prepends the 0 letter, evaluated at v=1. This gives an exact finite log/trilog endpoint representation at top weight with rational letters. Changes of cutoff normalization, integration constants, and log constants contribute only decomposable products at this weight. The exact lower-weight endpoint formula is obtained by the rational IBP/partial fraction prescription above; no arithmetic claim follows from the representation.

To test the fixed endpoint modulo products use the indecomposable boundary cobracket δ_(2,1)=Δ_(2,1)−swap Δ_(1,2), followed by the antisymmetric weight-two symbol. For chronological I(A;u,v,w;B), the first part sums the three cuts omitting one letter, placing the retained endpoint two-letter word in the first component and the omitted one-letter interval **between its neighboring labels** in the second. The flipped term subtracts the two cuts where the skipped *adjacent* pair is a single two-letter interval and the retained letter is an outer endpoint letter; the split skipped pair gives a product of logs and vanishes in the weight-two projection. This is the ordinary iterated-integral coproduct cut formula; all relevant endpoints here are rational. For the lower two-letter computation,
I(A;p,q;B) ≡ Li₂((A−q)/(p−q))−Li₂((B−q)/(p−q)) modulo log products,
with equal-letter log square zero in this projection. One-letter cut is log((B−p)/(A−p)), with canonical tangent limits when labels coincide; signs of rational arguments are torsion in the prime-factor projection. This calculation concerns the *complete fixed endpoint*, not setting the variable-cutoff differential symbol to infinity.

## Exact surviving projection for the actual signed numerator

For the four fixed endpoint kernels in the displayed order, the coefficient of **(5∧13)⊗19** in this coproduct projection is exactly **[0,0,0,1]**. The only nonzero G3g cut in that projection is from G(0,−189/19,−9;1): it has
I(0;−9,−189/19;1) ⊗ log(19/189).
The two-letter weight symbol is that of Li₂(21/2)−Li₂(104/9), whose 5∧13 coefficient is +1, and the 19 valuation of the log is +1. In the G3b kernel two apparent contributions cancel exactly: the same retained I(0;105,0;1) has coefficient +1 in 5∧13, multiplied respectively by 2·log(2/19) and log(361/4), giving −2+2. The other two kernels have no contributions to this projection. All one-letter boundary pairs in these explicit contributing terms have distinct values; the result is not an ambiguity of tangent conventions.

Therefore the projected fixed endpoint symbol coefficient is **exactly the actual residue r_(3,g)**. The independent streamed forest calculation of period_w6_fifth_weight3_streamed_residue_certificate.md certifies r_(3,g)=8548 mod 65521, nonzero over the rationals, with its inner residue cross-check. Combining that rational certificate with the boundary calculation here proves a genuine nonzero indecomposable weight-three component at the **complete fifth slice endpoint**. This does not assert transcendence or numerical independence of the resulting trilogarithm constants, nor a nonzero component of the remaining six-dimensional global period.

Exact boundary calculation, prime wedges, and word table (standalone JS set text=console.log):
```javascript

const ab=x=>x<0n?-x:x,g=(a,b)=>b?g(b,a%b):ab(a), f=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let d=g(a,b);return[a/d,b/d]},add=([a,b],[c,d])=>f(a*d+c*b,b*d),sub=([a,b],[c,d])=>f(a*d-c*b,b*d),div=([a,b],[c,d])=>f(a*d,b*c);
const eq=(a,b)=>a[0]===b[0]&&a[1]===b[1], zero=f(0),one=f(1), nb=f(-9),nf=f(-18,19),nc=f(-189,19);
function vp([a,b]){let V=new Map();for(let [k,s] of [[a,1],[b,-1]]){
 let n=ab(k);if(!n)throw Error('zero factor');for(let p=2n;p*p<=n;p++)while(n%p===0n){V.set(Number(p),(V.get(Number(p))??0)+s);n/=p;}
 if(n>1n)V.set(Number(n),(V.get(Number(n))??0)+s);}
 return [...V].filter(([,e])=>e);}
function H(x){let B=new Map();if(!x[1]||eq(x,zero)||eq(x,one))return B;
 for(let [p,a] of vp(sub(one,x)))for(let [q,b]of vp(x))if(p!==q){let L=p<q?[p,q]:[q,p],k=L.join(',');B.set(k,(B.get(k)??0)+(p<q?-1:1)*a*b);}return B;}
function two(A,u,v,B){if(eq(A,B)||eq(u,v))return new Map();
 let P=H(div(sub(A,v),sub(u,v))),Q=H(div(sub(B,v),sub(u,v)));for(let[k,z]of Q)P.set(k,(P.get(k)??0)-z);return P;}
function oneI(A,u,B){if(eq(A,B))return [];let p=sub(B,u),q=sub(A,u);return vp(div(eq(p,zero)?one:p,eq(q,zero)?one:q));}
function co(A,U,B){
 let J=new Map(),Q=[A,...U,B];
 function addT(W,L,s){for(let [k,a]of W)for(let [p,b]of L)J.set(k+'|'+p,(J.get(k+'|'+p)??0)+s*a*b);}
 for(let i=1;i<=3;i++){let z=U.filter((_,j)=>j!==i-1);addT(two(A,...z,B),oneI(Q[i-1],Q[i],Q[i+1]),1);}
 addT(two(Q[1],Q[2],Q[3],B),oneI(A,Q[1],B),-1);
 addT(two(A,Q[1],Q[2],Q[3]),oneI(A,Q[3],B),-1);
 return J;}

const roots={g:f(0),b:f(-2),f:f(-19),a:f(-38,21)};
const Phi={
 1:[['li',1,{a:-1},{b:1,a:-1}]],
 3:[['li',1,{g:2,a:-1},{b:1,f:1,a:-1}]],
 2:[['li',-1,{g:2,b:-1,f:-1},{a:1,b:-1,f:-1}],['li',-1,{b:-1},{a:1,b:-1}],['li',1,{g:1,f:-1},{f:-1}],['li',-1,{g:1,a:-1},{b:1,a:-1}],['prod',-1,{f:1,a:-1},{b:1,a:-1}]]
};
const words=(phi,d)=>{
 let D=d==='g'?zero:f(2),S=d==='g'?f(18):f(20);
 function vfold(r){let q=new Map();for(let[k,v]of Object.entries(r)){let s=add(roots[k],D);let name=eq(s,zero)?null:div(S,s);if(name)q.set(name.join('/'),(q.get(name.join('/'))??0)+v);q.set('0/1',(q.get('0/1')??0)-v);}return [...q].filter(z=>z[1]);}
 let W=new Map();function a(k,v){W.set(k,(W.get(k)??0)+v);}
 for(let [kind,sign,R,B]of Phi[phi]) for(let [x,u]of vfold(R))for(let [y,v]of vfold(B)){
 let c=sign*u*v;
 if(kind==='li')a(x+';'+y,-c);else{a(x+';'+y,c);a(y+';'+x,c);}}
 return [...W].filter(z=>z[1]);
};
const parse=s=>f(...s.split('/').map(BigInt)), groups=[[1,'b'],[2,'g'],[3,'b'],[3,'g']];
let C=groups.map(([i,d])=>{let R=new Map(), W=words(i,d);
for(let [z,s]of W){let[x,y]=z.split(';').map(parse);for(let[k,a]of co(zero,[y,x,zero],one))R.set(k,(R.get(k)??0)+s*a);}
return R;});
let keys=[...new Set(C.flatMap(a=>[...a.keys()]))],rows=keys.map(k=>[k,C.map(R=>R.get(k)??0)]).filter(z=>z[1].some(x=>x));
const unique=rows.filter(([,v])=>!v[0]&&!v[1]&&!v[2]&&v[3]);
text({nrows:rows.length,unique:unique.slice(0,20),data:rows.slice(0,12),words:groups.map(([i,d])=>words(i,d))});
```
