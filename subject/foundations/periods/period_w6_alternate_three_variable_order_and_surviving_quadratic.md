# A different three-variable W6 contraction and a genuine order-dependent quadratic

Scope: the fully signed W6 deletion projector numerator with the physical short-current multiplier. Keep all seven outside resistances fixed positive, and eliminate x=t02, y=t06, p=t34/(t34+t45). This is distinct from the earlier x=t02,y=t03,p contraction. The order **x→y→p** gives a rational-letter hyperlog procedure without any variable-dependent square-root change. In contrast **x→p→y** encounters a genuinely nonrational p alphabet over the rational y field, even after the five numerator factors are multiplied and the complete x integral is used. This is an order-specific alphabet obstruction, not a statement that the result needs elliptic functions or a new value of the seven-dimensional residual period.

## Why y can be eliminated before p without a variable radical

For the [positive W6 deletion projector](period_w6_positive_projector_degree_two_dilog_fibre.md), write U_d=A+Bx and U0=C+Dx. For fixed p each A,B,C,D is affine in the single *ordinary* resistance y: they are cotree polynomials or x-coefficients. The weighted numerator uses θ=Bx/(A+Bx), Q=(1−θ)P(θ,p), degree ≤4 in θ. Exact interpolation at five constant θ values can introduce only factors of A or B (and C,D if the response ratio is included); direct polynomial tree-current form gives the same statement. The θ integral of the full positive signed-square density is
R₀(y,p)+R₁(y,p) log(AD/(BC)),
with rational kernels whose only possible y-dependent factors are A,B,C,D,Δ=AD−BC. In particular this is not a statement about some residual term before x integration.

The apparent quadratic in y, Δ, is an exact square: Δ=A² z_f(0)² for the virtual 04 dipole current on shorted f=02, by differentiating R_eff(x)=U0/U_d at x=0 and applying Thomson. Its current numerator A z_f(0) is affine in y by the normalized tree-current formula on x=0, with p held fixed. Thus the y letters are rational functions of p over the outside field. Partial fractions and one integration by parts reduce the y integral to rational functions, logs and dilogs of rational functions of p, with possible outside algebraic constants after factoring the resulting p polynomials. On the positive domain the A,B,C,D factors stay positive; the same strict short-current argument as in the earlier audit gives Δ>0 for p∈[0,1]. The y endpoint divergences of individual primitives are taken only after their prescribed combined limits, using the original positive absolutely integrable density. Finally p integration is rational partial fractions and iterated logs of length at most three over that rational-letter field. This construction works with any single ordinary unsuppressed resistance as y; here t06 is chosen so we can compare the genuinely different p-first field explicitly.

## p-first quadratic from exact Green entries, not a removable numerator artefact

Set the seven fixed outside resistances to one. At either x=0 or x=∞ work on the corresponding reduced network H. Baseline y=1 Green blocks at vertices (3,5,6), in this order, are exactly
x=0: (1/55) [[21,8,3],[8,24,9],[3,9,24]];
x=∞: (1/66) [[34,14,8],[14,31,13],[8,13,31]].
Changing spoke06 from one to y changes the Green response by the rank-one term (y−1)G e₆e₆ᵀG / q(y), q(y)=G₆₆+(1−G₆₆)y. At either endpoint the virtual dipole effective resistance is R=p(1−p)+wᵀGw with w=(1−p)e₃+p e₅. Clearing q gives a quadratic in p. The two discriminants are exactly
C endpoint: ((24+31y)/55)²;
D endpoint: **(31+35y)(31+39y)/66²**.
The two zeros of the latter at −31/35 and −31/39 are distinct and simple, hence it is not a square in the rational y field, even after extending the field of constants algebraically. Thus the two D endpoint roots require a nonconstant quadratic extension in the direct p-first letter alphabet; as in the earlier lane the individual quadratic can be rationalized, and no elliptic inference is made.

To verify that these roots are present in the **summed θ amplitude**, not merely in a denominator list, specialize also y=1 temporarily. The D endpoint resistance is d(p)=D*(p)/66, D*=34+26p−29p², irreducible over the rationals (quadratic discriminant 4620). The C endpoint R_C=(21+29p−26p²)/55 has distinct rational roots, so it does not vanish at either D root. Let F=U_d^5 Q_d be the exact product of five forest factors. Its coefficient of x^4 is
f₄(p)=−1119525+3254500p+6281254p²−17395268p³+8223903p⁴.
An exact nonzero scaled remainder modulo D* is 4961125755883−1609440632824p. Thus f₄ is nonzero at both D roots. Since P(1,p)=f₄/(AB⁴), the θ=1 area coefficient is nonzero there. The short-current numerator is S_D=5d+(214−23p)/66, also nonzero at both D roots. These signed checks use the full factor product, not unsigned envelopes.

At θ→1 set u=1−θ and write the full θ integrand up to a smooth nonzero prefactor as u² K(u,p)/[d+(R_C−d)u]², K(0,p)=P(1,p)² S_D(p)². Near a D root p₀ the endpoint u=0 contribution has nonzero leading logarithm
2d K(0,p)/(R_C−d)³ · log d
modulo analytic terms and O(d² log d). To see this, replace K by K(0,p) on a small endpoint interval, integrate u²/(d+bu)² exactly, and note that each further Taylor power of u contributes log only from order d² onwards. Away from this endpoint the contour can be kept fixed or deformed locally, with analytic continuation chosen from positive parameters; no other endpoint supplies a matching branch since R_C(p₀)≠0. This proves both D endpoint singularities survive the complete x integral. The nonvanishing mod D* at the rational y fixture is sufficient to exclude an identically vanishing generic leading coefficient on the irreducible generic D-root pair. Thus x→p first has truly nonrational p letters for this ordinary choice of y, whereas x→y first avoids that quadratic entirely. The comparison is about exact representations before the final y or p integration, not necessary arithmetic or genus for the integrated period.

Exact Green/discriminant replay and independent forest coefficient replay (standalone JavaScript set text=console.log; run separately):

```javascript
const g=(a,b)=>b?g(b,a%b):a<0n?-a:a,F=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b;}let z=g(a,b);return[a/z,b/z]}, A=(x,y)=>F(x[0]*y[1]+y[0]*x[1],x[1]*y[1]), M=(x,y)=>F(x[0]*y[0],x[1]*y[1]), N=x=>F(-x[0],x[1]), D=(x,y)=>F(x[0]*y[1],x[1]*y[0]);
let e=[[0,1],[0,2],[0,3],[0,5],[0,6],[1,2],[2,3],[3,5],[5,6],[6,1]], supply={1:1,2:2,3:3,5:3,6:2};
function run(xzero){let V=[1,2,3,5,6].filter(v=>!xzero||v!==2), rows=V.map(a=>[...V.map(b=>F(0)),F(a===3?1:0),F(a===5?1:0),F(a===6?1:0)]);for(let [a,b] of e){if(a===0&&b===2)continue;for(let [u,v] of [[a,b],[b,a]])if(V.includes(u)){let U=V.indexOf(u),J=V.indexOf(v);rows[U][U]=A(rows[U][U],F(1));if(J>=0) rows[U][J]=A(rows[U][J],F(-1));}}for(let j=0;j<V.length;j++){let q=rows[j][j];rows[j]=rows[j].map(v=>D(v,q));for(let i=0;i<V.length;i++)if(i!==j){let a=rows[i][j];rows[i]=rows[i].map((v,k)=>A(v,N(M(a,rows[j][k]))));}}let [u,v,w]=[3,5,6].map(j=>rows[V.indexOf(j)].slice(-3));return[u,v,w];}

const sub=(a,b)=>A(a,N(b)), O=F(1), Z=F(0), sm=(xs)=>xs.reduce(A,Z);
function poly(a,b){let C=Array(a.length+b.length-1).fill(Z);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)C[i+j]=A(C[i+j],M(a[i],b[j]));return C;}
function row(wh){let[t,u,v]=run(wh),[a,b,w]=t,[,c,z]=u,[,,q0]=v,q=[sub(O,q0),q0]; // corrected next line: q(y)=q0+(1−q0)y
q=[q0,sub(O,q0)];const r0=[a,sm([M(F(2),b),N(M(F(2),a)),O]),sm([a,N(M(F(2),b)),c,N(O)])],K=poly([w,sub(z,w)],[w,sub(z,w)]);
const R=r0.map((r,j)=>[sub(M(r,q[0]),K[j]),A(M(r,q[1]),K[j])]);const C=poly(R[1],R[1]),B=poly(R[0],R[2]);let Dc=C.map((v,j)=>sub(v,M(F(4),B[j]))),f=[D(Dc[0],q[0]),D(Dc[2],q[1])];if(poly(q,f).some((v,j)=>v.join('/')!==Dc[j].join('/')))throw Error('disc');
return {green:[t,u,v].map(z=>z.map(a=>a.join('/'))),R:R.map(z=>z.map(a=>a.join('/'))),factors:[q,f].map(z=>z.map(a=>a.join('/'))),branches:[q,f].map(([a,b])=>D(N(a),b).join('/'))};}
text([row(true),row(false)]);

```

```javascript
const E=[[0,1],[0,2],[0,3],[0,5],[0,6],[1,2],[2,3],[3,5],[5,6],[6,1]],V=[1,2,3,5,6],inc=E.map(([a,b])=>V.map(j=>(j===a?1:0)-(j===b?1:0))),P=[1,2,3,3,2],M0=[0,0,1,0,0],M1=[0,0,0,1,0];
function det(C){let z=0;function r(i,m,p,s){if(i===C.length){z+=p*s;return;}for(let j=0;j<C.length;j++)if(!(m>>j&1)&&C[i][j]){let n=0;for(let k=j+1;k<C.length;k++)n+=m>>k&1;r(i+1,m|(1<<j),p*C[i][j],n%2?-s:s);}}r(0,0,1,1);return z;}
const comb=(a,k)=>!k?[[]]:a.flatMap((x,i)=>comb(a.slice(i+1),k-1).map(y=>[x,...y]));
let idx=E.map((_,i)=>i);
function br(e,f){return comb(idx.filter(i=>i!==e&&i!==f),3).map(I=>{let W=I.map(i=>inc[i]),u=det([...W,inc[e],inc[f]]);return [I,[u*det([...W,P,M0]),u*det([...W,P,M1])]];}).filter(([,p])=>p.some(x=>x));}
function flow(e){return comb(idx.filter(i=>i!==e),4).map(I=>{let W=I.map(i=>inc[i]);return[I,det([...W,inc[e]])*det([...W,P])];}).filter(([,x])=>x);}
let B=[[5,1],[6,2],[8,3],[9,4]].map(ef=>br(...ef)),R=flow(7);
const ect=[[5,1],[6,2],[8,3],[9,4],[7]], m=0,r=7;
const mask=S=>S.reduce((a,j)=>a|(1<<j),0),full=(1<<10)-1;
let supports=[...B,R].map((z,k)=>z.map(([I,v])=>[full^mask([...I,...ect[k]]),v]));
let trees=comb(idx,5).filter(I=>det(I.map(i=>inc[i]))!==0);
function perm(ch,fn,p=[]){if(!ch.length){fn(p);return;}for(let j of ch)perm(ch.filter(k=>k!==j),fn,[...p,j]);}


const x=1;
function pm(A,B){let R=Array(A.length+B.length-1).fill(0n);for(let i=0;i<A.length;i++)for(let j=0;j<B.length;j++)R[i+j]+=A[i]*B[j];return R;}
let A=[ [1n] ];
for(let Z of supports){let H=[[0n,0n],[0n,0n]];for(let [m,v]of Z){let[a,b]=typeof v==='number'?[v,v]:v,k=(m>>x)&1;H[k][0]+=BigInt(a);H[k][1]+=BigInt(b-a);}
 let R=Array.from({length:A.length+1},()=>[0n]);for(let j=0;j<A.length;j++)for(let k=0;k<2;k++){let q=pm(A[j],H[k]);for(let l=0;l<q.length;l++)R[j+k][l]=(R[j+k][l]??0n)+q[l];}A=R;}
let f4=A[4];function rem(C,D){let v=C.slice();for(let k=v.length-1;k>=2;k--){let z=v[k];for(let j=0;j<k+1;j++)v[j]*=D[2];for(let j=0;j<3;j++)v[k-2+j]-=z*D[j];}return v.slice(0,2);}
text({coeff:A.map(z=>z.map(String)),remainderD:rem(f4,[34n,26n,-29n]).map(String),remainderC:rem(A[1],[21n,29n,-26n]).map(String)});
```
