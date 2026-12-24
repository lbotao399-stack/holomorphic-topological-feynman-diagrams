# Global fourth Brown alphabet and convergent scalar wheel companions

Scope: full signed six-factor unsplit W6 projector, frozen sources, gauge t01=1, factor r/11. Continue x=t02, y=t12, z=t23 by fourth physical edge t=t03. This proves a stable global fourth denominator-reduction map, not nonzero fourth weight-two or another weight drop. Separately it gives a termwise absolutely convergent decomposition into standard index-shifted scalar W6 companion periods; their individual exact values are not evaluated here.

## Four-edge graph structure before elimination

Write U=A+xB, A=A₀+yA₁, B=B₀+yB₁. Treat the other eight resistances, one gauged, as outside parameters. There are outside polynomials a,b,c,d,e,f such that
A₀=a t+(a+c t)z,
A₁=b t+(b+d t)z,
B₀=e+f t+(b+d t)z,
B₁=b+d t.
Indeed x-contraction makes z=23 and t=03 parallel between merged 0=2 and node 3. Therefore A₀,A₁ are symmetric in z,t, and neither has a constant term in z,t: every spanning tree of the contracted graph omits at least one of the parallel pair. In the graph obtained by deleting x, y and z are in series through vertex2, and its Kirchhoff polynomial depends on y+z; thus the z-coefficient in B₀ equals B₁. In the graph obtained by deleting y, x and z are in series, proving that B₁ is also the z-coefficient of A₁. These are identities with all outside parameters varying, not a specialization.

Let L=b+d t and write Δ=A₁ B₀−A₀ B₁=Ψ² by the two-edge Dodgson relation. The coefficient of z² is L², so take the sign of Ψ with z-coefficient L. At z=0 the discriminant is t[b(e−a)+(bf−ad)t]. Since this is the square of a polynomial of degree ≤1 in t with zero constant, b(e−a)=0; b is not the zero forest polynomial (and is positive for positive outside resistances), hence e=a. The cross coefficient in z then fixes Ψ=g t+Lz with
**2g=f+b−c,  g²=bf−ad.**
These are actual outside-polynomial identities, where g is an oriented Dodgson coefficient.

## Exact stable fourth-step alphabet

Use K=a+ct, E=a+ft, H=a+(f−b)t, J=a+(f−g)t. After the exact third cancellation, f₃(t) consists of rational functions plus rational multiples of ordinary logarithms; its construction only uses z poles of A₀,A₁,B₀,Ψ and the z-independent B₁. The leading and constant z coefficients contribute the affine t factors K,L,E,t and outside constants. Pairwise resultants (constant of first times slope of second minus constant of second times slope of first) are exactly:
```
A₀,A₁   −(b−g)² t²
A₀,B₀   −J²
A₀,Ψ     (b−g)t J
A₁,B₀   −L H
A₁,Ψ     (b−g)L t
B₀,Ψ     L J
```
Proof is direct substitution of 2g=f+b−c and g²=bf−ad. These factors cover denominators arising in partial fractions even if one uses the full alphabet without compatibility pruning. In particular after factoring repeat squares the fourth-step alphabet is contained in
**{t, K, L, E, H, J}**, together with constant factors and infinity.
Algebraic justification of containment: the earlier y-normalized rational terms have poles only in A₀,A₁,B₀,B₁,Ψ. Taking the rational primitive of the second log coefficient at Ψ and forming R−V K_log'/K_log preserves this z denominator set. z partial fractions, endpoint evaluation and rational logs only add inverses or logarithms of leading coefficients, endpoint coefficients and pairwise resultants; differentiation does not add new divisors. The same set therefore controls the actual signed amplitude, although some letters may be absent after its cancellations. No claim of a nonzero weight-two word or necessity of every displayed letter.

At the fixture all other resistances one except t06=2, the actual spanning-tree determinant gives (a,b,c,d,f,g)=(34,52,21,32,69,50), satisfying both identities. Exact fourth candidate poles are therefore rational (outside factors e.g. b−g=2). The small checker below enumerates real tree cotrees, not random generic denominator coefficients.

## Decomposition into standard absolutely convergent scalar wheel companions

Let F be the product of the six actual forest polynomials of period_w6_unsplit_second_endpoint_and_third_alphabet.md. Expand the signed polynomial F²=Σ_ν C_ν t^ν. Each ν is a sum of twelve **genuine cotree incidence vectors**, degree 72. Two particular factors W_(12,02) and W_(61,06) each force t01 in every nonzero term: a tree already containing the two queried edges cannot contain the marked edge completing the triangle. Hence ν_01≥4. Then, in homogeneous projective form, exactly
M=(1/11) Σ_ν C_ν ∫ Ω · [t04/t01] t^ν / U_W6^14.
Each integral is a standard scalar wheel companion at D=28 with positive integer indices
a_e=ν_e+1+δ_(e,04)−δ_(e,01),  Σa_e=84=6·28/2.
This is a finite coefficient-explicit scalar graph-period decomposition, retaining all determinant signs in C_ν; it is not a replacement of the projector by the bare wheel or an evaluation of an indexed companion. Each term belongs to the same unramified MZV family. Importantly, termwise integration is legitimate here, not merely a formal integration of possibly divergent monomials.

To see convergence of each individual companion, use any minimum-tree chart of the unsplit W6 with largest chord j as gauge. Divide every factor by the same dominant cotree μ; each term is a nonnegative-exponent monomial because each really is a cotree. Proper wheel sparsity gives polynomial J_chart/μ². The only extra possibly negative factor is t04/t01, coming from affine regauging, with negative exponent at most one in each cube coordinate dividing t01. For such a coordinate q, fix the others in their positive interiors. The full cofactor gauge identity R_01=(t01/t_j)R_j is exact from the cycle-law kernel on ordinary-current columns (constant border unchanged), and R_j has uniformly bounded currents. Thus the normalized full product U~⁶R_01 vanishes at q=0. Coordinatewise valuations add across the six factors: distinct equal-degree cotree monomials map to distinct normalized chart monomials because the projective monomial change plus overall scaling is invertible. Hence the product's valuation is the sum of actual support minima; no cancellation across its different factors is needed for the vanishing. Each term of the square therefore supplies at least q², enough to repair the possible q^-1. This applies independently to all eleven cube coordinates of the unsplit graph. The denominator U~^14 is bounded away from zero on each closed cube, and the finite atlas proves every displayed scalar term absolutely converges. No statement is made that the individually indexed periods reduce to single zetas or are known in closed form.

Small exact coefficient replay (standalone JS set text=console.log):
```javascript

const gg=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a};
const F=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b;}let g=gg(a,b);return [a/g,b/g]};
const Z=F(0),O=F(1),B=(x,y)=>x[0]*y[1]<y[0]*x[1],add=(x,y)=>F(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),sub=(x,y)=>F(x[0]*y[1]-y[0]*x[1],x[1]*y[1]),mul=(x,y)=>F(x[0]*y[0],x[1]*y[1]),div=(x,y)=>F(x[0]*y[1],x[1]*y[0]),pow=(x,n)=>F(x[0]**BigInt(n),x[1]**BigInt(n));

const E=[[0,1],[0,2],[0,3],[0,4],[0,5],[0,6],[1,2],[2,3],[3,4],[4,5],[5,6],[6,1]];
const C=Array.from({length:6},(_,i)=>E.map((_,j)=>j===6+i||j===i?1:j===(i+1)%6?-1:0)); // spokes rows from hub around rim and back
const sp=[-16,1,2,3,5,3,2],sm=[-1,0,0,0,1,0,0];
const t=E.map((_,j)=>F(j===5?2:1)); // t06=2, others fixed 1 except x=t02
function det(M){let d=O;for(let i=0;i<M.length;i++){let j=i;while(j<M.length&&!M[j][i][0])j++;if(j===M.length)return Z;if(j!==i){[M[j],M[i]]=[M[i],M[j]];d=mul(d,F(-1));}let q=M[i][i];d=mul(d,q);for(let j=i+1;j<M.length;j++)if(M[j][i][0]){let q1=div(M[j][i],q);for(let k=i+1;k<M.length;k++)M[j][k]=sub(M[j][k],mul(q1,M[i][k]));}}return d;}
function U(x){t[1]=x;return det(C.map(a=>C.map(b=>t.reduce((s,r,k)=>add(s,mul(r,F(a[k]*b[k]))),Z))));}
let AA=U(Z),BB=sub(U(O),AA);
function R(x){t[1]=x;let G=Array.from({length:6},()=>Array(8).fill(Z));
for(let j=0;j<E.length;j++){let [a,b]=E[j],d=div(O,t[j]);for(let[u,l]of [[a,1],[b,-1]])if(u)for(let[v,k]of [[a,1],[b,-1]])if(v)G[u-1][v-1]=add(G[u-1][v-1],mul(d,F(l*k)));}
for(let i=0;i<6;i++){G[i][6]=F(sp[i+1]);G[i][7]=F(sm[i+1]);}
for(let i=0;i<6;i++){let q=G[i][i];for(let k=i;k<8;k++)G[i][k]=div(G[i][k],q);for(let j=0;j<6;j++)if(j!==i){let a=G[j][i];for(let k=i;k<8;k++)G[j][k]=sub(G[j][k],mul(a,G[i][k]));}}
let P=[[Z,Z],...G.map(a=>a.slice(6))], Y=E.map(([i,j],k)=>[0,1].map(s=>div(sub(P[i][s],P[j][s]),t[k])));
return det([0,1].flatMap(s=>C.map(r=>[...r.slice(1).map((c,j)=>mul(F(c),Y[j+1][s])),s?F(r[3]):Z])));
}
function val(th){let x=div(mul(AA,th),mul(BB,sub(O,th)));return div(R(x),sub(O,th));}

const vv=[1,2,3,4,5,6],vvs=E.map(([a,b])=>vv.map(x=>Number(x===a)-Number(x===b))), SP=sp.slice(1),SM=sm.slice(1), idx=E.map((_,j)=>j);
const choose=(A,n)=>n?A.flatMap((a,j)=>choose(A.slice(j+1),n-1).map(B=>[a,...B])):[[]];
function idet(A){let z=0;function d(j,m,p,s){if(j===A.length){z+=p*s;return;}for(let k=0;k<A.length;k++)if(!(m>>k&1)&&A[j][k]){let n=0;for(let q=k+1;q<A.length;q++)n+=m>>q&1;d(j+1,m|(1<<k),p*A[j][k],n%2?-s:s);}}d(0,0,1,1);return z;}
function forest(ef,Q){let r=new Map(),n=6-ef.length;
 for(let S of choose(idx.filter(x=>!ef.includes(x)),n)){let V=S.map(j=>vvs[j]),b=idet([...V,...ef.map(j=>vvs[j])]);if(!b)continue;
 const p=Q?b*idet([...V,...Q]):1;if(!p)continue;
 let T=idx.filter(j=>!S.includes(j)&&!ef.includes(j)),e=10*Number(T.includes(1))+Number(T.includes(6)),v=BigInt(p)*(T.includes(5)?2n:1n);
 r.set(e,(r.get(e)||0n)+v);}
 return [...r].filter(([,v])=>v);}
function mulXY(A,B){let P=new Map();for(let[k,a]of A)for(let[j,b]of B)P.set(k+j,(P.get(k+j)||0n)+a*b);return [...P].filter(([,v])=>v);}
function evXY(A,x,y){return A.reduce((s,[k,v])=>add(s,mul(F(v),mul(pow(x,Math.floor(k/10)),pow(y,k%10)))),Z);}

let Y=Array(16).fill(0n);for(let S of choose(idx,6)){if(!idet(S.map(e=>vvs[e])))continue;let T=idx.filter(e=>!S.includes(e)),j=Number(T.includes(1))+2*Number(T.includes(6))+4*Number(T.includes(7))+8*Number(T.includes(2));Y[j]+=T.includes(5)?2n:1n;}
const str=Y.map(String);
text({U:str, pol:[0,2,1,3].map(i=>[Y[i],Y[i+4],Y[i+8],Y[i+12]].map(String))});
```
