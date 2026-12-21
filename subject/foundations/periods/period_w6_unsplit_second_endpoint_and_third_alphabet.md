# Full signed unsplit W6: exact second endpoint and third Brown alphabet

Scope: exact initial steps of the already certified direct unsplit W6 order 02→12→23→03→34→04→45→05→56→06→61 with mark 01 fixed. Source and normalization are those of the [full vertex-width-three reduction](period_w6_full_vertex_width_mzv_and_first_endpoint.md): plus source (-16,1,2,3,5,3,2), minus source δ4−δ0, fixed constant border (0,C_04), weight r=t04 and global 1/11 from the two split legs. No later endpoint, particular multiple zeta combination, or highest-depth claim is made.

## Full bordered cofactor has six one-Kirchhoff factors

Use the wheel's star-tree rim triangle cycle basis in order (12,23,34,45,56,61). Contract each rim column in its own two-current row pair. The shortened determinant has rows indexed by rim edges and columns the five unmarked spokes plus the constant border. Outward forced rows match 12→02, 23→03, 56→05, 61→06. The remaining two-by-two uses rows 34,45 and columns 04 and border. For current vectors a=y34,b=y45,c=y04, the central determinant is, up to an orientation sign,
det[[a∧c,a⁺],[b∧c,b⁺]]=c⁺(a∧b).
Consequently R is (up to sign) the product of **five signed wedges** (12,02),(23,03),(56,05),(61,06),(34,45) and one ordinary plus current y04⁺. The exterior inverse-Laplacian forest argument in period_w6_marked_wheel_five_factor_cofactor.md applies verbatim on W6: each wedge is a squarefree incidence-minor polynomial over a **single** U rather than U² (rank-two determinant lemma and Cauchy–Binet; the two queried incidences cannot occur again in a surviving tree term). The one-current response also has one U denominator and its numerator excludes its own queried edge. Thus the exact signed numerator **F=U⁶R** is the product of six multiaffine cotree-support polynomials and the full integrand is r F²/(11 U¹⁴). This is a stronger numerator reduction than clearing all eleven raw columns separately; it does not replace F by an unsigned surrogate.

## Exact sparse x and y integration

Set x=t02 and y=t12. The wedge factor (12,02) numerator excludes both, so F has separate degree ≤5 in x and y; no other denominator is introduced by the forest factors. Write U=A(y)+x B(y), both A and B affine in y. With F²=Σ_(n=0)^10 e_n(y)x^n, the full first integral is the exact rational function
r/(11) Σ_(n=0)^10 e_n(y) · n!(12−n)!/[13! A(y)^(13−n) B(y)^(n+1)].
This is simply the beta integral on (0,∞) term by term in x, each convergent. It has common denominator A(y)^13 B(y)^11. Its numerator degree in y is at most 20, so no polynomial part at infinity occurs. Split at the two distinct affine poles in y (coincidences are handled by rational limit). For partial fractions c^a_h/(y−a)^h the h≥2 endpoint is c^a_h(−a)^(1−h)/(h−1); the simple-pole residues at a and b sum to zero and contribute c^a_1 log((−b)/(−a)). This performs the exact second Brown step over the outside coefficient field.

### Full nondegenerate endpoint fixture

Fix all other resistances to one except t06=2. Forest coefficient enumeration gives U=89+187x+136y+84xy. The two y poles are a=−89/136 and b=−187/84; the exact log argument is (−b)/(−a)=6358/1869. F is bidegree (5,5) with **29** nonzero signed support terms at this point. Two independent exact grounded-current checks verify the forest product against U⁶R, and at y=1 the beta first integral exactly reproduces the earlier 12×12 bordered cofactor endpoint.

The full weighted second endpoint is **R₂ + L₂ log(6358/1869)** with
```
R₂ = 24610064017827766099569861607236420774798384857215445098130308104879435486689973431/
     8603345384346327254502761267043472177772858644038712455240583326946152445013625711263447796940800
L₂ = -5992561866390729246221265460897074991/
     2613311295224087614562220911669926842320394148776960.
```
These exact numbers include r/11. The logarithmic coefficient is nonzero, so the second endpoint is not rational at this fixture (the nonzero logarithm of a positive rational unequal to one is transcendental by Lindemann–Weierstrass). This is a genuine weight-one readout, not a highest-depth statement for the final MZV period. An independent outward atanh remainder enclosure is **[530670166748781724343,530670166748781724344]/10^37**. No numerical fitting is used.

## Exact affine third-variable alphabet

Let z=t23. Write A=A₀+yA₁ and B=B₀+yB₁, with the four coefficients separately affine in z. The full y endpoint above has rational prefactors and one log, with candidate new factors only A₀,A₁,B₀,B₁ and A₁ B₀−A₀ B₁. For two selected edges the standard Kirchhoff/Dodgson relation evaluates the last factor as the square of Ψ^(x,y), up to orientation, and the minor is affine in z. Thus, after factoring the repeated square, all third-variable letters are affine; no variable-dependent radical appears in the direct Brown order. At the fixed remaining fixture the four polynomials are
(A₀,A₁,B₀,B₁)=(34+55z,52+84z,103+84z,84),
and A₁B₀−A₀B₁=(50+84z)². Therefore the actual partial integrand alphabet is contained in {0,∞,−34/55,−13/21,−103/84,−25/42}; this is containment, not a claim that every letter survives. Third integration is in hyperlogs of length at most two. This independent low-order verification is compatible with the general Brown vertex-width proof.

Exact independent second endpoint and third-alphabet replays (standalone JS set text=console.log; run separately):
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
const pairs=[[6,1],[7,2],[10,4],[11,5],[8,9]];
let Factors=pairs.map(ef=>forest(ef,[SP,SM]));Factors.push(forest([3],[SP]));
const FN=Factors.reduce(mulXY),UU=forest([],null);
for(let [x,y]of [[F(3,4),F(2,3)],[F(5,7),F(7,4)]]){
 t[6]=y;let k=div(evXY(FN,x,y),mul(R(x),pow(U(x),6)));if(k[0]!==k[1]&&k[0]!==-k[1])throw Error("cofactor");}
const b=(n,k)=>{let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n+1-j)/BigInt(j);return a;};
const facts=[1n];for(let j=1;j<=45;j++)facts.push(facts.at(-1)*BigInt(j));
const valU=new Map(UU), A2=[F(valU.get(0)),F(valU.get(1))],B2=[F(valU.get(10)),F(valU.get(11))];
function pm(a,b){let C=Array(a.length+b.length-1).fill(Z);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)C[i+j]=add(C[i+j],mul(a[i],b[j]));return C;}
function pp(a,k){let P=[O];for(let j=0;j<k;j++)P=pm(P,a);return P;}
function pa(a,b){let C=Array(Math.max(a.length,b.length)).fill(Z);return C.map((_,j)=>add(a[j]??Z,b[j]??Z));}
const Fxy=Array.from({length:6},()=>Array(6).fill(Z));for(let [k,v]of FN)Fxy[Math.floor(k/10)][k%10]=F(v);
let NY=[Z];
for(let i=0;i<=5;i++)for(let j=0;j<=5;j++){
 let k=i+j, w=F(facts[k]*facts[12-k],11n*facts[13]);
 let R=pm(pm(Fxy[i],Fxy[j]),pm(pp(A2,k),pp(B2,10-k)));
 NY=pa(NY,R.map(x=>mul(x,w)));
}
function ev(P,x){return P.reduceRight((s,v)=>add(mul(s,x),v),Z);}
const J=div(ev(NY,O),mul(pow(ev(A2,O),13),pow(ev(B2,O),11)));
const witness='341271242836280865315715797521197784/21569942906100225821592351448722578365802764892578125';
if(J.join('/')!==witness)throw Error('first fixture');
function partial(P,C,n,D,m){
 let a=div(mul(F(-1),C[0]),C[1]),d0=ev(D,a),t=div(D[1],d0);
 let Co=Array.from({length:n},(_,j)=>P.slice(j).reduce((s,w,k)=>add(s,mul(w,mul(F(b(j+k,j)),pow(a,k)))),Z));
 let Q=Array.from({length:n},(_,j)=>mul(F((j%2?-1n:1n)*b(m+j-1,j)),pow(t,j)));
 let W=pm(Co,Q).slice(0,n),den=mul(pow(C[1],n),pow(d0,m));
 return {a,coeff:W.map(w=>div(w,den)).reverse()};
}
let ca=partial(NY,A2,13,B2,11),cb=partial(NY,B2,11,A2,13);
if(add(ca.coeff[0],cb.coeff[0])[0])throw Error('residue sum');
let rat=Z;for(let {a,coeff}of [ca,cb])for(let h=2;h<=coeff.length;h++)rat=add(rat,mul(coeff[h-1],div(O,mul(F(h-1),pow(mul(F(-1),a),h-1)))));
let lg=ca.coeff[0],arg=div(cb.a,ca.a),str=v=>v.join("/");
let z=div(sub(arg,O),add(arg,O)),L=Z;for(let k=0;k<120;k++)L=add(L,mul(F(2,2*k+1),pow(z,2*k+1)));let err=div(mul(F(2,241),pow(z,241)),sub(O,pow(z,2)));let low=add(rat,mul(lg,add(L,err))),high=add(rat,mul(lg,L));let sc=10n**37n;text({lo:String(low[0]*sc/low[1]),hi:String((high[0]*sc+high[1]-1n)/high[1]),scale:String(sc)});text({UU:UU.map(([k,v])=>[k,String(v)]),Fsupport:FN.length,Fdegrees:[Math.max(...FN.map(([k])=>Math.floor(k/10))),Math.max(...FN.map(([k])=>k%10))],poles:[ca.a,cb.a].map(str),coeff:[rat,lg,arg].map(str),fixtureCross:J.join('/')===witness});

```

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

let Y=Array(8).fill(0n);for(let S of choose(idx,6)){if(!idet(S.map(e=>vvs[e])))continue;let T=idx.filter(e=>!S.includes(e)),j=Number(T.includes(1))+2*Number(T.includes(6))+4*Number(T.includes(7));Y[j]+=T.includes(5)?2n:1n;}
let u=j=>[Y[j],Y[j+4]],m=(a,b)=>[a[0]*b[0],a[0]*b[1]+a[1]*b[0],a[1]*b[1]],D0=m(u(1),u(2)).map((a,j)=>a-m(u(0),u(3))[j]);text({polys:[0,2,1,3].map(u).map(a=>a.map(String)),square:D0.map(String)});

```
