# Actual signed seventh prefactor: a finite Laurent bounds certificate

Scope: G3 paired channel on the fixed W6 slice with seventh edge w=t45 variable; other four remaining resistances fixed as in the sixth note. This computes the rational coefficient multiplying the seventh unit HΔ channel. It does not by itself establish that the complete fixed seventh weight-five projection is nonzero.

Define δ=8+12w, v=δσ, T=δτ, G=δγ, W=δω, V=δχ, and leave x unchanged. The pinned Kirchhoff table gives d=δ(1+12σ), h=2δσ, g0=(δ−2)δσ, j=δ(2/3+6σ)−1/3. Therefore
- t=(τ−γ−2σ)/(1+12σ), z=(ω−γt)/τ, independent of δ;
- u=[γ−(δ−2)σ]/(1+12σ), affine in δ;
- J=[2δσγ+jτ]/(1+12σ), affine in δ;
- y=(χ−ω)/τ−J/(δτ), affine in δ^(-1);
- v=δσ, w=(δ−8)/12.
The identity TU=−W²+(W+ht)V+xTV gives U=δ Ubar with Ubar independent of δ. The change from (x,V,W,T,G,v) to (x,y,z,t,u,v) has Jacobian (T²d²)^(-1), and scaling the five variables V,W,T,G,v contributes δ^5. With r=v the overall measure times r therefore contributes δ². This exact algebra is valid for generic complex δ in the rational function field, not merely an asymptotic along a real ray.

Each signed forest factor is multiaffine. The negative δ-weight can enter only via y=t12; the (12,02) wedge excludes y, so F has min exponent ≥−5. For positive weight, only u,v,w can contribute. They are the three incident edges at vertex4; each nonzero forest monomial corresponds to a full tree after adding its required wedge or current edges, and at least one of the three must be retained. Thus at most two contribute to any factor, and at most one contributes to the (34,45) wedge, which excludes u,w. Hence F has max exponent ≤11. The density including r and measure is δ^(2−14) times F² times a δ-independent rational form. In the normalized variables the actual G3 endpoint residue extractions are δ-independent linear operations: the x beta integral uses δ-independent Ubar; V=0 means χ=0, the W0=Gt endpoint means ω=γt; the nested L,g,v residues are at τ=γ=σ=0 and Jacobians are already accounted for. No δ-dependent normalization of the logarithmic coefficients is needed; a constant log of the rescaling can only enter lower weight, not the selected G3 prefactor.

It follows exactly that **R(δ)=Res_(v=0)ρ(v,w(δ)) has δ-Laurent exponents in [-22,10]**. Its physical seventh residue in w is (1/12)[δ^-1]R(δ), or (1/12)[δ^21]δ^22R(δ). This adds a finite degree-32 bound to the prior local pole statement.

For each sampled δ, write fσ(σ)=δ ρ(δσ,w). The previous v-local proof with w fixed gives fσ(σ)=Pδ(σ)/[σ^12(1+12σ)^11], degree(Pδ)≤20. The check uses σ=1..22 and both shifted grids 1..21 / 2..22 plus the opposite-pole residue; R(δ)=Res_(σ=0)fσ. The outer check uses δ=1..34 and shifted grids 1..33 / 2..34. The previous exact w=1 sixth residue is δ=20 and must be reproduced; δ=20,v=1 and 2 already replay 8548 and 36870 exactly modulo 65521.

The same scaling also gives an independent symbolic alternative: if the δ-Laurent forest product is Σ F_i δ^i, the needed density coefficient comes only from [δ^11]F² = 2Σ_(i=0)^5 F_i F_(11−i). No negative-weight F_i can contribute because max i=11. This six-pair extraction may be done before any of the five local coefficient operations; it would be a useful independent sparse replay, but the certificate below uses interpolation instead.

The paired unit EΔ=∫_(κ=3)^∞ HΔ(κ)dlog(κ+1) is an ordinary strictly positive convergent integral. Indeed on the physical domain Li₂(−ξ²/D)<0 and η goes from ∞ down to 3. The absolute integrals can be bounded after swapping η and ξ, since ξ²/D≤ξ/η, dlog ξ−dlog(ξ+1)=dξ/[ξ(ξ+1)] and 1/(η+κ/(1+κ))≤1/η. The η inner bound is ∫_(η=3)^∞|Li₂(−ξ/η)| dη/η=|Li₃(−ξ/3)|=O(1+log³ξ). Therefore HΔ(κ)=O((1+log³κ)/κ) and the extra κ integral converges. A nonzero rational prefactor then makes this named paired seventh representative nonzero as a real number, but does not establish numerical weight or rule out cancellation by the other named channels.

## Completed exact certificate, including a variable-cutoff projection

All 748 forest cuts completed over F_65521. On both interpolation levels the overlapping shifted grids agree and reproduce the off-grid cut; each of the 34 inner grids independently satisfies the opposite-residue check and the linear-functional coefficient check. The previous w=1 R=37355 mod65521 is reproduced at δ=20. The exact modular result is
```json
{"p":65521,"allCoefficients":[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,47007,60320,14888,880,30815,39100,4385,29726,36247,0,0,0,0],"deltaResidue":60320,"physicalSeventh":26867,"checkNormalized":60210,"chol":[9265,1800,18160,567,8762,54355,48734,57258,35291,52462,60492,4574,19519,54620,53620,12473,40990,57247,25566,52074,42136,64455,28654,31948,22445,50649,11784,53331,10796,17971,25834,4182,16322]}
```
In particular [δ^-1]R = 60320 mod65521, and **Res_(w=−2/3)R(w)dw = 26867 mod65521**, hence nonzero over Q. The many vanishing outer coefficients are observed only in this prime field; no smaller characteristic-zero Laurent bound is needed or asserted. The physical actual paired G3 seventh top contribution is the negative of this rational residue times the positive EΔ specified above.

The later [corrected fixed-word endpoint certificate](period_w6_sixth_replacement_and_seventh_fixed_word_projection.md) replaces the earlier variable-cutoff shortcut. The rational residue itself and the paired representative do not require the old boundary assembly. A clean rerun independently reproduced every one of these 748 forest cuts.

## Reproducible data and code

Below each record is [δ,R,Rb,offgrid,inner sample array]. The inner samples are fσ(σ)=δρ(δσ,w), at σ=1..22 in order.
```json
[[1,1284,64237,20431,[21874,48575,30048,27582,46333,22607,11808,58357,14104,62323,16126,28124,63228,32771,1146,6799,56736,6542,45571,41637,61106,50100]],[2,51982,13539,17594,[41361,33945,21384,55496,38795,65507,64452,55559,22162,64262,62954,61951,29300,23633,52054,43676,21315,6886,8950,64285,46164,38692]],[3,19059,46462,54014,[18364,36199,40017,6334,4375,21269,16653,9945,41807,8538,60540,49185,58669,61982,62069,38572,55428,59079,29409,10488,3543,41906]],[4,65504,17,61346,[32703,37915,23911,18639,7560,59409,27227,2097,57020,10243,46929,20876,50631,27199,63916,26919,43537,59855,2971,50698,6488,11919]],[5,46834,18687,46749,[18571,55929,9417,41878,61183,2246,31800,47268,64552,30253,15129,10667,4431,51457,26902,22627,35257,46661,12368,34254,50058,35418]],[6,31884,33637,49938,[9143,33432,18562,59665,55380,39835,34353,37651,7651,10741,59359,57154,58468,50426,58603,58859,24041,24189,20870,55973,64716,53715]],[7,42337,23184,62151,[6867,373,61187,24343,21965,57356,12144,54491,50622,18498,41998,27466,20917,28250,47347,3499,28981,27931,26352,20956,43063,40145]],[8,38365,27156,31928,[35369,300,3302,31166,48817,44876,36620,29564,36048,31155,30176,50714,19096,8749,58319,41908,16753,51657,60857,1569,47044,925]],[9,24870,40651,10922,[36574,18661,29849,44200,39821,53369,41894,56638,8544,59740,62472,45125,12857,6347,18959,61989,61115,18810,33104,2257,28701,24265]],[10,28538,36983,45731,[30165,60434,47531,10959,10305,20936,38318,42650,30401,4441,18730,43646,55212,388,42627,19354,25754,46379,7072,35006,32494,29269]],[11,9391,56130,12333,[64250,7387,21682,62028,8345,4123,47619,20782,57763,16720,48484,56638,8174,1300,61478,35246,63584,4937,64313,64026,45224,8137]],[12,53116,12405,48400,[42902,53346,27433,31953,32635,63015,23496,14091,35678,30350,29586,52001,27449,6743,61979,34551,42712,34787,11540,14524,40301,62704]],[13,46154,19367,39719,[32198,36486,28534,44890,985,63594,18914,32194,35768,37997,38882,24778,10489,61462,41928,22761,13205,13466,6721,2148,45834,35949]],[14,9290,56231,23159,[19975,5899,42647,49702,44736,4388,30256,29415,22922,6734,9390,53277,46727,49796,48237,21216,6020,635,4272,2775,40516,54349]],[15,45477,20044,62553,[22539,11550,64999,33177,36023,50944,54069,24736,48270,61673,2097,31683,55539,62207,25373,292,24524,5940,18011,40699,64093,17858]],[16,57299,8222,31433,[31776,27783,24680,21022,18940,20286,58563,46161,62337,41418,57548,11172,35699,35768,21864,13827,24000,53585,39006,7168,33110,1475]],[17,51501,14020,28824,[15337,58355,47200,37131,17298,31083,24336,50563,31501,6338,13545,34979,63545,49220,51483,48496,18130,53251,21291,9194,1692,11654]],[18,57342,8179,42120,[33010,33645,47470,5801,32501,34108,14545,49528,21941,17796,22973,32699,20225,33548,12432,22150,56911,9418,44543,60475,13227,18721]],[19,32339,33182,19370,[56391,59267,30753,46430,47490,2730,27152,65494,22325,63840,1283,25039,7289,57598,49859,49628,57073,38070,37967,14547,35166,58559]],[20,37355,28166,42320,[22414,16449,42292,3736,5859,62662,38307,41316,27537,53975,60803,35346,13240,3809,8825,59502,64400,62276,3801,11999,55957,33059]],[21,4508,61013,59529,[65096,15549,22452,47720,5584,10526,8575,57422,24059,40650,43774,17446,120,60843,60971,15635,42257,16863,64821,15901,1189,21218]],[22,63085,2436,13149,[42601,37964,33568,64886,971,8735,32262,60686,26058,59684,48446,54817,47212,48415,31536,34557,5115,16124,5066,40749,41896,50911]],[23,44924,20597,31539,[26417,17338,8942,59895,40180,45209,41933,23136,44703,49045,46334,43690,9962,51348,56866,17931,25126,48126,57171,54359,17795,52318]],[24,53523,11998,8608,[19862,36171,65016,32843,19263,49622,49325,13178,59203,19868,348,13112,59372,37354,43939,33592,34086,37984,2020,9118,50040,19556]],[25,14193,51328,57040,[15854,34648,33603,25718,9273,27025,60203,56088,56729,32807,57229,63642,30276,7933,22719,19695,21489,44966,36460,28052,31026,53104]],[26,62094,3427,5284,[28298,53153,4139,34987,51109,21676,44321,41496,26973,55037,65088,19101,39513,64720,60443,19884,2216,25915,36160,3063,41811,1409]],[27,42226,23295,7748,[54112,58584,49237,21483,16409,12842,2522,35772,63448,60167,5546,10059,10657,65414,55865,9279,21430,35433,23839,7606,54171,49632]],[28,2084,63437,37256,[9498,50909,46887,52061,27341,44420,32385,13767,53494,53870,1404,26057,15736,54571,63729,2479,49458,57738,38456,44314,3465,60526]],[29,34707,30814,50157,[34003,27354,31498,50858,47711,571,51207,14246,1574,55706,17023,37032,29731,21155,31671,46555,61534,61825,18681,37054,35001,9791]],[30,29294,36227,53099,[37565,13051,3845,62075,18952,61495,56562,49623,39959,50765,21021,59014,45582,18922,47818,57554,26993,6883,19918,49482,49260,64763]],[31,11595,53926,28472,[25855,26477,56858,2126,611,25783,24262,49323,56662,1157,4253,31412,45683,43254,20030,21042,55105,42864,2546,55042,57820,4765]],[32,23615,41906,34729,[11017,38218,52892,10847,28339,16653,64832,51966,49523,59454,24192,22791,35435,60298,57312,25199,52827,5547,23950,3788,19947,12373]],[33,1216,64305,29551,[50280,42045,61147,13466,50856,20421,49629,57492,7100,32648,53267,59557,38489,56111,25423,49998,5017,1011,39300,18690,27476,61807]],[34,3672,61849,5556,[19568,53087,21003,10711,4553,48737,53128,5772,12071,34422,21544,42002,23422,2382,61962,4685,49513,48903,3633,12887,57710,15667]]]
```

Actual cut solver (construct new Function('cut','delta',source); cut is the physical v, not σ). All known polynomial support checks and exact coefficient arithmetic are identical to the prior sixth solver, with the extra cotree factor w where appropriate. Known denominators at these grids are units: h,d,δ, 1+12σ and the factorial/binomial/integer formulas; no appeal to physical positivity at negative finite-field w cuts is made.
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
let WWARR=U(Z),BB=sub(U(O),WWARR);
function R(x){t[1]=x;let G=Array.from({length:6},()=>Array(8).fill(Z));
for(let j=0;j<E.length;j++){let [a,b]=E[j],d=div(O,t[j]);for(let[u,l]of [[a,1],[b,-1]])if(u)for(let[v,k]of [[a,1],[b,-1]])if(v)G[u-1][v-1]=add(G[u-1][v-1],mul(d,F(l*k)));}
for(let i=0;i<6;i++){G[i][6]=F(sp[i+1]);G[i][7]=F(sm[i+1]);}
for(let i=0;i<6;i++){let q=G[i][i];for(let k=i;k<8;k++)G[i][k]=div(G[i][k],q);for(let j=0;j<6;j++)if(j!==i){let a=G[j][i];for(let k=i;k<8;k++)G[j][k]=sub(G[j][k],mul(a,G[i][k]));}}
let P=[[Z,Z],...G.map(a=>a.slice(6))], Y=E.map(([i,j],k)=>[0,1].map(s=>div(sub(P[i][s],P[j][s]),t[k])));
return det([0,1].flatMap(s=>C.map(r=>[...r.slice(1).map((c,j)=>mul(F(c),Y[j+1][s])),s?F(r[3]):Z])));
}
function val(th){let x=div(mul(WWARR,th),mul(BB,sub(O,th)));return div(R(x),sub(O,th));}

const vv=[1,2,3,4,5,6],vvs=E.map(([a,b])=>vv.map(x=>Number(x===a)-Number(x===b))), SP=sp.slice(1),SM=sm.slice(1), idx=E.map((_,j)=>j);
const choose=(A,n)=>n?A.flatMap((a,j)=>choose(A.slice(j+1),n-1).map(B=>[a,...B])):[[]];
function idet(A){let z=0;function d(j,m,p,s){if(j===A.length){z+=p*s;return;}for(let k=0;k<A.length;k++)if(!(m>>k&1)&&A[j][k]){let n=0;for(let q=k+1;q<A.length;q++)n+=m>>q&1;d(j+1,m|(1<<k),p*A[j][k],n%2?-s:s);}}d(0,0,1,1);return z;}

const pairs=[[6,1],[7,2],[10,4],[11,5],[8,9]], b=(n,k)=>{if(k<0||k>n)return 0n;let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n+1-j)/BigInt(j);return a;};
const facts=[1n];for(let j=1;j<=50;j++)facts.push(facts.at(-1)*BigInt(j));
const key=(x,u,w)=>4096*x+64*u+w;
function addM(R,k,v){if(v)R.set(k,(R.get(k)??0n)+v);}
const Y=[[0,1,0,-53n],[0,1,1,-1n],[1,1,0,1n]].map(([u,_,w,v])=>[u,w,v]), ZS=[[0,0,-50n],[0,1,1n]];
function forest(ef,Q){let R=new Map(),n=6-ef.length;
for(let S of choose(idx.filter(x=>!ef.includes(x)),n)){
 let V=S.map(j=>vvs[j]),a=idet([...V,...ef.map(j=>vvs[j])]);if(!a)continue;let B=a*idet([...V,...Q]);if(!B)continue;
 let T=idx.filter(j=>!S.includes(j)&&!ef.includes(j)),x=Number(T.includes(1)),py=Number(T.includes(6)),pz=Number(T.includes(7)),w=BigInt(B)*(T.includes(5)?2n:1n)*84n**BigInt(2-py-pz);
 for(let [u,y,b] of py?Y:[[0,0,1n]])for(let [_,z,c] of pz?ZS:[[0,0,1n]])addM(R,key(x,u,y+z),w*b*c); }
return [...R].filter(([,z])=>z);}
function mulZ(A,B){let M0=new Map();for(let[k,a]of A)for(let[j,b]of B)addM(M0,j+k,a*b);return [...M0].filter(([,z])=>z);}


const prime=65521, mod=x=>{let y=x%prime;return y<0?y+prime:y}, mulm=(a,b)=>a*b%prime, mm=(...a)=>a.reduce(mulm,1), inv=Array(prime).fill(0);inv[1]=1;for(let i=2;i<prime;i++)inv[i]=mod(-Math.floor(prime/i)*inv[prime%i]);
function pw(a,n){a=mod(a);if(n<0){if(!a)throw Error('pole');a=inv[a];n=-n;}let z=1;while(n){if(n&1)z=mulm(z,a);a=mulm(a,a);n>>=1;}return z;}
const BN=Array.from({length:80},(_,i)=>Array.from({length:i+1},(_,j)=>0));for(let n=0;n<80;n++){BN[n][0]=1;for(let k=1;k<=n;k++)BN[n][k]=mod((BN[n-1]?.[k]??0)+BN[n-1][k-1]);}
const bi=(n,j)=>n>=0?(BN[n]?.[j]??0):mod((j%2?-1:1)*BN[-n+j-1][j]);const fac=Array.from({length:40},()=>1);for(let j=1;j<40;j++)fac[j]=mulm(fac[j-1],j);
function addN(M,k,v){if(v)M.set(k,mod((M.get(k)||0)+v));}
function times(A,B){let R=new Map();for(let [i,a]of A)for(let [j,b]of B)addN(R,i+j,mulm(a,b));return [...R].filter(e=>e[1]);}

function rawU(ef,Q){let M=new Map();for(let S of choose(idx.filter(x=>!ef.includes(x)),6-ef.length)){
 let V=S.map(j=>vvs[j]),a=idet([...V,...ef.map(j=>vvs[j])]);if(!a)continue;
 let b0=a*idet([...V,...Q]);if(!b0)continue;
 let T=idx.filter(e=>!S.includes(e)&&!ef.includes(e)), code=Number(T.includes(1))+2*Number(T.includes(6))+4*Number(T.includes(7))+8*Number(T.includes(2))+16*Number(T.includes(8));addN(M,code,mod(b0*(T.includes(5)?2:1)*(T.includes(3)?cut:1)*(T.includes(9)?wc:1)));}
return [...M].filter(z=>z[1]);}
const wc=mm(mod(delta-8),inv[12]);let FSH=[...pairs.map(a=>rawU(a,[SP,SM])),rawU([3],[SP])],d=mod(delta+12*cut),h=mod(2*cut),jj=mod(mm(mod(2*delta-1),inv[3])+6*cut),g0=mm(mod(delta-2),mod(cut));
const X=2**24,UU=2**18,W=2**12,T=64,G=1, id=inv[d];
let tv=[[T,id],[G,mod(-id)],[0,mod(-h*id)]],uv=[[G,id],[0,mod(-g0*id)]],
 yw=[[UU,1],[W,prime-1],[G,mod(-h*id)],[T,mod(-jj*id)]],
 zw=[[W,1],[T+G,mod(-id)],[2*G,id],[G,mod(h*id)]];
function lift(P){let R=new Map();for(let [b,c]of P){
 let [x,y,z,t,u]=[1,2,4,8,16].map(k=>Number(Boolean(k&b)));
 let A=[[x*X+(2-y-z)*T,c]];
 if(y)A=times(A,yw);if(z)A=times(A,zw);if(t)A=times(A,tv);if(u)A=times(A,uv);for(let [j,v]of A)addN(R,j,v);}
 return [...R].filter(z=>z[1]);}
let Fs=FSH.map(lift),FF=Fs.reduce(times);
function bits(k){return [Math.floor(k/X),Math.floor(k/UU)%64,Math.floor(k/W)%64,Math.floor(k/T)%64,k%64];}

const PW=49,PK=PW*PW, SZ=21*PK;
let blocks=Array.from({length:6},()=>Array.from({length:6},()=>[]));for(let [k,v]of FF){let[n,m,w,p,q]=bits(k);blocks[n][m].push([w*PK+p*PW+q,v]);}
let mom=Array.from({length:11},(_,n)=>mm(cut,fac[n],fac[12-n],inv[11],inv[fac[13]]));
const lookup=a=>Array.from({length:241},(_,i)=>pw(a,i-120)), ds=lookup(d), gs=lookup(d+g0), ts=lookup(-d-g0-h), hs=lookup(h), nhs=lookup(-h);let U16=new Uint16Array(SZ),res=0,at50=0,nnz=0,pairsN=0,now=Date.now(),limit=26000,done=true;
outer:for(let n=0;n<=10;n++)for(let m=0;m<=n;m++){
 if(Date.now()-now>limit){done=false;break outer;}
 U16.fill(0);
 for(let i=Math.max(0,n-5);i<=Math.min(5,n);i++)for(let j=Math.max(0,m-5);j<=Math.min(5,m);j++){
  let L=blocks[i][j],R=blocks[n-i][m-j];if(6*i+j>6*(n-i)+m-j)continue;
  let f=L===R?1:2;pairsN+=L.length*R.length;
  for(let[x,a]of L)for(let[y,b]of R){
   let k=x+y;U16[k]=(U16[k]+f*a*b)%prime;
  }
 }
 const qc=Array.from({length:21},(_,k)=>{let q=0;for(let u=0;u<=n-m;u++){let e=k+u-25+2*m;if(e!==0)q=mod(q+mm(bi(n-m,u),hs[n-m-u+120],inv[mod(e)],gs[e+120]));}return q;});
 for(let v=0;v<SZ;v++)if(U16[v]){
  let k=Math.floor(v/PK),p=Math.floor(v/PW)%PW,q=v%PW,ell=12+n-p;if(ell<0)continue;
  let w=n+m+k-25;if(w>=0)throw Error('star support');
  let c0=mm(U16[v],mom[n],mod(n%2?1:-1),bi(12-m,n-m),ds[-w-1+120],bi(w,ell)), t2=mod(w-ell);
  // sign from G3=-V times L sign (-1)^n; included via n parity above
  let at=mm(qc[k],gs[q+120],ts[w-ell+120]),z=0;
  for(let u=0;u<=n-m;u++){
   let e=k+u-25+2*m,s=-1-q-e;
   if(e>=0)throw Error('primitive e');
   let c=mm(bi(n-m,u),hs[n-m-u+120],inv[mod(e)]);
   
   if(s>=0)z=mod(z+mm(c,bi(w-ell,s),nhs[w-ell-s+120],s%2?prime-1:1));
  }
  at50=mod(at50+mm(c0,at));res=mod(res+mm(c0,z,id));nnz++;
 }
}
return {delta,cut,done,elapsed:Date.now()-now,nnz,pairsN,at50,res};

```

Inner checker (construct new Function('A',source); A is array of [σ,δ*res mod65521]). The two extra fields W/projected are harmless inherited algebraic diagnostics; only R,Rb and offGridNormalized are used here.
```javascript

const p=65521,M=x=>(x%p+p)%p,P=(a,n)=>{if(n<0)return P(P(a,p-2),-n);let z=1;for(a=M(a);n;n>>=1,a=M(a*a))if(n&1)z=M(z*a);return z;};
const B=(n,k)=>{let a=1;for(let i=1;i<=k;i++)a=M(a*(n-i+1)*P(i,-1));return a;};
const y=([x,r])=>M(M(r*P(x,12))*P(1+12*x,11));
const evalp=(q,x)=>q.reduceRight((s,a)=>M(s*x+a),0);
const mul1=(a,x)=>{let b=Array(a.length+1).fill(0);for(let i=0;i<a.length;i++){b[i]=M(b[i]-a[i]*x);b[i+1]=M(b[i+1]+a[i]);}return b;};
const x0=0,x1=M(-1*P(12,-1));
function local(q,c,k,s,n,b){
 let z=0;
 for(let i=0;i<=k;i++){
   let h=0;for(let j=i;j<q.length;j++)h=M(h+M(q[j]*B(j,i))*P(c,j-i));
   z=M(z+M(h*B(n+k-i-1,k-i))*P(M(-b*P(s,-1)),k-i));
 }
 return M(z*P(s,-n));
}
function interp(A){let q=Array(A.length).fill(0);for(let i=0;i<A.length;i++){
 let f=[1],den=1;for(let j=0;j<A.length;j++)if(j!==i){f=mul1(f,A[j][0]);den=M(den*(A[i][0]-A[j][0]));}
 let a=M(y(A[i])*P(den,-1));for(let k=0;k<q.length;k++)q[k]=M(q[k]+a*f[k]);
 }return q;
}
if(A.length!==22)throw Error('need 22 cuts');
const q=interp(A.slice(0,21)),q2=interp(A.slice(1)),R=local(q,x0,11,1,11,12),Rb=M(P(12,-11)*local(q,x1,10,x1,12,1));
if(q.some((x,i)=>x!==q2[i])||evalp(q,A[21][0])!==y(A[21])||M(R+Rb))throw Error('residue check failed');
let W=A.slice(0,21).map(([x],i)=>local(interp(A.slice(0,21).map(([x],j)=>[x,Number(i===j)])),0,11,1,11,12));
if(M(W.reduce((s,w,i)=>M(s+w*A[i][1]),0))!==R)throw Error('linear weights');
return {p,q,R,Rb,W,projected: M(8*R),offGridNormalized:y(A[21])};

```

Outer checker (construct new Function('A',source); A is [δ,R] sorted numerically).
```javascript

const p=65521,M=x=>(x%p+p)%p,P=(a,n)=>{if(n<0)return P(P(a,p-2),-n);let z=1;for(a=M(a);n;n>>=1,a=M(a*a))if(n&1)z=M(z*a);return z;};
const B=(n,k)=>{let a=1;for(let i=1;i<=k;i++)a=M(a*(n-i+1)*P(i,-1));return a;};
const y=([x,r])=>M(r*P(x,22));
const evalp=(q,x)=>q.reduceRight((s,a)=>M(s*x+a),0);
const mul1=(a,x)=>{let b=Array(a.length+1).fill(0);for(let i=0;i<a.length;i++){b[i]=M(b[i]-a[i]*x);b[i+1]=M(b[i+1]+a[i]);}return b;};
const x0=0,x1=M(-1*P(12,-1));
function local(q,c,k,s,n,b){
 let z=0;
 for(let i=0;i<=k;i++){
   let h=0;for(let j=i;j<q.length;j++)h=M(h+M(q[j]*B(j,i))*P(c,j-i));
   z=M(z+M(h*B(n+k-i-1,k-i))*P(M(-b*P(s,-1)),k-i));
 }
 return M(z*P(s,-n));
}
function interp(A){let q=Array(A.length).fill(0);for(let i=0;i<A.length;i++){
 let f=[1],den=1;for(let j=0;j<A.length;j++)if(j!==i){f=mul1(f,A[j][0]);den=M(den*(A[i][0]-A[j][0]));}
 let a=M(y(A[i])*P(den,-1));for(let k=0;k<q.length;k++)q[k]=M(q[k]+a*f[k]);
 }return q;
}

if(A.length!==34 || A.some(([x,r],i)=>x!==i+1))throw Error('need 34 cuts');
const q=interp(A.slice(0,33)),q2=interp(A.slice(1));
if(q.some((x,i)=>x!==q2[i])||evalp(q,A[33][0])!==y(A[33]))throw Error('outer check failed');
if(A[19][1]!==37355)throw Error('prior residue anchor failed');
const chol=Array.from({length:33},(_,i)=>interp(A.slice(0,33).map(([x],j)=>[x,Number(i===j)]))[21]);
if(M(chol.reduce((s,w,i)=>M(s+w*A[i][1]),0))!==q[21])throw Error('residue weights');
return {p,allCoefficients:q,deltaResidue:q[21],physicalSeventh:M(q[21]*P(12,-1)),checkNormalized:y(A[33]),chol};
```
Practical worker-free driver if parallelism unavailable:
```javascript
const A=[];
for(let delta=1;delta<=34;delta++){
 const cuts=Array.from({length:22},(_,i)=>{
  let s=i+1, r=cutSolver(delta*s,delta);
  if(!r.done) throw Error(JSON.stringify(r));
  return [s,(delta*r.res)%65521];
 });
 A.push([delta,innerChecker(cuts).R]);
}
console.log(outerChecker(A));
```
A parallel Node run used seven independent worker threads partitioned by δ modulo 7. The proof does not depend on this execution mode.
