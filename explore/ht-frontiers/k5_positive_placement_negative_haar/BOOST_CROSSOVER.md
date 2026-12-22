# Joint finite-tilt series and sharp crossover at the right witness

At r=.531572831 and input stereographic rotation u=.041413, exterior orientation z=i, define F(y) as the normalized signed score (apex weight times squared far projected displacement stripped), with y=v². Exact rational directed coefficient bounds are
    5.699·10^−10 < F(0) < 5.700·10^−10,
    −1.20034 < F′(0) < −1.20032.
Using analytic remainder below yields F>4.4×10^−13 for every physical 0<v≤21.78×10^−6, F<0 at v=21.80×10^−6, and F′<0 for 0≤y≤10^−6. Hence a unique zero in that narrow interval along this exact ray within 0<v≤.001. The normalized margin decreases rather than increases; controlling actual joint derivatives enlarges the previous positive interval >21-fold. This is not uniform over the tiny scalene tube and not a statement about other placements or Haar sign.

At each tip use the right witness quantities B_i=Im Cayley with sign convention and P_i=|Cayley|². Put
    h_i(y)=[1+yP_i]^−1 f(4y B_i²/[1+yP_i]^2),
    f(q)=Σ_{n≥0}q^n/(2n+1).
Then ℓ_i=2vB_i h_i, s=(B_M/B_F) h_M/h_F, G=ℓ_F²=4B_F² y h_F². Let K_i=(1+yP_i)^2−4yB_i², K_0=(1+y)^2, ν_i=w_i(K_i/K_0)^(1/4), with ν_apex=1. The normalized cosh score at each mark has exact expansion q_i(s)+G p_i(s)+..., using the apex/far/median quadratic and quartic polynomials already given in the slope notes. At y=0, h_i′=−P_i+(4/3)B_i², ν_i′/w_i=(P_i−1)/2−B_i², and s′=s(0)(h_M′−h_F′). Consequently the exact derivative is the sum of slope motion s′Σw_i q_i′, genuine quartic 4B_F²Σw_i p_i, and weight motion Σν_i′q_i. The directed intervals center near −.00413911, +.01839147, and −1.21458240 respectively.

For analytic control take complex |y|≤.01. The exact source has B_i<.8, P_i<11, and w_M<.397,w_F<.984. Thus |4yB_i²/(1+yP_i)^2|<.033, |f−1|<.012, |h_i|<1.163, |h_F|>.89, |s|<.667, |G|<.035. Also |K_i−1|<.258, so the relevant fourth root branches exist throughout and |(K_i/K_0)^(1/4)|<1.07. Write each normalized score as an exact cosine power series, using the cosh product average at linear arguments in s times sqrt(G); each linear argument factor has modulus <2.51. The sum of two absolute remainder contributions gives |S_i/G|≤(2.51)^2/[1−(2.51)^2·.035/12]. This covers the analytic quotient even at y=0, without choosing a square-root branch for G, since powers are integral. With the true weight bounds the total analytic F has modulus <24. Cauchy gives |a_n|≤24·100^n and remainder |F−F(0)−yF′(0)|≤240000 y²/(1−100y). The derivative tail is <2400[(1−100y)^−2−1]≤.481 for y≤10^−6, hence strict decrease. Scalar guards also verify the two signs with exact rational arithmetic.

## Directed coefficient checker (exact BigInt)

```javascript
function check(){
const abs=x=>x<0n?-x:x;function gcd(a,b){a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a}
class R{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);let g=gcd(n,d);this.n=n/g*(d<0n?-1n:1n);this.d=abs(d)/g}
a(o){return new R(this.n*o.d+o.n*this.d,this.d*o.d)} s(o){return new R(this.n*o.d-o.n*this.d,this.d*o.d)}
m(o){return new R(this.n*o.n,this.d*o.d)} v(o){return new R(this.n*o.d,this.d*o.n)}
p(k){return k<0?new R(this.d**BigInt(-k),this.n**BigInt(-k)):new R(this.n**BigInt(k),this.d**BigInt(k))}
lt(o){return this.n*o.d<o.n*this.d} f(){return Number(this.n)/Number(this.d)}}
let Q=(n,d)=>new R(n,d),o=Q(1),z=Q(0),D=1n<<112n;
function test(x){if(!x)throw Error('assert')}
function root(q){let n=q.n*D*D/q.d;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)break;x=y}return [Q(x,D),Q(x+1n,D)]}
function at(x){let p=x.a(x.p(3).v(Q(3)));return [p,p.a(x.p(5).v(Q(5).m(o.s(x.p(2)))))]}
function j(m){let S=o,c=o,M=o;for(let k=1;k<=12;k++){c=c.m(Q(2*k-3,2*k));M=M.m(Q(2*k+1,2*k+4));S=S.a(c.m(M).m(m.p(k)))}return [S.s(m.p(13).v(o.s(m))),S]}
let r=Q(531572831,1000000000),u=Q(41413,1000000),v=Q(1,10000000);
let c=o.s(u.p(2)).v(o.a(u.p(2))),ss=Q(2).m(u).v(o.a(u.p(2))),K0=o.a(v.p(2)).p(2);
function data(a,b){let d=o.a(a).p(2).a(b.p(2)),A=o.s(r.p(2)).v(d),B=Q(2).m(b).v(d),P=o.s(a).p(2).a(b.p(2)).v(d);
let den=o.a(v.p(2).m(P)),num=Q(2).m(v).m(B),K=den.p(2).s(num.p(2)),x=num.v(den);
let [kl,kh]=root(K.v(K0));return [x,root(kl.v(A))[0],root(kh.v(A))[1],B,A,P]}
let [xL,dlL,dhL,BL,AL,PL]=data(z.s(r.m(c)),r.m(ss)),[xF,dlF,dhF,BF,AF,PF]=data(r.m(ss),r.m(c));
let [loL,hiL]=at(xL),[glo,ghi]=at(xF),a=loL.v(ghi),b=hiL.v(glo);
test(Q(1,2).lt(a)&&b.lt(Q(53,100))&&ghi.lt(Q(2,1000)));
let q0=s=>Q(-1).a(Q(3).m(s)).s(s.p(2)).v(Q(2));
let qF=s=>o.s(s).s(s.p(2)).v(Q(2)),qM=s=>s.p(2).s(s).s(o).v(Q(2));
let qf=qF(b).s(ghi.p(2)),qm=qM(a).s(ghi.p(2));test(z.lt(qf)&&qm.lt(z));
let eR=o.a(r).v(o.s(r)),C=o.a(r.p(2)).v(o.s(r.p(2))),H=C.p(2),[sl,sh]=root(H.p(2).s(o)),elo=H.s(sh),ehi=H.s(sl);test(z.lt(elo)&&elo.lt(ehi));
let betaHi=root(eR.m(ehi))[1].m(j(eR.p(-2))[1]).v(j(ehi.p(2))[0]);
let pair=dlF.m(qf).a(dhL.m(qm));test(pair.lt(z));
let guard=q0(a).s(ghi.p(2)).a(betaHi.m(pair));
let s=BL.v(BF),pf=qF(s),pm=qM(s),pairG=root(o.v(AF))[0].m(pf).a(root(o.v(AL))[1].m(pm)),gG=q0(s).a(betaHi.m(pairG));
test(z.lt(pf)&&pm.lt(z)&&pairG.lt(z));
test(Q(56,100000000000).lt(guard)&&Q(56,100000000000).lt(gG));const betaLo=root(eR.m(elo))[0].m(j(eR.p(-2))[0]).v(j(elo.p(2))[1]);
let lL=root(o.v(AL)),lF=root(o.v(AF));
let wL=[betaLo.m(lL[0]),betaHi.m(lL[1])],wF=[betaLo.m(lF[0]),betaHi.m(lF[1])];
let add=(a,b)=>[a[0].a(b[0]),a[1].a(b[1])],ct=x=>[x,x],scale=(a,b)=>b.lt(z)?[a[1].m(b),a[0].m(b)]:[a[0].m(b),a[1].m(b)];
test(wL[1].lt(Q(397,1000))&&wF[1].lt(Q(984,1000)));test(BL.lt(Q(8,10))&&BF.lt(Q(8,10))&&s.lt(Q(51,100))&&PL.lt(Q(11))&&PF.lt(Q(11)));
let q=[q0(s),qF(s),qM(s)];
let dq=[Q(3).s(Q(2).m(s)).v(Q(2)),Q(-1).s(Q(2).m(s)).v(Q(2)),Q(2).m(s).s(o).v(Q(2))];
let poly=cs=>cs.reduceRight((p,x)=>p.m(s).a(Q(x)),z).v(Q(48));
let p=[poly([-5,33,-54,33,-5]),poly([2,-4,15,-13,-5]),poly([-5,-13,15,-4,2])];
let mix=a=>add(ct(a[0]),add(scale(wF,a[1]),scale(wL,a[2])));
let d=(P,B)=>P.s(o).v(Q(2)).s(B.p(2));
let sy=s.m(PL.s(PF).m(Q(-1)).a(Q(4,3).m(BL.p(2).s(BF.p(2)))));
let t1=scale(mix(dq),sy),t2=scale(mix(p),Q(4).m(BF.p(2))),t3=add(scale(wF,d(PF,BF).m(q[1])),scale(wL,d(PL,BL).m(q[2])));
let slope=add(t1,add(t2,t3)),value=mix(q);
test(Q(-121,100).lt(slope[0])&&slope[1].lt(Q(-119,100)));
test(Q(5699,10n**13n).lt(value[0])&&value[1].lt(Q(5700,10n**13n)));
let pr=(a,n=1000000000000000n)=>a.map(x=>(x.n*n/x.d).toString());
return {slope:pr(slope),t1:pr(t1),t2:pr(t2),t3:pr(t3),value:pr(value)}}
console.log(check());
```

## Exact analytic scalar checks (standalone, EXIT0)

```python
from fractions import Fraction as Q
q=Q
assert q('.0256')/q('.89')**2<q('.033')
assert 1/(q('.89')*q('.967'))<q('1.163')
assert q('.033')/(3*q('.967'))<q('.012')
assert q('.988')/q('1.11')>q('.89')
assert q('.51')*q('1.163')/q('.89')<q('.667')
assert 4*q('.8')**2*q('.01')*q('1.163')**2<q('.035')
assert 2*q('.11')+q('.11')**2+q('.0256')<q('.258')
assert q('1.258')/q('.99')**2<q('1.07')**4
M=q('2.51')
assert (1+q('1.07')*(q('.984')+q('.397')))*M*M/(1-M*M*q('.035')/12)<24
R=lambda y:240000*y*y/(1-100*y)
y=q(2178,10**8)**2
assert q(5699,10**13)-q('1.20034')*y-R(y)>q(44,10**14)
y=q(2180,10**8)**2
assert q(5700,10**13)-q('1.20032')*y+R(y)<0
assert 2400*((1-100*q(1,10**6))**-2-1)<q('.481')
print('PASS exact Cauchy remainder and wider finite boost crossover guards')
```
