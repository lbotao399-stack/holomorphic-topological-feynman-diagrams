# Exact positive finite boost strip at right source r=.531572831

For the true right-isosceles canonical source at r=531572831/10^9, fix input stereographic rotation u=41413/10^6 and transverse exterior orientation z=i. At v=10^−7 the finite normalized signed score has a rigorous lower >5.6984337×10^−10 (floor of the directed guard in units 10^−17 is 56984337); the generic normalized lower exceeds 5.6991247×10^−10 (floor 56991247). Exact replay below. Beyond a single boost, every physical finite 0<v≤10^−6 with this source and orientation has normalized score >4.7×10^−10. No claim of radius optimality, opening interval, or full Haar sign.

## Finite correction

In the exact transverse representative write q_i=|Cayley_i|², B_i=Im Cayley_i, and g=ℓ_F>0. Here q_i<11 and |B_i|<1.5 follow respectively from ((1+r)/(1−r))²<11 and sinh R=2r/(1−r²)<1.5. At 0<v≤.001, define h_i by ℓ_i/(2v)=B_i h_i. From atanh(x)/x between 1 and 1+x²/[3(1−x²)], and its exact argument x=2vB_i/(1+v²q_i), we get 1−11v²≤h_i≤1+3.001v². Indeed x²≤9v² and 3/(1−9·10^−6)<3.001. The limiting slope s0=B_M/B_F lies strictly between .509 and .510 by rational checker. Thus |s(v)−s0|≤.53·14.001v²/(1−11v²)<8v², both slopes in [.50,.53], and g≤3v/(1−9v²)<3.001v.

The exact relative finite weights are w_i (K_i/K_0)^(1/4), where K_i=(1+v²q_i)^2−4v²B_i² and K_0=(1+v²)^2. Since K_i≥1−9v²≥(1−3v²)^4 and K_i^(1/4)≤1+5.5v², the ratio differs from 1 by at most 5.5v². For the lower use (1−3v²)/sqrt(1+v²)≥(1−3v²)(1−v²/2)≥1−3.5v². The unperturbed apex-normalized tip weights w_i are <1.5 (since k≤1), and apex exactly 1.

Normalize signed score by the positive apex weight and by g². Each leading q_i(s) quadratic on [.50,.53] has magnitude <.7 and derivative abs <1.1. By rewriting cosh X cosh Y as average of two coshes, the normalized difference between each finite score and its quadratic is <g²: each individual cosh remainder is nonnegative and ≤(1.5g)^4/20 (arguments bounded by 1.5g<.005). The difference of the average of two such nonnegative remainders and the third such remainder is bounded by their common bound. Therefore the full normalized discrepancy from the generic leading value is strictly less than
    [(1+2·1.5)·1.1·8 + 2·1.5·5.5·.7 + 4.002·3.001²] v² <90 v².
For v≤10^−6 this gives the stated positive margin. For strictly positive v normalization is legitimate even as the unnormalized score tends to zero.

Exact rational replay for the endpoint, using the same 112-bit square-root guards and J series as the old witness:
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
let [kl,kh]=root(K.v(K0));return [x,root(kl.v(A))[0],root(kh.v(A))[1],B,A]}
let [xL,dlL,dhL,BL,AL]=data(z.s(r.m(c)),r.m(ss)),[xF,dlF,dhF,BF,AF]=data(r.m(ss),r.m(c));
let [loL,hiL]=at(xL),[glo,ghi]=at(xF),a=loL.v(ghi),b=hiL.v(glo);
test(Q(1,2).lt(a)&&b.lt(Q(53,100))&&ghi.lt(Q(2,1000)));
let q0=s=>Q(-1).a(Q(3).m(s)).s(s.p(2)).v(Q(2));
let qF=s=>o.s(s).s(s.p(2)).v(Q(2)),qM=s=>s.p(2).s(s).s(o).v(Q(2));
let qf=qF(b).s(ghi.p(2)),qm=qM(a).s(ghi.p(2));test(z.lt(qf)&&qm.lt(z));
let eR=o.a(r).v(o.s(r)),C=o.a(r.p(2)).v(o.s(r.p(2))),H=C.p(2),[sl,sh]=root(H.p(2).s(o)),elo=H.s(sh),ehi=H.s(sl);test(z.lt(elo)&&elo.lt(ehi));
let betaHi=root(eR.m(ehi))[1].m(j(eR.p(-2))[1]).v(j(ehi.p(2))[0]);
let pair=dlF.m(qf).a(dhL.m(qm));test(pair.lt(z));
let guard=q0(a).s(ghi.p(2)).a(betaHi.m(pair));
let s=BL.v(BF);test(Q(509,1000).lt(s)&&s.lt(Q(510,1000)));let pf=qF(s),pm=qM(s),pairG=root(o.v(AF))[0].m(pf).a(root(o.v(AL))[1].m(pm)),gG=q0(s).a(betaHi.m(pairG));
test(z.lt(pf)&&pm.lt(z)&&pairG.lt(z));
test(Q(56,100000000000).lt(guard)&&Q(56,100000000000).lt(gG));return {guard:(guard.n*10n**17n/guard.d).toString(),generic:(gG.n*10n**17n/gG.d).toString(),s:s.f(),g:ghi.f()}}
console.log(check());
```
