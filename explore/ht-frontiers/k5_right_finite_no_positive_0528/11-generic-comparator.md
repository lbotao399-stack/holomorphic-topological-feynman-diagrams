# Strict generic small-boost quadratic no-go through right radius .531

The generic normalized quadratic Q is strictly negative for every input angle and every true right-isosceles source 0<r≤.531. This extends the earlier generic-only cutoff .52. Together with the exact generic and finite witnesses at .531575 it brackets the **generic** first-positive infimum in [.531,.531575). Do not apply this lower bound to all finite placements or a Haar statement. No angular grid: one quartic in a single real angular invariant and eight exact Bernstein subintervals.

The generic quadratic is negative definite when Δ=3(1+x+y)²−8(1+x²+y²)>0 for normalized positive weights 1,x,y. For right sources x=k√(1−T cosφ), y=k√(1−T sinφ), k=β(R)√cosh R/β(H), cosh H=cosh²R. Write W=T(cosφ+sinφ), A=2−W, P=1−W+(W²−T²)/2. Then x²+y²=k²A and xy=k²√P. Therefore Δ=−5−5k²A+6k√(A+2√P)+6k²√P. At fixed W the right hand side decreases with T, so use T_cap=T(.531). At fixed T,W the function is concave in k: linear coefficient positive and quadratic coefficient −5A+6√P≤−2A since P≤A²/4 for physical W. This still holds with larger T at fixed physically arisen W, because P decreases; P at enlarged T remains positive for all W (complete the square to get P≥(1−T_cap²)/2). It suffices to test endpoint k values .9495 and .953. For each, set K=k² and define
    U0=36KA−25(1+KA)^2−36K²P,
    U1=132K+60K²A.
The condition Δ>0 is equivalent to U0+U1√P>0, by squaring the positive sides (5+5KA−6K√P≥5+2KA>0). Since U1>0, the sufficient quartic P U1²−U0²>0 implies Δ>0 irrespective of the sign of U0. The quartic is strictly >.19 by minimum exact Bernstein coefficients at both k endpoints on eight intervals covering [−1.18,1.18] and |W|≤sqrt(2)T_cap<1.18.

For r in [.52,.531], use P_R weighted beta integral derivative bound 1/2≤β'/β≤1/[2(1−e^(−2d))]. Then (log k)_R≥.909−.874/(1−.029)>0 since T>.818, 1/sqrt(2−T²)<.874, m_H<.029. At .52, η=e^(R−H) cosh R>.93549, m_R<.099723,m_H>.02877, and Catalan J bounds give k>.9495. On the whole interval η increases (previous exact η derivative proof for r≥.48) and η(.531)<.938. Upper J ratio by U(m_R(.531))/L(.029), giving k<.953. The exact standalone BigInt directed audit follows; it passed both strict .19 gates (display approximations .192431598 and 16.75951871 are not the guards).

```javascript
function check(){const abs=x=>x<0n?-x:x;function gcd(a,b){a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a}
class R{constructor(n,d=1n){n=BigInt(n);d=BigInt(d);let g=gcd(n,d);this.n=n/g*(d<0n?-1n:1n);this.d=abs(d)/g}
a(o){return new R(this.n*o.d+o.n*this.d,this.d*o.d)} s(o){return new R(this.n*o.d-o.n*this.d,this.d*o.d)}
m(o){return new R(this.n*o.n,this.d*o.d)} v(o){return new R(this.n*o.d,this.d*o.n)}
p(k){return k<0?new R(this.d**BigInt(-k),this.n**BigInt(-k)):new R(this.n**BigInt(k),this.d**BigInt(k))}
lt(o){return this.n*o.d<o.n*this.d} f(){return Number(this.n)/Number(this.d)}}
let Q=(n,d)=>new R(n,d),o=Q(1),z=Q(0),D=1n<<112n;
function test(x){if(!x)throw Error('assert')}

const mn=(a,b)=>a.lt(b)?a:b, c=(n,k)=>k==0?1:n*c(n-1,k-1)/k;
let add=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||z).a(b[i]||z)),sc=(a,s)=>a.map(x=>x.m(s)),mu=(a,b)=>a.reduce((p,x,i)=>add(p,[...Array(i).fill(z),...sc(b,x)]),[]);
let T=r=>Q(2).m(r).v(o.a(r.p(2))),C=r=>o.a(r.p(2)).v(o.s(r.p(2))),L=m=>o.s(m.v(Q(4))).s(Q(5,128).m(m.p(2))).s(Q(7,512).m(m.p(3)).v(o.s(m))), U=m=>o.s(m.v(Q(4))).s(Q(5,128).m(m.p(2)));
let r0=Q(52,100),r1=Q(531,1000),rl=T(r0),TT=T(r1);
test(Q(818,1000).lt(rl)&&TT.lt(Q(831,1000)));
test(o.lt(Q(874,1000).p(2).m(Q(2).s(Q(831,1000).p(2)))));
test(Q(874,1000).v(Q(971,1000)).lt(Q(909,1000)));
let eh=Q(5895,1000),ehl=Q(589,100), m=Q(2877,100000), M=Q(99723,1000000), mhigh=Q(29,1000);
test(C(r0).p(2).lt(eh.a(eh.p(-1)).v(Q(2)))&&ehl.a(ehl.p(-1)).v(Q(2)).lt(C(r0).p(2)));
test(m.lt(eh.p(-2))&&ehl.p(-2).lt(mhigh));
test(o.s(r0).v(o.a(r0)).p(2).lt(M));
let eta0=Q(93549,100000),eta1=Q(938,1000);let v0=o.a(rl).v(eta0).s(o),v1=o.a(TT).v(eta1).s(o);
test(z.lt(v0)&&z.lt(v1)&&o.s(C(r0).p(-4)).lt(v0.p(2))&&v1.p(2).lt(o.s(C(r1).p(-4))));
let klo=Q(9495,10000),khi=Q(953,1000);
test(klo.p(2).lt(eta0.m(L(M).v(U(m)).p(2))));
test(eta1.m(U(o.s(r1).v(o.a(r1)).p(2)).v(L(mhigh)).p(2)).lt(khi.p(2)));
let runs=[[-118,0],[0,70],[70,76],[76,78],[78,80],[80,82],[82,88],[88,118]], lo=Q(118,100);
test(Q(2).m(TT.p(2)).lt(lo.p(2)));
function jet(k){let K=k.p(2), A=[Q(2),Q(-1)], P=[o.s(TT.p(2).v(Q(2))),Q(-1),Q(1,2)], B=add([o],sc(A,K)),g0=add(add(sc(A,Q(36).m(K)),sc(mu(B,B),Q(-25))),sc(P,Q(-36).m(K.p(2)))),g1=add([Q(132).m(K)],sc(A,Q(60).m(K.p(2))));return add(mu(P,mu(g1,g1)),sc(mu(g0,g0),Q(-1)))}
function bern(P,l,h){let n=P.length-1;let d=P.map((_,i)=>P.reduce((s,e,j)=>j<i?s:s.a(e.m(Q(c(j,i))).m(l.p(j-i)).m(h.s(l).p(i))),z));return d.map((_,j)=>d.reduce((s,e,i)=>i>j?s:s.a(e.m(Q(c(j,i),c(n,i)))),z))}
let out=[]; for(let k of [klo,khi]){let v=runs.flatMap(([a,b])=>bern(jet(k),Q(a,100),Q(b,100))).reduce(mn);test(Q(19,100).lt(v));out.push(v.f());}return out
}
console.log(check());
```
