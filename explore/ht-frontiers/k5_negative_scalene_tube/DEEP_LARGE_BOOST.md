# Strict negative deep-aperture tube for actual scalene perturbations near onset

Reference is the true right source at r=.528 with apex fixed at disk origin. Move either outer tip independently by Euclidean disk distance at most ε=10^−7. For every such actual source, every input spatial rotation and every finite transverse boost 0<v≤.001, the exact normalized signed score obeys S<−5×10^−5(ℓ_1²+ℓ_2²), after apex axial shift and apex weight normalization. Thus this proves an angular aperture of strict negative placements for an open genuine scalene source tube, not all finite placements and not a Haar statement. The transverse representative covers all placements whose apex null shear |λ|≥1000, because v^−1−v=|λ|. The squared-tilt factor explicitly accounts for asymptotically vanishing raw score. The shapes remain noncollinear because true triangle inequalities have strict gaps at the reference, or directly the determinant of the two disk tangent directions remains nonzero at radius changes of 10^−7.

## Exact uniform generic margin at the right reference

Use the exact right generic dispersion comparator with W=T(cosφ+sinφ), A=2−W, P=1−W+(W²−T²)/2, K=k². Delta = −5−5KA+6k sqrt(A+2sqrt P)+6K sqrt P. The same k envelope hold, and at fixed T=T(.528) exact univariate Bernstein minimum for the positive quartic L=P U1²−U0² is >60 on the entire W range at both k extremes; code below. Here U0=36KA−25(1+KA)²−36K²P, U1=132K+60K²A. Since A≤3.18, sqrt P≤1.59, |U0|<U1 sqrt P from L>0, first unsquaring gives U0+U1 sqrt P>60/(2·1.59·(132+60·3.18))>60/1040. Second unsquaring denominator satisfies 6k sqrt(A+2sqrt P)+5+5KA−6K sqrt P<37, so Delta>.0015. Concavity in k makes the endpoint lower bound uniform. This is a strict all-angle generic margin.

## Perturbed leading weights and finite actual correction

Cayley map is <10 Lipschitz on |source|<.533, Re Cayley>.304. All true side distances are >1; true hyperbolic movements for tip-to-apex and tip-to-tip at most 3ε and 6ε. Since |(logβ)'|≤2/3 for d>1, each apex-normalized leading generic weight w_i=β(opposite side)/[β(opposite apex side)·sqrt(Re Cayley)] changes in log by <23ε, hence in absolute value by <35ε, uniformly in input rotation. Reference w_i<1.5, perturbed ≤1.501. Derivatives of the dispersion Delta=3(1+w1+w2)²−8(1+w1²+w2²) have modulus <25 for both weights on this range, giving perturbed Delta>.0013. The matrix of minus twice the generic quadratic has trace 2 and determinant Delta/4; therefore when evaluated on the TRUE finite actual l values its score is ≤−Delta L/16.

For these perturbed sources the exact transverse representative has Cayley P_i≤11, |B_i|≤1.5, |ℓ_i|≤3.001v. Relative fourth-root correction differs from 1 by ≤5.5v² as in the robust positive witness but independent of angle. The apex factor is normalized away; each of the two tip quadratic forms has spectral norm <.56, so the weight correction costs at most 2·1.501·5.5·.56 v² L. The positive cosh remainder is ≤.088(X²+Y²)² (elementary positive fourth-order cosh product bound for |X|,|Y|≤.06). Here X²+Y²≤2L for apex and ≤(7/4)L for tips. Finite tip weights <1.502, and L≤2·3.001²v². Thus total error ≤31v² L, proving the strict margin. All formulas retain actual physical twists and sign; no replacement of l by first-order projections has been made in the finite quadratic.

## Exact univariate comparator (BigInt)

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
let Tc=T(Q(528,1000)); let runs=[[-118,0],[0,70],[70,76],[76,78],[78,80],[80,82],[82,88],[88,118]], lo=Q(118,100);
test(Q(2).m(Tc.p(2)).lt(lo.p(2)));
function jet(k){let K=k.p(2), A=[Q(2),Q(-1)], P=[o.s(Tc.p(2).v(Q(2))),Q(-1),Q(1,2)], B=add([o],sc(A,K)),g0=add(add(sc(A,Q(36).m(K)),sc(mu(B,B),Q(-25))),sc(P,Q(-36).m(K.p(2)))),g1=add([Q(132).m(K)],sc(A,Q(60).m(K.p(2))));return add(mu(P,mu(g1,g1)),sc(mu(g0,g0),Q(-1)))}
function bern(P,l,h){let n=P.length-1;let d=P.map((_,i)=>P.reduce((s,e,j)=>j<i?s:s.a(e.m(Q(c(j,i))).m(l.p(j-i)).m(h.s(l).p(i))),z));return d.map((_,j)=>d.reduce((s,e,i)=>i>j?s:s.a(e.m(Q(c(j,i),c(n,i)))),z))}
let out=[]; for(let k of [klo,khi]){let v=runs.flatMap(([a,b])=>bern(jet(k),Q(a,100),Q(b,100))).reduce(mn);test(Q(60).lt(v));out.push(v.f());}return out
}
console.log(check());
```

## Exact rounded scalar guards, independently replayed

```python
from fractions import Fraction as Q
r=Q('.528'); eps=Q(1,10**7); d=Q('.533')
assert r+eps<d and 2*(r-eps)>1 and 2*(Q('1.4')*r-2*eps)>1
assert 2/(1-d*d)<3 and 2/(1-d)**2<10 and (1-d)/(1+d)>Q('.304')
assert Q('1.4')**2<2
assert 6+10/(2*Q('.304'))<23
assert Q('1.5')*23/(1-23*eps)<35
assert Q('1.5')+35*eps<Q('1.501')
assert max(6*(1+2*Q('1.501')),16*Q('1.501'))<25
A=Q('3.18'); P=Q('1.59')
assert 2*P*(132+60*A)<1040
assert 36*(2*A)<Q('15.2')**2
assert Q('15.2')+5+5*A<37
assert Q(60,1040*37)>Q('.0015')
assert Q('.0015')-2*25*35*eps>Q('.0013')
assert ((1+d)/(1-d))**2<11 and 2*d/(1-d*d)<Q('1.5')
assert Q('1.501')*(1+Q('5.5')*Q('.001')**2)<Q('1.502')
err=2*Q('1.501')*Q('5.5')*Q('.56')+Q('.088')*(4+2*Q(49,16)*Q('1.502'))*2*Q('3.001')**2
assert err<31
assert Q('.0013')/16-31*Q('.001')**2>Q(5,10**5)
print("PASS near-onset true scalene deep-aperture margin")
```
