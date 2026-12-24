# Analytic extension of negative scalene aperture to |λ|≥150 at r=.528

Keep the same true scalene tube established for the deep aperture: independently perturb either tip of the right r=.528 source by Euclidean disk radius 10^−7, apex fixed. For every such actual noncollinear source, every input angle, and every finite |λ|≥150, the normalized actual signed score is <−7.9·10^−5(ℓ_1²+ℓ_2²) after apex shift and apex weight normalization. This covers additional 150≤|λ|<1000. Together with the existing core, only 3<|λ|<150 remains unresolved for this tube.

Use [DEEP_LARGE_BOOST.md](DEEP_LARGE_BOOST.md) for actual transverse representative, uniform perturbation loss <.000175 in dispersion, finite quadratic and Cauchy-free cosine remainder. The improvement is to certify a shifted dispersion target before unsquaring rather than divide a quartic residual by worst-case denominators. In right geometry W=T(cosφ+sinφ), A=2−W, P=1−W+(W²−T²)/2, K=k². For δ=.0235, set J=5+δ+5KA, U0=36KA−J²−36K²P, U1=72K+12KJ. Then Δ>δ follows from P U1²−U0²>0 exactly as in the unshifted case: J−6K√P>0 and U1>0. The strictly positive fourth-degree Bernstein coefficients for both k endpoints (.9495,.953) on the rational intervals below prove this inequality for every W, not a point sample. Concavity in k then transfers the target to the actual beta weight. The minima are >.745 and >17.77 respectively (we use exact positivity, not rounded output), so right-source Δ>.0235 and perturbed Δ>.023325.

The exact transverse representative has v<1/150 for |λ|≥150. For all v≤1/150, use |ℓ_i|<3.002v instead of 3.001v. The fourth-root factors and .088 positive cosine remainder stay valid; the latter uses |X|,|Y|<.06 and X²+Y²<.007. The actual finite error remains <31 v²L, L=ℓ_1²+ℓ_2². Thus normalized actual score <−[(.0235−.000175)/16−31/(150²)]L <−7.9e−5 L. As before no asymptotic projection displacement is dropped; the leading quadratic is evaluated on the actual finite projected positions.

## Exact shifted quartic (BigInt; PASS)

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
let Tc=T(Q(528,1000)); let runs=[[-118,0],[0,70],[70,74],[74,76],[76,77],[77,78],[78,79],[79,80],[80,81],[81,82],[82,88],[88,118]], lo=Q(118,100);
test(Q(2).m(Tc.p(2)).lt(lo.p(2)));
function jet(k){let K=k.p(2), A=[Q(2),Q(-1)], P=[o.s(Tc.p(2).v(Q(2))),Q(-1),Q(1,2)], J=add([Q(5).a(Q(235,10000))],sc(A,Q(5).m(K))),g0=add(add(sc(A,Q(36).m(K)),sc(mu(J,J),Q(-1))),sc(P,Q(-36).m(K.p(2)))),g1=add([Q(72).m(K)],sc(J,Q(12).m(K)));return add(mu(P,mu(g1,g1)),sc(mu(g0,g0),Q(-1)))}
function bern(P,l,h){let n=P.length-1;let d=P.map((_,i)=>P.reduce((s,e,j)=>j<i?s:s.a(e.m(Q(c(j,i))).m(l.p(j-i)).m(h.s(l).p(i))),z));return d.map((_,j)=>d.reduce((s,e,i)=>i>j?s:s.a(e.m(Q(c(j,i),c(n,i)))),z))}
let out=[]; for(let k of [klo,khi]){let v=runs.flatMap(([a,b])=>bern(jet(k),Q(a,100),Q(b,100))).reduce(mn);test(Q(0).lt(v));out.push(v.f());}return out
}
console.log(check());
```

## Exact finite error replacement guards (Python; EXIT0)

```python
from fractions import Fraction as Q
q=Q
u=q(1,150)
assert 3/(1-9*u*u)<q('3.002')
assert (1-q(3)*u*u)**4<=1-q(9)*u*u
assert q('1.501')*(1+q('5.5')*u*u)<q('1.502')
assert 2*q('3.002')*u<q('.06') and 2*(2*q('3.002')*u)**2<q('.007')
err=2*q('1.501')*q('5.5')*q('.56')+q('.088')*(4+2*q(49,16)*q('1.502'))*2*q('3.002')**2
assert err<31
assert (q('.0235')-q('.000175'))/16-31*u*u>q('.000079')
print("PASS strengthened finite upper aperture scalar guards")
```
