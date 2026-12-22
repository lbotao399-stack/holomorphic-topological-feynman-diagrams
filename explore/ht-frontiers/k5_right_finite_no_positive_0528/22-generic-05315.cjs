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
let r0=Q(531,1000),r1=Q(53150,100000),rl=T(r0),TT=T(r1);
test(Q(818,1000).lt(rl)&&TT.lt(Q(831,1000)));
test(o.lt(Q(874,1000).p(2).m(Q(2).s(Q(831,1000).p(2)))));
test(Q(874,1000).v(Q(971,1000)).lt(Q(909,1000)));
let eh=Q(6214126,1000000),ehl=Q(589,100), m=Q(258964,10000000), M=Q(93841579,1000000000), mhigh=Q(29,1000);
test(C(r0).p(2).lt(eh.a(eh.p(-1)).v(Q(2)))&&ehl.a(ehl.p(-1)).v(Q(2)).lt(C(r0).p(2)));
test(m.lt(eh.p(-2))&&ehl.p(-2).lt(mhigh));
test(o.s(r0).v(o.a(r0)).p(2).lt(M));
let eta0=Q(9378839,10000000),eta1=Q(9381,10000);let v0=o.a(rl).v(eta0).s(o),v1=o.a(TT).v(eta1).s(o);
test(z.lt(v0)&&z.lt(v1)&&o.s(C(r0).p(-4)).lt(v0.p(2))&&v1.p(2).lt(o.s(C(r1).p(-4))));
let klo=Q(951564,1000000),khi=Q(953,1000);
test(klo.p(2).lt(eta0.m(L(M).v(U(m)).p(2))));
test(eta1.m(U(o.s(r1).v(o.a(r1)).p(2)).v(L(mhigh)).p(2)).lt(khi.p(2)));
let runs=[[-1180,0],[0,700],[700,740],[740,760],[760,764],[764,768],[768,772],[772,776],[776,780],[780,790],[790,800],[800,810],[810,820],[820,880],[880,1180]], lo=Q(118,100);
test(Q(2).m(TT.p(2)).lt(lo.p(2)));
function jet(k){let K=k.p(2), A=[Q(2),Q(-1)], P=[o.s(TT.p(2).v(Q(2))),Q(-1),Q(1,2)], B=add([o],sc(A,K)),g0=add(add(sc(A,Q(36).m(K)),sc(mu(B,B),Q(-25))),sc(P,Q(-36).m(K.p(2)))),g1=add([Q(132).m(K)],sc(A,Q(60).m(K.p(2))));return add(mu(P,mu(g1,g1)),sc(mu(g0,g0),Q(-1)))}
function bern(P,l,h){let n=P.length-1;let d=P.map((_,i)=>P.reduce((s,e,j)=>j<i?s:s.a(e.m(Q(c(j,i))).m(l.p(j-i)).m(h.s(l).p(i))),z));return d.map((_,j)=>d.reduce((s,e,i)=>i>j?s:s.a(e.m(Q(c(j,i),c(n,i)))),z))}
let out=[]; for(let k of [klo,khi]){let v=runs.flatMap(([a,b])=>bern(jet(k),Q(a,1000),Q(b,1000))).reduce(mn);test(Q(8,100).lt(v));out.push(v.f());}return out
}
console.log(check());
