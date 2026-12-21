const text = (value) => console.log(value);
function pfAudit() {
const Z=[0n],O=[1n],X=[0n,1n];const tr=a=>{while(a.length>1&&a.at(-1)===0n)a.pop();return a};const pz=a=>a.length===1&&a[0]===0n;function gcd(a,b){return b?gcd(b,a%b):a<0n?-a:a};function cn(a){return a.reduce((s,x)=>gcd(s,x),0n)}function prim(a){let c=cn(a);if(!c)return Z; if(a.at(-1)<0n)c=-c;return a.map(x=>x/c)}const add=(a,b)=>tr(Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]??0n)+(b[i]??0n)));const neg=a=>a.map(x=>-x);const sc=(a,n)=>tr(a.map(x=>x*n));const sub=(a,b)=>add(a,neg(b));function mul(a,b){let c=Array(a.length+b.length-1).fill(0n);a.forEach((x,i)=>b.forEach((y,j)=>c[i+j]+=x*y));return tr(c)}function pg(a,b){if(pz(b))return prim(a);let r=a.slice();while(r.length>=b.length&&!pz(r)){let k=r.length-b.length;r=prim(sub(sc(r,b.at(-1)),Array(k).fill(0n).concat(sc(b,r.at(-1)))));}return pg(b,r);}function divp(a,b){let r=a.slice(),q=Array(Math.max(1,a.length-b.length+1)).fill(0n);while(r.length>=b.length&&!pz(r)){let k=r.length-b.length;let c=r.at(-1)/b.at(-1);if(r.at(-1)%b.at(-1)!==0n)throw Error("bad division");q[k]=c;r=sub(r,Array(k).fill(0n).concat(sc(b,c)));}if(!pz(r))throw Error("nonexact");return tr(q);}
function F(a,b=O){if(pz(a))return [Z,O];let g=pg(a,b),c=gcd(cn(a),cn(b));a=divp(a,g).map(x=>x/c);b=divp(b,g).map(x=>x/c);if(b.at(-1)<0n){a=neg(a);b=neg(b)}return [a,b];}
const R=(n,d=1)=>F([BigInt(n)],[BigInt(d)]),h=F(X), P=(a,b)=>F(add(mul(a[0],b[1]),mul(b[0],a[1])),mul(a[1],b[1])), M=(a,b)=>F(mul(a[0],b[0]),mul(a[1],b[1])), S=(a,b)=>P(a,[neg(b[0]),b[1]]),Q=(a,b)=>F(mul(a[0],b[1]),mul(a[1],b[0])), d0=a=>a.length===1?Z:a.slice(1).map((x,i)=>x*BigInt(i+1)), D=a=>F(sub(mul(d0(a[0]),a[1]),mul(a[0],d0(a[1]))),mul(a[1],a[1]));const sh=a=>a.map(x=>x.map(String));function eq(a,b){if(!pz(S(a,b)[0]))throw Error(JSON.stringify([sh(a),sh(b)]));}
const x=S(h,R(1)),d=Q(M(h,S(h,R(5))),x), d4=P(d,R(4)),k=Q(D(d),R(2)),l=Q(S(R(0),k),M(d,d4)),r=Q(R(1),M(R(2),x)),q=Q(M(h,S(R(9),h)),M(R(2),M(M(x,x),M(d,d4))));
const a0=Q(P(S(M(h,R(5)),M(h,h)),R(4)),R(4)),b0=Q(x,R(4)),a=P(P(D(a0),M(b0,k)),r),b=P(P(D(b0),M(a0,l)),q),c=P(D(a),M(b,k)),f=P(D(b),M(a,l)),delta=S(M(a,f),M(b,c));
eq(delta,F([-15n,-112n,72n,-28n,3n],[0n,0n,640n,32n,-192n,32n]));
const cp=P(D(c),M(f,k)),fp=P(D(f),M(c,l)),v=Q(S(M(cp,f),M(fp,c)),delta),w=Q(D(delta),delta);
const tw=a=>S(D(a),Q(a,M(R(2),h))), A=P(h,R(1)),A1=tw(A),A2=tw(A1),A3=tw(A2), G=S(S(A3,M(w,A2)),M(v,A1));
const ev=(a,t)=>a.reduceRight((s,x)=>s*t+x,0n);function val(a,t){return F([ev(a[0],BigInt(t))],[ev(a[1],BigInt(t))]);}
function residue(a,t){return val(M(a,S(h,R(t))),t);}
eq(residue(l,0),R(-1,8));eq(residue(l,5),R(-1,8));eq(residue(q,5),R(1,8));eq(val(l,1),R(-1,8));eq(val(q,1),R(1,4));eq(val(M(k,M(x,x)),1),R(2));eq(val(M(r,x),1),R(1,2));
eq(F([k[0].at(-1)],[k[1].at(-1)]),R(1,2));const hl=M(M(h,h),l);eq(F([hl[0].at(-1)],[hl[1].at(-1)]),R(-1,2));
eq(P(q,M(h,l)),Q(R(-1),M(R(2),S(h,R(5)))));
const N=[-15n,-112n,72n,-28n,3n], H=[-4n,-1n,1n]; if(pg(N,d0(N)).length!==1||pg(N,H).length!==1)throw Error('cyclic roots fail');
eq(G,F([-225n,-2710n,8436n,-8518n,5790n,-2170n,380n,-26n,3n],mul([0n,0n,0n,2n],mul([-1n,1n],mul([-5n,1n],mul(H,N))))));
return {G:sh(G), delta:sh(delta)};
}
console.log(JSON.stringify(pfAudit()));
