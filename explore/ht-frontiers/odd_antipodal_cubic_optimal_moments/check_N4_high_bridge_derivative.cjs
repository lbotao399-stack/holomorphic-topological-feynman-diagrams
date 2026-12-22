const text = console.log;
const Q=1n<<96n, abs=x=>x<0n?-x:x, fl=(a,b)=>b<0n?fl(-a,-b):a<0n?-((-a+b-1n)/b):a/b, min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y);
const F=(a,b=1)=>[fl(BigInt(a)*Q,BigInt(b)),-fl(-BigInt(a)*Q,BigInt(b))], add=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[1],-a[0]], sub=(a,b)=>add(a,neg(b)), mul=(a,b)=>{let p=a.flatMap(x=>b.map(y=>x*y));return [fl(min(p),Q),-fl(-max(p),Q)]}, div=(a,b)=>{if(b[0]<=0n&&b[1]>=0n)throw "div";let p=a.flatMap(x=>b.map(y=>fl(x*Q,y))),q=a.flatMap(x=>b.map(y=>-fl(-x*Q,y)));return [min(p),max(q)]}, isq=n=>{if(n<0n)throw "sqrt";if(n===0n)return n;let x=1n<<BigInt((n.toString(2).length+1)>>1);while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}, sq=a=>[isq(a[0]*Q),1n+isq(a[1]*Q)], pw=(a,n)=>{let r=F(1);while(n--)r=mul(r,a);return r}, show=a=>a.map(x=>Number(x)/Number(Q));


const I=(a,b)=>[a[0],b[1]], pt=(a)=>[a,a], one=F(1), two=F(2), half=F(1,2), powh=(x,k)=>k<0?div(one,sq(x)):mul(pw(x,k),sq(x)); // k=-1,0,1,2,3
const CF=Array.from({length:3},(_,s)=>{let a=[F(1)];for(let j=0;j<97;j++)a.push(mul(a[j],F((3-2*(s+1)+2*j)*(1+2*j),4*(j+1)*(j+2))));return a;});
const clamp=z=>[z[0]<0n?0n:z[0],z[1]>Q?Q:z[1]];
function hyper(z,s){z=clamp(z); // s=1,2,3; monotonic (integral representation)
 const coeff=CF[s-1],nn=z[1]<F(3,5)[0]?56:96; const calc=t=>{let a=coeff[nn];for(let j=nn-1;j>=0;j--)a=add(coeff[j],mul(t,a));return a;};
 const z0=pt(z[0]),z1=pt(z[1]), a=calc(s===1?z0:z1),b=calc(s===1?z1:z0);
 const err=nn===56?F(1,1000000000000)[1]:s===1?F(1,288)[1]:s===2?F(1,96*96)[1]:F(1,96*96)[1];
 return [a[0]-(s===1?0n:err),b[1]+(s===1||s===3?err:0n)];
}
function prepare(c,s){
 const d2=sub(one,mul(c,c)), k=2*s-3;
 const g=v=>div(powh(add(one,v),k),sq(v));
 const gc=g(c), co=[one], A=add(neg(half),mul(F(k),c)), B=mul(F(k),c);
 for(let n=0;n<2*(s+24)-1;n++)co.push(div(add(mul(sub(A,mul(F(n),add(one,mul(two,c)))),co[n]),mul(sub(B,mul(F(n-1),c)),co[n-1]||F(0))),mul(F(n+1),add(one,c))));
 const tail=mul(mul(F(72,5),pw(F(4,3),2*s)),pw(F(2,3),48))[1]; 
 const ce=Array.from({length:s},(_,j)=>co[2*j]), cs=pw(c,2*s);
 function Gs(x){let z=add(d2,mul(x,x));return div(hyper(div(d2,z),s),sq(z));}
 function inner(u){let u2=pw(u,2), q=F(0);for(let j=23;j>=0;j--)q=add(co[2*(s+j)],mul(q,u2));return mul(c,mul(div(gc,cs),mul(add(q,[-tail,tail]),Gs(mul(c,u)))));}
 function middle(t){let u=mul(t,div(one,sq(two))),u2=pw(u,2),v=sub(one,u2),x=mul(c,v);let poly=F(0);for(let j=s-1;j>=0;j--)poly=add(ce[j],mul(poly,pw(v,2)));poly=mul(poly,gc);let gu=add(mul(u,sub(mul(half,g(add(c,x))),poly)),div(mul(half,powh(add(one,mul(c,u2)),k)),sq(c)));return mul(mul(sq(two),c),div(mul(gu,Gs(x)),pw(x,2*s)));}
 function outer(t){let w=div(t,c),w2=pw(w,2);let poly=F(0);for(let j=0;j<s;j++)poly=add(div(ce[j],pw(c,2*j)),mul(poly,w2));poly=mul(gc,mul(w,poly));let gterm=div(mul(mul(half,w2),powh(add(one,mul(add(one,c),w)),k)),sq(add(one,mul(c,w))));let z=add(one,mul(d2,w2));return div(mul(sub(gterm,poly),hyper(div(mul(d2,w2),z),s)),mul(c,sq(z)));}
 let exact=neg(div(mul(F(4,2*s-1),mul(gc,ce[s-1])),mul(pw(c,2*s-2),d2)));
 return {inner,middle,outer,exact,c,d2,k,gc,ce};
}
const D=(c,N,s)=>{const p=prepare(c,s);let a=F(0);for(let j=0;j<N;j++){let v=I(F(j,N),F(j+1,N));a=add(a,add(mul(half,p.inner(mul(half,v))),add(p.middle(v),p.outer(v))));}return add(mul(F(2,N),a),p.exact);};

const J=x=>[x,F(0),F(0)], X=x=>[x,one,F(0)], ja=(a,b)=>a.map((v,i)=>add(v,b[i])),jn=a=>a.map(neg),js=(a,b)=>ja(a,jn(b)), jm=(a,b)=>a.map((_,i)=>Array.from({length:i+1},(_,j)=>mul(a[j],b[i-j])).reduce(add,F(0)));
const jf=(a,f,d,e)=>[f,mul(d,a[1]),add(mul(d,a[2]),mul(e,pw(a[1],2)))], ji=a=>{let v=div(one,a[0]);return jf(a,v,neg(pw(v,2)),pw(v,3));}, jq=a=>{let v=sq(a[0]);return jf(a,v,div(half,v),neg(div(F(1,8),pw(v,3))));},jd=(a,b)=>jm(a,ji(b)),jp=(a,n)=>{let z=J(one);while(n--)z=jm(z,a);return z;};
const jph=(a,k)=>k<0?ji(jq(a)):jm(jp(a,k),jq(a));
const jH=(z,s)=>{let az=sub(one,z[0]), a=F(3-2*s,2),  b=sub(a,one),u=div(one,az), d=mul(a,jph(J(az),-1)[0]); // coarse derivative bounds below
let md=mul(F(s===1?1:s===2?1:3,2),pw(u,s===1?2:1)), me=mul(F(2),pw(u,s===1?3:s===2?2:1));
let range=J(hyper(z[0],s));return jf(z,range[0],[-md[1],md[1]],[-me[1],me[1]]);};
function jetMid(p,t,s){
 let {c,d2,k,gc,ce}=p, u=jm(t,J(div(one,sq(two)))),u2=jp(u,2),v=js(J(one),u2),x=jm(J(c),v);
 let poly=J(F(0));for(let j=s-1;j>=0;j--)poly=ja(J(ce[j]),jm(poly,jp(v,2)));poly=jm(poly,J(gc));
 let gx=jd(jph(ja(J(add(one,c)),x),k),jq(ja(J(c),x)));
 let gu=ja(jm(u,js(jm(J(half),gx),poly)),jd(jm(J(half),jph(ja(J(one),jm(J(c),u2)),k)),J(sq(c))));
 let den=ja(J(d2),jp(x,2)), H=jd(jH(jd(J(d2),den),s),jq(den));
 return jm(J(mul(sq(two),c)),jd(jm(gu,H),jp(x,2*s)));
}
function jetOuter(p,t,s){
 let {c,d2,k,gc,ce}=p,w=jd(t,J(c)),w2=jp(w,2), poly=J(F(0));
 for(let j=0;j<s;j++)poly=ja(J(div(ce[j],pw(c,2*j))),jm(poly,w2));poly=jm(J(gc),jm(w,poly));
 let gt=jd(jm(jm(J(half),w2),jph(ja(J(one),jm(J(add(one,c)),w)),k)),jq(ja(J(one),jm(J(c),w))));
 let z=ja(J(one),jm(J(d2),w2));
 return jd(jm(js(gt,poly),jH(jd(jm(J(d2),w2),z),s)),jm(J(c),jq(z)));
}
const DM=(c,N,s,Ninner=512)=>{const p=prepare(c,s);let a=F(0),b=F(0);
 for(let j=0;j<Ninner;j++){let v=I(F(j,Ninner),F(j+1,Ninner));a=add(a,mul(half,p.inner(mul(half,v))));}
 for(let j=0;j<N;j++){let v=I(F(j,N),F(j+1,N)),mid=F(2*j+1,2*N);
 let q=add(jetMid(p,X(v),s)[2],jetOuter(p,X(v),s)[2]),err=mul(F(1,12*N*N),F(1))[1],mag=max(q.map(abs));
 let E=-fl(-err*mag,Q);
 b=add(b,add(add(p.middle(mid),p.outer(mid)),[-E,E]));}
 return add(add(mul(F(2,Ninner),a),mul(F(2,N),b)),p.exact);};

function HP(z,s){z=clamp(z);
 const cs=CF[s-1],N=z[1]<F(3,5)[0]?56:96;
 const coeff=j=>sub(mul(F(j+1),cs[j+1]),mul(F(j),cs[j]));
 const calc=t=>{let a=coeff(N);for(let j=N-1;j>=0;j--)a=add(coeff(j),mul(t,a));return a;};
 const a=calc(pt(z[s===1?1:0])),b=calc(pt(z[s===1?0:1]));
 let err=mul(F(N+1),cs[N+1]),E=max(err.map(abs));if(N===56)E=mul([0n,E],pw(pt(z[1]),N+1))[1];
 return [a[0]-(s===1?E:0n),b[1]+(s===2?E:0n)];
}
const HC=(z,ratio,s)=>[hyper(z[0],s),mul(HP(z[0],s),ratio),F(0)];
function prepC(c0,s){
 let c=X(c0),d2=js(J(one),jp(c,2)), k=2*s-3,
 g=v=>jd(jph(ja(J(one),v),k),jq(v)),
 gc=g(c), co=[J(one)], A=ja(J(neg(half)),jm(J(F(k)),c)), B=jm(J(F(k)),c);
 for(let n=0;n<2*(s+24)-1;n++)co.push(jd(ja(jm(js(A,jm(J(F(n)),ja(J(one),jm(J(two),c)))),co[n]),jm(js(B,jm(J(F(n-1)),c)),co[n-1]||J(F(0)))),jm(J(F(n+1)),ja(J(one),c))));
 const tail=mul(mul(F(72,5),pw(F(4,3),2*s)),pw(F(2,3),48))[1];
 const ce=Array.from({length:s},(_,j)=>co[2*j]), cs=jp(c,2*s);
 function Gs(x){let den=ja(d2,jp(x,2)), zz=jd(d2,den),ratio=neg(div(two,mul(c0,den[0])));return jd(HC(zz,ratio,s),jq(den));}
 function inner(t){let u=J(mul(half,t)), u2=jp(u,2),q=J(F(0));for(let j=23;j>=0;j--)q=ja(co[2*(s+j)],jm(q,u2));return jm(jm(J(half),c),jm(jd(gc,cs),jm(ja(q,[[-tail,tail],[-tail,tail],F(0)]),Gs(jm(c,u)))));}
 function middle(t){let u=J(div(t,sq(two))),u2=jp(u,2),v=js(J(one),u2),x=jm(c,v);let poly=J(F(0));for(let j=s-1;j>=0;j--)poly=ja(ce[j],jm(poly,jp(v,2)));poly=jm(gc,poly);let gu=ja(jm(u,js(jm(J(half),g(ja(c,x))),poly)),jd(jm(J(half),jph(ja(J(one),jm(c,u2)),k)),jq(c)));return jm(jm(J(sq(two)),c),jd(jm(gu,Gs(x)),jp(x,2*s)));}
 function outer(t){let w=jd(J(t),c),w2=jp(w,2), poly=J(F(0));for(let j=0;j<s;j++)poly=ja(jd(ce[j],jp(c,2*j)),jm(poly,w2));poly=jm(gc,jm(w,poly));let gt=jd(jm(jm(J(half),w2),jph(ja(J(one),jm(ja(J(one),c),w)),k)),jq(ja(J(one),jm(c,w))));let zz=ja(J(one),jm(d2,w2)),a=jd(jm(d2,w2),zz);return jd(jm(js(gt,poly),HC(a,div(a[1],sub(one,a[0])),s)),jm(c,jq(zz)));}
 let exact=jn(jd(jm(J(F(4,2*s-1)),jm(gc,ce[s-1])),jm(jp(c,2*s-2),d2)));
 return {inner,middle,outer,exact};
}
const Der=(c,N,s)=>{const p=prepC(c,s);let a=F(0);for(let j=0;j<N;j++){let v=I(F(j,N),F(j+1,N));a=add(a,add(p.inner(v)[1],add(p.middle(v)[1],p.outer(v)[1])));}return add(mul(F(2,N),a),p.exact[1]);};

let best=-1000n*Q;for(let j=8900;j<9010;j+=2){let c=I(F(j,10000),F(j+2,10000));let d=sub(mul(F(9),Der(c,512,2)),Der(c,512,1));text([j,d.map(String)]);if(d[1]>=0n)throw "derivative";best=max([best,d[1]]);}text({upper:String(best),Q:String(Q)});
