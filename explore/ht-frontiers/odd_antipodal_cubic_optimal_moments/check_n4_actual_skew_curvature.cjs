const text=console.log;
{
const Q=1n<<96n, abs=x=>x<0n?-x:x, fl=(a,b)=>b<0n?fl(-a,-b):a<0n?-((-a+b-1n)/b):a/b, min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y);
const F=(a,b=1)=>[fl(BigInt(a)*Q,BigInt(b)),-fl(-BigInt(a)*Q,BigInt(b))], add=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[1],-a[0]], sub=(a,b)=>add(a,neg(b)), mul=(a,b)=>{let p=a.flatMap(x=>b.map(y=>x*y));return [fl(min(p),Q),-fl(-max(p),Q)]}, div=(a,b)=>{if(b[0]<=0n&&b[1]>=0n)throw "div";let p=a.flatMap(x=>b.map(y=>fl(x*Q,y))),q=a.flatMap(x=>b.map(y=>-fl(-x*Q,y)));return [min(p),max(q)]}, isq=n=>{if(n<0n)throw "sqrt";if(n===0n)return n;let x=1n<<BigInt((n.toString(2).length+1)>>1);while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}, sq=a=>[isq(a[0]*Q),1n+isq(a[1]*Q)], pw=(a,n)=>{let r=F(1);while(n--)r=mul(r,a);return r}, show=a=>a.map(x=>Number(x)/Number(Q));


const I=(a,b)=>[a[0],b[1]], pt=(a)=>[a,a], one=F(1), two=F(2), half=F(1,2), powh=(x,k)=>k<0?div(one,sq(x)):mul(pw(x,k),sq(x)); // k=-1,0,1,2,3
const CF=Array.from({length:3},(_,s)=>{let a=[F(1)];for(let j=0;j<384;j++)a.push(mul(a[j],F((3-2*(s+1)+2*j)*(1+2*j),4*(j+1)*(j+2))));return a;});
const clamp=z=>[z[0]<0n?0n:z[0],z[1]>Q?Q:z[1]];
function hyper(z,s){z=clamp(z); // s=1,2,3; monotonic (integral representation)
 const coeff=CF[s-1],nn=z[1]<F(3,5)[0]?56:384; const calc=t=>{let a=coeff[nn];for(let j=nn-1;j>=0;j--)a=add(coeff[j],mul(t,a));return a;};
 const z0=pt(z[0]),z1=pt(z[1]), a=calc(s===1?z0:z1),b=calc(s===1?z1:z0);
 const powfast=(x,n)=>{let r=one;while(n){if(n&1)r=mul(r,x);n>>=1;if(n)x=mul(x,x);}return r;};
 const e0=nn===56?F(1,1000000000000)[1]:s===1?F(1,1152)[1]:s===2?F(1,384*384)[1]:F(1,384*384)[1];
 const err=mul([0n,e0],powfast(pt(z[1]),nn+1))[1];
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
const jH=(z,s)=>{z[0]=clamp(z[0]);if(z[1][0]===0n&&z[1][1]===0n&&z[2][0]===0n&&z[2][1]===0n)return J(hyper(z[0],s));let az=sub(one,z[0]), a=F(3-2*s,2),  b=sub(a,one),u=div(one,az), d=mul(a,jph(J(az),-1)[0]); // coarse derivative bounds below
let md=s===1?div(F(1),sq(az)):F(2),me=s===1?div(F(1),az):s===2?div(F(1),sq(az)):F(2);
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



function jetPack(p,s){let {c,d2,gc,ce}=p; // recompute normalized Taylor coefficients
 let k=2*s-3,co=[one],A=add(neg(half),mul(F(k),c)),B=mul(F(k),c);
 for(let n=0;n<2*(s+24)-1;n++)co.push(div(add(mul(sub(A,mul(F(n),add(one,mul(two,c)))),co[n]),mul(sub(B,mul(F(n-1),c)),co[n-1]||F(0))),mul(F(n+1),add(one,c))));
 const E=mul(mul(F(16*48*48),pw(F(4,3),2*s)),pw(F(2,3),48))[1];
 return t=>{let u=jm(J(half),t),u2=jp(u,2),qq=J(F(0));for(let j=23;j>=0;j--)qq=ja(J(co[2*(s+j)]),jm(qq,u2));qq=ja(qq,[[-E,E],[-E,E],[-E,E]]);
 let Z=ja(J(d2),jp(jm(J(c),u),2));
 return jm(J(div(mul(half,mul(c,gc)),pw(c,2*s))),jd(jm(qq,jH(jd(J(d2),Z),s)),jq(Z)));};
}
const Prec=(c,N,s)=>{const p=prepare(c,s),inr=jetPack(p,s);let a=F(0);
 for(let j=0;j<N;j++){
 let v=I(F(j,N),F(j+1,N)),mid=F(2*j+1,2*N);
 let q=add(jetMid(p,X(v),s)[2],jetOuter(p,X(v),s)[2]),m=add(p.middle(mid),p.outer(mid));
 if(j){q=add(q,inr(X(v))[2]);m=add(m,mul(half,p.inner(mul(half,mid))));}
 else m=add(m,mul(half,p.inner(mul(half,v))));
 let E=mul(F(1,12*N*N),[0n,max(q.map(abs))])[1];a=add(a,add(m,[-E,E]));}
 return add(mul(F(2,N),a),p.exact);
};

let out=[F(9014,10000),F(9016,10000)].map(c=>sub(mul(F(9),Prec(c,512,2)),Prec(c,512,1)));text({tight:out.map(v=>v.map(String))});if(!(out[0][0]>0n&&out[1][1]<0n))throw "tight";
}
{
const Q=1n<<96n, abs=x=>x<0n?-x:x, fl=(a,b)=>b<0n?fl(-a,-b):a<0n?-((-a+b-1n)/b):a/b, min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y);
const F=(a,b=1)=>[fl(BigInt(a)*Q,BigInt(b)),-fl(-BigInt(a)*Q,BigInt(b))], add=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[1],-a[0]], sub=(a,b)=>add(a,neg(b)), mul=(a,b)=>{let p=a.flatMap(x=>b.map(y=>x*y));return [fl(min(p),Q),-fl(-max(p),Q)]}, div=(a,b)=>{if(b[0]<=0n&&b[1]>=0n)throw "div";let p=a.flatMap(x=>b.map(y=>fl(x*Q,y))),q=a.flatMap(x=>b.map(y=>-fl(-x*Q,y)));return [min(p),max(q)]}, isq=n=>{if(n<0n)throw "sqrt";if(n===0n)return n;let x=1n<<BigInt((n.toString(2).length+1)>>1);while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}, sq=a=>[isq(a[0]*Q),1n+isq(a[1]*Q)], pw=(a,n)=>{let r=F(1);while(n--)r=mul(r,a);return r}, show=a=>a.map(x=>Number(x)/Number(Q));


const I=(a,b)=>[a[0],b[1]], pt=(a)=>[a,a], one=F(1), two=F(2), half=F(1,2), powh=(x,k)=>k<0?div(one,sq(x)):mul(pw(x,k),sq(x)); // k=-1,0,1,2,3
const CF=Array.from({length:3},(_,s)=>{let a=[F(1)];for(let j=0;j<384;j++)a.push(mul(a[j],F((3-2*(s+1)+2*j)*(1+2*j),4*(j+1)*(j+2))));return a;});
const clamp=z=>[z[0]<0n?0n:z[0],z[1]>Q?Q:z[1]];
function hyper(z,s){z=clamp(z); // s=1,2,3; monotonic (integral representation)
 const coeff=CF[s-1],nn=z[1]<F(3,5)[0]?56:384; const calc=t=>{let a=coeff[nn];for(let j=nn-1;j>=0;j--)a=add(coeff[j],mul(t,a));return a;};
 const z0=pt(z[0]),z1=pt(z[1]), a=calc(s===1?z0:z1),b=calc(s===1?z1:z0);
 const err=nn===56?F(1,1000000000000)[1]:s===1?F(1,1152)[1]:s===2?F(1,384*384)[1]:F(1,384*384)[1];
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
const jH=(z,s)=>{z[0]=clamp(z[0]);if(z[1][0]===0n&&z[1][1]===0n&&z[2][0]===0n&&z[2][1]===0n)return J(hyper(z[0],s));let az=sub(one,z[0]), a=F(3-2*s,2),  b=sub(a,one),u=div(one,az), d=mul(a,jph(J(az),-1)[0]); // coarse derivative bounds below
let md=s===1?div(F(1),sq(az)):F(2),me=s===1?div(F(1),az):s===2?div(F(1),sq(az)):F(2);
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


const ph=(x,k)=>k<0?div(one,mul(pw(x,-k-1),sq(x))):mul(pw(x,k),sq(x));
const jph2=(x,k)=>k<0?ji(jm(jp(x,-k-1),jq(x))):jm(jp(x,k),jq(x));
const poly=(x,co)=>co.reduceRight((a,b)=>add(b,mul(x,a)),F(0));
const jpoly=(x,co)=>co.reduceRight((a,b)=>ja(J(b),jm(x,a)),J(F(0)));
function makeCur(c,s){
 let d2=sub(one,pw(c,2)), k=[-3,-1,1][s-1], C=s===1?[F(3,4)]:s===2?[F(-27,4),sub(mul(F(3),c),F(54)),F(-66)]:[F(0),mul(F(-45),c),F(270)];
 let gc=div(ph(add(one,c),k),sq(c)),base=[one], A=add(neg(half),mul(F(k),c)), B=mul(F(k),c);
 for(let n=0;n<2*(s+26);n++)base.push(div(add(mul(sub(A,mul(F(n),add(one,mul(two,c)))),base[n]),mul(sub(B,mul(F(n-1),c)),base[n-1]||F(0))),mul(F(n+1),add(one,c))));
 const uv=[poly(c,C),add(mul(C[1]??F(0),c),mul(two,mul(C[2]??F(0),pw(c,2)))),mul(C[2]??F(0),pw(c,2))];
 const co=n=>add(add(mul(base[n],uv[0]),mul(base[n-1]??F(0),uv[1])),mul(base[n-2]??F(0),uv[2]));
 const ce=Array.from({length:s},(_,j)=>co(2*j));
 let sTail=add(add([0n,max(uv[0].map(abs))],mul(F(3,4),[0n,max(uv[1].map(abs))])),mul(F(9,16),[0n,max(uv[2].map(abs))]));
 const tail=mul(sTail,mul(mul(F(72,5),pw(F(4,3),2*s)),pw(F(2,3),52)))[1];
 const ib=Array.from({length:26},(_,j)=>co(2*(s+j)));
 let exact=neg(div(mul(F(4,2*s-1),mul(gc,ce[s-1])),mul(pw(c,2*s-2),d2)));
 return {c,d2,k,C,gc,ce,ib,tail,exact};
}
const CQ=(p,t,s,region)=>{
 let {c,d2,k,C,gc,ce,ib,tail}=p;
 const g=x=>jm(jpoly(x,C),jd(jph2(ja(J(one),x),k),jq(x)));
 const Gs=x=>{let den=ja(J(d2),jp(x,2));return jd(jH(jd(J(d2),den),s),jq(den));};
 if(region===0){
  let u=jm(J(half),t), u2=jp(u,2), q=ja(jpoly(u2,ib),J([-tail,tail]));
  return jm(J(div(mul(half,mul(c,gc)),pw(c,2*s))),jm(q,Gs(jm(J(c),u))));
 }
 if(region===1){
  let u=jm(J(div(one,sq(two))),t),u2=jp(u,2),v=js(J(one),u2),x=jm(J(c),v),lc=jm(J(c),u2),pol=jm(J(gc),jpoly(jp(v,2),ce));
  let gneg=jd(jm(J(half),jm(jph2(ja(J(one),lc),k),jpoly(lc,C))),J(sq(c))),
      gu=ja(jm(u,js(jm(J(half),g(ja(J(c),x))),pol)),gneg);
  return jm(J(mul(sq(two),c)),jd(jm(gu,Gs(x)),jp(x,2*s)));
 }
 let w=jd(t,J(c)),w2=jp(w,2),pol=J(F(0));
 for(let j=0;j<s;j++)pol=ja(J(div(ce[j],pw(c,2*j))),jm(pol,w2));pol=jm(J(gc),jm(w,pol));
 const CP=Array.from({length:3},(_,j)=>uvC(C,c,j));
 let gterm=jd(jm(jm(J(half),jp(w,2*s-3-k)),jm(jph2(ja(J(one),jm(J(add(one,c)),w)),k),jpoly(w,CP))),jq(ja(J(one),jm(J(c),w))));
 let z=ja(J(one),jm(J(d2),w2));
 return jd(jm(js(gterm,pol),jH(jd(jm(J(d2),w2),z),s)),jm(J(c),jq(z)));
};
function uvC(C,c,j){ // coefficients of w²P(c+1/w)
 return j===0?(C[2]??F(0)):j===1?add(C[1]??F(0),mul(two,mul(c,C[2]??F(0)))):poly(c,C);
}
const CUR=(c,N,Ninner)=>{let ps=[1,2,3].map(s=>makeCur(c,s)),a=F(0),b=F(0);for(let j=0;j<Ninner;j++){let v=I(F(j,Ninner),F(j+1,Ninner));for(let s=1;s<=3;s++)a=add(a,CQ(ps[s-1],J(v),s,0)[0]);}
 for(let j=0;j<N;j++){let v=I(F(j,N),F(j+1,N)),mid=F(2*j+1,2*N),jet=[F(0),F(0),F(0)],mv=F(0);for(let s=1;s<=3;s++)for(let r=1;r<=2;r++){jet=ja(jet,CQ(ps[s-1],X(v),s,r));mv=add(mv,CQ(ps[s-1],J(mid),s,r)[0]);}
 let err=mul(F(1,12*N*N),[0n,max(jet[2].map(abs))])[1];b=add(b,add(mv,[-err,err]));}
 return add(add(mul(F(2,Ninner),a),mul(F(2,N),b)),ps.map(p=>p.exact).reduce(add,F(0)));
};

let out=CUR(F(1803,2000),256,512);text({curvaturePoint:out.map(String)});if(out[0]<=F(1,2)[1])throw "point";
}
{
const Q=1n<<96n, abs=x=>x<0n?-x:x, fl=(a,b)=>b<0n?fl(-a,-b):a<0n?-((-a+b-1n)/b):a/b, min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y);
const F=(a,b=1)=>[fl(BigInt(a)*Q,BigInt(b)),-fl(-BigInt(a)*Q,BigInt(b))], add=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[1],-a[0]], sub=(a,b)=>add(a,neg(b)), mul=(a,b)=>{let p=a.flatMap(x=>b.map(y=>x*y));return [fl(min(p),Q),-fl(-max(p),Q)]}, div=(a,b)=>{if(b[0]<=0n&&b[1]>=0n)throw "div";let p=a.flatMap(x=>b.map(y=>fl(x*Q,y))),q=a.flatMap(x=>b.map(y=>-fl(-x*Q,y)));return [min(p),max(q)]}, isq=n=>{if(n<0n)throw "sqrt";if(n===0n)return n;let x=1n<<BigInt((n.toString(2).length+1)>>1);while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}, sq=a=>[isq(a[0]*Q),1n+isq(a[1]*Q)], pw=(a,n)=>{let r=F(1);while(n--)r=mul(r,a);return r}, show=a=>a.map(x=>Number(x)/Number(Q));


const I=(a,b)=>[a[0],b[1]], pt=(a)=>[a,a], one=F(1), two=F(2), half=F(1,2), powh=(x,k)=>k<0?div(one,sq(x)):mul(pw(x,k),sq(x)); // k=-1,0,1,2,3
const CF=Array.from({length:3},(_,s)=>{let a=[F(1)];for(let j=0;j<385;j++)a.push(mul(a[j],F((3-2*(s+1)+2*j)*(1+2*j),4*(j+1)*(j+2))));return a;});
const clamp=z=>[z[0]<0n?0n:z[0],z[1]>Q?Q:z[1]];
function hyper(z,s){z=clamp(z); // s=1,2,3; monotonic (integral representation)
 const coeff=CF[s-1],nn=z[1]<F(3,5)[0]?56:384; const calc=t=>{let a=coeff[nn];for(let j=nn-1;j>=0;j--)a=add(coeff[j],mul(t,a));return a;};
 const z0=pt(z[0]),z1=pt(z[1]), a=calc(s===1?z0:z1),b=calc(s===1?z1:z0);
 const err=nn===56?F(1,1000000000000)[1]:s===1?F(1,1152)[1]:s===2?F(1,384*384)[1]:F(1,384*384)[1];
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
const jH=(z,s)=>{z[0]=clamp(z[0]);if(z[1][0]===0n&&z[1][1]===0n&&z[2][0]===0n&&z[2][1]===0n)return J(hyper(z[0],s));let az=sub(one,z[0]), a=F(3-2*s,2),  b=sub(a,one),u=div(one,az), d=mul(a,jph(J(az),-1)[0]); // coarse derivative bounds below
let md=s===1?div(F(1),sq(az)):F(2),me=s===1?div(F(1),az):s===2?div(F(1),sq(az)):F(2);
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


const ph=(x,k)=>k<0?div(one,mul(pw(x,-k-1),sq(x))):mul(pw(x,k),sq(x));
const jph2=(x,k)=>k<0?ji(jm(jp(x,-k-1),jq(x))):jm(jp(x,k),jq(x));
const poly=(x,co)=>co.reduceRight((a,b)=>add(b,mul(x,a)),F(0));
const jpoly=(x,co)=>co.reduceRight((a,b)=>ja(J(b),jm(x,a)),J(F(0)));
function makeCur(c,s){
 let d2=sub(one,pw(c,2)), k=[-3,-1,1][s-1], C=s===1?[F(3,4)]:s===2?[F(-27,4),sub(mul(F(3),c),F(54)),F(-66)]:[F(0),mul(F(-45),c),F(270)];
 let gc=div(ph(add(one,c),k),sq(c)),base=[one], A=add(neg(half),mul(F(k),c)), B=mul(F(k),c);
 for(let n=0;n<2*(s+26);n++)base.push(div(add(mul(sub(A,mul(F(n),add(one,mul(two,c)))),base[n]),mul(sub(B,mul(F(n-1),c)),base[n-1]||F(0))),mul(F(n+1),add(one,c))));
 const uv=[poly(c,C),add(mul(C[1]??F(0),c),mul(two,mul(C[2]??F(0),pw(c,2)))),mul(C[2]??F(0),pw(c,2))];
 const co=n=>add(add(mul(base[n],uv[0]),mul(base[n-1]??F(0),uv[1])),mul(base[n-2]??F(0),uv[2]));
 const ce=Array.from({length:s},(_,j)=>co(2*j));
 let sTail=add(add([0n,max(uv[0].map(abs))],mul(F(3,4),[0n,max(uv[1].map(abs))])),mul(F(9,16),[0n,max(uv[2].map(abs))]));
 const tail=mul(sTail,mul(mul(F(72,5),pw(F(4,3),2*s)),pw(F(2,3),52)))[1];
 const ib=Array.from({length:26},(_,j)=>co(2*(s+j)));
 let exact=neg(div(mul(F(4,2*s-1),mul(gc,ce[s-1])),mul(pw(c,2*s-2),d2)));
 return {c,d2,k,C,gc,ce,ib,tail,exact};
}
const CQ=(p,t,s,region)=>{
 let {c,d2,k,C,gc,ce,ib,tail}=p;
 const g=x=>jm(jpoly(x,C),jd(jph2(ja(J(one),x),k),jq(x)));
 const Gs=x=>{let den=ja(J(d2),jp(x,2));return jd(jH(jd(J(d2),den),s),jq(den));};
 if(region===0){
  let u=jm(J(half),t), u2=jp(u,2), q=ja(jpoly(u2,ib),J([-tail,tail]));
  return jm(J(div(mul(half,mul(c,gc)),pw(c,2*s))),jm(q,Gs(jm(J(c),u))));
 }
 if(region===1){
  let u=jm(J(div(one,sq(two))),t),u2=jp(u,2),v=js(J(one),u2),x=jm(J(c),v),lc=jm(J(c),u2),pol=jm(J(gc),jpoly(jp(v,2),ce));
  let gneg=jd(jm(J(half),jm(jph2(ja(J(one),lc),k),jpoly(lc,C))),J(sq(c))),
      gu=ja(jm(u,js(jm(J(half),g(ja(J(c),x))),pol)),gneg);
  return jm(J(mul(sq(two),c)),jd(jm(gu,Gs(x)),jp(x,2*s)));
 }
 let w=jd(t,J(c)),w2=jp(w,2),pol=J(F(0));
 for(let j=0;j<s;j++)pol=ja(J(div(ce[j],pw(c,2*j))),jm(pol,w2));pol=jm(J(gc),jm(w,pol));
 const CP=Array.from({length:3},(_,j)=>uvC(C,c,j));
 let gterm=jd(jm(jm(J(half),jp(w,2*s-3-k)),jm(jph2(ja(J(one),jm(J(add(one,c)),w)),k),jpoly(w,CP))),jq(ja(J(one),jm(J(c),w))));
 let z=ja(J(one),jm(J(d2),w2));
 return jd(jm(js(gterm,pol),jH(jd(jm(J(d2),w2),z),s)),jm(J(c),jq(z)));
};
function uvC(C,c,j){ // coefficients of w²P(c+1/w)
 return j===0?(C[2]??F(0)):j===1?add(C[1]??F(0),mul(two,mul(c,C[2]??F(0)))):poly(c,C);
}

function HH(z,ratio,s){
 let Z=clamp(z[0]), cs=CF[s-1], nn=Z[1]<F(3,5)[0]?56:384,a=F(0);
 for(let j=nn;j>=0;j--)a=add(sub(mul(F(j+1),cs[j+1]),mul(F(j),cs[j])),mul(Z,a));
 let tail=max(mul(F(nn+1),cs[nn+1]).map(abs));if(nn===56)tail=mul([0n,tail],pw(pt(Z[1]),nn+1))[1];
 return [hyper(Z,s),mul(add(a,[-tail,tail]),ratio),F(0)];
}
function jmakeCur(c0,s){
 let c=X(c0),d2=js(J(one),jp(c,2)), k=[-3,-1,1][s-1], C=s===1?[J(F(3,4))]:s===2?[J(F(-27,4)),js(jm(J(F(3)),c),J(F(54))),J(F(-66))]:[J(F(0)),jm(J(F(-45)),c),J(F(270))];
 let gc=jd(jph2(ja(J(one),c),k),jq(c)),base=[J(one)], A=ja(J(neg(half)),jm(J(F(k)),c)), B=jm(J(F(k)),c);
 for(let n=0;n<2*(s+26);n++)base.push(jd(ja(jm(js(A,jm(J(F(n)),ja(J(one),jm(J(two),c)))),base[n]),jm(js(B,jm(J(F(n-1)),c)),base[n-1]||J(F(0)))),jm(J(F(n+1)),ja(J(one),c))));
 let uv=[C.reduceRight((a,b)=>ja(b,jm(c,a)),J(F(0))),ja(jm(C[1]??J(F(0)),c),jm(J(two),jm(C[2]??J(F(0)),jp(c,2)))),jm(C[2]??J(F(0)),jp(c,2))];
 let co=n=>ja(ja(jm(base[n],uv[0]),jm(base[n-1]??J(F(0)),uv[1])),jm(base[n-2]??J(F(0)),uv[2]));
 let ce=Array.from({length:s},(_,j)=>co(2*j)), ib=Array.from({length:26},(_,j)=>co(2*(s+j)));
 let tail=mul(F(50000),mul(mul(F(72,5),pw(F(4,3),2*s)),pw(F(2,3),52)))[1];
 let exact=jn(jd(jm(J(F(4,2*s-1)),jm(gc,ce[s-1])),jm(jp(c,2*s-2),d2)));
 return {c,d2,k,C,gc,ce,ib,tail,exact};
}
function jpc(x,co){return co.reduceRight((a,b)=>ja(b,jm(x,a)),J(F(0)));};
const jCQ=(p,t,s,region)=>{
 let {c,d2,k,C,gc,ce,ib,tail}=p;
 const g=x=>jm(jpc(x,C),jd(jph2(ja(J(one),x),k),jq(x)));
 const Gs=x=>{let den=ja(d2,jp(x,2));return jd(HH(jd(d2,den),neg(div(two,mul(c[0],den[0]))),s),jq(den));};
 if(region===0){
  let u=J(mul(half,t)),u2=jp(u,2),q=ja(jpc(u2,ib),[[-tail,tail],[-tail,tail],F(0)]);
  return jm(jm(J(half),c),jm(jd(gc,jp(c,2*s)),jm(q,Gs(jm(c,u)))));
 }
 if(region===1){
  let u=J(div(t,sq(two))),u2=jp(u,2),v=js(J(one),u2),x=jm(c,v),lc=jm(c,u2),pol=jm(gc,jpc(jp(v,2),ce));
  let gneg=jd(jm(J(half),jm(jph2(ja(J(one),lc),k),jpc(lc,C))),jq(c)),
      gu=ja(jm(u,js(jm(J(half),g(ja(c,x))),pol)),gneg);
  return jm(jm(J(sq(two)),c),jd(jm(gu,Gs(x)),jp(x,2*s)));
 }
 let w=jd(J(t),c),w2=jp(w,2),pol=J(F(0));
 for(let j=0;j<s;j++)pol=ja(jd(ce[j],jp(c,2*j)),jm(pol,w2));pol=jm(gc,jm(w,pol));
 const CP=[C[2]??J(F(0)),ja(C[1]??J(F(0)),jm(J(two),jm(c,C[2]??J(F(0))))),jpc(c,C)];
 let gterm=jd(jm(jm(J(half),jp(w,2*s-3-k)),jm(jph2(ja(J(one),jm(ja(J(one),c),w)),k),jpc(w,CP))),jq(ja(J(one),jm(c,w))));
 let z=ja(J(one),jm(d2,w2)),a=jd(jm(d2,w2),z);
 return jd(jm(js(gterm,pol),HH(a,div(a[1],sub(one,a[0])),s)),jm(c,jq(z)));
};
const CURder=(c,N)=>{let ps=[1,2,3].map(s=>jmakeCur(c,s)),a=F(0);for(let j=0;j<N;j++){let v=I(F(j,N),F(j+1,N));for(let s=1;s<=3;s++)for(let r=0;r<=2;r++)a=add(a,jCQ(ps[s-1],v,s,r)[1]);}
return add(mul(F(2,N),a),ps.map(p=>p.exact[1]).reduce(add,F(0)));};

let out=CURder(I(F(901,1000),F(902,1000)),512);text({curvatureCDerivative:out.map(String)});if(!(out[0]>F(-3000)[1]&&out[1]<F(3000)[0]))throw "derivative";
}
