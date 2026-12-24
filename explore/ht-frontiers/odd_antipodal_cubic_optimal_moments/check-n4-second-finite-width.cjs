const text=console.log;
const Q=1n<<96n, abs=x=>x<0n?-x:x, fl=(a,b)=>b<0n?fl(-a,-b):a<0n?-((-a+b-1n)/b):a/b, min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y);
const F=(a,b=1)=>[fl(BigInt(a)*Q,BigInt(b)),-fl(-BigInt(a)*Q,BigInt(b))], add=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[1],-a[0]], sub=(a,b)=>add(a,neg(b)), mul=(a,b)=>{let p=a.flatMap(x=>b.map(y=>x*y));return [fl(min(p),Q),-fl(-max(p),Q)]}, div=(a,b)=>{if(b[0]<=0n&&b[1]>=0n)throw "div";let p=a.flatMap(x=>b.map(y=>fl(x*Q,y))),q=a.flatMap(x=>b.map(y=>-fl(-x*Q,y)));return [min(p),max(q)]}, isq=n=>{if(n<0n)throw "sqrt";if(n===0n)return n;let x=1n<<BigInt((n.toString(2).length+1)>>1);while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}, sq=a=>[isq(a[0]*Q),1n+isq(a[1]*Q)], pw=(a,n)=>{let r=F(1);while(n--)r=mul(r,a);return r}, show=a=>a.map(x=>Number(x)/Number(Q));


const I=(a,b)=>[a[0],b[1]], pt=(a)=>[a,a], one=F(1), two=F(2), half=F(1,2), powh=(x,k)=>k<0?div(one,sq(x)):mul(pw(x,k),sq(x)); // k=-1,0,1,2,3
const CF=Array.from({length:3},(_,s)=>{let a=[F(1)];for(let j=0;j<384;j++)a.push(mul(a[j],F((3-2*(s+1)+2*j)*(1+2*j),4*(j+1)*(j+2))));return a;});
const clamp=z=>[z[0]<0n?0n:z[0],z[1]>Q?Q:z[1]];
function hyper(z,s){z=clamp(z); // s=1,2,3; monotonic (integral representation)
 const coeff=CF[s-1],nn=z[1]<F(3,5)[0]?56:384; const calc=t=>{let a=coeff[nn];for(let j=nn-1;j>=0;j--)a=add(coeff[j],mul(t,a));return a;};
 const z0=pt(z[0]),z1=pt(z[1]), a=calc(s===1?z0:z1),b=calc(s===1?z1:z0);
 const powfast=(x,n)=>{let r=one;while(n){if(n&1)r=mul(r,x);n>>=1;if(n)x=mul(x,x);}return r;};
 const e0=nn===56?F(1,1000000000000)[1]:s===1?F(1,1152)[1]:s===2?F(1,6*384*384)[1]:F(1,384*384)[1];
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
let md=s===1?div(F(1,3),sq(az)):s===2?F(1,4):F(2),me=s===1?div(F(1,3),az):s===2?div(F(1,3),sq(az)):F(2);
let range=J(hyper(z[0],s));return jf(z,range[0],[-md[1],md[1]],[-me[1],me[1]]);};
function jetMid(p,t,s){
 let {c,d2,k,gc,ce}=p, u=jm(t,J(div(one,sq(two)))),u2=jp(u,2),v=js(J(one),u2),x=jm(J(c),v);
 let poly=J(F(0));for(let j=s-1;j>=0;j--)poly=ja(J(ce[j]),jm(poly,jp(v,2)));poly=jm(poly,J(gc));
 let gx=jd(jph(ja(J(add(one,c)),x),k),jq(ja(J(c),x)));
 let gu=ja(jm(u,js(jm(J(half),gx),poly)),jd(jm(J(half),jph(ja(J(one),jm(J(c),u2)),k)),J(sq(c))));
 let den=ja(J(d2),jp(x,2)), H=jd(jH(js(J(one),jd(jp(x,2),den)),s),jq(den));
 return jm(J(mul(sq(two),c)),jd(jm(gu,H),jp(x,2*s)));
}
function jetOuter(p,t,s){
 let {c,d2,k,gc,ce}=p,w=jd(t,J(c)),w2=jp(w,2), poly=J(F(0));
 for(let j=0;j<s;j++)poly=ja(J(div(ce[j],pw(c,2*j))),jm(poly,w2));poly=jm(J(gc),jm(w,poly));
 let gt=jd(jm(jm(J(half),w2),jph(ja(J(one),jm(J(add(one,c)),w)),k)),jq(ja(J(one),jm(J(c),w))));
 let z=ja(J(one),jm(J(d2),w2));
 return jd(jm(js(gt,poly),jH(js(J(one),ji(z)),s)),jm(J(c),jq(z)));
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
 return jm(J(div(mul(half,mul(c,gc)),pw(c,2*s))),jd(jm(qq,jH(js(J(one),jd(jp(jm(J(c),u),2),Z)),s)),jq(Z)));};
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

let endpoints=[];for(let c of [F(12,100),F(18,100)]){let a=Prec(c,2048,1),b=Prec(c,2048,2);let v=sub(mul(F(9),b),a);endpoints.push(v);text([show(c),show(v),v.map(String)]);}if(!(endpoints[0][1]<0n&&endpoints[1][0]>0n))throw "not certified";
