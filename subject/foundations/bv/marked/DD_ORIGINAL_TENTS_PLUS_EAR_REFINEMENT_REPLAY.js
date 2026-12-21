
const dv=new DataView(new ArrayBuffer(8));
function up(x){if(x===Infinity)return x;if(x===0)return Number.MIN_VALUE;dv.setFloat64(0,x);dv.setBigUint64(0,dv.getBigUint64(0)+(x>0?1n:-1n));return dv.getFloat64(0);}
const dn=x=>-up(-x), I=x=>[x,x];
function add(a,b){return[dn(a[0]+b[0]),up(a[1]+b[1])]}
function neg(a){return[-a[1],-a[0]]}
const sub=(a,b)=>add(a,neg(b));
function mul(a,b){let z=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return[dn(Math.min(...z)),up(Math.max(...z))]}
function div(a,b){if(b[0]<=0)throw 0;return mul(a,[dn(1/b[1]),up(1/b[0])]);}
const im=(a,x)=>mul(a,I(x)), one=a=>sub(I(1),a);
function sq(a){return[a[0]*a[1]<=0?0:dn(Math.min(a[0]*a[0],a[1]*a[1])),up(Math.max(a[0]*a[0],a[1]*a[1]))]}
function sqrt1(x){if(x<=0)return I(0);if(x<2**(-900))return im(sqrt1(x*2**1000),2**(-500));let v=Math.sqrt(x),a=dn(v),b=up(v);while(up(a*a)>x)a=dn(a);while(dn(b*b)<x)b=up(b);return[a,b]}
function rt(a){return[sqrt1(a[0])[0],sqrt1(a[1])[1]]}
const clip=(a,l,h)=>[Math.max(a[0],l),Math.min(a[1],h)];
const pi=sub(im(atan0(div(I(1),I(5))),16),im(atan0(div(I(1),I(239))),4)); // 25/8 < pi < 101/32, e.g. Machin plus alternating sums
const ps=div(I(5),im(pi,64));
function atan0(x){let p=x, xx=sq(x), a=I(0);for(let j=0;j<15;j++){let term=div(p,I(2*j+1));a=j%2?sub(a,term):add(a,term);p=mul(p,xx);}let pe=div(p,I(31)),e=Math.max(-pe[0],pe[1]);return[dn(a[0]-e),up(a[1]+e)];}
const halfAtan=atan0(I(.5));
function at(x){if(x[1]<=.5)return atan0(x);return add(halfAtan,atan0(div(sub(x,I(.5)),add(I(1),im(x,.5)))));}
function phiPt(x){if(x<=0)return I(0);if(x>=1)return im(pi,.5);let X=I(x), y=one(X);let th=x<=.5?at(rt(div(X,y))):sub(im(pi,.5),at(rt(div(y,X))));return clip(sub(th,rt(mul(X,y))),0,pi[1]/2);}
function phi(x){x=clip(x,0,1);return[phiPt(x[0])[0],phiPt(x[1])[1]]}
function ff(z,k2){function f(x,k,lo){if(x===0)return 0;if(k===0)return Math.sign(x);const y=div(I(x),rt(add(I(k),sq(I(x)))));return y[lo?0:1];}return clip([f(z[0],k2[z[0]>=0?1:0],true),f(z[1],k2[z[1]>=0?0:1],false)],-1,1);}

function logSmall(a) { // |a|<=1/3
 let t=a,u=sq(a),s=I(0);for(let k=0;k<20;k++){s=add(s,div(t,I(2*k+1)));t=mul(t,u);}
 let err=div(t,im(one(u),41));let e=Math.max(-err[0],err[1]);return im([dn(s[0]-e),up(s[1]+e)],2);
}
let ln2=logSmall(div(I(1),I(3)));
function logPt(a){let n=0;while(a>=2){a/=2;n++}while(a<1){a*=2;n--}return add(logSmall(div(sub(I(a),I(1)),add(I(a),I(1)))),im(ln2,n));}
function logI(a){return [logPt(a[0])[0],logPt(a[1])[1]]}
function atanP(a){if(a<0)return neg(atanP(-a));if(a>1)return sub(im(pi,.5),at(div(I(1),I(a))));return at(I(a));}
function atanI(a){return[atanP(a[0])[0],atanP(a[1])[1]]}
function abs(a){return [a[0]*a[1]<=0?0:Math.min(Math.abs(a[0]),Math.abs(a[1])),Math.max(Math.abs(a[0]),Math.abs(a[1]))]}

function primitive(a,d,c,D,w,mode){
 let s=rt(D),k=add(add(mul(a,sq(w)),im(mul(d,w),2)),c);
 let I0=div(sub(atanI(div(add(mul(a,w),d),s)),atanI(div(d,s))),s);
 if(mode===0)return I0;
 let I1=sub(div(logI(div(k,c)),im(a,2)),mul(div(d,a),I0));
 if(mode===1)return I1;
 let H0=div(add(sub(div(add(mul(a,w),d),k),div(d,c)),mul(a,I0)),im(D,2));
 if(mode===2)return H0;
 const H1=sub(div(sub(div(I(1),c),div(I(1),k)),im(a,2)),mul(div(d,a),H0)); if(mode===3)return H1;return div(sub(sub(I0,im(mul(d,H1),2)),mul(c,H0)),a);
}
function qd(z,y,g){
 let l=sq(I(z)),t=one(l),Y=I(y),d=rt(div(t,add(t,im(mul(l,Y),4))));
 return [mul(d,abs(sub(I(1),im(Y,2)))),d];
}
function nat(z,y,m){
 let Y=one(y),l=sq(z),t=one(l),D=add(mul(t,Y),mul(l,y)),R=div(Y,one(mul(t,y)));
 let slo=rt(div(mul(sq(I(z[0])),I(y[0])),add(mul(one(sq(I(z[0]))),one(I(y[0]))),mul(sq(I(z[0])),I(y[0])))))[0];
 let shi=rt(div(mul(sq(I(z[1])),I(y[1])),add(mul(one(sq(I(z[1]))),one(I(y[1]))),mul(sq(I(z[1])),I(y[1])))))[1];
 let a=I(0);
 for(let i=1;i<=m;i++){
   let u=div(I(i),I(m)), xlo=add(I(slo),mul(one(I(slo)),u)), xhi=add(I(shi),mul(one(I(shi)),u));
   let A=clip(div(mul(u,add(u,mul(sub(I(2),u),I(slo)))),mul(add(I(1),I(slo)),sq(xlo))),0,1);
   let X=clip(div(I(t[1]),one(im(sq(xhi),l[0]))),0,1);
   let xi=I(X[1]),rho=one(xi),term=I(rt(rho)[0]),sum=term;
   for(let j=0;j<10;j++){term=mul(mul(term,rho),div(I((2*j+1)**2),I((2*j+2)*(2*j+3))));sum=add(sum,term)}
   let chord=div(mul(mul(xi,add(I(1),xi)),one(mul(div(I(43),I(75)),rho))),I(2));
   let U=Math.min(chord[1],one(mul(div(I(7),I(11)),add(sum,rt(mul(xi,rho)))))[1]);
   a=add(a,mul(mul(A,rt(A)),I(U)));
 }
 let K=div(im(mul(mul(mul(y,sq(Y)),rt(R)),div(a,I(m))),5),im(mul(D,add(I(1),I(slo))),6));
 return Math.min(K[1],mul(Y,div(I(5),I(6)))[1]);
}
function upper(z,y,g){
 let l=sq(z),t=one(l),Y=one(y),D=add(mul(t,Y),mul(l,y)),R=div(Y,one(mul(t,y))),s=rt(clip(div(mul(l,y),D),0,1));
 let K=nat(z,y,12);
 let dhi=qd(z[0],y[0],g)[1][1],dlo=qd(z[1],y[1],g)[1][0];
 let qhi=qd(z[0],y[y[0]>=.5?1:0],g)[0][1],qlo=qd(z[1],y[y[0]>=.5?0:1],g)[0][0];
 if(qhi>=1)throw Error("shape cutoff too small");
 let alphaL=div(I(l[1]),one(mul(t,y)));
 // Use monotone l/(1-(1-l)y), not correlated t,l box.
 alphaL=div(I(l[1]),one(mul(one(I(l[1])),I(y[1]))));
 let babs=abs(div(sub(I(1),im(y,2)),one(mul(t,y))));
 let cap=g?im(mul(I(qhi),add(div(I(16),I(25)),mul(sq(I(qhi)),div(I(9),I(25))))),2)[1]:im(mul(l,babs),2)[1];
 let Q=I(qhi),Dq=one(sq(Q)),dt=rt(Dq);
let pstar=I(Math.min(sq(Q)[1],Math.max(sq(I(qlo))[0],g?.5:.25))),den0=one(pstar);
let scale=rt(div(mul(pstar,g?den0:mul(den0,sq(den0))),mul(sq(Q),g?Dq:mul(Dq,sq(Dq)))));
 let ww=I(dhi),fac=g?div(I(311),I(200)):div(I(41),I(25));
 let P=(j,v=ww)=>sub(primitive(I(1),neg(Q),I(1),Dq,v,j),primitive(I(1),Q,I(1),Dq,v,j));
 let angle=atanI(div(Q,dt));
 let Hf=mul(div(I(g?15:75),I(g?128:512)),mul(pi,rt(div(t,mul(y,one(mul(t,y)))))));let rec=I(0),last=0; for(let v0 of [.625,.8125,.9375]){let knot=im(I(dhi),v0)[1]; if(knot>=dlo)break;let delta=Math.max(0,sub(sub(fac,I(1)),im(Hf,1-v0))[0]);let inc=Math.max(0,sub(I(delta),I(last))[0]);last=delta;rec=add(rec,mul(div(I(inc),I(dlo)),sub(P(g?1:3,I(dlo)),P(g?1:3,I(knot)))));}let loss=I(0); if(g){const ri=div(mul(t,one(mul(t,y))),y);
 const kk=im(I(Math.max(1,add(sq(l),ri)[1])),4);
 let h=Math.max(0,one(div(im(I(l[0]),16),kk))[1]);loss=mul(mul(one(I(h)),div(fac,I(dlo))),P(1,I(dlo)));loss=add(loss,im(rec,h));
 if(2*dlo>dhi){let band=sub(P(0,I(2*dlo)),P(0,ww));loss=add(loss,mul(mul(div(I(4),I(5)),div(im(I(l[0]),2),kk)),band));}}
 let out;
 if(g)out=im(div(mul(scale,add(angle,mul(dt,sub(sub(sub(mul(div(fac,I(dlo)),P(1)),P(0)),add(mul(div(I(3),I(20)),P(0,im(ww,.75))),mul(div(I(1),I(20)),P(0,im(ww,.5))))),loss)))),pi),2);
 else {let core=add(add(angle,mul(Q,dt)),mul(mul(Dq,dt),sub(sub(sub(mul(div(fac,I(dlo)),P(3)),rec),P(2)),add(mul(div(I(3),I(20)),P(4,im(ww,.75))),mul(div(I(1),I(20)),P(4,im(ww,.5)))))));out=im(div(mul(mul(alphaL,scale),core),pi),2);}
 if(!g){let LP=mul(alphaL,div(add(t,im(mul(l,y),4)),t));
 let h=LP[1]<=.2?0:Math.max(0,one(div(I(1),im(I(LP[1]),5)))[1]);out=im(out,h);}
 return up(K*Math.min(out[1],cap));
}
function gen(D,k){let a=[2**(-D)];for(let j=D;j>1;j--)for(let i=1;i<=k;i++)a.push(2**(-j)*(1+i/k));return a.concat(a.slice(0,-1).reverse().map(x=>1-x));}
function run(D,k){
 let p=gen(D,k),sum=[0,0],n=0;
 for(let i=0;i<p.length-1;i++)for(let j=0;j<p.length-1;j++){
 let z=[p[i],p[i+1]],y=[p[j],p[j+1]],g=Number(y[0]>=.5);
 let V=up((z[1]-z[0])*(y[1]-y[0]));sum[g]=up(sum[g]+up(V*upper(z,y,g))); n++;}
 return {D,k,n,sum,all:up(up(sum[0]+sum[1])+2**(-D))};
}


const r=run(12,4);
if(!(r.sum[0]<dn(34411/10000000)&&r.sum[1]<dn(39819/10000000)))throw Error("directed plus refinement");
if((34411n+39819n)*4096n+10000000n>=7668n*10n*4096n)throw Error("strict refined adverse cap");
console.log(r);
