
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

function fastT(D,k,W){
 let p=gen(D,k),sum=[0,0],n=0;const incN=12;
 for(let i=0;i<p.length-1;i++)for(let j=0;j<p.length-1;j++){
 let z=[p[i],p[i+1]],y=[p[j],p[j+1]],l=sq(z),t=one(l),pos=y[0]<.5,
    al=div(I(l[1]),one(mul(one(I(l[1])),I(y[1])))),Kr=nat(z,y,12);
 let dhi=qd(z[0],y[0],0)[1][1],dlo=qd(z[1],y[1],0)[1][0];
 let qhi=qd(z[0],y[pos?0:1],0)[0][1],qlo=qd(z[1],y[pos?1:0],0)[0][0];
 let Q=I(qhi),fa=one(im(sq(Q),2)),vq=div(I(dhi),I(W))[1];
 function dd(v){
   return add(sq(add(v,fa)),one(sq(fa)));
 }
 let Ib=I(0),It=I(0);
 for(let m=0;m<incN;m++){
  let a=im(div(I(vq),I(incN)),m),b=im(div(I(vq),I(incN)),m+1), A=sq(a),B=sq(b);
  let F=add([A[0],B[1]],fa),den=add(sq(F),one(sq(fa))); 
  let m3=div(sub(mul(B,b),mul(A,a)),I(3));
  Ib=add(Ib,div(m3,den));It=add(It,div(mul(m3,add(I(1),B)),sq(den)));
 }
 function nom(w){
  let Qlo=sq(I(qlo))[0],Qhi=sq(Q)[1],x=I(Math.max(Qlo,Math.min(Qhi,w?.25:.5))),r=one(x);
  return rt(mul(x,w?mul(sq(r),r):r));
 }
 let rb=div(mul(im(mul(nom(false),Ib),4),div(I(311),I(200))),im(pi,dlo));
 let rw=div(mul(im(mul(mul(nom(true),It),al),16),div(I(41),I(25))),im(pi,dlo));
 let ri=div(mul(t,one(mul(t,y))),y),kk=im(I(Math.max(1,add(sq(l),ri)[1])),4);
 let hb=Math.max(0,one(div(im(I(l[0]),16),kk))[1]);
 let LP=mul(al,div(add(t,im(mul(l,y),4)),t)),hw=LP[1]<=.2?0:Math.max(0,one(div(I(1),im(I(LP[1]),5)))[1]);
 let A=mul(sub(I(z[1]),I(z[0])),sub(I(y[1]),I(y[0])));
 let bb=mul(mul(A,I(Kr)),im(rb,hb)),ww=mul(mul(A,I(Kr)),im(rw,hw));
 sum[0]=up(sum[0]+(pos?bb[1]:ww[1]));sum[1]=up(sum[1]+(pos?ww[1]:bb[1]));n++;
 }
 return {n,sum,all:sum.map(x=>up(x+2**(-D)))};
}
function gen(D,k){let a=[2**(-D)];for(let j=D;j>1;j--)for(let i=1;i<=k;i++)a.push(2**(-j)*(1+i/k));return a.concat(a.slice(0,-1).reverse().map(x=>1-x));}

const W=[5/4,3/2,2,3], n0=[[3324,2761],[2068,1726],[937,786],[293,247]],out=[];
for(let j=0;j<4;j++){
 const ans=fastT(11,4,W[j]);
 if(!(ans.sum[0]<dn(n0[j][0]/1000000)&&ans.sum[1]<dn(n0[j][1]/1000000)))throw Error("directed tail threshold");
 out.push(ans);
}
console.log(out);
