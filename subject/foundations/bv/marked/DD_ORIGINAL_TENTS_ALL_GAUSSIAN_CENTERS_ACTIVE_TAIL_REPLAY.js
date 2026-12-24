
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


function tailE(W,n=256){
 let R=div(I(1),I(W)),tot=I(0),co=div(I(5*128),I(96*231)),g=div(I(10),I(13)),h=div(I(7),I(39));
 for(let j=0;j<n;j++){
  let a=im(div(R,I(n)),j),b=im(div(R,I(n)),j+1),A=I(a[0]),B=I(b[1]);
  let den1=rt(add(add(I(1),mul(h,sq(B))),mul(g,B)));
  const q=x=>sub(add(I(1),mul(h,sq(x))),mul(g,x));
  let den2=rt(I(Math.max(q(A)[1],q(B)[1])));
  let F=add(div(add(I(1),A),I(den1[1])),div(clip(one(B),0,1),I(den2[1])));
  let mass=div(sub(mul(sq(b),b),mul(sq(a),a)),I(3));
  tot=add(tot,mul(mass,F));
 }
 return mul(co,tot)[0];
}

const E=tailE(1,256);
if(!(E>up(16017/1000000)))throw Error("active reciprocal inverse tail lower");
if(16017n-2n*7991n<35n||16017n-2n*7668n<35n)throw Error("strict positive low inverse tails");
console.log(E);