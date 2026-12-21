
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


function gen(D,k){let a=[2**(-D)];for(let j=D;j>1;j--)for(let i=1;i<=k;i++)a.push(2**(-j)*(1+i/k));return a.concat(a.slice(0,-1).reverse().map(x=>1-x));}
function shapes(D,k,m){
 let p=gen(D,k),out=[];
 for(let i=0;i<p.length-1;i++)for(let j=0;j<p.length-1;j++){
 let z=[p[i],p[i+1]],y=[p[j],p[j+1]],l=sq(z),t=one(l),pos=y[0]<.5,
    al=div(I(l[1]),one(mul(one(I(l[1])),I(y[1])))),Kr=nat(z,y,m);
 let dhi=qd(z[0],y[0],0)[1][1],dlo=qd(z[1],y[1],0)[1][0];
 let qhi=qd(z[0],y[pos?0:1],0)[0][1],qlo=qd(z[1],y[pos?1:0],0)[0][0];
 let Q=I(qhi),fa=one(im(sq(Q),2)),A=mul(mul(sub(I(z[1]),I(z[0])),sub(I(y[1]),I(y[0]))),I(Kr));
 function nom(w){
  let Qlo=sq(I(qlo))[0],Qhi=sq(Q)[1],x=I(Math.max(Qlo,Math.min(Qhi,w?.25:.5))),r=one(x);
  return rt(mul(x,w?mul(sq(r),r):r));
 }
 let bnorm=div(im(nom(false),4),im(pi,dlo)),wnorm=div(im(mul(nom(true),al),16),im(pi,dlo));
 let ri=div(mul(t,one(mul(t,y))),y), LP=mul(al,div(add(t,im(mul(l,y),4)),t));
 out.push({l,t,A,ri,y});
 }
 return out;
}



function recHi(r,n=192){
 let qTot=I(0);for(let k=0;k<n;k++){
  let q=[div(I(k),I(n))[0],div(I(k+1),I(n))[1]],qq=sq(q),qr=im(mul(q,r),2),b0=add(I(1),sq(r)),pref=div(mul(add(I(1),qq),rt(clip(one(qq),0,1))),pi);
  for(let e of [-1,1]){
   let b=add(b0,im(qr,e));
   if(b[0]<=0)continue;
   let sp=add(I(1),r),sm=clip(one(r),0,1),k0=mul(div(I(10),I(13)),b),m0=div(I(3),I(13));
   let p=div(sp,rt(add(mul(m0,sq(sp)),k0))),m=div(sm,rt(add(mul(m0,sq(sm)),k0)));
   let dif=Math.max(0,sub(p,m)[0]);
   qTot=add(qTot,div(mul(pref,I(dif)),b));
  }
 }
 const fac=div(I(5*128*8*13),I(48*315*11*10));
 return div(mul(fac,qTot),im(r,n))[0];
}
function rowNN(S,v,doD=true,doR=true){
 let v2=sq(v),rL=I(v[0]),rH=I(v[1]),adir=div(I(128*5),I(315*384)),arec=div(I(25*128*16),I(384*315*11)),d0=add(I(5),v2),dX=div(I(40),im(d0,11));
 const plus=add(I(1),v),minus=one(v);
 const dir=mul(mul(adir,d0),add(div(add(I(1),rL),rt(add(mul(div(I(3),I(11)),sq(plus)),dX))),div(clip(one(rH),0,1),rt(add(mul(div(I(3),I(11)),sq(minus)),dX)))))[0];
 let e0=add(I(1),mul(div(I(11),I(13)),v2)),rec=Math.max(div(arec,mul(e0,rt(e0)))[0],v[0]>=.5?recHi(v):0);
 let totals=[0,0];
 for(let {l,t,A,ri,y} of S){
   const P=div(im(mul(A,rt(ri)),2),pi),T=sub(I(2),t);
   for(let e of [-1,1]){
     const sv=im(v,e),f=mul(ri,sq(one(sv)));
     const kd=add(sq(add(t,mul(T,sv))),f),kr=add(sq(add(T,mul(t,sv))),f);
     const kd0=I(kd[0]),kr0=I(kr[0]);
     const ud=Math.max(0,sub(div(im(mul(l,v2),12),kd0),I(1))[1]);
     const ur=Math.max(0,sub(div(im(l,12),kr0),I(1))[1]);
     if(doD)totals[0]=up(totals[0]+div(im(P,2*ud),kd0)[1]);
     if(doR)totals[1]=up(totals[1]+div(im(P,ur),kr0)[1]);
   }
 }
 return [dir,rec,...totals];
}

const vals=[[52208,52200,52192,52182,52170,52158,52144,52128,52111,52092,52071,52048,52023,51995,51965,51933,51897,51858,51816,51770,51721,51667,51609,51546,51478,51405,51326,51242,51151,51053,50949,50838,50719,50593,50458,50315,50163,50002,49832,49652,49463,49263,49053,48833,48601,48359,48106,47841],[38458,38395,38290,38143,37956,37729,37464,37162,36824,36453,36050,35617,35156,34670,34159,33627,33076,32508,31925,31328,30721,30106,29483,28855,35149,35262,35366,35462,35550,35628,35696,35752,35797,35827,35839,35831,35798,35729,35610,35415,35190,34962,34649,34420,34152,33837,33466,33177],[1,5873,4612,4488,4649,4927,5274,5654,6060,6491,6925,7391,7868,8358,8870,9367,9857,10350,10842,11308,11792,12297,12790,13257,13689,14101,14482,14815,15136,15441,15720,15965,16174,16347,16500,16607,16676,16701,16686,16645,16610,16561,16487,16384,16250,16086,15899,15687],[11539,11569,11597,11622,11640,11655,11666,11672,11673,11669,11659,11642,11620,11593,11560,11522,11478,11431,11379,11320,11257,11187,11111,11027,10936,10840,10739,10631,10515,10391,10262,10128,9987,9840,9689,9535,9382,9226,9064,8895,8719,8536,8349,8155,7955,7753,7548,7336]],D=24,S=shapes(D,3,12),J=48,tail=5n*1000000n;
for(let j=0;j<J;j++){
 let a=rowNN(S,[j/J,(j+1)/J],j>0,true);
 for(let k of [1,3])if(!(k===1?a[k]>up(vals[k][j]/1000000):a[k]<dn(vals[k][j]/1000000)))throw Error("reciprocal native row");
 if(BigInt(vals[1][j]-2*vals[3][j]-4000)*4096n<=2n*tail)throw Error("reciprocal full margin");
 if(j>0){
  for(let k of [0,2])if(!(k===0?a[k]>up(vals[k][j]/1000000):a[k]<dn(vals[k][j]/1000000)))throw Error("direct native row");
  if(BigInt(vals[0][j]-2*vals[2][j]-13000)*4096n<=2n*tail)throw Error("direct full margin");
 }
}
const zs=[2**-24];
for(let k=24;k>=6;k--)for(let j=1;j<=4;j++)zs.push(2**(-k)*(1+j/4));
zs.push(1/48);zs.sort((a,b)=>a-b);
for(let i=0;i<zs.length-1;i++){
 let a=rowNN(S,[zs[i],zs[i+1]],true,false);
 if(!(a[0]>up(52000/1000000)&&a[2]<dn(1200/1000000)))throw Error("local direct row");
}
if((52000n-2n*1200n-13000n)*4096n<=2n*tail)throw Error("small direct full margin");
if((50000n-13000n)*60n<=2000000n)throw Error("analytic tiny direct margin");
console.log("NN actual DDNDDN physical original ratio lower bounds verified");
