
const abs=x=>x<0n?-x:x,gcd=(a,b)=>b?gcd(b,a%b):abs(a);
function Q(a,b=1){a=BigInt(a);b=BigInt(b);let g=gcd(a,b)*(b<0n?-1n:1n);return [a/g,b/g]}
const A=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),M=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),V=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),N=a=>Q(-a[0],a[1]),S=(a,b)=>A(a,N(b)),pw=(a,k)=>Q(a[0]**BigInt(k),a[1]**BigInt(k)),gt=(a,b)=>S(a,b)[0]>0n,min=(a,b)=>gt(a,b)?b:a;
const one=Q(1),zero=Q(0),half=Q(1,2),CAN=10n**16n;
function isqrt(n){let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y;}}
const rt=x=>Q(isqrt(x[0]*CAN**2n/x[1])+1n,CAN);
const fl=x=>x[0]*CAN/x[1],cl=x=>(x[0]*CAN+x[1]-1n)/x[1];
let B,Fh,Blo;function F(t){return A(one,M(gt(t,half)?Blo:B,S(t,half)));}
function f(m,k){return S(A(S(m,M(V(k,Q(3)),pw(m,3))),M(V(pw(k,2),Q(10)),pw(m,5))),M(V(pw(k,3),Q(42)),pw(m,7)));}
function pos(w,minus,lh,hbins){const dco=minus?A(one,w):S(one,w),max=minus?V(one,dco):one;let sum=0n;
 for(let i=0;i<hbins;i++){let l=M(max,Q(i,hbins)),h=M(max,Q(i+1,hbins)),d=min(M(l,S(one,l)),M(h,S(one,h))),k=lh===null?one:V(lh,A(lh,d));let mu=S(one,M(dco,h)),wgt=pw(F(l),3);
 const dm=gt(l,half)?M(l,S(one,l)):gt(half,h)?M(h,S(one,h)):Q(1,4); const fac=lh===null?one:Q(isqrt(V(A(lh,Q(1,4)),A(lh,dm))[0]*CAN**2n/V(A(lh,Q(1,4)),A(lh,dm))[1]),CAN);sum+=fl(M(fac,M(S(h,l),M(wgt,f(mu,k)))));
 }
 return Q(sum,CAN);
}
function neg(w,ll,n){let p=V(w,A(one,w));let tot=0n;
 for(let i=0;i<n;i++){let x=Q(i,n),y=Q(i+1,n),m=M(p,pw(x,2)),mh=M(p,pw(y,2)),nu=S(w,M(A(one,w),m)),d=M(mh,S(one,mh)),g=pw(S(Fh,M(B,m)),3);
  const R=rt(V(A(ll,Q(1,4)),A(ll,d)));const G=M(M(V(M(p,y),Q(n,2)),M(nu,g)),R);
  tot+=cl(G);
 }
 return Q(tot,CAN);
}
// An upper on exp(-x) by a finite positive e^x Taylor reciprocal.
function att(l,L){let q=M(Q(4),M(l,L)),term=one,u=one;
 for(let i=1;i<=12;i++){term=V(M(term,q),Q(i));u=A(u,term);}
 return V(one,u);
}

const lo=Number(process.argv[2]??502),hi=Number(process.argv[3]??540); if(!Number.isInteger(lo)||!Number.isInteger(hi)||lo<502||hi>600||lo>=hi)throw Error('expected width endpoints as integer thousandths in [.502,.600]'); const n=96,Ls=[Q(0),Q(1,1000),Q(1,250),Q(1,100),Q(1,40),Q(1,20),Q(1,10),Q(1,5),Q(2,5),Q(4,5),Q(1),null];
if(lo<502||hi>600||lo>=hi)throw Error('prepared new bands only');
let worst=0,adverse=0;
for(let j=lo;j<hi;j+=2){let wl=Q(j,1000),wh=Q(Math.min(j+2,hi),1000);
 for(let k=0;k<Ls.length-1;k++)for(let a=0;a<3;a++){Blo=Q(19*a,100);B=Q(19*(a+1),100);Fh=A(one,M(B,half));
 let ll=Ls[k],lh=Ls[k+1],mp=S(pos(wh,true,lh,n),neg(wh,ll,n)),pl=M(V(S(one,wh),A(one,wh)),pos(wl,false,lh,n)),margin=A(pl,mp[0]<0n?M(mp,att(wl,ll)):zero);
 if(margin[0]<0n){let bad=M(M(Q(2),M(B,A(one,wh))),N(margin));if(!gt(Q(1,810),bad)||k===Ls.length-2){console.log({j,k,a,m:Number(margin[0])/Number(margin[1])});throw Error('compensation failed')}adverse++;worst=Math.max(worst,Number(bad[0])/Number(bad[1]));}
 }
}console.log({lo,hi,adverse,worst});
