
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
 const yv=Math.max(y[0],Math.min(1/3,y[1])), yy=I(yv), ym=y[0]<=1/3&&1/3<=y[1]?div(I(4),I(27)):mul(yy,sq(one(yy)));let K=div(im(mul(mul(ym,rt(R)),div(a,I(m))),5),im(mul(D,add(I(1),I(slo))),6));
 return Math.min(K[1],mul(Y,div(I(5),I(6)))[1]);
}


function gen(D,k){let a=[2**(-D)];for(let j=D;j>1;j--)for(let i=1;i<=k;i++)a.push(2**(-j)*(1+i/k));return a.concat(a.slice(0,-1).reverse().map(x=>1-x));}
function shapes(D,k,m){
 let p=[2**(-D)];for(let i=D-1;i>=0&&2**(-i)<1/k;i--)p.push(2**(-i));let t0=[...p];for(let j=1;j<k;j++)p.push(j/k);p.push(...t0.reverse().map(x=>1-x));let out=[];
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
 let g=im(add(div(mul(l,y),t),mul(y,one(y))),4),c=sub(I(1),im(y,2)),ell=div(I(l[0]),one(mul(one(I(l[0])),I(y[0]))));out.push({A,g,c,ell,d:[dlo,dhi],q:[qlo,qhi]});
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

function lowerNN(v){
 let v2=sq(v),rL=I(v[0]),rH=I(v[1]),adir=div(I(128*5),I(315*384)),arec=div(I(25*128*16),I(384*315*11)),d0=add(I(5),v2),dX=div(I(40),im(d0,11));
 const plus=add(I(1),v),minus=one(v);
 const dir=mul(mul(adir,d0),add(div(add(I(1),rL),rt(add(mul(div(I(3),I(11)),sq(plus)),dX))),div(clip(one(rH),0,1),rt(add(mul(div(I(3),I(11)),sq(minus)),dX)))))[0];
 let e0=add(I(1),mul(div(I(11),I(13)),v2)),rec=Math.max(div(arec,mul(e0,rt(e0)))[0],v[0]>=.5?recHi(v):0);

 return [dir,rec];
}

const F1=div(I(128),I(315)),um=div(I(8),I(11)),G0=mul(div(I(5),I(32)),pi),b0=mul(F1,um),
      F2=div(I(128),I(231)),um2=div(I(8),I(13)),b2=mul(F2,um2);
function table(){
 const grid=[2**(-16)];for(let j=-16;j<14;j++)for(let k=1;k<=16;k++)grid.push((1+k/16)*2**j);
 let masses=[],N=96;
 for(let j=0;j<N;j++){
  const A=div(I(j),I(N)),B=div(I(j+1),I(N));
  let aa=[],bb=[],pa=I(1),pb=I(1);for(let k=0;k<=13;k++){aa.push(pa);bb.push(pb);pa=mul(pa,A);pb=mul(pb,B);}
  const M=(m,e)=>{
    let row=e===3?[1,-3,3,-1]:[1,-4,6,-4,1],z=I(0);
    for(let k=0;k<row.length;k++){let p=2*m+2*k+1;z=add(z,div(im(sub(bb[p],aa[p]),row[k]),I(p)));}
    return clip(im(z,(m===1?4:20)*(e===3?2:1)),0,10);
  };
  masses.push([sq(A),sq(B),M(1,3),M(2,3),M(1,4),M(2,4)]);
 }
 let tab=grid.map(a=>{
   let F1=I(0),F2=I(0),G1=I(0),G2=I(0);
   for(let [s1,s2,m1,m2,g1,g2] of masses){
     const u=[s1[0],s2[1]],b=clip(add(I(a),im(u,1-a)),Math.min(a,1),Math.max(a,1)),z=rt(b);
     F1=add(F1,div(m1,z));F2=add(F2,div(m2,z));let zz=mul(b,z);
     G1=add(G1,div(g1,zz));G2=add(G2,div(g2,zz));
   }
   return [F1,F2,G1,G2];
 });
 return {grid,tab};
}
const FT=table();
function ff(a,m,hi){
 const {grid,tab}=FT;
 if(a===Infinity)return 0;
 if(a<=grid[0])return hi?(m<2?1:Infinity):tab[0][m][0];
 if(a>=grid[grid.length-1]){
  if(!hi)return 0;
  const z=rt(I(a)),b=mul(div(I(m%2===0?5:15),I(m%2===0?32:64)),pi);
  // m=1 uses E sqrt(Z) from Gamma 2: 15pi/64; m=0 uses 5pi/32.
  if(m<2)return div(b,z)[1];return div(b,im(mul(z,I(a)),2))[1];
 }
 let l=0,r=grid.length-1;
 while(l+1<r){let i=(l+r)>>1;if(grid[i]<=a)l=i;else r=i;}
 return hi?tab[l][m][1]:tab[r][m][0];
}
function cmp(S,v,doD=true,doR=true){
 let v2=sq(v),rl=I(v[0]),rh=I(v[1]),plus=add(I(1),v),minus=clip(one(v),0,1),ap=sq(plus),am=sq(minus),
 dm=one(v2),u0=div(I(2),I(3)),u1=div(I(1),I(3));
 let out=[0,0];
 for(let {A,g,c,ell,d,q} of S){
  let P=div(mul(A,rt(g)),pi),L=im(mul(ell,g),2),qd0=rt(clip(one(sq(q)),0,1)),d2=sq(d),dq=mul(d2,c);
  let PD=div(mul(A,qd0),mul(pi,I(d[0]))),PR=div(mul(mul(A,qd0),I(d[1])),pi);
  for(let e of [-1,1]){
    if(doD){
     let a=add(sq(sub(I(1),im(mul(c,v),e))),mul(g,v2)),astd=add(mul(d2,sq(sub(I(1),im(mul(c,v),e)))),mul(sq(qd0),v2)),A0=I(a[0]);
     let high=up(ff(div(a,ap)[0],0,true)+(v[1]===1?1:ff(div(a,am)[0],0,true)));
     let low=dn(ff(div(a,ap)[1],1,false)+(v[1]===1?0:ff(div(a,am)[1],1,false)));
     let hi=Math.max(0,sub(I(high),mul(div(mul(L,v2),a),I(low)))[1]);
     const pr=Math.min(div(P,A0)[1],div(PD,astd)[1]);
     out[0]=up(out[0]+mul(I(pr),I(hi))[1]);
    }
    if(doR){
     let a=add(sq(sub(v,im(c,e))),g),astd=add(sq(sub(I(1),im(mul(dq,v),e))),mul(mul(d2,v2),sq(qd0))),A0=I(a[0]);
     let h=v[1]<=.5?div(I(4),I(5))[1]:v[1]<=.75?div(I(17),I(20))[1]:1;
     const x=div(a,ap),y=v[1]===1?I(Infinity):div(a,am);
     if(v[0]>0){
       let val=div(sub(I(ff(x[0],0,true)),I(ff(y[1],0,false))),rl)[1];h=Math.min(h,val);
     }
     if(v[1]<1){
        let d1=ff(x[0],2,true);
        if(isFinite(d1))h=Math.min(h,div(im(mul(a,I(d1)),4),sq(dm))[1]);
     }
     let dd=add(mul(u1,add(I(1),div(v2,I(3)))),mul(u0,a));
     let low=div(im(mul(a,b2),2),mul(dd,rt(dd)))[0];
     if(v[0]>0){
       const z0=div(sub(I(ff(x[1],1,false)),I(ff(y[0],1,true))),rh)[0];
       low=Math.max(low,z0);
     }
     if(v[1]<1)low=Math.max(low,div(im(mul(a,I(ff(y[1],3,false))),4),sq(dm))[0]);
     let hi=Math.max(0,sub(I(h),mul(div(L,a),I(Math.max(0,low))))[1]);
     const pr=Math.min(div(P,A0)[1],div(PR,astd)[1]);
     out[1]=up(out[1]+mul(I(pr),I(hi))[1]);
    }
  }
 }
 return out;
}

const D=20,S=shapes(D,80,16),J=40,K=[[52067n,38449n,1n,13922n],[52057n,38358n,1n,14992n],[52044n,38206n,1n,16042n],[52030n,37996n,1n,16634n],[52013n,37729n,1n,16778n],[51995n,37406n,1n,16623n],[51974n,37031n,28757n,16285n],[51951n,36605n,27874n,15742n],[51925n,36133n,27028n,15233n],[51896n,35617n,26215n,14801n],[51865n,35061n,25427n,14420n],[51829n,34468n,24670n,14104n],[51790n,33843n,23936n,13825n],[51747n,33188n,23229n,13584n],[51700n,32508n,22545n,13364n],[51648n,31806n,21884n,13169n],[51590n,31087n,21244n,12972n],[51527n,30353n,20617n,12779n],[51457n,29608n,20014n,12588n],[51381n,28855n,19415n,12405n],[51298n,34291n,18836n,12237n],[51207n,34420n,18267n,12069n],[51108n,34532n,17710n,11905n],[51001n,34630n,17165n,11744n],[50884n,34710n,16627n,11587n],[50757n,34773n,16100n,11431n],[50620n,34816n,15581n,11275n],[50472n,34835n,15071n,11121n],[50313n,34826n,14565n,10967n],[50141n,34782n,14070n,10811n],[49957n,34691n,13581n,10654n],[49761n,34524n,13096n,10496n],[49550n,34279n,12618n,10338n],[49326n,34001n,12143n,10174n],[49087n,33692n,11667n,10004n],[48833n,33349n,11194n,9829n],[48565n,33024n,10717n,9645n],[48280n,32702n,10235n,9449n],[47980n,32355n,9746n,9243n],[47663n,32002n,29253n,8964n]];
for(let j=0;j<J;j++){let v=[j/J,(j+1)/J],a=lowerNN(v),b=cmp(S,v,j>=6,true);
 if(!(a[1]>up(Number(K[j][1])/1000000)&&b[1]<dn(Number(K[j][3])/1000000)))throw Error("reciprocal directed row "+j);
 if(j>=6&&!(a[0]>up(Number(K[j][0])/1000000)&&b[0]<dn(Number(K[j][2])/1000000)))throw Error("direct directed row "+j);
}
console.log("Directed NN contrast ratio rows verified");
