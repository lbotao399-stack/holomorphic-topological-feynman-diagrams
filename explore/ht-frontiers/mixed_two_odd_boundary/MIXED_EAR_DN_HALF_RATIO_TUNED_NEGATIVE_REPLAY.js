const {Worker}=require("node:worker_threads");
function run(code,data){return new Promise((yes,no)=>{const wk=new Worker("const {parentPort,workerData:job}=require('node:worker_threads');\n"+code,{eval:true,workerData:data});wk.once("message",yes);wk.once("error",no);wk.once("exit",c=>{if(c)no(Error("worker "+c));});});}
const ea="const ONE=[1,1],ZERO=[0,0],E=2**-48;\nfunction dn(x){return x-E*(Math.abs(x)+1)}function up(x){return x+E*(Math.abs(x)+1)}\nconst rat=(a,b=1)=>[dn(a/b),up(a/b)],ia=(a,b)=>[dn(a[0]+b[0]),up(a[1]+b[1])],neg=a=>[-a[1],-a[0]],sub=(a,b)=>ia(a,neg(b));\nfunction im(x,y){let a=x[0]*y[0],b=x[0]*y[1],c=x[1]*y[0],d=x[1]*y[1];return [dn(Math.min(a,b,c,d)),up(Math.max(a,b,c,d))]}\nconst div=(x,y)=>{if(y[0]<=0)throw Error('den');return im(x,[dn(1/y[1]),up(1/y[0])])};\nconst bits=new DataView(new ArrayBuffer(8));\nfunction dy(x){bits.setFloat64(0,x);const b=bits.getBigUint64(0),ex=Number((b>>52n)&2047n),ma=b&((1n<<52n)-1n);return [ex===0?ma:ma+(1n<<52n),ex===0?-1074:ex-1075]}\nfunction leSquare(x,y){const [a,p]=dy(x),[b,q]=dy(y),s=2*p-q;return s>=0?(a*a<<BigInt(s))<=b:a*a<=(b<<BigInt(-s))}\nfunction geSquare(x,y){const [a,p]=dy(x),[b,q]=dy(y),s=2*p-q;return s>=0?(a*a<<BigInt(s))>=b:a*a>=(b<<BigInt(-s))}\nconst sqrt=x=>{let a=Math.max(0,x[0]),b=Math.max(0,x[1]),l=Math.max(0,dn(Math.sqrt(a))),h=up(Math.sqrt(b));if(!leSquare(l,a)||!geSquare(h,b))throw Error('sqrt enclosure');return [l,h]};\nconst sq=x=>im(x,x),pow=(x,n)=>n===0?ONE:im(x,pow(x,n-1));\nconst min=Math.min,max=Math.max,clip=x=>[Math.max(x[0],0),Math.min(x[1],1)];\n\nconst sqr=x=>{let a=x[0],b=x[1];return [a<=0&&b>=0?0:Math.max(0,dn(Math.min(a*a,b*b))),up(Math.max(a*a,b*b))]};\nfunction fsqrt(a,b){let A=Math.max(0,a),B=Math.max(0,b),l=Math.max(0,dn(Math.sqrt(A))),h=up(Math.sqrt(B));if(l&&!(l*l>2**-900&&l*l*(1+2**-47)<=A)&&!leSquare(l,A))throw Error('sqrt lower');if(!(h*h>2**-900&&h*h*(1-2**-47)>=B)&&!geSquare(h,B))throw Error('sqrt upper');return [l,h]}\nconst pi=[rat(157,50)[0],rat(22,7)[1]],STEP=2048,EMAX=131072,ET=[ONE];\nlet e=ONE,ep=ONE,qStep=rat(1,STEP),z0=ONE;\nfor(let i=1;i<=9;i++){ep=im(ep,im(qStep,rat(1,i)));z0=i%2?sub(z0,ep):ia(z0,ep);}\nz0=[z0[0],up(z0[1]+im(ep,im(qStep,rat(1,10)))[1])];\nfor(let i=1;i<=EMAX;i++){e=clip(im(e,z0));ET.push(e)}\nfunction expneg(z){let i=Math.max(0,Math.min(EMAX,Math.floor(dn(z[0]*STEP)))),j=Math.max(0,Math.ceil(up(z[1]*STEP)));return [j>EMAX?0:ET[j][0],ET[i][1]];}\n\n\nconst Delta=ONE, amin=rat(1,2),amax=rat(17,25),ar=[amin[0],amax[1]];\nconst Cnorm=div(ONE,sqrt(pi));\n\nconst TT=ET.map(e=>clip(div(sub(ONE,e),ia(ONE,e))));\nfunction tanh(u){\n let a=Math.max(0,Math.min(EMAX,Math.floor(dn(u[0]*2*STEP))));\n let b=Math.max(0,Math.ceil(up(u[1]*2*STEP)));\n return [TT[a][0],b>EMAX?1:TT[b][1]];\n}\nfunction rangeabs(x){return x[0]<=0&&x[1]>=0?[0,Math.max(-x[0],x[1])]:[Math.min(Math.abs(x[0]),Math.abs(x[1])),Math.max(Math.abs(x[0]),Math.abs(x[1]))]}\nfunction HH(u){let [a,b]=tanh(rangeabs(u));return [Math.max(0,dn(1-b*b)),Math.min(1,up(1-a*a))];}\nfunction hAt(a,z){if(a===0||z===1)return ZERO;const q=a*(1-z)/(1-a*a*z);return [Math.max(0,q-2**-43),Math.min(1,q+2**-43)];}\n\nconst NQ=640,NT=512,NY=144,first=25,ac=rat(119,200),w=rat(1,2),multi=rat(2),qmax=rat(4);\nconst combineC=[1,4,6,4,1],combineP=[1,3,3,1],p4=[1,1,2,4,40],d4=[1,2,4,40,16],ga=[1,2,6,32,100];\n\nconst sc=sqrt(rat(1,3)),norm=div(ONE,sqrt(pi));\nconst ys=[];\nfor(let j=0;j<NY;j++)for(const sign of [-1,1])ys.push(im(rat(1,2*NY),ia(rat(2*j+1),im([sign,sign],sc))));\nfunction ferr(m,fl,ymax){\n let z=ZERO;\n for(let k=0;k<=4;k++)z=ia(z,im(rat(combineC[k]*ga[4-k]*fl[k]),pow([0,m[1]],k)));\n const c=im(im(rat(2,4320),norm),im([ymax,ymax],pow(div([ymax,ymax],rat(NY)),4)));\n return up(im(c,z)[1]+1e-7);\n}\nfunction signTanh(x){if(x[0]>=0)return tanh(x);if(x[1]<=0)return neg(tanh(neg(x)));return [-tanh([0,-x[0]])[1],tanh([0,x[1]])[1]];}\nfunction markers(m,s,shift,phase){\n let H0=ZERO,P0=ZERO,HD=ZERO,PD=ZERO;\n const B=signTanh(shift),v=sqr(B),hm=sub(ONE,v),phaseM=sub(phase,ONE);\n \n const ymax=s[0]>0?Math.min(4,up(10/s[0])):4,unit=[ymax,ymax],dw=im(div(unit,rat(2*NY)),norm);\n for(const r of ys){\n   const y=im(unit,r),q=im(dw,expneg(sqr(y))),e=im(s,y);\n \n   for(const pt of [ia(m,e),sub(m,e)]){\n      const A=signTanh(pt),u=sqr(A),H=clip(sub(ONE,u)),Z=sub(ONE,im(u,v)),U=sub(ONE,im(A,B));\n      const hM=div(sub(A,B),U),HM=div(im(H,hm),sqr(U));\n      const dHd=neg(div(im(im(v,H),ia(sub(ONE,im(rat(3),u)),im(im(u,v),ia(ONE,u)))),sqr(Z)));\n      const dHp=neg(div(im(im(rat(2),H),ia(im(A,v),im(w,B))),Z));\n      H0=ia(H0,im(q,H));P0=ia(P0,im(q,im(rat(2),A)));\n      HD=ia(HD,im(q,ia(dHd,im(rat(1,2),im(phaseM,HM)))));\n      PD=ia(PD,im(q,ia(dHp,im(rat(3,2),im(phaseM,hM)))));\n   }\n }\n const eh=ferr(s,d4,ymax),ep=ferr(s,p4,ymax);\n H0=clip(ia(H0,[-eh,eh]));\n P0=ia(P0,[-2*ep,2*ep]);\n HD=ia(HD,[-2*eh,2*eh]);\n PD=ia(PD,[-4*ep,4*ep]);\n return [H0,P0,HD,PD];\n}\nconst TH=Array.from({length:NT},(_,i)=>{\n const th=clip([rat(i,NT)[0],rat(i+1,NT)[1]]),m=sub(ONE,th),v=sub(rat(1,2),th),z=ia(ONE,im(ac,v));\n const A=[],B=[];\n for(let j=0;j<=4;j++){\n  A.push(im(rat(combineC[j]),im(pow(z,4-j),pow(v,j))));\n  let x=j<=3?im(ac,im(rat(combineP[j]),im(pow(z,3-j),pow(v,j)))):ZERO;\n  if(j>=1)x=ia(x,im(rat(combineP[j-1]),im(pow(z,4-j),pow(v,j-1))));\n  B.push(x);\n }\n return [th,m,sqrt(im(th,m)),A,B];\n});\nconst TM=Array.from({length:NT},(_,i)=>{\n const th=rat(2*i+1,2*NT),m=sub(ONE,th),v=sub(rat(1,2),th),z=ia(ONE,im(ac,v));\n const A=[],B=[];\n for(let j=0;j<=4;j++){\n  A.push(im(rat(combineC[j]),im(pow(z,4-j),pow(v,j))));\n  let x=j<=3?im(ac,im(rat(combineP[j]),im(pow(z,3-j),pow(v,j)))):ZERO;\n  if(j>=1)x=ia(x,im(rat(combineP[j-1]),im(pow(z,4-j),pow(v,j-1))));\n  B.push(x);\n }\n return [th,m,sqrt(im(th,m)),A,B];\n});\n\nfunction fall(n,r){let v=1;for(let i=0;i<r;i++)v*=n-i;return v;}\nfunction bd(f,g,r){\n const z=rat(13,10),v=rat(1,2);let y=ZERO;\n for(let i=0;i<=r;i++)if(i<=f&&r-i<=g){\n  const c=rat((r===2&&i===1?2:1)*fall(f,i)*fall(g,r-i));\n  y=ia(y,im(c,im(pow(ac,i),im(pow(z,f-i),pow(v,g-(r-i))))));\n }\n return y;\n}\nconst DA=Array.from({length:5},(_,j)=>Array.from({length:3},(_,r)=>im(rat(combineC[j]),bd(4-j,j,r))));\nconst PA=Array.from({length:5},(_,j)=>Array.from({length:3},(_,r)=>ia(j<=3?im(ac,im(rat(combineP[j]),bd(3-j,j,r))):ZERO,j>=1?im(rat(combineP[j-1]),bd(4-j,j-1,r)):ZERO)));\n\nfunction markerBd(m,L){\n const inv=div(ONE,L),i2=sqr(inv),V1=ia(rat(1,2),rat(2,NT)),V2=ia(rat(1,3),rat(4,NT));\n const f1=ia(rat(3*m[1],2),im(im(rat(m[2],4),inv),V1));\n const f2=ia(ia(rat(9*m[2],4),im(rat(m[2],2),inv)),ia(im(im(rat(3*m[3],4),inv),V1),im(im(rat(m[4],16),i2),V2)));\n return [rat(m[0]),f1,f2];\n}\nfunction thetaErr(AB,MB,k,c){\n const er=ia(ia(im(AB[k][2],MB[0]),im(rat(2),im(AB[k][1],MB[1]))),im(AB[k][0],MB[2]));\n return im(rat(c,24*NT*NT),er)[1];\n}\nconst table=[];\nfor(let v=job.lo;v<job.hi;v++){\n const ql=rat(4*v*v,NQ*NQ),qh=rat(4*(v+1)*(v+1),NQ*NQ),qm=im(rat(1,2),ia(ql,qh)),L=sqr(qm),phase=expneg(im(rat(2),L));\n const Dw=Array(5).fill(ZERO),D0=Array(5).fill(ZERO),Pw=Array(5).fill(ZERO),P0=Array(5).fill(ZERO);\n const mid=L[0]>=.0075; for(const [th,m,s,A,B] of (mid?TM:TH)){\n  const [H0,HP0,HD,HP]=markers(m,div(s,qm),im(w,th),phase);\n  for(let j=0;j<=4;j++){\n   Dw[j]=ia(Dw[j],im(A[j],HD));D0[j]=ia(D0[j],im(A[j],H0));\n   Pw[j]=ia(Pw[j],im(B[j],HP));P0[j]=ia(P0[j],im(B[j],HP0));\n  }\n }\n \n const ws=[Dw,Pw,D0,P0].map(x=>x.map(y=>im(rat(1,NT),y)));\n if(mid){\n  const h=markerBd(d4,L),p=markerBd(p4,L);\n  const err=[DA,PA,DA,PA].map((B,j)=>Array.from({length:5},(_,k)=>thetaErr(B,j%2?p:h,k,[2,4,1,2][j])));\n  for(let i=0;i<4;i++)for(let j=0;j<5;j++)ws[i][j]=ia(ws[i][j],[-err[i][j],err[i][j]]);\n }\n table.push([ql,qh,...ws]);\n}\nparentPort.postMessage(table);\n";const sa="// Standalone exact check of the covariance-weighted Mellin reduction at s=0.\n// No imports or floating-point arithmetic in any equality.\nconst A=x=>x<0n?-x:x, gcd=(x,y)=>y?gcd(y,x%y):A(x);\nfunction Q(x,y=1n){x=BigInt(x);y=BigInt(y);if(!y)throw Error('zero denominator');const g=gcd(x,y)*(y<0n?-1n:1n);return [x/g,y/g]}\nconst add=(x,y)=>Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),mul=(x,y)=>Q(x[0]*y[0],x[1]*y[1]),eq=(x,y)=>x[0]===y[0]&&x[1]===y[1],rdiv=(x,y)=>Q(x[0]*y[1],x[1]*y[0]);\nconst choose=(n,k)=>{let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a;};\nconst ints=(n,f)=>Array.from({length:n},(_,j)=>f(j));\nfunction P(k,s) {let q=Q(0);\n for(let i=0;i<=k+1;i++)for(let l=0;l<=i;l++)for(let h=0;h<=i-l;h++){\n  const K=k+1-i,N=i-l-h,m=k+1-l;\n  const H1=ints(K,j=>Q(1-s+j)),H2=ints(i-l,j=>Q(1-s+j)),I1=ints(K+h,j=>Q(3-2*s+2*j,2)),I2=ints(N,j=>Q(1-2*s+2*j,2));\n  const dh=Math.ceil(m/2),di=Math.floor(m/2);\n  (K>=i-l?H1:H2).splice(0,dh);\n  if(K+h>=di)I1.splice(0,di);else I2.splice(1,di);\n  const z=[...H1,...H2,...I1,...I2,...ints(l,j=>Q(1+2*s+2*j,2))].reduce(mul,Q(1));\n  q=add(q,mul(z,Q(choose(k+1,i)*choose(i,l)*choose(i-l,h),BigInt(k+2+l-i+h)*2n**BigInt(m))));\n }\n return q;\n}\nfunction coeff(k,j){let d=1n;for(let l=1;l<=k+4;l++)if(l!==j)d*=BigInt(l-j);return mul(Q(96,5n*d),P(k,j))}\nfunction G(t){if(t===1||t===2)return [Q(1),t===1?1:0];if(t<1)throw Error('pole');let [v,p]=G(t-2);return [mul(Q(t-2,2),v),p]}\nfunction B(a,b){let [x,i]=G(a),[y,j]=G(b),[z,k]=G(a+b);return [rdiv(mul(x,y),z),i+j-k]}\nfunction native(k){let S=Q(0),deg=null;\n for(let i=0;i<=k+1;i++)for(let l=0;l<=i;l++)for(let h=0;h<=i-l;h++){\n  let x=Q(choose(k+1,i)*choose(i,l)*choose(i-l,h),k+2+l-i+h),p=0;\n  for(let [u,v] of [[3,7+2*k],[3+2*i,4+2*k-2*i],[1+2*l,2+2*i-2*l],[5+2*k-2*i+2*h,1+2*i-2*l-2*h]]){const [w,e]=B(u,v);x=mul(x,w);p+=e}\n  if(deg===null)deg=p;if(deg!==p)throw Error('inconsistent pi power');S=add(S,x);\n }\n if(deg!==4)throw Error('wrong pi power');return S;\n}\n\nfunction cp(k){\nlet C=ints(k+4,j=>Q(0));\nfor(let i=0;i<=k;i++)for(let j=0;j<i+4;j++)C[j]=add(C[j],mul(Q(choose(k,i)*(-2n)**BigInt(i)),coeff(i,j+1)));\nreturn C;\n}\nfunction bern(c){let n=c.length-1;return ints(n+1,k=>ints(k+1,i=>mul(c[i],Q(choose(k,i),choose(n,i)))).reduce(add,Q(0)))}\n\nconst ONE=[1,1],ZERO=[0,0],E=2**-48;\nfunction dn(x){return x-E*(Math.abs(x)+1)}function up(x){return x+E*(Math.abs(x)+1)}\nconst rat=(a,b=1)=>[dn(a/b),up(a/b)],ia=(a,b)=>[dn(a[0]+b[0]),up(a[1]+b[1])],neg=a=>[-a[1],-a[0]],sub=(a,b)=>ia(a,neg(b));\nfunction im(x,y){let a=x[0]*y[0],b=x[0]*y[1],c=x[1]*y[0],d=x[1]*y[1];return [dn(Math.min(a,b,c,d)),up(Math.max(a,b,c,d))]}\nconst div=(x,y)=>{if(y[0]<=0)throw Error('den');return im(x,[dn(1/y[1]),up(1/y[0])])};\nconst bits=new DataView(new ArrayBuffer(8));\nfunction dy(x){bits.setFloat64(0,x);const b=bits.getBigUint64(0),ex=Number((b>>52n)&2047n),ma=b&((1n<<52n)-1n);return [ex===0?ma:ma+(1n<<52n),ex===0?-1074:ex-1075]}\nfunction leSquare(x,y){const [a,p]=dy(x),[b,q]=dy(y),s=2*p-q;return s>=0?(a*a<<BigInt(s))<=b:a*a<=(b<<BigInt(-s))}\nfunction geSquare(x,y){const [a,p]=dy(x),[b,q]=dy(y),s=2*p-q;return s>=0?(a*a<<BigInt(s))>=b:a*a>=(b<<BigInt(-s))}\nconst sqrt=x=>{let a=Math.max(0,x[0]),b=Math.max(0,x[1]),l=Math.max(0,dn(Math.sqrt(a))),h=up(Math.sqrt(b));if(!leSquare(l,a)||!geSquare(h,b))throw Error('sqrt enclosure');return [l,h]};\nconst sq=x=>im(x,x),pow=(x,n)=>n===0?ONE:im(x,pow(x,n-1));\nconst min=Math.min,max=Math.max,clip=x=>[Math.max(x[0],0),Math.min(x[1],1)];\n\nconst sqr=x=>{let a=x[0],b=x[1];return [a<=0&&b>=0?0:Math.max(0,dn(Math.min(a*a,b*b))),up(Math.max(a*a,b*b))]};\nfunction fsqrt(a,b){let A=Math.max(0,a),B=Math.max(0,b),l=Math.max(0,dn(Math.sqrt(A))),h=up(Math.sqrt(B));if(l&&!(l*l>2**-900&&l*l*(1+2**-47)<=A)&&!leSquare(l,A))throw Error('sqrt lower');if(!(h*h>2**-900&&h*h*(1-2**-47)>=B)&&!geSquare(h,B))throw Error('sqrt upper');return [l,h]}\nconst pi=[rat(157,50)[0],rat(22,7)[1]],STEP=2048,EMAX=131072,ET=[ONE];\nlet e=ONE,ep=ONE,qStep=rat(1,STEP),z0=ONE;\nfor(let i=1;i<=9;i++){ep=im(ep,im(qStep,rat(1,i)));z0=i%2?sub(z0,ep):ia(z0,ep);}\nz0=[z0[0],up(z0[1]+im(ep,im(qStep,rat(1,10)))[1])];\nfor(let i=1;i<=EMAX;i++){e=clip(im(e,z0));ET.push(e)}\nfunction expneg(z){let i=Math.max(0,Math.min(EMAX,Math.floor(dn(z[0]*STEP)))),j=Math.max(0,Math.ceil(up(z[1]*STEP)));return [j>EMAX?0:ET[j][0],ET[i][1]];}\n\nconst positiveMass=(x)=>{if(x[0]<0n)throw Error('not nonnegative');if(x[0]===0n)return ZERO;let a=Number(x[0])/Number(x[1]);return [a*(1-E),a*(1+E)]};\nconst chooseI=(n,j)=>positiveMass(Q(choose(n,j))), gt=(a,b)=>a[0]*b[1]>b[0]*a[1];\nconst fact= x=>x<2?1n:BigInt(x)*fact(x-1);\n\n\nconst rneg=x=>Q(-x[0],x[1]);\nfunction atanBounds(q){\n const X=Q(1,q),X2=mul(X,X);let p=X,S=Q(0);\n for(let j=0;j<40;j++){const v=mul(p,Q(1,2*j+1));S=add(S,j%2?rneg(v):v);p=mul(p,X2);}\n return [S,add(S,mul(p,Q(1,81)))];\n}\nconst MA=atanBounds(5),MB=atanBounds(239),pilo=add(mul(Q(16),MA[0]),rneg(mul(Q(4),MB[1]))),pihi=add(mul(Q(16),MA[1]),rneg(mul(Q(4),MB[0])));\nconst piFine=[positiveMass(pilo)[0],positiveMass(pihi)[1]],invPi=div(ONE,sqrt(piFine)),K=9,TAY=104,w=rat(1,2);\nconst polys=ints(K,j=>cp(2*j));\nfor(const ps of polys)bern(ps).forEach(positiveMass);\nconst MM=ints(K,j=>ints(TAY+2,n=>positiveMass(polys[j].map((c,k)=>mul(c,Q(2,n+2*k+2))).reduce(add,Q(0)))));\nconst act=ints(K,j=>{\n let m=Q(0),[den,p]=B(3,7);\n for(let k=0;k<=2*j;k++){const [bv,pv]=B(3+2*k,7);if(p!==pv)throw Error('active scale');m=add(m,mul(rdiv(bv,den),Q(choose(2*j,k)*(-2n)**BigInt(k))));}\n if(j===8&&!gt(Q(13,400),m))throw Error('active tail moment');\n return positiveMass(m);\n});\nif(MM[8][0][1]>=rat(1,200)[0])throw Error('mixed tail cap');\nconst ec=[];\nfor(let n=0;n<TAY+2;n++){if(n===0)ec.push(Q(1));else if(n===1)ec.push(Q(2));else ec.push(mul(ec[n-2],Q(2,n)));}\n\nconst steps=[];\nfor(let k=0;k<14;k++)for(let j=0;j<1024;j++){const v=Q((2n**BigInt(k))*BigInt(1024+j),1024000);if(gt(Q(12),v))steps.push(v);}\nsteps.push(Q(12));\nfunction evalPin(a){\n const b=positiveMass(a),s=sqrt(im(w,b)),xs=[ONE];for(let n=1;n<TAY+2;n++)xs.push(im(xs[n-1],s));\n const ts=ints(TAY+2,n=>{const v=im(positiveMass(mul(ec[n],Q(n+1))),xs[n]);return n%2?im(v,invPi):v;});\n const E=div(ia(ts[TAY],ts[TAY+1]),rat(3,4));\n return ints(K,j=>{let y=ZERO;for(let n=0;n<TAY;n++){const v=im(ts[n],MM[j][n]);y=ia(y,n%2?neg(v):v);}return clip(ia(y,[-E[1],E[1]]));});\n}\nconst inv=ints(K,j=>positiveMass(Q(1,fact(2*j))));\nfunction powWeight(j,b){return im(inv[j],im(expneg(im(rat(2),b)),pow(im(rat(2),b),2*j)));}\nconst lim=positiveMass(Q(1,fact(18)));\n\nfunction bounds(bl,br,L,R){\n let S=ZERO,ST=ZERO;const b=[bl[0],br[1]],uu=im(rat(2),br);\n for(let j=0;j<K;j++){\n  const z=clip(sub(act[j],[R[j][0],L[j][1]])),v=powWeight(j,bl),q=powWeight(j,br);\n  let yl=Math.min(v[0],q[0]),yh=Math.max(v[1],q[1]);\n  if(j>=bl[0]&&j<=br[1])yh=Math.max(yh,powWeight(j,rat(j))[1]);\n  const term=im(z,[yl,yh]);S=ia(S,term);if(j)ST=ia(ST,term);\n }\n let rho=ONE;if(uu[1]<18)rho=clip(div(im(expneg(uu),im(pow(uu,18),lim)),sub(ONE,div(uu,rat(19)))));\n const tails=[-im(rat(1,200),rho)[1],im(rat(7,200),rho)[1]];\n const v=ia(S,tails),pin=im(im(rat(1024,525),invPi),sqrt(im(w,b))),pinL=im(im(rat(1024,525),invPi),sqrt(im(w,bl))),pinR=im(im(rat(1024,525),invPi),sqrt(im(w,br)));\n const dl=sub(sub(ONE,L[0]),pinL),dr=sub(sub(ONE,R[0]),pinR),ex=expneg(im(rat(2),b)),de=ia(im(ex,[dr[0],dl[1]]),im(pin,sub(ex,ONE)));\n return [v,ia(de,ia(ST,tails))];\n}\nconst table=[];let prev=evalPin(steps[0]);\nfor(let i=0;i<steps.length-1;i++){\n const l=steps[i],r=steps[i+1],mid=mul(Q(1,2),add(l,r)),bl=positiveMass(l),br=positiveMass(r),bm=positiveMass(mid),post=evalPin(r),mp=evalPin(mid);\n const [B,def]=bounds(bl,br,prev,post),[Bm,Dm]=bounds(bm,bm,mp,mp);\n table.push([bl,br,B,def,bm,Bm,Dm]);prev=post;\n}\n\n\nparentPort.postMessage(table);\n";
const nj=7,first=25,last=640;
Promise.all([...Array.from({length:nj},(_,i)=>run(ea,{lo:first+Math.floor((last-first)*i/nj),hi:first+Math.floor((last-first)*(i+1)/nj)})),run(sa,{})]).then(all=>{
const shapeTable=all.pop(),earTable=all.flat();
const ONE=[1,1],ZERO=[0,0],E=2**-48;
function dn(x){return x-E*(Math.abs(x)+1)}function up(x){return x+E*(Math.abs(x)+1)}
const rat=(a,b=1)=>[dn(a/b),up(a/b)],ia=(a,b)=>[dn(a[0]+b[0]),up(a[1]+b[1])],neg=a=>[-a[1],-a[0]],sub=(a,b)=>ia(a,neg(b));
function im(x,y){let a=x[0]*y[0],b=x[0]*y[1],c=x[1]*y[0],d=x[1]*y[1];return [dn(Math.min(a,b,c,d)),up(Math.max(a,b,c,d))]}
const div=(x,y)=>{if(y[0]<=0)throw Error('den');return im(x,[dn(1/y[1]),up(1/y[0])])};
const bits=new DataView(new ArrayBuffer(8));
function dy(x){bits.setFloat64(0,x);const b=bits.getBigUint64(0),ex=Number((b>>52n)&2047n),ma=b&((1n<<52n)-1n);return [ex===0?ma:ma+(1n<<52n),ex===0?-1074:ex-1075]}
function leSquare(x,y){const [a,p]=dy(x),[b,q]=dy(y),s=2*p-q;return s>=0?(a*a<<BigInt(s))<=b:a*a<=(b<<BigInt(-s))}
function geSquare(x,y){const [a,p]=dy(x),[b,q]=dy(y),s=2*p-q;return s>=0?(a*a<<BigInt(s))>=b:a*a>=(b<<BigInt(-s))}
const sqrt=x=>{let a=Math.max(0,x[0]),b=Math.max(0,x[1]),l=Math.max(0,dn(Math.sqrt(a))),h=up(Math.sqrt(b));if(!leSquare(l,a)||!geSquare(h,b))throw Error('sqrt enclosure');return [l,h]};
const sq=x=>im(x,x),pow=(x,n)=>n===0?ONE:im(x,pow(x,n-1));
const min=Math.min,max=Math.max,clip=x=>[Math.max(x[0],0),Math.min(x[1],1)];

const sqr=x=>{let a=x[0],b=x[1];return [a<=0&&b>=0?0:Math.max(0,dn(Math.min(a*a,b*b))),up(Math.max(a*a,b*b))]};
function fsqrt(a,b){let A=Math.max(0,a),B=Math.max(0,b),l=Math.max(0,dn(Math.sqrt(A))),h=up(Math.sqrt(B));if(l&&!(l*l>2**-900&&l*l*(1+2**-47)<=A)&&!leSquare(l,A))throw Error('sqrt lower');if(!(h*h>2**-900&&h*h*(1-2**-47)>=B)&&!geSquare(h,B))throw Error('sqrt upper');return [l,h]}
const pi=[rat(157,50)[0],rat(22,7)[1]],STEP=2048,EMAX=131072,ET=[ONE];
let e=ONE,ep=ONE,qStep=rat(1,STEP),z0=ONE;
for(let i=1;i<=9;i++){ep=im(ep,im(qStep,rat(1,i)));z0=i%2?sub(z0,ep):ia(z0,ep);}
z0=[z0[0],up(z0[1]+im(ep,im(qStep,rat(1,10)))[1])];
for(let i=1;i<=EMAX;i++){e=clip(im(e,z0));ET.push(e)}
function expneg(z){let i=Math.max(0,Math.min(EMAX,Math.floor(dn(z[0]*STEP)))),j=Math.max(0,Math.ceil(up(z[1]*STEP)));return [j>EMAX?0:ET[j][0],ET[i][1]];}



const w=rat(1,2),pinK=im(rat(1024,525),div(ONE,sqrt(pi)));
const pol=Array(5).fill(ZERO),absI=x=>Math.max(Math.abs(x[0]),Math.abs(x[1]));
function fw(n,bl,bh,L){
 const f=b=>{const z=ia(b,L),q=pow(div(b,z),4);return n===4?q:div(q,z)};
 if(n===4)return [f(bl)[0],f(bh)[1]];
 return [Math.min(f(bl)[0],f(bh)[0]),Math.max(f(bl)[1],f(bh)[1])];
}
function HW(n,bl,bh,Ll,Lh){
 const [lo]=fw(n,bl,bh,Lh),[_,rhi]=fw(n,bl,bh,Ll);let hi=rhi;
 if(n===5&&bl[0]<=im(rat(4),Ll)[1]&&im(rat(4),Ll)[0]<=bh[1])hi=Math.max(hi,div(rat(256,3125),Ll)[1]);
 return [lo,hi];
}


const part=[];let EQ=ZERO;
const aa=rat(62,100),tmax=rat(2),two=rat(2),wmin=rat(1,2);
const Ae=rat(6,5),Pe=rat(68,100);
function absBox(x){return [0,Math.max(Math.abs(x[0]),Math.abs(x[1]))];}
function Rbd(D,P,Th,qh){
 return [ia(D[0],im(Th,P[0])),ia(ia(D[1],im(Th,P[1])),im(im(rat(2),qh),P[0])),
 ia(ia(D[2],im(Th,P[2])),ia(im(im(rat(4),qh),P[1]),im(rat(2),P[0])))];
}
function miderr(alpha,G,r1,r2,Ll,Lh,Tl,Th,qh,R){
 const a1=ia(r1,im(im(rat(2),alpha),qh)),a2=ia(ia(r2,im(rat(2),alpha)),ia(im(im(rat(4),sqr(alpha)),Lh),im(im(im(rat(4),alpha),qh),r1)));
 return im(im(G,expneg(im(alpha,Tl))),ia(R[2],ia(im(im(rat(2),a1),R[1]),im(a2,R[0]))));
}

let EB=ZERO;
function Berr(F0,F1,F2,alpha,R0,R1,W,bl,Tl){
 const k=div(alpha,w),ex=expneg(im(alpha,Tl)),b2=sqr(bl);
 const g1=div(rat(4),bl),g2=div(rat(25),b2);
 const A0=im(ex,F0),A1=im(ex,ia(F1,im(k,F0))),A2=im(ex,ia(F2,ia(im(im(rat(2),k),F1),im(sqr(k),F0))));
 return im(W,ia(im(A2,R0),ia(im(im(rat(2),A1),ia(R1,im(g1,R0))),im(A0,ia(im(im(rat(2),g1),R1),im(g2,R0))))));
}
for(const [bl,bh,B,deficit,bm,Bm,Dm] of shapeTable){
 const b=[bl[0],bh[1]],C=im(pinK,sqrt(im(w,b))),Cm=im(pinK,sqrt(im(w,bm))),j=Array(5).fill(ZERO);
 let Ebox=ZERO;
 for(let [ql,qh,DD,PP,D0,P0] of earTable){
  const qm=im(rat(1,2),ia(ql,qh)),Lm=sqr(qm),l=sqr(ql),H=sqr(qh),Q=sub(qh,ql),T=ia(div(bm,w),Lm);
  const R5=fnm(bm,im(w,Lm)),W=im(im(two,Q),R5);
  const phase=expneg(im(rat(1,4),T)),ew=im(Bm,phase);
  const damp=im(phase,ia(Dm,im(Cm,clip(sub(ONE,expneg(im(rat(3,4),T)))))));
  for(let k=0;k<=4;k++){
   const V0=sub(D0[k],im(T,P0[k])),VD=sub(DD[k],im(T,PP[k]));
   j[k]=ia(j[k],im(W,ia(im(damp,V0),im(ew,VD))));
  }
  const den=ia(bl,im(w,l)),r1=div(im(im(rat(10),w),qh),den);
  const r2=ia(div(im(rat(10),w),den),div(im(im(rat(120),sqr(w)),H),sqr(den)));
  const Tl=ia(div(bl,w),l),Th=ia(div(bh,w),H),G=[0,HW(5,bl,bh,im(w,l),im(w,H))[1]];
  const V=[ONE,div(rat(2),ql),div(rat(6),l)];
  const phi=expneg(im(rat(2),l)),p1=im(im(rat(4),qh),phi),p2=im(ia(rat(4),im(rat(16),H)),phi);
  const M=[phi,ia(im(phi,V[1]),p1),ia(im(phi,V[2]),ia(im(im(rat(2),p1),V[1]),p2))];
  const D=V.map((v,k)=>im(rat(3,5),ia(v,M[k]))),P=V.map((v,k)=>im(Pe,ia(im(rat(1,2),v),im(rat(3,2),M[k]))));
  const rw=Rbd(D,P,Th,qh),rp=Rbd(V.map(v=>im(Ae,v)),V.map(v=>im(rat(34,25),v)),Th,qh);
  const ee=ia(im(absBox(B),miderr(rat(1,4),G,r1,r2,l,H,Tl,Th,qh,rw)),im(C,miderr(ONE,G,r1,r2,l,H,Tl,Th,qh,rp)));
  Ebox=ia(Ebox,im(div(pow(Q,3),rat(12)),ee));
 }
 EQ=ia(EQ,im(sub(bh,bl),Ebox));

 let r=ZERO;
 for(let k=0;k<=4;k++){const P=im(sub(bh,bl),j[k]);pol[k]=ia(pol[k],P);if(k===0)r=P;}
 part.push([b,r]);
}
function fnm(b,L){const z=ia(b,L);return div(pow(div(b,z),4),z);}
const da=rat(1,40),d=[-da[1],da[1]],d2=sqr(d),d3=im(d,d2),d4=sqr(d2);let S=pol[0];
for(const [i,q] of [[1,d],[2,d2],[3,d3],[4,d4]])S=ia(S,im(pol[i],q));

let lowL=ZERO,farL=ZERO;
const q0=sqr(earTable[0][0]),kp0=pinK;
const pp=x=>[0,Math.max(0,x[1])],mm=x=>[0,Math.max(0,-x[0])];
for(const [bl,bh,B] of shapeTable){
 const dual=[bl[0],bh[1]],Pin=im(kp0,sqrt(im(w,dual))),W=sub(bh,bl),z=ia(dual,rat(8));
 const ep=expneg(im(rat(1,2),dual)),ep0=expneg(im(rat(2),dual)),bp=im(pp(B),ep),bm=im(mm(B),ep),cp=im(Pin,ep0);
 const qsmall=im(q0,ia(im(bp,div(rat(47,10),bl)),im(rat(104,10),ia(bm,cp))));
 lowL=ia(lowL,im(W,qsmall));
 const power=pow(div(bh,ia(bh,rat(8))),4);
 const qbig=im(power,ia(im(expneg(rat(4)),ia(im(bp,div(rat(6,5),z)),im(bm,rat(683,1000)))),im(cp,im(im(rat(1,4),expneg(rat(16))),rat(272,100)))));
 farL=ia(farL,im(W,qbig));
}
const small=rat(41,1000000);
const big=ia(im(expneg(rat(6)),ia(im(rat(43,100),rat(41,1000)),im(rat(5),rat(19,1000)))),rat(1,100000000));
const EBcertificate=rat(16,100000);
const O=ia(S,[0,ia([0,EQ[1]],ia([0,EBcertificate[1]],ia([0,lowL[1]],ia([0,farL[1]],ia(small,big)))))[1]]);
if(O[1]>=rat(-955,1000000)[0])throw Error('negative half ratio guard '+JSON.stringify({O}));
console.log(JSON.stringify({pol,S,EQ,EBcertificate,lowL,farL,small,big,O,counts:[shapeTable.length,earTable.length]}));



}).catch(e=>{console.error(e);process.exitCode=1;});
