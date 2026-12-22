const R=(a,b=1)=>[BigInt(a),BigInt(b)],m=(x,y)=>R(x[0]*y[0],x[1]*y[1]),a=(x,y)=>R(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),s=(x,y)=>a(x,R(-y[0],y[1])),d=(x,y)=>m(x,R(y[1],y[0])),p=(x,y)=>x[0]*y[1]<y[0]*x[1],sum=(...xs)=>xs.reduce(a,R(0)),pr=(...xs)=>xs.reduce(m,R(1)),pow=(x,n)=>Array(n).fill(x).reduce(m,R(1));
function T(n,q,j,b){const k=n+2*(q+1+j);let g=R(1);for(let i=k-2;i>0;i-=2)g=m(g,R(i,2));let bt=R(1);for(let i=0;i<=q;i++)bt=m(bt,R(2,n+10+2*i));for(let i=1;i<=q;i++)bt=m(bt,R(i));return d(m(g,bt),pow(b,Math.ceil(k/2)));} // n=2s; if k odd Gamma divided by sqrt(pi)
function U(n,b){return sum(pr(R(6),T(n,0,0,b)),pr(R(9),T(n,0,1,b)));}
function D(n,b){return sum(...[[36,108,120],[36,170,212]].flatMap((cs,j)=>cs.map((v,q)=>pr(R(v),T(n,q,j,b)))));}
const w=R(13,250),b=s(R(1),m(R(2),w)),e=R(1024,525);
const pin=pr(R(28,25),U(2,R(1))),pass=m(e,U(3,R(1))),ear=pr(e,R(1,2),D(1,b));
const loss=sum(m(e,a(D(1,b),m(R(2),U(3,b)))),pr(R(2),w,a(D(4,b),m(R(2),U(6,b)))));
const low=s(m(R(2),s(s(R(1271,2000),m(pin,w)),pr(a(pass,ear),pow(w,2)))),m(loss,pow(w,2)));
const roundedLow=s(m(R(2),s(s(R(1271,2000),m(R(448,100),w)),pr(R(53675,1000),pow(w,2)))),m(R(168968,1000),pow(w,2)));
if(p(R(448,100),pin)||!p(pass,R(6415,1000))||!p(ear,R(47260,1000))||!p(loss,R(168968,1000))||!p(R(579,10000),roundedLow)||!p(R(579,10000),low))throw Error('cross-products');
console.log([pin,pass,ear,loss,roundedLow,low].map(x=>String(x[0]*1000000n/x[1])));
