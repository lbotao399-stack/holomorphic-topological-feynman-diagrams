function detExact(){
const z=[0n],x=[0n,1n], a=[5n,2n,1n], b=[5n,-2n,1n], d=[0n,0n,1n], e=[4n,0n,1n];
const nz=q=>q.length===1&&q[0]===0n,tr=q=>{while(q.length>1&&q.at(-1)===0n)q.pop();return q},C=n=>[BigInt(n)];
function A(f,g){return tr(Array.from({length:Math.max(f.length,g.length)},(_,i)=>(f[i]??0n)+(g[i]??0n)))}
function S(f,g){return A(f,g.map(x=>-x))}
function M(f,g){const r=Array(f.length+g.length-1).fill(0n);for(let i=0;i<f.length;i++)for(let j=0;j<g.length;j++)r[i+j]+=f[i]*g[j];return tr(r)}
const prod=(...L)=>L.reduce(M,C(1)),der=f=>tr(f.length===1?z.slice():f.slice(1).map((x,i)=>x*BigInt(i+1)));
function Q(f,g,exact=true){if(nz(g))throw Error("zero");const r=f.slice(),q=Array(Math.max(1,r.length-g.length+1)).fill(0n);while(!nz(r)&&r.length>=g.length){const k=r.length-g.length;if(r.at(-1)%g.at(-1))throw Error("nonint");const c=r.at(-1)/g.at(-1);q[k]=c;for(let j=0;j<g.length;j++)r[k+j]-=c*g[j];tr(r);}if(exact&&!nz(r))throw Error("nonexact");return [tr(q),r];}
const H=prod(x,e,a,b), T=Array.from({length:8},()=>Array(8).fill(z)), la=prod(C(8),A(x,C(1)),x,e,b),lb=prod(C(8),S(x,C(1)),x,e,a),LL=prod(C(-8),a,b),KK=prod(C(8),x,H),w0=A(A(M(C(3),M(d,d)),M(C(12),d)),C(17)),w1=A(A(M(C(3),M(d,d)),M(C(8),d)),C(5));
T[0][0]=T[1][1]=T[4][4]=la;T[2][2]=T[3][3]=T[5][5]=lb;T[0][1]=T[2][3]=LL;T[1][0]=T[3][2]=KK;
T[4][2]=prod(C(-1),d,e,a,w0);T[4][3]=prod(e,a,w1);T[5][0]=prod(C(-1),d,e,b,w0);T[5][1]=prod(e,b,w1);T[7][7]=prod(C(16),d,e,A(d,C(3)));
const c0=S(S(C(4),M(d,d)),M(C(3),d)),c1=A(d,C(3)),LL0=S(C(1),x),RR0=A(C(1),x);
let R=[M(LL0,c0),M(LL0,c1),M(RR0,c0),M(RR0,c1),M(C(8),LL0),M(C(8),RR0),M(C(8),S(d,C(1))),C(-8)];
let U=[];for(let k=0;k<8;k++){U.push(R);R=R.map((r,j)=>T.reduce((u,row,i)=>A(u,M(R[i],row[j])),S(prod(C(8),H,der(r)),prod(C(8*k),der(H),r))));}
let prev=C(1),sign=1;for(let k=0;k<7;k++){let j=U.findIndex((row,i)=>i>=k&&!nz(row[k]));if(j<0)throw Error("rank");if(j!==k){[U[j],U[k]]=[U[k],U[j]];sign=-sign;}let D=U[k][k];for(let i=k+1;i<8;i++)for(let j=k+1;j<8;j++)U[i][j]=Q(S(M(U[i][j],D),M(U[i][k],U[k][j])),prev)[0];prev=D;}
let f=M(C(sign),U[7][7]),deg=f.length-1,factors=[];for(const s of [x,e,a,b]){let n=0;while(true){let [q,r]=Q(f,s,false);if(!nz(r))break;f=q;n++;}factors.push(n);}
function gd(a,b){return b?gd(b,a%b):a<0n?-a:a}
let content=f.reduce(gd,0n),pow2=0;while(content%2n===0n){content/=2n;pow2++;}
let coeff=f.map(x=>x/(content*2n**BigInt(pow2)));if(coeff.some((x,i)=>i%2&&x))throw Error("odd residual");
return {deg,factors,pow2,content:String(content),coeff:coeff.filter((_,i)=>i%2===0).map(String)};
}
function audit(r){
const p=53,c=r.coeff.map(BigInt),mod=x=>((x%p)+p)%p,tr=a=>{while(a.length>1&&!a.at(-1))a.pop();return a},Z=a=>a.length===1&&!a[0],S=(a,b)=>tr(Array.from({length:Math.max(a.length,b.length)},(_,i)=>mod((a[i]??0)-(b[i]??0))));
function iv(a){let n=p-2,v=1;while(n){if(n&1)v=v*a%p;a=a*a%p;n>>=1;}return v;}
function M(a,b){const out=Array(a.length+b.length-1).fill(0);a.forEach((x,i)=>b.forEach((y,j)=>out[i+j]=(out[i+j]+x*y)%p));return tr(out);}
function rem(f,g){const r=f.slice();while(!Z(r)&&r.length>=g.length){const k=r.length-g.length,x=r.at(-1)*iv(g.at(-1))%p;for(let j=0;j<g.length;j++)r[k+j]=mod(r[k+j]-x*g[j]);tr(r);}return r;}
function gcd(a,b){return Z(b)?M(a,[iv(a.at(-1))]):gcd(b,rem(a,b));}
function pow(a,n,f){let v=[1];while(n){if(n&1)v=rem(M(v,a),f);a=rem(M(a,a),f);n>>=1;}return v;}
const P=tr(c.map(x=>mod(Number(x%53n))));if(P.length!==26)throw Error("degree drop");let x=[0,1],g=x;for(let k=1;k<=25;k++){g=pow(g,53,P);if(k===5 && JSON.stringify(gcd(P,S(g,x)))!=="[1]")throw Error("Rabin gcd failed");}if(!Z(S(g,x)))throw Error("Rabin cycle failed");
function val(a,p){let n=0;while(a%p===0n){a/=p;n++;}return n;}
if(val(-c[0],3n)-val(c.at(-1),3n)!==-1)throw Error("nonsquare norm failed");
if(r.deg!==153||JSON.stringify(r.factors)!=="[19,18,12,12]"||r.content!=="1215"||r.pow2!==134)throw Error("determinant extraction failed");
function gd(a,b){return b?gd(b,a%b):a<0n?-a:a;}
const num=1215n*2n**18n*c.reduce((a,b)=>a+b,0n),den=5n**10n*8n**16n*4n**16n,gc=gd(num,den);
if(num/gc!==-45861188536096677n||den/gc!==34359738368000000000n)throw Error("t=1 stress failed");
return {rabin53:"pass",norm_v3:-1,t1:[String(num/gc),String(den/gc)]};
}
const r=detExact(); console.log(JSON.stringify({r,audit:audit(r)}));
