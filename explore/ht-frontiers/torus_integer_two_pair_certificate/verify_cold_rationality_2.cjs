console.log((()=>{

function eg(a,b){if(!b)return [a,1,0];let [g,x,y]=eg(b,a%b);return [g,y,x-Math.floor(a/b)*y]}
function fl(a,b){return (a>=0n?a/b:-((-a+b-1n)/b))}
function mod(a,p){return (a%p+p)%p}
function inv(a,p){return mod(eg(a,p)[1],p)}
function gcdDegree(F,R,p){
 let a=F.map(x=>Number(mod(x,BigInt(p)))),b=R.map(x=>Number(mod(x,BigInt(p))));
 if(!a.at(-1)||!b.at(-1))return -1;
 while(b.length){let v=inv(b.at(-1),p);for(let k=a.length-b.length;k>=0;k--){let c=a[k+b.length-1]*v%p;for(let j=0;j<b.length;j++)a[j+k]=mod(a[j+k]-c*b[j],p)}
 while(a.length&&!a.at(-1))a.pop();[a,b]=[b,a]}
 return a.length-1;
}
let bins={}, counts=[0,0],bad=[],deg={};
for(let i=1;i<=1045;i++)for(let j=i+1;BigInt(j)**4n<8n*BigInt(i)**5n;j++){
 let D=j*j-i*i;
 let [g,v,w]=eg(i,j);if(g!==1)continue;counts[0]++;
 for(let s of [-1,1]){
 let x=BigInt(i),X=BigInt(j),d=BigInt(s),y0=BigInt(-w*s),Y0=BigInt(v*s);
 let dd=BigInt(Math.max(7,D));
 let W0=x*y0+X*Y0,W1=x*Y0+X*y0,S=x*x+X*X,P=x*X;
 let ends=[[dd*W0+7n*W1,dd*S+14n*P],[dd*W0-7n*W1,dd*S-14n*P]];if(s<0)ends.reverse();
 let [[m0,m1],[M0,M1]]=ends;
 let lo=-fl(21n*M1+32n*M0,32n*M1),hi=fl(-5n*m1-8n*m0,8n*m1);
 for(let k=lo;k<=hi;k++){
  let y=y0+k*x,Y=Y0+k*X;
  
  let P=x*X,S=x*x+X*X,B=x**4n+X**4n,U0=5n*S+8n*(x*y+X*Y),U1=10n*P+8n*(x*Y+X*y),A=(x+y)*(x+2n*y)-(X+Y)*(X+2n*Y);
  let F=[d*(3n*S*U0+4n*P*P),52n*P*P*A-3n*d*S*U1,-4n*P*P*d,-52n*P*P*A],R=[9n*B*S*U0+8n*P**4n,-9n*B*(S*U1+2n*P*U0),18n*B*P*U1-16n*P**4n,0n,8n*P**4n];
  while(!F.at(-1))F.pop();
  function strip(A,e) {for(;;){if(A.length<2)return;let B=A.slice(1);for(let k=B.length-2;k>=0;k--)B[k]+=e*B[k+1];if(A[0]+e*B[0])return;A.splice(0,A.length,...B)}}
  for(let e of [-1n,0n,1n]){strip(F,e);strip(R,e)}

  counts[1]++;deg[F.length-1]=(deg[F.length-1]??0)+1;
  let hit=false;for(let p of [101,103,107,109,113,127,131,137,139,149,151,157,163,167,173])if(gcdDegree(F,R,p)===0){bins[p]=(bins[p]??0)+1;hit=true;break}
  if(!hit)bad.push([i,j,Number(y),Number(Y),String(F),String(R)]);
 }
 }
}
return {counts,bins,deg,bad};
})());
