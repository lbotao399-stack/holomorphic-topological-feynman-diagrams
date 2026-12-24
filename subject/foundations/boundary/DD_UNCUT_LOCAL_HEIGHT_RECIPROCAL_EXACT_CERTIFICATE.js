
const S=100000000n;
const ceil=(a,b)=>(a+b-1n)/b;
function isqrt(n){if(n<2n)return n;let l=1n,h=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(l+1n<h){let m=(l+h)>>1n;if(m*m<=n)l=m;else h=m;}return l;}
function run(n0){const n=BigInt(n0);let total=0n;
for(let j=0n;j<n;j++){
 const rr=(j+1n)**3n*(n-j);
 const sq=ceil(rr*S*S,n**4n), k=isqrt(sq), X=k*k===sq?k:k+1n;
 for(let i=0n;i<n;i++){
  const aL=i*i*(n-j-1n), aH=(i+1n)**2n*(n-j), bL=(n-i-1n)**2n*j,bH=(n-i)**2n*(j+1n);
  let P,Q;
  if(3n*aL>aL+bH){P=aL;Q=aL+bH;}else if(3n*aH<aH+bL){P=aH;Q=aH+bL;}else {P=1n;Q=3n;}
  const f=P*(2n*Q-3n*P); 
  if(f>0n)total+=ceil(X*f,Q*Q);
 }
}
return {n:n0,total:String(total),upper_num:String(256n*total),upper_den:String(25n*S*n*n),upper:Number(256n*total)/Number(25n*S*n*n)};}

const out=run(32); if (4n*BigInt(out.upper_num)>=BigInt(out.upper_den))throw Error('certificate failed'); console.log(out);
