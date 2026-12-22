# An analytic three-group threshold and a strongly separated physical N15 test

Use the odd antipodal boundary-origin height tree with one direct exposed attachment. Consider three inactive slope groups
m_+=R x, m_−=−x, m_0=0,   shapes p, Rp, A−(R+1)p,
where x>0, p>0, A>(R+1)p, and 1≤R≤3. These shapes can come from explicit half-integer attachment counts (the analytic tune theorem also permits continuous positive shapes). Balance K₁=0 is exact for every x. This class has a midpoint inactive group and widely separated positive and negative slopes at large x; it is not a perturbation of a single two-group tune.

## Complete cubic tune threshold in this family

Write r=√(1+x^-2), s=√(R²+x^-2), and L=S_u/x, where
S_u=(A−(R+1)p)+px s+Rp x r.
The exact balanced raw-moment identity from [the balanced raw-moment identity](ODD_ANTIPODAL_ANGULAR_SPREAD_OBSTRUCTION.md) gives
(A)_3 K₃/x³ = (A+2)L/x²
 + pR [(R+1)−2(s−r)] L
 + pR [2R s+2r−3(R²−1)].
Indeed S_(m²)=pR(R+1)x², S_(um)=pR x²(s−r), S_(um²)=pR x³(Rs+r), S_(m³)=pR(R²−1)x³, since the middle group's slope is zero.

Both r and s strictly decrease with x, and L does as well. The difference s−r is nondecreasing because its derivative is x^-3(1/r−1/s)≥0. Its limit as x→∞ is R−1, so the middle bracket is nonnegative for R≤3 and is nonincreasing. Thus the whole right side is strictly decreasing, with the first term strictly decreasing and the last term decreasing independently of its sign. Its limit as x→0 is +∞ (equivalently K₃→1/(A+1)>0), and its large-x limit is
pR [5−R²+2pR(3−R)].
Therefore the complete global cubic-tune classification on this exact three-group family is: one and only one simple zero when this limit is negative, and no zero when it is nonnegative. Simplicity follows because the derivative of the normalized function is strictly negative everywhere; at its zero this gives K₃′<0. For p=1/2 the threshold reduces to R>5/2 within the specified interval 1≤R≤3. This conclusion uses no numerical slope scan and is independent of the sign of K₅.

## Actual separated N15 example, fifth sign independently checked

Take N15, A=7, p=1/2, R=3. Assign the positive group to one subdivided inactive path, the negative group to the one inactive direct pin, and the middle group to the ten remaining subdivided paths (shape five). The cubic theorem above gives its unique tune. Its x-bracket I=[291223/100000,291224/100000] was checked with directed rational arithmetic: K₃ at the left is positive, at the right negative, and K₅(I)⊂(−22,−20). To replay, use the fixed outward 2^-72 dyadic coefficient evaluator of [the outward dyadic evaluator](FIFTEEN_TERMINAL_ANTIPODAL_RESTRICTED_PATH_NO_GO.md). Replace the doubled group shapes [1,2,11] by [1,3,10], and the three slope factors by [3,−1,0]. Evaluate degree-three output at the two x endpoints and degree-five output on their closed interval. The exact strict comparisons are lower(K₃(left))>0, upper(K₃(right))<0, lower(K₅(I))>−22, upper(K₅(I))<−20. Display values were approximately 8.81310×10^-7, −1.50520×10^-6, and K₅ enclosure [−20.931506,−20.921622]; they do not enter the proof.

To make every pin distinct, replace the ten centered subdivided paths by slope pairs ±jη, j=1,…,5, for sufficiently small fixed rational η>0. Keep +3x as the isolated subdivided path and −x as the inactive direct pin. Positive exposed +i is direct, negative exposed −i subdivided; all inactive points z(m)=(1+im)/√(1+m²) have positive real parts. The split keeps the exact slope balance, so K₁=0, and the cubic simple zero can be retuned by IFT while K₅<0 persists. The grouping has well-separated slopes −x,0,3x already at the limiting tune, which lies outside the bounded small-variance neighborhood from the other certificate. With the physical odd height ℓ and direct chord nonzero, the actual distinct split has a simple pole and not a leading log. No fifth sign is claimed throughout all R,p, and the cubic theorem makes no assertion outside 1≤R≤3.

## Independent exact separated-shape replay

```javascript

const S=1n<<72n;
function fd(a,b){if(b<=0n)throw 0;let q=a/b,r=a%b;return r<0n?q-1n:q} function cd(a,b){return -fd(-a,b);}
function rat(a,b=1){a=BigInt(a); b=BigInt(b);return [fd(a*S,b),cd(a*S,b)]}
const Z=rat(0),O=rat(1);function add(a,b){return [a[0]+b[0],a[1]+b[1]]} function neg(a){return [-a[1],-a[0]]}function sub(a,b){return add(a,neg(b))}
function mul(a,b){let c=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]].sort((x,y)=>x<y?-1:x>y?1:0);return [fd(c[0],S),cd(c[3],S)];}
function pinv(a){if(a[0]<=0n)throw 0;return [fd(S*S,a[1]),cd(S*S,a[0])];}
function isqrt(n){if(n<0n)throw 0; if(n<2n)return n;let l=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let m=(l+n/l)/2n;if(m>=l)return l;l=m;}}
function sqrt(a){return [isqrt(a[0]*S),isqrt(a[1]*S)+1n];}
function A(v,d=Z){return [v,d]} const ZERO=A(Z),ONE=A(O);
function da(a,b){return A(add(a[0],b[0]),add(a[1],b[1]));}
function dm(a,b){return A(mul(a[0],b[0]),add(mul(a[0],b[1]),mul(a[1],b[0])));}
function ds(a,b){return A(mul(a[0],b),mul(a[1],b))}
function droot(a){let u=sqrt(a[0]);return A(u,mul(a[1],pinv(mul(rat(2),u))));}
function rise(a,n){let r=O;for(let i=0;i<n;i++)r=mul(r,add(a,rat(i)));return r;}
function halfR(m,n){let b=1n;for(let i=0;i<n;i++)b*=BigInt(m+2*i);return [b,2n**BigInt(n)];}
function intR(m,n){let b=1n;for(let i=0;i<n;i++)b*=BigInt(m+i);return b;}
function fact(n){return intR(1,n)}
function bin(n,k){let a=1n;for(let j=0;j<k;j++)a*=BigInt(n-j);return a/fact(k);}
function coeffs(n){let p=[];for(let h=0;h<=n;h++)for(let a=0;2*a<=h;a++){let h2=Math.floor(h/2),[p1,q1]=halfR(1,h2),[p2,q2]=halfR(1,a),[p3,q3]=halfR(7+n-2*a,a);let sign=(n%2?-1n:1n); // signs (n-h)+(h-2a)=n
let top=sign*bin(-h,n-h)*bin(h,2*a)*p1*p2*q3;
let bottom=q1*fact(h2)*q2*p3;
p.push([n-h,h-2*a,rat(top,bottom)]);}return p;}
const co3=coeffs(3),co5=coeffs(5);
const groups=[1,3,10].map(m=>Array.from({length:6},(_,n)=>{let [a,b]=halfR(m,n);return Array.from({length:n+1},(_,k)=>rat(a*bin(n,k),b*fact(n)));}));
const conv=Array.from({length:6},(_,n)=>Array.from({length:n+1},(_,s)=>rat(fact(n),intR(7,n)*bin(n,s))));
function data(T,X,N){
 let weights=[rat(3),rat(-1),Z];
 let x=A(X,O);
 let p=Array.from({length:N+1},(_,i)=>Array(i+1).fill(ZERO));p[0][0]=ONE;
 for(let g=0;g<3;g++){
  let m=ds(x,weights[g]);let u=droot(da(ONE,dm(m,m)));
  let Up=[ONE],Mp=[ONE];for(let i=1;i<=N;i++){Up.push(dm(Up[i-1],u));Mp.push(dm(Mp[i-1],m));}
  let q=Array.from({length:N+1},(_,i)=>Array(i+1).fill(ZERO));
  for(let i=0;i<=N;i++)for(let j=0;j<=i;j++)for(let n=0;n<=N-i;n++)for(let k=0;k<=n;k++)
  q[i+n][j+k]=da(q[i+n][j+k],dm(p[i][j],ds(dm(Up[n-k],Mp[k]),groups[g][n][k])));
  p=q;
 }
 let kn=co=>co.reduce((s,[r,m,c])=>da(s,ds(p[r+m][m],mul(c,conv[r+m][m]))),ZERO);
 return [kn(co3),N>=5?kn(co5):ZERO];
}
function show(X){return X.map(x=>Number(x)/Number(S))}


const left=data(Z,rat(291223,100000),3)[0][0], right=data(Z,rat(291224,100000),3)[0][0];
const x=[rat(291223,100000)[0],rat(291224,100000)[1]];
const fifth=data(Z,x,5)[1][0];
if(!(left[0]>0n&&right[1]<0n&&fifth[0]>rat(-22)[1]&&fifth[1]<rat(-20)[0]))throw Error('separated cubic/fifth guard');
console.log('PASS exact separated N15 bracket',show(left),show(right),show(fifth));
```
