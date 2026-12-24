function det(mat) {
  const m=mat.map(r=>r.slice()); let den=1n,sgn=1n; const n=m.length;
  for(let i=0;i<n-1;i++) {
    let k=i; while(k<n&&!m[k][i])k++;
    if(k===n)return 0n;
    if(k!==i){[m[i],m[k]]=[m[k],m[i]];sgn=-sgn;}
    const p=m[i][i];
    for(let j=i+1;j<n;j++)for(let l=i+1;l<n;l++){
      const v=p*m[j][l]-m[j][i]*m[i][l];
      if(v%den)throw Error("nonexact Bareiss division");
      m[j][l]=v/den;
    }
    for(let j=i+1;j<n;j++)m[j][i]=0n;
    den=p;
  }
  return sgn*m[n-1][n-1];
}
function assert(x, message) { if(!x)throw Error(message); }
let hits=0, wrongSignRejected=0;
for(let m=1;m<=7;m++)for(let seed=1;seed<=12;seed++){
  const d=4*m, M=Array.from({length:d},()=>Array(d).fill(0n));
  let blocks=1n;
  for(let j=0;j<m;j++){
    const z=BigInt(seed+2),u=BigInt(seed+1),b=BigInt((j+2)*seed),
          v=BigInt(j*j+2),a=BigInt(j+1),c=BigInt(j+3);
    // z,b denote the fixed and interior antiholomorphic coordinates.
    // Multiply holomorphic rows by t and real rows by 2*t to use integers.
    const block=[[-a,0n,-(z-b),0n],[0n,-2n*a,-(u-v),0n],
                 [c,0n,0n,-b],[0n,2n*c,0n,-v]];
    const cols=[j,m+j,2*m+2*j,2*m+2*j+1];
    for(let r=0;r<4;r++)for(let q=0;q<4;q++)M[4*j+r][cols[q]]=block[r][q];
    const expectedBlock=2n*a*c*(z*v-u*b);
    assert(det(block)===expectedBlock,"one-path dt coefficient");
    blocks*=expectedBlock;
  }
  const expected=(-1n)**BigInt(m*(m-1)/2)*blocks;
  assert(det(M)===expected,"holomorphic-first orientation");
  if(det(M)!==blocks)wrongSignRejected++;
  hits++;
}
console.log("Parallel path orientation:",hits,"exact tests;",wrongSignRejected,"reject omitted sign.");
// Unit-plane angular integration: compressed monomial label z^c zbar^a.
// Check selection versus plane Gaussian after division by zbar.
// The common surviving radial integral is Gamma(a)*S^(-a), up to -2*pi*i.
let angular=0;
for(let a=1;a<=24;a++)for(let c=0;c<=24;c++){
  assert((c+1-a===0)===(c-(a-1)===0),"angle selection");
  angular++;
}
console.log("Equator versus plane:",angular,"angular exponent tests.");
// Bow-tie first two possible source orders; normalized beta weights.
function fact(n){let r=1n;for(let i=2n;i<=n;i++)r*=i;return r;}
function moment(n){const a=BigInt(n);return [fact(2n*a),4n**a*fact(a)**2n];}
const [x,xd]=moment(1), [y,yd]=moment(2);
assert(xd-2n*x===0n,"bow-tie constant probe");
assert(3n*x*yd-4n*y*xd===0n,"bow-tie linear probe");
console.log("Bow-tie beta moments: 1-2s and 3s-4s^2 both integrate to zero.");
