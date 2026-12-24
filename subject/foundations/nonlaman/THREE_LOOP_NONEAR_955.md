# Non-ear orbit 955/34: exact nonzero longitudinal coefficient after a vanishing transverse test

The canonical three-loop graph has edge mask 955, edges \(01,02,04,05,12,14,15,23\), terminals \(34\). In the diamond-with-pendant labeling, orient the base edges in order \((x,A),(A,y),(x,B),(B,y),(A,B),(y,r)\), then append \((A,w),(w,B)\) along the high-high bridge. Use fibre order \(A,B,y,w\) grouped by the two complex coordinates. In pure \((2,0)\), with terminal difference \(z\), put \(X=\bar z,\ R^2=z\cdot\bar z>0,\ D_0=[X,\nu]\) with \(z\cdot\nu=0\). Set
\[
\lambda_y=\alpha\nu,\quad \lambda_A=\beta\nu+\gamma X,\quad
\lambda_B=0,\quad\lambda_w=\varepsilon\nu .
\]
The fully transverse test \([\alpha\beta^2\varepsilon]\) gives zero by bridge-current antisymmetry. The next specified coefficient is **actually nonzero after integration**:
\[
\boxed{[\alpha\beta^2\varepsilon\gamma]\mathcal A
=+\frac{5D_0^4}{216R^6}.}
\]
Here \(\gamma\) multiplies the vector \(X=\bar z\), accounting for the positive length dimension in the source and the power \(R^{-6}\), not \(R^{-10}\). This statement does not classify every degree-four source tensor of this graph or claim the displayed degree five coefficient is universally its first nonzero one.

## Gaussian and radial cancellation

Collapse the extra bridge path, combine its shape-1 width with the old bare bridge of shape 2; the relative measure factor is \(c/2\) in terms of combined conductance \(c\). The grouping sign is minus relative to the old diamond/pendant. Let \(a_1,b_1,a_2,b_2,c\) remain the inner conductances; put \(\tau_2=a_2+b_2\) (the diagonal sum excluding the bridge), inner determinant \(D_D\), inner conductance \(S_D\), harmonic voltages \(f_1,f_2\), and \(b_6\) the pendant conductance. Write \(T_*=S_D+b_6,\ s=b_6/T_*,\ \Delta f=f_1-f_2,\ p_A=1-s+s f_1\). At the outer \(y\) Gaussian let \(C=\lambda_y+(1-f_1)\lambda_A\), and \(Z=X-\bar y\) for the conditional terminal difference.

The two old diamond factors multiply to a constant times \([Z,\lambda_A]^2\), with negative scalar prefactor \(-a_2 b_2 D_D^{-2}\). This follows from the two conditional minors since \(\lambda_B=0\) and both inner antiholomorphic shifts are along the same \(\lambda_A\), so their bracket is zero. The outer path bracket is \(D_0(\alpha+(1-f_1)\beta)/T_*\); the inner one is
\[
[Z,\lambda_A]=D_0(s\beta+\alpha\gamma/T_*).
\]
The new bridge path contributes its own source \(\varepsilon\) times the bracket between \(A-B\) and \(\nu\). Its longitudinal coordinate difference is
\[
s\Delta f+
\gamma\left[\frac{\tau_2}{D_D}-\frac{\Delta f(1-f_1)}{T_*}\right].
\]
Indeed the difference of the two inner source responses to a unit source at \(A\) is \(\tau_2/D_D\). The harmonic phase has \(\gamma\)-linear response \(R^2p_A\). Combining the linear phase contribution and the two angular responses gives, relative to the old cubic angular/width integrand and the new positive \(c/2\) insertion,
\[
\frac{\tau_2}{D_D}+\frac{\Delta f(1-f_1)}{T_*}+R^2s\Delta f\,p_A .
\]
The two old/new minus signs cancel. All three displayed terms are needed; dropping the phase would give a different integration identity.

Use the positive diamond projective measure \(d\mu\) from [the shared star–mesh result](DIAMOND_CURRENT_DISTRIBUTION.md). The radial/pendant part of the old cubic integral is \(S_D^2dS_D\,s^3ds\,e^{-R^2sS_D}\). Because \(c\) scales linearly with \(S_D\), the first two terms give the \(\Gamma(3)\) moment while the last gives \(\Gamma(4)\). The ratio is \(3/(R^2s)\). The \(s\)-averages of \((1-s)\) and \(p_A\) are \(1/2\) and \((1+f_1)/2\). After the integrations, and \(\Gamma(3)=2\) canceling the width beta \(1/2\), the normalized coefficient is
\[
\int\left[
 \frac{c\tau_2}{D_D}
 +(2+f_1)\frac{c\Delta f}{S_D}\right]d\mu .
\]
The bridge fraction \(c\Delta f/S_D=u-w\) is antisymmetric in the two currents of the joint star–mesh law. Moreover, in those variables the conditional average of \(f_1\) is exactly \(1/2\). To verify this before the remaining \(u,w,t\) integrations, use the earlier \(X',Y',t,\theta\) star coordinates (primes distinguish them from the external angular variable), and put
\[
A_0=Y'(1-w),\qquad B_0=X'(1-u),\qquad
L_\theta=A_0+(B_0-A_0)\theta .
\]
The measure in \(\theta\) is proportional to \(L_\theta^{-2}d\theta\), and \(f_1=\theta B_0/L_\theta\). Direct integration gives \(\int_0^1 L_\theta^{-2}d\theta=1/(A_0B_0)\) and \(\int_0^1 \theta B_0 L_\theta^{-3}d\theta=1/(2A_0B_0)\). The full bridge-antisymmetric term vanishes; the surviving \(\int c\tau_2/D_D\,d\mu\) is strictly positive.

## Exact rational evaluation of the remaining integral

For the same star–mesh coordinates with \(S_D=1\), write \(x_d=P X',\ y_d=QY',\ z_d=1-t,\ P+Q=V\). The transformed response is
\[
\frac{c\tau_2}{D_D}
=\frac{x_d y_d}{x_d y_d+x_d z_d+y_d z_d}\left(1+\frac{x_d y_d}{z_d V}\right).
\]
Integrate \(\theta\) by \(\int_0^1 L_\theta^{-3}d\theta=(A_0+B_0)/(2A_0^2 B_0^2)\), then set \(u=t(1-Y'),w=t(1-X')\). The resulting \(t\)-integrand is
\[
\frac{u^2w^2}{2(1-u)^2(1-w)^2}
\frac{(1-u-w+u w/t)(2-u-w-(u+w-2u w)/t)}{t^2}
\]
on \(0<u,w<t<1\). It is symmetric in \(u,w\). Restrict to \(0<w<u<1\), double, and integrate \(t\) from \(u\) to 1. The remaining \(w,u\) integrand in partial fractions is
\[
\frac{u^2}{6}+\frac u3-\frac12
-w^2\!\left(\frac{2u^2}3-\frac u2-\frac16\right)
-w\!\left(-\frac{u^2}2+\frac u3+\frac16\right)
-\frac{(u-5)(u-1)}{6(w-1)}
-\frac{(u-1)^2}{3(w-1)^2}.
\]
After integrating \(w\in[0,u]\), this becomes
\[
-\frac{2u^5}{9}+\frac{5u^4}{12}+\frac{u^3}{18}
+\frac{7u^2}{12}-\frac{5u}{6}
+\left(-\frac{u^2}{6}+u-\frac56\right)\log(1-u).
\]
Its integral on \([0,1]\) is \(5/216\), using \(\int_0^1 u^j\log(1-u)du=-H_{j+1}/(j+1)\). No complex logarithm branch is involved in the integral.

## Independent exact controls

The following Node script performs 100 nonzero Cramer/angular checks in the full four-vertex interior (before the bridge reduction), including the separate first source deformation of the angular coefficient and evaluation of the phase voltage. It agrees exactly for all fixtures over a fixed ordinary prime field; the above proof of the integral is independent. The optional short SymPy replay evaluates the final rational/log integral.

```javascript

const prime=65521;
const mod=x=>((x%prime)+prime)%prime;
const inv=[0,1];
for(let i=2;i<prime;i++)inv[i]=mod(-Math.floor(prime/i)*inv[prime%i]);
function dt(M){
 let A=M.map(r=>r.map(mod)),d=1;
 for(let j=0;j<A.length;j++){
  let k=j;while(k<A.length&&A[k][j]===0)k++;if(k===A.length)return 0;
  if(k!==j){[A[k],A[j]]=[A[j],A[k]];d=mod(-d);}
  d=mod(d*A[j][j]);const z=inv[A[j][j]];
  for(let i=j+1;i<A.length;i++){let r=mod(A[i][j]*z); for(let k=j+1;k<A.length;k++)A[i][k]=mod(A[i][k]-r*A[j][k]);}
 }
 return d;
}

const E=[[0,1],[1,3],[0,2],[2,3],[1,2],[3,5],[1,4],[4,2]],I=[1,2,3,4];
const inc=E.map(([a,b])=>I.map(j=>+(j===a)- +(j===b)));
const mul=(a,b)=>mod(a*b), dot=(a,b)=>mod(a.reduce((p,w,i)=>p+w*b[i],0));
let partitions=[];
for(let mask=1;mask<256;mask++){
 const A=E.map((_,j)=>j).filter(j=>mask>>j&1),B=E.map((_,j)=>j).filter(j=>!(mask>>j&1));
 if(A.length!==4)continue;
 let s=mul(mod((-1)**A.reduce((x,y)=>x+y,0)),mul(dt(A.map(j=>inc[j])),dt(B.map(j=>inc[j]))));
 if(s)partitions.push([A,B,s]);
}
let count=0;
for(let k=1;k<=100;k++){
 let C=Array.from({length:8},(_,i)=>1+(k*(i+3)**3+19*i)%43),L=I.map(()=>I.map(()=>0)),S=I.map(()=>0);
 for(let [e,[a,b]] of E.entries()){
  let i=I.indexOf(a),j=I.indexOf(b),c=C[e];
  if(i>=0){L[i][i]+=c;if(b===0)S[i]+=c;}
  if(j>=0){L[j][j]+=c;if(a===0)S[j]+=c;}
  if(i>=0&&j>=0){L[i][j]-=c;L[j][i]-=c;}
 }
 let D=dt(L);if(!D)throw Error("bad width denominator");
 let Z=I.map((_,i)=>I.map((_,j)=>mul(mod((-1)**(i+j)*dt(L.filter((_,k)=>k!==j).map(row=>row.filter((_,k)=>k!==i)))),inv[D])));
 const p=Z.map(q=>dot(q,S)), PE=inc.map((v,j)=>mod(dot(v,p)+ +(E[j][0]===0)- +(E[j][1]===0)));
 const qcols=[2,0,3].map(j=>inc.map(v=>dot(v,Z.map(row=>row[j]))));
 let full=0,angle=0;
 for(let [A,B,s]of partitions){
  let t=0;
  for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(i!==j){
   let z=mul(qcols[0][A[i]],qcols[2][A[j]]);
   for(let r=0;r<4;r++)if(r!==i&&r!==j)z=mul(z,qcols[1][A[r]]);
   t=mod(t+z);
  }
  full=mod(full+mul(mul(s,t),B.reduce((u,i)=>mul(u,PE[i]),1)));
  let d=B.reduce((v,j)=>mod(v+B.reduce((u,i)=>mul(u,i===j?qcols[1][i]:PE[i]),1)),0);
  angle=mod(angle+mul(mul(s,t),d));
 }

 let [a,b,c,d,e,f,g,h]=C,kappa=inv[g+h],width=mul(g,mul(h,kappa));e=mod(e+width);
 const A=mod(a+b+e),B=mod(c+d+e), DD=mod(mul(A,B)-e*e);
 const f1=mul(mod(mul(B,a)+e*c),inv[DD]),f2=mul(mod(mul(A,c)+e*a),inv[DD]);
 const SD=mod(a+c-mul(a,f1)-mul(c,f2)),T=mod(SD+f),s=mul(f,inv[T]);
 const df=mod(f1-f2),pA=mod(1-s+mul(s,f1));
 const base=mul(mul(kappa,mul(c,d)),mul(mul(inv[DD],inv[DD]),mul(mul(s,s),inv[T])));
 let old=mul(base,mul(s,df));
 let newangle=mul(base,mod(mul(c+d,inv[DD])+mul(mul(df,mod(1-f1)),inv[T])));
 if(full!==old||angle!==newangle||p[0]!==pA)throw Error("bridge phase-angle witness mismatch "+k);
 if(angle)count++;

}
console.log(JSON.stringify({cases:100,nonzero:count}));

```

```python

import sympy as s
u,w,t=s.symbols('u w t',positive=True)
A=1-u-w+u*w/t
B=2-u-w-(u+w-2*u*w)/t
f=s.integrate(s.expand(A*B/t**2),(t,u,1))
R=s.cancel(u**2*w**2/(1-u)**2/(1-w)**2*f)
print('fold R',s.apart(R,w))
G=s.integrate(s.apart(R,w),(w,0,u))
G=s.expand_log(G,force=True)
print('G',s.simplify(G))
G=s.expand(G).subs(s.log(u-1),s.log(1-u)+s.I*s.pi)
print('real G',s.simplify(G))
assert s.integrate(G,(u,0,1))==s.Rational(5,216)
print('exact',s.integrate(G,(u,0,1)))

```
