# The shared pure-holomorphic diamond period is \(K=1/24\)

This is the exact integral common to the old pure \((2,0)\) low/low diamond–pendant amplitude and the dense three-loop non-ear 766/45 amplitude. It belongs to \(\mathbb Q\); no zeta value remains. Define \(A_i=s_i(1-s_i)\), \(L=1-h\), \(p=\omega s_1+(1-\omega)s_2\), \(Q_0=p(1-p)-L\omega(1-\omega)(s_1-s_2)^2\). The integral is
\[
K=\int_{(0,1)^4}\frac{A_1 A_2^2\omega(1-\omega)^3 h L}{Q_0^4}\,ds_1\,ds_2\,d\omega\,dh.
\]

## Reduction to one real variable

Reflect both \(s_i\) simultaneously to restrict to \(s_1>s_2\) and multiply by 2. Use \(s_1=p+(1-p)a,\ s_2=p-pb\), with \(m=(1-p)a+pb\), so \(\omega=pb/m,\ 1-\omega=(1-p)a/m\), \(Q_0=p(1-p)(1-Lab)\), and the measure gives \(p(1-p)/m\). Then
\[
K=2\int
 \frac{(1-L)L\,a^3 b(1-a)(1-b)^2 (1-p)
             [p+(1-p)a]\,[1-p+pb]^2}
 {m^5(1-Lab)^4}\,da\,db\,dp\,dL .
\]
The elementary identity
\[
\int_0^1\frac{(1-L)L}{(1-Lab)^4}\,dL=\frac1{6(1-ab)^2}
\]
follows by expanding in \(ab\), since \(\binom{j+3}{3}/[(j+2)(j+3)]=(j+1)/6\). This also justifies the step by monotone convergence. Split into \(a\ge b\) and \(a<b\). On the first branch put \(a=s,\ b=st\); on the second put \(a=st,\ b=s\) and replace \(p\) by \(1-p\). With \(U=p+(1-p)s,\ V=1-p+pst,\ M=1-p+pt\), the result is
\[
K=\frac13\int_0^1 ds\,dt\,dp\,
  \frac{ t(1-s)(1-st)^2(1-p)\,UV^2
         +t^3(1-st)(1-s)^2p\,VU^2}
       {M^5(1-s^2t)^2}.
\]
The two summands are positive. To integrate \(p\), use \(u=1-p+pt\), and replace a term \(u^k\) in the transformed numerator by \((1-t^{k-4})/(k-4)\) if \(k\ne4\), or \(-\log t\) if \(k=4\), all with common \(1/(1-t)\). Then put \(t=q^2\) with \(0<q<1\); to integrate the polynomial in \(s\) against \((1-q^2s^2)^{-2}\) use \(J_n=\int_0^1 s^n/(1-q^2s^2)ds,\ I_n=\int_0^1 s^n/(1-q^2s^2)^2ds\):
\[
J_0=\frac{\log(1+q)-\log(1-q)}{2q},\qquad
J_1=-\frac{\log(1+q)+\log(1-q)}{2q^2},
\]
\[
I_0=\frac1{2(1-q^2)}+\frac{J_0}2,\quad I_1=\frac1{2(1-q^2)},\quad
J_n=\frac{J_{n-2}-1/(n-1)}{q^2},\quad I_n=\frac{I_{n-2}-J_{n-2}}{q^2}\quad(n\ge2).
\]

## Exact elementary primitive

Let \(\ell=\log q,\ \ell_-=\log(1-q),\ \ell_+=\log(1+q)\). A primitive of the final one-variable integrand is
\[
\mathcal P(q)=B_{0-}\ell\ell_-+B_{0+}\ell\ell_+
 +(B_0+2/9)\ell+(B_-+1/9)\ell_-+(B_++1/9)\ell_++B_* ,
\]
where the rational coefficients are
\[
\begin{aligned}
B_{0-}&=\frac{q^3+q}{3(q+1)^4},&
B_{0+}&=-\frac{q^3+q}{3(q-1)^4},\\
B_0&=\frac{34q^6+21q^4+14q^2-2}{9(q^2-1)^4},\\
B_-&=\frac{q^7-6q^5-25q^4+q^3-2q^2-1}{36q^2(q+1)^3},&
B_+&=\frac{q^7-6q^5+25q^4+q^3+2q^2+1}{36q^2(q-1)^3},\\
B_*&=\frac{-8q^8+24q^6-422q^4+57q^2-53}{108(q^2-1)^3}.
\end{aligned}
\]
This can be checked by direct differentiation against the preceding two finite integrations; the symbolic replay below computes rather than guesses the coefficients. In the rational-times-log reduction, both log-product coefficients have no simple poles. More strikingly, after integration by parts the remainder has *no logarithmic multipliers*: it is simply \(1/[9(q+1)]+1/[9(q-1)]+2/(9q)\), integrated by the added log terms in \(\mathcal P\). Taylor expansion at the endpoints gives \(\mathcal P(0^+)=19/54\) and \(\mathcal P(1^-)=85/216\). As the original final integrand is integrable, the primitive's finite limits exist, and the exact constant terms after the endpoint-log cancellations give these limits. Thus \(K=85/216-19/54=1/24\).

## Consequences for the kernels

- Low/low diamond with pendant, pure \((2,0)\): the stated old sign-normalized coefficient is \(-2D_0^3K/R^6=-D_0^3/(12R^6)\).
- Dense three-loop non-ear 766/45: the new coefficient is \(-D_0^4 K/(2R^8)=-D_0^4/(48R^8)\). This is an exact elementary value for one genuinely dense non-ear scalar, not just a positive bound.
- Three-loop non-ear 763/35: let \(\beta_A,\beta_B\) denote independently the collinear sources on the old high diamond vertices \(A,B\), besides the attachment source \(\alpha\) and the new path source \(\varepsilon\). The **sum** of the coefficients of \(\alpha\beta_A^2\varepsilon\) and \(\alpha\beta_B^2\varepsilon\) equals \(+D_0^4/(8R^8)\). In the reduction the sum of the two old diamond source weights is \(a_2b_2+a_1b_1\), symmetric under \(A\leftrightarrow B\). The added width and harmonic factor for the chosen path are \(s b_1 f_1/2\); symmetry replaces \(b_1 f_1\) by \((b_1 f_1+b_2 f_2)/2=S_D/2\) inside this summed integral. Therefore the new insertions multiply the magnitude of the old summed period by \(3/(4R^2)\), using \(\Gamma(4)/\Gamma(3)=3\) and canceling the old Schur scale \(sS_D\). The old sum is twice the old single-source magnitude. The additional fibre sign turns the old minus into plus. This does not prove either individual 763 coefficient is rational.

## Symbolic replay and independent cubature

The following standalone SymPy script starts with the folded cube, performs the exact \(p\) integration and \(s\) recurrence, computes a rational integration-by-parts primitive in formal logarithms, and reads the power-zero terms at both endpoints. It prints the remainder and endpoints before adding the simple-log primitive; the displayed remainder contributes exactly \(+(2/9)\log q+(1/9)\log(1-q)+(1/9)\log(1+q)\).

```python

import sympy as S
p,s,t,u,q,L0,LM,LP=S.symbols('p s t u q L0 LM LP')
U=p+(1-p)*s;V=1-p+p*s*t
P=t*(1-s)*(1-s*t)**2*(1-p)*U*V**2+t**3*(1-s*t)*(1-s)**2*p*V*U**2
pol=S.Poly(P.subs(p,(1-u)/(1-t)),u)
N=0
for (k,),a in pol.terms():
 N+=a*((1-t**(k-4))/S.Integer(k-4) if k!=4 else -2*L0)/(1-t)
N=S.Poly(S.cancel(N.subs(t,q*q)),s)
J=[(LP-LM)/(2*q),-(LP+LM)/(2*q**2)]
I=[1/(2*(1-q*q))+J[0]/2,1/(2*(1-q*q))]
for n in range(2,N.degree()+1):
 J.append((J[n-2]-S.Rational(1,n-1))/q**2);I.append((I[n-2]-J[n-2])/q**2)
expr=S.Poly(S.expand(2*q*S.Add(*[a*I[n] for (n,),a in N.terms()])/3),L0,LM,LP)
for powers,R in expr.terms():
 print(powers,S.apart(R,q))

def redRat(R):
 A=0; B=0
 for z in S.Add.make_args(S.apart(R,q)):
  a,den=S.fraction(z)
  if not den.has(q):
   A+=S.integrate(z,q)
  else:
   cf,den=den.as_coeff_Mul();a/=cf
   c,p=den.as_base_exp()
   if den==q:c,p=q,1
   if p==1:B+=a/den
   else:A+=a/c**(p-1)/(1-p)
 return S.expand(A),S.expand(B)
r=dict(expr.terms());prim=0;rem={}
Ls=[L0,LM,LP]
for deg in range(2,-1,-1):
 for key in sorted(list(r)):
  if sum(key)!=deg:continue
  A,B=redRat(r[key]);rem[key]=S.apart(B,q)
  m=S.prod(L**k for L,k in zip(Ls,key));prim+=A*m
  for j in range(3):
   if key[j]:
    k=list(key);k[j]-=1;k=tuple(k)
    r[k]=r.get(k,0)-A*key[j]/[q,q-1,q+1][j]
print('remainder',rem)
e=S.symbols('e',positive=True);w=S.symbols('w')
def end(which):
 ret=0
 for powers,R in S.Poly(prim,L0,LM,LP).terms():
  N=8
  one=S.series(R.subs(q,1-e if which else e),e,0,1).removeO()
  if which: logs=[S.series(S.log(1-e),e,0,N).removeO(),w,S.series(S.log(2-e),e,0,N).removeO()]
  else: logs=[w,S.series(S.log(1-e),e,0,N).removeO(),S.series(S.log(1+e),e,0,N).removeO()]
  ret+=S.expand(one*S.prod(L**p for L,p in zip(logs,powers))).coeff(e,0)
 return S.expand(ret)
print('boundary0',end(False))
print('boundary1',end(True))
print('primitive',S.Poly(prim,L0,LM,LP))

```

The independent positive folded-cube Node replay below agrees numerically without using the antiderivative. Outputs are 0.041662315843095654, 0.041665562671170976, and 0.04166617350740219 at 32³, 64³, and 96³ points respectively (two Duffy sectors each). The analytic calculation, not the convergence of this control, proves the rational value.

```javascript

function GL(n){
 let p=[];
 for(let i=0;i<Math.ceil(n/2);i++){
  let z=Math.cos(Math.PI*(i+.75)/(n+.5)),d;
  for(let j=0;j<10;j++){
   let a=1,b=z;
   for(let k=2;k<=n;k++)[a,b]=[b,((2*k-1)*z*b-(k-1)*a)/k];
   d=n*(a-z*b)/(1-z*z); const zz=z-b/d;
   if(Math.abs(zz-z)<2e-16)break;z=zz;
  }
  let w=1/((1-z*z)*d*d);p.push([(1-z)/2,w]);if(i<n-1-i)p.push([(1+z)/2,w]);
 }
 return p;
}

function val(n){
 let G=GL(n),x=0;
 for(const [p,wp]of G)for(const [T,wT] of G)for(const [v,wv]of G)
 for(const [a,b]of [[T,T*v],[T*v,T]]){
  const s=1-a,t=1-b,N=a+(1-a)*(a+b-a*b), M=1-p+p*t;
  const U=p+(1-p)*s,V=1-p+p*s*t;
  const Q=t*a*(a+b-a*b)**2*(1-p)*U*V**2+t**3*(a+b-a*b)*a*a*p*V*U**2;
  x+=wp*wT*wv*T*Q/(3*M**5*N*N);
 }
 return x;
}
for(const n of [32,64,96])console.log(JSON.stringify([n,val(n)]));

``


```

# Individual non-ear 763/35 quartic period: also rational

The strictly positive individual integral in the 763/35 witness (the one multiplying \(3D_0^4/R^8\) at \(\alpha\beta_A^2\varepsilon\)) is
\[
J_A=\int \frac{A_1A_2^2\omega^2(1-\omega)^3 (1-s_1) h L f_1}{Q_0^5},
\qquad f_1=L s_1+h p.
\]
It evaluates exactly to **\(1/72\)**. Thus the actual integrated coefficients in the stated path orientation are \(+D_0^4/(24R^8)\) at \(\alpha\beta_A^2\varepsilon\) and \(+D_0^4/(12R^8)\) at \(\alpha\beta_B^2\varepsilon\), the second obtained by subtracting from the earlier exact symmetric sum.

## Folded rational reduction

Reflect \(s_i\mapsto1-s_i\) when restricting \(s_1>s_2\); the \((1-s_1)f_1\) factor then becomes the sum \((1-s_1)f_1+s_1(1-f_1)\). Under the same midpoint substitution \(a,b,p\) as for \(K\), put \(U=p+(1-p)a,\ V=1-p+pb\), \(m=(1-p)a+pb\). The sum is \(S_0+L S_1\), with \(S_0=(1-U)p+U(1-p)\) and \(S_1=(1-2U)(1-p)a\). The exact transformed integrand is
\[
\frac{(1-L)L\,a^3b^2(1-a)(1-b)^2 UV^2(S_0+LS_1)}
 {m^6(1-Lab)^5}.
\]
The two elementary \(L\) integrals are \((2-ab)/[12(1-ab)^3]\) and \(1/[12(1-ab)^3]\), respectively. Define
\[
P(a,b,p)=(1-a)(1-b)^2UV^2\big((2-ab)S_0+S_1\big).
\]
Fold by \(a=s,b=st\) and the symmetric \(a=st,b=s\) with \(p\mapsto1-p\) on the latter branch:
\[
J_A=\frac1{12}\int ds\,dt\,dp\,
\frac{t^2P(s,st,p)+t^3P(st,s,1-p)}
     {(1-p+pt)^6(1-s^2t)^3}.
\]
The same linear \(u=1-p+pt\) integration and \(t=q^2\) substitution apply. For the \(s\)-moment now use \(K_n=\int_0^1 s^n(1-q^2s^2)^{-3}ds\), with
\[
K_0=\frac1{4(1-q^2)^2}+\frac34 I_0,\qquad
K_1=\frac{2-q^2}{4(1-q^2)^2},\qquad
K_n=(K_{n-2}-I_{n-2})/q^2.
\]
After integrating rational pieces by parts in \(q\), the remainder is again log-free:
\[
\frac1{24(q+1)}+\frac1{24(q-1)}+\frac1{12q}.
\]
The exact symbolic replay below outputs the rational multipliers of \(\log q,\log(1\pm q),\log q\log(1\pm q)\) in the primitive before adding this explicit remainder primitive. Its boundary expansions there are \(5/36-(1/12)\log\epsilon\) and \(11/72-(1/24)\log\epsilon-(1/24)\log2\) at the two endpoints. The remainder primitive \((1/24)\log(1-q)+(1/24)\log(1+q)+(1/12)\log q\) cancels the endpoint logs, leaving \(11/72-5/36=1/72\). Integrability and the limit of the primitive are ensured independently by the universal Gaussian-first bound or the positive original Schwinger integral.

### Standalone exact replay and numerical control

This exact SymPy implementation integrates \(p\)-monomial moments before assembling the \(s\) recurrence. A second exact implementation substituting \(p=(1-u)/(1-t)\) directly into the whole numerator and then expanding in \(u\) gave the same remainder and both endpoint constants. The independent positive folded-cube Node replay gives 0.013891943488796327, 0.013889665530263296, 0.013889235947120698 at 32³, 64³, 96³ points in each Duffy sector, approaching 0.01388888888888889. Numerical controls are not used for the exact result.

```python

import sympy as S
p,s,t,u,q,L0,LM,LP,a,b=S.symbols('p s t u q L0 LM LP a b')
U=p+(1-p)*a;V=1-p+p*b
S0=(1-U)*p+U*(1-p)
S1=(1-2*U)*(1-p)*a
P=(1-a)*(1-b)**2*U*V**2*((2-a*b)*S0+S1)
P=t*t*P.subs({a:s,b:s*t},simultaneous=True)+t**3*P.subs({a:s*t,b:s,p:1-p},simultaneous=True)

R=S.Poly(S.expand(P),s,p)
def pmoment(k):
 A=0; B=0
 for j in range(k+1):
  if j==5:B-=2*S.binomial(k,j)*(-1)**j
  else:A+=S.binomial(k,j)*(-1)**j*(1-t**(j-5))/(j-5)
 return [S.cancel(c/(1-t)**(k+1)) for c in (A,B)]
mom=[pmoment(k)for k in range(R.degree(p)+1)]
N={}
for (i,j),r in R.terms():
 for k in range(2):
  N[i,k]=N.get((i,k),0)+r*mom[j][k]
N={key:S.cancel(value.subs(t,q*q)) for key,value in N.items()}
J=[[0,-1/(2*q),1/(2*q)],[0,-1/(2*q*q),-1/(2*q*q)]]
I=[[1/(2*(1-q*q)),J[0][1]/2,J[0][2]/2],[1/(2*(1-q*q)),0,0]]
K=[[1/(4*(1-q*q)**2)+3*I[0][0]/4,3*I[0][1]/4,3*I[0][2]/4],[(2-q*q)/(4*(1-q*q)**2),0,0]]
for n in range(2,R.degree(s)+1):
 J.append([(J[n-2][i]-(S.Rational(1,n-1) if i==0 else 0))/q**2 for i in range(3)])
 I.append([(I[n-2][i]-J[n-2][i])/q**2 for i in range(3)])
 K.append([(K[n-2][i]-I[n-2][i])/q**2 for i in range(3)])
Y=[1,LM,LP]
expr=S.Poly(S.Add(*[S.cancel(q*sum(N.get((n,k),0)*K[n][l] for n in range(R.degree(s)+1))/6)*L0**k*Y[l] for k in range(2) for l in range(3)]),L0,LM,LP)
def redRat(R):
 A=0; B=0
 for z in S.Add.make_args(S.apart(R,q)):
  a,den=S.fraction(z)
  if not den.has(q):
   A+=S.integrate(z,q)
  else:
   cf,den=den.as_coeff_Mul();a/=cf
   c,p=den.as_base_exp()
   if den==q:c,p=q,1
   if p==1:B+=a/den
   else:A+=a/c**(p-1)/(1-p)
 return S.expand(A),S.expand(B)
r=dict(expr.terms());prim=0;rem={}
Ls=[L0,LM,LP]
for deg in range(2,-1,-1):
 for key in sorted(list(r)):
  if sum(key)!=deg:continue
  A,B=redRat(r[key]);rem[key]=S.apart(B,q)
  m=S.prod(L**k for L,k in zip(Ls,key));prim+=A*m
  for j in range(3):
   if key[j]:
    k=list(key);k[j]-=1;k=tuple(k)
    r[k]=r.get(k,0)-A*key[j]/[q,q-1,q+1][j]
print('remainder',rem)
e=S.symbols('e',positive=True);w=S.symbols('w')
def end(which):
 ret=0
 for powers,R in S.Poly(prim,L0,LM,LP).terms():
  N=8
  one=S.series(R.subs(q,1-e if which else e),e,0,1).removeO()
  if which: logs=[S.series(S.log(1-e),e,0,N).removeO(),w,S.series(S.log(2-e),e,0,N).removeO()]
  else: logs=[w,S.series(S.log(1-e),e,0,N).removeO(),S.series(S.log(1+e),e,0,N).removeO()]
  ret+=S.expand(one*S.prod(L**p for L,p in zip(logs,powers))).coeff(e,0)
 return S.expand(ret)
print('boundary0',end(False))
print('boundary1',end(True))
print('primitive',S.Poly(prim,L0,LM,LP))

```

```javascript

function GL(n){
 let p=[];
 for(let i=0;i<Math.ceil(n/2);i++){
  let z=Math.cos(Math.PI*(i+.75)/(n+.5)),d;
  for(let j=0;j<10;j++){
   let a=1,b=z;
   for(let k=2;k<=n;k++)[a,b]=[b,((2*k-1)*z*b-(k-1)*a)/k];
   d=n*(a-z*b)/(1-z*z); const zz=z-b/d;
   if(Math.abs(zz-z)<2e-16)break;z=zz;
  }
  let w=1/((1-z*z)*d*d);p.push([(1-z)/2,w]);if(i<n-1-i)p.push([(1+z)/2,w]);
 }
 return p;
}

function val(n){
 let G=GL(n),x=0;
 function P(a,b,p){
  const U=p+(1-p)*a,V=1-p+p*b;
  const S0=(1-U)*p+U*(1-p), S1=(1-2*U)*(1-p)*a;
  return (1-a)*(1-b)**2*U*V**2*((2-a*b)*S0+S1);
 }
 for(const [p,wp]of G)for(const [T,wT] of G)for(const [v,wv]of G)
 for(const [a,b]of [[T,T*v],[T*v,T]]){
  const s=1-a,t=1-b,N=a+(1-a)*(a+b-a*b), M=1-p+p*t;
  const Q=t*t*P(s,s*t,p)+t**3*P(s*t,s,1-p);
  x+=wp*wT*wv*T*Q/(12*M**6*N**3);
 }
 return x;
}
for(const n of [32,64,96])console.log(JSON.stringify([n,val(n)]));

```
