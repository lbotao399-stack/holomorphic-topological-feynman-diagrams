# Arbitrarily many non-ear nonzero pure-holomorphic scalar examples from a diamond

[The exact current distribution](DIAMOND_CURRENT_DISTRIBUTION.md) now gives each moment in closed rational form. This companion derives the fixed-width orientation and prefactor and independently evaluates the second moment.

Start with the fixed-terminal low/low diamond plus pendant described in the exact \(K\) benchmark. Use the base orientation \((x,A),(A,y),(x,B),(B,y),(A,B),(y,r)\). Append \(a\) additional length-two paths parallel to the edge \(A\to y\) and \(b\) parallel to \(B\to y\), each using its own new internal vertex. Do not otherwise modify the graph. Let \(k=a+b\). Time order is the base then the individual new path blocks, both edges directed toward \(y\); use grouped complex coordinate fibres in base order \(A,B,y\) followed by the \(k\) new vertices. The resulting simple graph has \(k+2\) loops and is non-ear for all \(k\): the only initially removable degree-two vertices are the newly added path interiors, and after deleting them the base internal vertices all have degree three.

In pure \((2,0)\) fix \(x-r\) difference \(z\), put \(D_0=[\bar z,\nu]\), \(R^2=z\cdot\bar z>0\) and \(z\cdot\nu=0\). Use sources \(\lambda_y=\alpha\nu,\lambda_A=\beta\nu,\lambda_B=0\) and \(\lambda_j=\varepsilon_j\nu\) at each new vertex. Write \(C_{a,b}\) for the coefficient \([\alpha\beta^2\prod_j\varepsilon_j]\) in the oriented scalar amplitude. Let
\[
Q_0=p(1-p)-L\omega(1-\omega)(s_1-s_2)^2,\quad
p=\omega s_1+(1-\omega)s_2,\quad L=1-h,
\]
\[
d\mu=\frac{W^2\omega(1-\omega)^3s_2(1-s_2)hL}{Q_0^4}\,ds_1\,ds_2\,d\omega\,dh,\qquad
W^2=s_1(1-s_1)s_2(1-s_2),
\]
and let \(v=b_1 f_1/S_D=\omega(1-s_1)(L s_1+h p)/Q_0\). This is the fraction of total current leaving the \(y\) side of the inner diamond that enters by the \(A\to y\) edge; \(1-v=b_2f_2/S_D\) and \(0<v<1\). The leading coefficient is
\[
C_{a,b}=
\varepsilon_k\frac{(k+2)!}{(a+1)!(b+1)!}\frac{D_0^{k+3}}{R^{2k+6}}
\int v^a(1-v)^b\,d\mu,\qquad
\varepsilon_k=(-1)^{1+3k+\binom{k}{2}}.
\]
Thus every graph in this two-parameter family has an actual nonzero integrated scalar coefficient, not just generically nonzero angular determinant. The coefficient is at the smallest allowed pure source degree \(m=k+3\). The sign convention above fixes even versus odd reorderings; the integral demonstrates strict normalized magnitude independently of that convention.

Proof: collapse each new vertex at fixed positive path times. The new edge has inverse Gamma shape 1 and source angular bracket \([A-y,\varepsilon_j\nu]\) or \([B-y,\varepsilon_j\nu]\). At this leading total source degree, the retained old core needs exactly its cubic source term, so all additional brackets use their harmonic drops \(s f_1\) or \(s f_2\), with \(s=b_6/(S_D+b_6)\). Combine the \(a\) shape-1 widths with the bare shape-2 edge to get shape \(a+2\), with relative factor \(b_1^a/(a+1)!\), and do likewise for \(B\). The old scale radial moment \(\Gamma(3)\) changes to \(\Gamma(k+3)\); the factors \(S_D^k s^k v^a(1-v)^b\) from the insertions cancel the additional radial Schur denominators and leave \(R^{-2k}\). Three old fibre pairs cross the \(k\) new pairs in grouping the first-coordinate fibres, and \(\binom{k}{2}\) more crossings come from the new pairs themselves. The base sign is minus. This proves both prefactor and sign. Since \(0<v<1\), convergence follows directly from the old positive finite \(\mu\) integral.

## Exact rational sum at every loop order

The Kirchhoff identity gives \(\sum_{a+b=k}\binom{k}{a}v^a(1-v)^b=1\). With the exact mass \(\int d\mu=K=1/24\), this means
\[
\sum_{a+b=k}
  \frac{(a+1)(b+1)}{(k+1)(k+2)}\,C_{a,b}
 =\frac{\varepsilon_k}{24}\frac{D_0^{k+3}}{R^{2k+6}}.
\]
The left side is a specifically weighted family of distinct graph coefficients, not a claim on each separate graph period. At \(k=1\), the exact calculations of the two individual moments give \(\int v\,d\mu=1/72\), \(\int(1-v)d\mu=1/36\), hence the individual earlier quartics. For higher \(k\) the moment formula isolates exactly what remains to evaluate; it does not claim a common measure distribution determined by its first two moments.


## The second moment is \(1/160\): three exact four-loop non-ear coefficients

The next individual moment evaluates exactly:
\[
\int v^2 d\mu=\frac1{160}.
\]
It is **not** the value obtained by fitting a scaled Beta(1,2) measure to the first two moments (that would give \(1/144\)). Consequently
\[
\int v(1-v)d\mu=\frac{11}{1440},\qquad
\int (1-v)^2d\mu=\frac{29}{1440}.
\]
For \(k=2\), the three \((a,b)=(2,0),(1,1),(0,2)\) graph coefficients normalized by \(D_0^5/R^{10}\) are respectively
\[
\frac1{40},\qquad \frac{11}{240},\qquad \frac{29}{360}.
\]
They have positive orientation sign in the stated conventions. These are actual exact integrated four-loop coefficients, in contrast to merely a rational weighted sum.

To derive the moment, use the two midpoint branches of \(K\). Before the \(L\) integration their combined numerator is the \(K\)-numerator without its leading factor 2, multiplied by
\[
\frac{b'^2}{m^2(1-Lab')^2}
 \left(\big((1-a)(p+L(1-p)a)\big)^2+
       \big((p+(1-p)a)(1-La)\big)^2\right);
\]
here \(b'\) is the second midpoint variable and \(m=(1-p)a+pb'\). With \(x=ab'\), the three \(L\) moments for the powers \(L^j\) of this bracket are
\[
\int_0^1\frac{L^{j+1}(1-L)}{(1-Lx)^6}\,dL
=\frac{10-10x+3x^2,\ 5-2x,\ 3}{60(1-x)^4}\quad(j=0,1,2),
\]
where the numerator is selected by \(j\). This comes from the binomial expansion just as for \(K\). Folding \(a=s,b'=st\) or the opposite with \(p\mapsto1-p\) leaves denominator \((1-p+pt)^7(1-s^2t)^4\). Integrate \(p\) linearly and put \(t=q^2\) as before. The next recurrence for \(W_n=\int_0^1s^n(1-q^2s^2)^{-4}ds\) is
\[
W_0=\frac1{6(1-q^2)^3}+\frac56K_0,\quad
W_1=\frac{3-3q^2+q^4}{6(1-q^2)^3},\qquad
W_n=(W_{n-2}-K_{n-2})/q^2,
\]
where \(K_n\) is the denominator-power-three moment in the first-moment reduction. Rational-pole integration by parts cancels all log-multiplied remainders and leaves only \(1/[50(q+1)]+1/[50(q-1)]+1/(25q)\). The endpoint constants after integrating this and canceling boundary logarithms are \(2513/36000\) and \(1369/18000\). Their difference is \(1/160\). All intermediate algebra is reproduced by the standalone SymPy script.

An independent positive folded-cube cubature gives \(0.00625240031922531\), \(0.006250611336281122\), \(0.006250273277479786\) at 32³, 64³ and 96³ points per Duffy sector, respectively, converging toward \(0.00625\). This corroborates the closed calculation and numerically separates it from the rejected Beta-moment guess.

```python

import sympy as S
p,s,t,u,q,L0,LM,LP,a,b,v=S.symbols('p s t u q L0 LM LP a b v')
U=p+(1-p)*a;V=1-p+p*b
C=S.Poly(S.expand(((1-a)*(p+v*(1-p)*a))**2+(U*(1-v*a))**2),v)
hs=[(10-10*a*b+3*(a*b)**2),(5-2*a*b),S.Integer(3)]
P=(1-p)*(1-a)*(1-b)**2*U*V**2*sum(r*hs[i] for (i,),r in C.terms())
P=t**3*P.subs({a:s,b:s*t},simultaneous=True)+t**3*P.subs({a:s*t,b:s,p:1-p},simultaneous=True)
R=S.Poly(S.expand(P),s,p)
def pmoment(k):
 A=0; B=0
 for j in range(k+1):
  if j==6:B-=2*S.binomial(k,j)*(-1)**j
  else:A+=S.binomial(k,j)*(-1)**j*(1-t**(j-6))/(j-6)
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
W=[[1/(6*(1-q*q)**3)+5*K[0][0]/6,5*K[0][1]/6,5*K[0][2]/6],[(3-3*q*q+q**4)/(6*(1-q*q)**3),0,0]]
for n in range(2,R.degree(s)+1):
 J.append([(J[n-2][i]-(S.Rational(1,n-1) if i==0 else 0))/q**2 for i in range(3)])
 I.append([(I[n-2][i]-J[n-2][i])/q**2 for i in range(3)])
 K.append([(K[n-2][i]-I[n-2][i])/q**2 for i in range(3)])
 W.append([(W[n-2][i]-K[n-2][i])/q**2 for i in range(3)])
Y=[1,LM,LP]
expr=S.Poly(S.Add(*[S.cancel(q*sum(N.get((n,k),0)*W[n][l] for n in range(R.degree(s)+1))/30)*L0**k*Y[l] for k in range(2) for l in range(3)]),L0,LM,LP)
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
  const x1=(1-a)*p, y1=(1-a)*(1-p)*a,x2=U,y2=-U*a;
  const S0=x1*x1+x2*x2, S1=2*(x1*y1+x2*y2),S2=y1*y1+y2*y2, a0=a*b;
  return (1-p)*(1-a)*(1-b)**2*U*V**2*((10-10*a0+3*a0*a0)*S0+(5-2*a0)*S1+3*S2);
 }
 for(const [p,wp]of G)for(const [T,wT] of G)for(const [v,wv]of G)
 for(const [a,b]of [[T,T*v],[T*v,T]]){
  const s=1-a,t=1-b,N=a+(1-a)*(a+b-a*b), M=1-p+p*t;
  const Q=t**3*(P(s,s*t,p)+P(s*t,s,1-p));
  x+=wp*wT*wv*T*Q/(60*M**7*N**4);
 }
 return x;
}
for(const n of [32,64,96])console.log(JSON.stringify([n,val(n)]));

```
