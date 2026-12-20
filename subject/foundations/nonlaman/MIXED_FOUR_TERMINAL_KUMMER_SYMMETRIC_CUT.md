# Four-terminal mixed fan: positive Kummer cut with a symmetric-square period sector

This is an explicit next example beyond the three-terminal mixed fan classifications. It is a four-terminal, still one-common-center graph. The analytically continued definite cut has a nonzero compact K3 transcendental component. Its particular Kummer surface is elliptically split, and its cut is exactly a signed determinant of products of elliptic-reducible one-dimensional periods. The theorem below distinguishes a rank-three symmetric-square monodromy sector from a linear sum of single elliptic periods; it does not claim irreducibility against products of elliptic periods or arithmetic independence of any isolated value.

## Physical graph, normalized simplex coefficient, exact cut

Use \((H,T)=(1,1)\) with all four fixed real coordinates zero, and holomorphic pins
\[
x=-1,\quad y=1,\quad r=0,\quad z_4=i\sqrt{\eta},\qquad \eta>0.
\]
Take two direct edges \(x\to A,y\to A\), one two-edge path \(A\to B_1\to r\), and two paths \(A\to B_j\to z_4\), \(j=2,3\). There are three ordered paths, eight bare edges, and four integrated vertices. Use edge order as written, and the component-grouped fibre order \(A,B_1,B_2,B_3\). A full original \(8\times8\) angular determinant replay in eight integer configurations verifies the same bracket-block orientation as the three-terminal fan: the angular polynomial is
\[
\epsilon_3[X-A,Y-A]\prod_{j=1}^3[A-Z_j,B_j-Z_j],\qquad
\epsilon_3=-1,\quad Z_1=r,\ Z_{2,3}=z_4,
\]
with vectors rescaled in the real angular coordinate by \(1/2\). It also follows by moving all time forms first, using one minus in each ordered path fibre block, and changing from paired to component-grouped fibres, as in the earlier normalized mixed fan. The path conditional brackets are \(-u_A\lambda_j/(2\tau_j)\), the direct bracket is \(-(\bar x-\bar y)u_A/2\), the same Gaussian variance is \(1/(2\rho)\), and the real fourth moment is \(3/(4\rho^2)\). The grouped heat shapes are \(3/2,3/2,1/2,1\). Only the two \(z_4\)-paths have a nontrivial beta grouping, giving \(\Gamma(1/2)^2/\Gamma(1)=\pi\). The radial integral is \(\Gamma(1)/Q_4\), since the grouped shapes sum to \(9/2\) and the mixed Gaussian plus one fourth Wick moment remove \(3/2+2\). Thus the actual coefficient of \(\lambda_1\lambda_2\lambda_3\) is \(3\pi/32\) times the positive simplex integral
\[
J_4(\eta)=\int_{\Delta_3}
  \frac{\sqrt{pq/s}}{Q_4}\,dp\,dq\,dt,\qquad
  Q_4=\sum_{i<j}|z_i-z_j|^2 p_i p_j
\]
with simplex weights \(p,q,s,t\) at \(x,y,r,z_4\). In particular, the \(\eta\)-dependent path phases do not enter this minimal-source coefficient. Analytic continuation of this scalar function varies the single parameter \(\eta\) that is a squared height in the physical family; it is not an independent fictitious variation of incompatible pairwise distances.

Set \((p,q,s)=(1-t)(P,Q,S)\), \(P+Q+S=1\), \(B=P+Q\), \(M=Q-P\), \(Q_3=B-M^2=4PQ+PS+QS\). Direct substitution gives
\[
Q_4=t(1-t)\left[\eta+M^2+\frac{Q_3}{t}\right].
\]
The simplex Jacobian is \((1-t)^2\). Therefore replacing \(t\) by \(R=M^2+Q_3/t\) gives a positive Stieltjes transform
\[
J_4(\eta)=\int_0^\infty\frac{C_4(R)}{R+\eta}\,dR,\qquad
C_4(h)=\int_{\Delta_2:\,B<h}
  \sqrt{PQ/S}\,\frac{(h-B)^{3/2}}{(h-M^2)^{5/2}}\,dP\,dQ .
\]
For clarity the \(t\)-measure after canceling the factor in \(Q_4\) is \(\sqrt{PQ/S}\,(1-t)^{3/2}dt/t\), and \(|dt/dR|=Q_3/(R-M^2)^2\); this yields the displayed density. The complete integral is finite for \(\eta>0\), for example by the generic scalar convergence theorem or elementary corner estimates. Thus \(\int C_4(R)/(1+R)\,dR<\infty\). For \(h>1\) the whole open \(P,Q,S\) simplex occurs, the density is smooth (the extra denominator is uniformly bounded away from zero locally in \(h\)), and the Stieltjes boundary value satisfies \(\operatorname{Disc}J_4(-h)=-2\pi i C_4(h)\). This follows by the same approximate-identity argument as in the three-terminal cut. The real integrand of \(C_4(h)\) is strictly positive on the open simplex.

## The six-line branch sextic, compact lift, and real cycle

Write \(w=\sqrt h>1,\ \Sigma=P+Q+S\), and homogenize the three extra factors as
\[
L_0=w^2\Sigma-P-Q,\qquad L_+=w\Sigma+Q-P,\qquad L_-=w\Sigma-Q+P.
\]
Set \(\mathcal W^2=PQS L_0L_+L_-\). The six branch lines are distinct and no three concur. One direct argument is below from the smooth conic in the dual plane: six distinct points on a smooth conic contain no collinear triple. At \(h=4\), their coefficient vectors are
\((1,0,0),(0,1,0),(0,0,1),(3,3,4),(1,3,2),(3,1,2)\).
The replay checks all twenty triple determinants are nonzero. Thus each of the fifteen pairwise crossings gives locally \(\mathcal W^2=uv\), an ordinary \(A_1\) node, and there are no other singularities. The branch degree is six, so the normal double-plane has \(K=\pi^*(K_{\mathbb P^2}+3H)=0\); its structure sheaf pushforward is \(\mathcal O\oplus\mathcal O(-3)\), giving irregularity zero. The \(A_1\) resolution is crepant and preserves irregularity, hence the projective smooth resolution is K3. Equivalently the pullback of
\[
\eta_X=\frac{\Omega_{\mathbb P^2}}{\mathcal W}
\]
is the global holomorphic canonical two-form; \(\Omega_{\mathbb P^2}\) here is the standard homogeneous projective numerator of degree three, such that this quotient descends. Locally at a node, with \(v=u z^2,\mathcal W=u z\), the form \(du\wedge dv/\mathcal W=2\,du\wedge dz\) explicitly extends.

The actual cut density is the real integral of
\[
\omega_X=\frac{PQ\,L_0^2}{(L_+L_-)^2}\,\eta_X
\]
over the positive-sheet simplex (affine chart \(\Sigma=1\)). Its doubled lift takes the simplex on this sheet minus the other sheet, since deck negation reverses the two-form. The edges are on the ramification lines \(P,Q,S\). At their corner nodes, resolution can add a real circle in the exceptional complex \(\mathbb P^1\) as a boundary of the lifted faces, capped inside that \(\mathbb P^1\). Both forms are regular near this cycle and have zero pullback to a complex curve, so these caps do not change the integral. This gives a compact real 2-cycle on which the periods of both forms are twice their strictly positive simplex integrals; the cycle pairs nontrivially with a holomorphic two-form and is not algebraic.

The polar divisor of \(\omega_X\) is contained in the strict transforms of \(L_+\) and \(L_-\) and the nine exceptional curves over branch crossings involving one of these two lines. Their union is a simple normal crossing tree of rational curves: the common \(L_+\cap L_-\) exceptional joins the two strict transforms and four exceptional leaves attach to each. Hence \(H_1(D,\mathbb C)=0\) for this containing divisor, and duality with supports gives \(H^3_D(X,\mathbb C)=0\). The long exact sequence then shows \(H^2(X)\to H^2(X\setminus D)\) is onto; the actual meromorphic form defines a class admitting a compact cohomology lift. This step alone, together with a sign-definite full period, would **not** establish a nonzero (0,2) part of the actual compact class. That requires the separate residue check below.

## Explicit genus-two and elliptic splitting

In dual coordinates \([u:v:z]\), the six line points all lie on the smooth conic
\[
2w^2uv-(w^2-1)(uz+vz)=0.
\]
The parameter \(u/v\) gives the six points \(0,\infty,-1,1,k,k^{-1}\), \(k=(w-1)/(w+1)\in(0,1)\). In the plane of projective quadratics set
\[
\kappa=\frac{2w^2}{w^2-1},\qquad
F(T)=P T^2+(P+Q+\kappa S)T+Q .
\]
The six lines are evaluations at those six points: \(P\) is the evaluation at infinity, \(Q=F(0)\), \(S=-F(-1)/\kappa\),
\[
L_0=\frac{w^2-1}{2}F(1),\quad
L_+=\frac{(w+1)^2}{2w}F(k),\quad
L_-=\frac{(w-1)^2}{2w}F(1/k).
\]
Consequently the double plane is the Kummer surface of the Jacobian of
\[
C:\quad y^2=f(T)=T(T^2-1)(T-k)(T-k^{-1}).
\]
One can see the identification directly: on \(\operatorname{Sym}^2 C\), send an unordered root pair to its quadratic \(F\). The square of \(y_1y_2\) is, up to the stated nonzero scales, the product of the six linear evaluations of \(F\). Its remaining involution is simultaneous hyperelliptic inversion of the two points, which becomes negation on the genus-two Jacobian after using a Weierstrass base point in the Abel map. This is the usual six-tangent-lines model of a Kummer surface, also discussed by Clingher and Doran, [Note on a geometric isogeny of K3 surfaces](https://www.charlesdoran.net/uploads/6/7/5/1/6751141/36_note_on_a_geometric_isogeny_of_k3_surfaces_2011.pdf), in the tangent configuration case.

This particular genus-two family is **elliptically split**. The base involution \(T\mapsto(k-T)/(1-kT)\) swaps \((0,k),(\infty,k^{-1}),(-1,1)\). Its fixed points are \(a=(1-\sqrt{1-k^2})/k\) and \(a^{-1}\). Set \(\xi=(T-a)/(T-a^{-1})\). The involution is \(\xi\mapsto-\xi\), and the branch roots are \(\pm1,\pm a,\pm a^2\). Up to constant scaling the new sextic is \(y^2=(\xi^2-1)(\xi^2-a^2)(\xi^2-a^4)\). The two lifts \((\xi,y)\mapsto(-\xi,\pm y)\) give elliptic quotients using \(X=\xi^2\) and \(Y=y\) or \(Y=\xi y\), respectively. Their pulled-back one-forms span the two holomorphic directions, so the Jacobian is isogenous to their product. In fact \(T\mapsto1/T\) becomes \(\xi\mapsto a^2/\xi\); its lift is \(y\mapsto i a^3y/\xi^3\), up to sign, which conjugates the two elliptic involutions. Thus the two elliptic quotients are isomorphic over the complex parameter field after finite algebraic extension: \(\operatorname{Jac}(C)\sim E^2\).

## Checked plane-to-product factors

In the chart \(P=1\) the quadratic roots are ordered \(T_1<T_2\). The positive simplex is precisely \(T_1<-1<T_2<0\): \(F\) has positive coefficients and \(F(-1)=-\kappa S<0\); conversely a pair in these intervals gives \(Q=T_1T_2>0\), \(S=-(1+T_1)(1+T_2)/\kappa>0\). Here
\[
dQ\wedge dS=\frac{T_1-T_2}{\kappa}\,dT_1\wedge dT_2,\qquad
\mathcal W^2=-D_0^2 f(T_1)f(T_2),\qquad D_0=\frac{(w^2-1)^2}{4w^2}.
\]
The sign in the square follows by multiplying the six evaluation factors written above. The homogeneous multiplier has the factorization
\[
\frac{PQ L_0^2}{(L_+L_-)^2}
=\frac{4w^4}{(w^2-1)^2}\,R(T_1)R(T_2),\qquad
R(T)=\frac{T(1-T)^2}{(T-k)^2(T-k^{-1})^2}.
\]
Thus the pullback of \(\omega_X\) to \(C\times C\) is a fixed nonzero common factor times the **antisymmetric** product
\[
\phi_1\boxtimes\phi_0-\phi_0\boxtimes\phi_1,\qquad \phi_r=T^rR(T)\,dT/y.
\]
The antisymmetry is exactly the Jacobian factor \(T_1-T_2\), not an assumed relation between roots. Under exchange of the two curves the resulting exterior two-form is invariant because the differential factors also exchange.

Taking the positive simplex orientation rather than the root-chart orientation gives the exact real determinant
\[
C_4(h)=\frac{8w^4}{(w^2-1)^3}(A_0 B_1-A_1 B_0),\quad
A_r=\int_{-\infty}^{-1}\frac{T^rR(T)}{\sqrt{-f(T)}}dT,\quad
B_r=\int_{-1}^0\frac{T^rR(T)}{\sqrt{f(T)}}dT .
\]
Here \(f<0\) on the first interval and \(f>0\) on the second, and \(R<0\) on both. This formula comes from \(T_2-T_1>0\) and \(\kappa D_0=(w^2-1)/2\). These intervals are branch-to-branch paths on \(C\); each differential integral doubles to a closed cycle period (with the factor \(i\) appropriate to the first branch), and neither path contains a pole. By the isogeny above, these genus-two second-kind periods are linear combinations of periods on two copies of \(E\), which suffices to make the full cut a sum of products of elliptic periods. The positive product-domain formula agrees independently with the positive simplex cut at \(h=2,4,9\).

## Genuine nonzero (0,2) projection

Each \(\phi_r\) for \(r=0,1\) is second kind on \(C\). Its only poles are at \(T=k,k^{-1}\), where local parameter \(z\) has \(T=b+z^2\). At such points the expansion has \(z^{-4},z^{-2},z^0,\dots\) in the differential coefficient and no residues. At infinity \(R(T)=O(T^{-1})\), so both forms are regular. Let \(\psi_s=T^s dT/y\), \(s=0,1\), the holomorphic basis. The de Rham intersection pairing of \(\phi_r\) against \(\psi_s\) is, up to a common nonzero sign/normalization convention, the sum of \(\operatorname{Res}_b[(\int\psi_s)\phi_r]\) at these two branch points. This is the usual local-primitive residue computation of the cup product for second-kind differentials, obtained by cutting off the local primitives and applying Stokes.

For an explicit calculation put \(F_b(T)=f(T)/(T-b)\), \(U_r(T)=T^r(T-b)^2R(T)\), \(V_s(T)=T^s\). In local parameter \(z\), \(\phi_r=2U_r(T)z^{-4}dz/\sqrt{F_b(T)}\), \(\psi_s=2V_s(T)dz/\sqrt{F_b(T)}\). The residue at \(b\) is exactly
\[
\left.\frac4{F_b}\left[V_sU_r'+\frac13U_rV_s'-\frac23\,V_sU_r\frac{F_b'}{F_b}\right]\right|_{T=b}.
\]
At \(h=4\), \(k=1/3\), the exact pairing matrix in \((r,s)\) is
\[
\begin{pmatrix}-3/32&-9/128\\[2pt]9/128&3/32\end{pmatrix},
\qquad \det=-63/16384\ne0.
\]
Generically the symbolic determinant is
\[
-\frac{16 k^4(k^2-8k+1)(k^2-4k+1)}
 {9(k-1)^4(k+1)^8}.
\]
In \(H^1(C)\), pairing against the holomorphic basis tests the \((0,1)\) component. Thus the two \((0,1)\) components of \(\phi_0,\phi_1\) are independent, and their antisymmetric product on \(C\times C\) has nonzero \((0,2)\) component. On resolving the rational map to the Kummer surface, the pullback of a compact lift of \(\omega_X\) and this product class agree off a divisor. Their difference is supported on divisors and therefore of type \((1,1)\) (the degree-two Gysin images of the irreducible divisors). Hence the actual compact class on the Kummer surface has nonzero \((0,2)\) component, unlike a purely algebraic cohomology class. A positive period alone would not justify this last conclusion.


## Exact monodromy statement for the definite cut and amplitude

After a finite algebraic cover of the \(h\)-parameter, the rational \(H^2\) local system of the resolved pencil splits as
\[
\mathbb Q(-1)^{19}\ \oplus\ \operatorname{Sym}^2 H^1(E).
\]
Indeed an isogeny \(\operatorname{Jac}(C)\sim E^2\) gives the decomposition of \(\Lambda^2(H^1(E)\oplus H^1(E))\) into the rank-three symmetric square and three copies of the determinant (Tate) line; a Kummer resolution adds the sixteen exceptional algebraic classes, fixed after adjoining their finite labels. Here “fixed algebraic part” refers to this flat sublocal system. A special fibre can acquire further classes of type \((1,1)\) inside the rank-three factor without supplying any flat algebraic local subsystem on the base. The ambiguities in choosing a compact lift of our open de Rham class are supported on the globally identified polar divisor components: these are flat algebraic classes after the same finite cover and cannot alter the rank-three projection. Alternatively the explicit antisymmetric-product form on \(C\times C\) supplies the rank-three projection algebraically, without selecting a lift.

The elliptic quotient \(E\) has Legendre modulus
\[
\lambda=\frac{a^2-a^4}{1-a^4}=\frac{a^2}{1+a^2},
\qquad a=\frac{1-\sqrt{1-k^2}}k .
\]
It is a nonconstant algebraic function of \(h\). On a smooth compactification of the parameter cover this is a finite map; remove its finitely many extra branch values and inverse images. The resulting monodromy in the Legendre base, even after any further finite algebraic pullback, has finite-index image. The two Legendre local monodromies at \(0,1\) are nontrivial unipotents with distinct fixed lines (from the two elliptic period germs \(K(\lambda),K(1-\lambda)\), having nonzero logarithmic terms at opposite endpoints). Any finite-index image contains powers of both. The logarithms of those powers generate the two opposite nilpotent directions of \(\mathfrak{sl}_2\) after a basis choice. Their action on \(\operatorname{Sym}^2\) is irreducible: an invariant subspace for the unipotents is invariant for their polynomial logarithms, hence for \(\mathfrak{sl}_2\), and its degree-two symmetric representation has no proper nonzero invariant subspace. This gives irreducible rank-three monodromy over \(\mathbb C\) on every finite cover.

There are two separate nonvanishing checks. The exact residue determinant establishes that the compact lift of the **actual cut form** has a nonzero \((0,2)\) component, hence a nonzero projection on the rank-three factor. The positive integral of the **holomorphic** two-form on the real doubled simplex separately establishes that this real homology cycle has nonzero rank-three dual projection. A locally flat cycle pairs with the algebraic de Rham family of forms to give a germ of periods. On the rank-three factor this map intertwines monodromy, is nonzero by the first check, and is injective by irreducibility. By the second check the orbit of the cut germ therefore contains the irreducible rank-three subquotient. Adding the constant Tate part does not change this conclusion.

It follows that \(C_4(h)\) as a function of \(h\), and hence \(J_4(\eta)\) as a function of its squared-height parameter by its branch discontinuity, cannot be a finite algebraic-coefficient linear combination of individual **complete** elliptic periods (first or second kind, algebraic elliptic moduli and algebraic differentials), even allowing additional classical dlog-iterated functions. After fixing algebraic coefficients on a finite cover, each single elliptic family contributes a continuation space which is a quotient of its rank-two compact cycle local system. Such finite direct sums and their quotients, with the filtered classical summands, have no rank-three irreducible subquotient. The monodromy statement does not exclude products of elliptic periods, elliptic iterated functions, or other higher classes. The formula above gives products for the **cut itself only**. It does not represent the Stieltjes/Cauchy-transform amplitude \(J_4\) by products. No special-value arithmetic claim is made.

## Standalone checks

The first block verifies all line triples and directly quadratures the positive density over the simplex. The second, independent block quadratures the separated genus-two product formula on its two intervals. The third gives exact residue matrices. In particular \(C_4(2),C_4(4),C_4(9)\) are respectively \(0.123596184543093\ldots\), \(0.083418323834603\ldots\), \(0.0423471680783191\ldots\).

```python
from itertools import combinations
from math import sqrt
import sympy as s
from scipy.integrate import quad
lines=[(1,0,0),(0,1,0),(0,0,1),(3,3,4),(1,3,2),(3,1,2)]
dets=[s.Matrix(g).det() for g in combinations(lines,3)]
assert len(dets)==20 and all(dets)
print('no triple crossings:',len(dets), 'determinants',dets)
for h in (2.,4.,9.):
 def inner(v):
    r=1-v*v
    def f(t):
       M=r*(1-2*t);B=r
       return 2*r*r*sqrt(t*(1-t))*(h-B)**1.5/(h-M*M)**2.5
    return quad(f,0,1,epsabs=1e-12,epsrel=1e-12)[0]
 C=quad(inner,0,1,epsabs=1e-11,epsrel=1e-11)[0]
 assert C>0
 print(h,format(C,'.14g'))

```

```python
import mpmath as m
m.mp.dps=35
for h in map(m.mpf,[2,4,9]):
  w=m.sqrt(h);k=(w-1)/(w+1)
  f=lambda t:t*(t*t-1)*(t-k)*(t-1/k)
  R=lambda t:t*(1-t)**2/((t-k)**2*(t-1/k)**2)
  AA=[m.quad(lambda x:(-1/x)**r*R(-1/x)/(x*x*m.sqrt(-f(-1/x))),[0,m.mpf('.5'),1]) for r in (0,1)]
  BB=[m.quad(lambda x:(-x)**r*R(-x)/m.sqrt(f(-x)),[0,m.mpf('.5'),1]) for r in (0,1)]
  value=8*w**4/(w*w-1)**3*(AA[0]*BB[1]-AA[1]*BB[0])
  print(h,m.nstr(value,23))
  expected={2:'0.12359618454309',4:'0.083418323834603',9:'0.042347168078319'}[int(h)]
  assert abs(value-m.mpf(expected))<m.mpf('1e-11')

```

```python
import sympy as s
T,k=s.symbols('T k', nonzero=True)
f=T*(T*T-1)*(T-k)*(T-1/k)
M=s.zeros(2)
for b in (k,1/k):
    Fb=s.cancel(f/(T-b))
    Cb=s.cancel(T*(1-T)**2*(T-b)**2/((T-k)**2*(T-1/k)**2))
    for r in range(2):
        for j in range(2):
            U=T**r*Cb
            V=T**j
            # local t=b+z^2: residue of (integral psi_j)*phi_r
            res=s.cancel(4*(V*s.diff(U,T)+U*s.diff(V,T)/3-2*V*U*s.diff(Fb,T)/(3*Fb))/Fb)
            M[r,j]+=s.factor(res.subs(T,b))
M=M.applyfunc(s.factor)
M4=M.subs(k,s.Rational(1,3))
assert M4==s.Matrix([[-s.Rational(3,32),-s.Rational(9,128)],[s.Rational(9,128),s.Rational(3,32)]])
assert M4.det()==-s.Rational(63,16384)
print('pairing at h=4',M4,'determinant',M4.det())
print('generic determinant',s.factor(M.det()))
```
