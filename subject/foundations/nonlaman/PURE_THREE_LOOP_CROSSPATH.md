# A genuinely coupled three-loop pure-holomorphic deficit-one amplitude beyond \(K_{2,4}\)

The graph has six vertices \(x,0,U,V,w,Y\), the two fixed ones \(x,0\), and eight directed edges in this order:
\[
(x,U),(U,0),(x,V),(V,0),(U,w),(w,V),(x,Y),(Y,w).
\]
It is biconnected before fixing terminals, and deleting the terminals leaves a connected four-vertex interior. It is not isomorphic to \(K_{2,4}\): its degree multiset is \(3,3,3,3,2,2\), rather than \(4,4,2,2,2,2\). The heat convention is the same bare type \((2,0)\) Gaussian-first scalar position projection as in the prior notes. The complex-component grouped fibre order is \(U,V,w,Y\). With noncoincident terminal difference \(z\), put \(R^2=z\cdot\bar z\). Use \(\lambda_U=\beta\nu,\lambda_Y=\alpha\nu,\lambda_V=\lambda_w=0\), where \(z\cdot\nu=0\) and \([\bar z,\nu]\ne0\). Then
\[
[\alpha\beta^3]\mathcal A=-6\,\frac{[\bar z,\nu]^4}{R^8}\int_{(0,1)^6_{\mathrm{sec}}}\frac{N}{D^2 F^4}.
\]
Here notation for the integral means the sum over the **seven** maximum-coordinate charts; in chart \(i\) set the \(i\)-th conductance to 1 and integrate over the other six positive variables from 0 to 1. The polynomial definitions below use the effective conductance \(g\) of \(x\to Y\to w\), with the direct edge inverse times \(a,b,c,d,e,f\) assigned to the other six edges in order. Every term of the integrand is nonnegative and the integrand is strictly positive inside every chart. The certificate below proves absolute convergence. Thus the displayed coefficient is the first nonzero total source degree (degree four), for this source specialization and generic terminals.

## Gaussian and angular reduction

Define
\[
A=a+b+e,\quad B=c+d+f,\quad
H=g+\frac{e(a+b)}A+\frac{f(c+d)}B,\quad D=ABH,\quad
C_U=B(g+e)+f(c+d).
\]
The grounded Laplacian on \(U,V,w\) after integrating \(Y\) has diagonal \((A,B,g+e+f)\) and off-diagonal entries \(-e,-f\) from \(U,V\) to \(w\). Its determinant is \(D\). The harmonic voltage vector \(p\) solves that Laplacian with right-hand side \((a,c,g)\). The source-response vector \(q\) has a unit source at \(U\) and zero otherwise. Directly,
\[
q_U=C_U/D,\quad q_V=ef/D,\quad
1-p_w=(ebB+fdA)/D,\quad
(p_U-p_V)(q_w-q_V)-(p_w-p_V)(q_U-q_V)=-gd/D .
\]
For the last identity, let \(u=a/A,v=c/B,j=e/A,k=f/B\). Then \(p_U=u+jp_w,\ p_V=v+kp_w,\ p_w=(g+eu+fv)/H;\ q_w=j/H,\ q_U=1/A+jq_w,\ q_V=kq_w\). The combination equals \(\{e[u(1-k)-v(1-j)]+vH-(1-k)(g+eu+fv)\}/(AH)=-gd/(ABH)\).

The four directed length-two blocks factor the pure time-first angular determinant. The U and V blocks give \([\bar z,\nu]\beta q_U\) and \([\bar z,\nu]\beta q_V\). The w block gives \([\bar z,\nu]\beta\{(p_U-p_V)(q_w-q_V)-(p_w-p_V)(q_U-q_V)\}\). The Y block is linear in its own source, with \(\alpha(1-p_w)[\bar z,\nu]\) at the requested coefficient. Terms in the harmonic phase and in the old source shifts involving \(\alpha\) cannot contribute because the Y block already supplies \(\alpha\). The sign from component ordering is \((-1)^{\binom42}=+1\); the negative sign comes from the old w block's computed response, not a convention-dependent omitted minus. The complex Gaussian produces \(D^{-2}\). Direct-edge inverse width measures carry \(abcdef\) and the integrated Y path leaves the measure \(dg\) times its ratio measure, which integrates to 1 at this coefficient.

Let \(F\) be the spanning-tree polynomial of the **reduced** 5-vertex graph after replacing the two Y edges by the single g edge. Then \(F/D\) is the conductance between \(x\) and \(0\). The old-time integrand contains \(\exp[-R^2 F/D]\) times \(N/D^6\), where
\[
N=abcdef\ C_U\, ef\,gd\,(ebB+fdA).
\]
The numerator degree is 15 and denominator degree is 18. In each maximum-coordinate chart the radial density is \(\rho^6d\rho\), so integrating \(\rho^3e^{-R^2 \rho F/D}\) supplies \(\Gamma(4) D^4/(R^8F^4)\). The projective formula follows.

## Finite convergence certificate

Both \(D\) and \(F\) have nonnegative coefficients: \(F\) is for spanning trees and \(D\) is for spanning trees after identifying the two terminals. Treat parallel edges after identification as distinct labelled edges. Choose a sector sorting all seven edge conductances from largest to smallest, write the largest as 1 and each next value as the preceding value times a number \(t\) in \((0,1)\). For a subset \(J\) of edges, let \(\mathrm{val}_J P\) denote the minimum monomial degree of \(P\) on the variables in \(J\). For the nested tails \(J\) of the sector ordering, the exponents \(\mathrm{val}_J D\) and \(\mathrm{val}_J F\) are each attained by a single monomial simultaneously, by inserting the preferred (earlier) edges greedily without cycles in the two corresponding graphic matroids. Equivalently each prefix achieves its maximal possible independent size. Thus each polynomial is bounded below by the product of the tail factors at its corresponding minimum exponents, and every numerator monomial is bounded above by the analogous product. The Jacobian contributes \(|J|-1\) to the tail variable's exponent. It follows that each sector integral is absolutely finite provided
\[
|J|+\mathrm{val}_J N-2\,\mathrm{val}_J D-4\,\mathrm{val}_J F >0
\]
for every proper nonempty subset. The following exact integer replay enumerates all 126 subsets and certifies a minimum of 1. It is a proof of convergence of the specific leading amplitude, not of all source orders for this new topology.

Save the following as a standalone Node file. Expected output:

```text
{"D":21,"F":24,"counts":{"1":3,"2":12,"3":9,"4":24,"5":22,"6":21,"7":22,"8":6,"9":6,"10":1}}
```



## Independent exact Gaussian, conductance and orientation replay

Append to the previous replay. This builds the full and reduced Laplacians directly, computes Cramer numerators and Bareiss determinants, and uses the uncontracted eight-edge angular matrix. All 100 cases are nonzero and agree in exact integer arithmetic. Expected second line: `{"controls":100,"angularNonzero":100}`.



## All-source compact formula and absolute convergence

The same graph in fact has an arbitrary-source formula. Let \(v\) be the fraction on the collapsed \(x\to Y\to w\) path multiplying \(x\) in the conditional harmonic mean at \(Y\). Define the effective source three-vector
\[
C=(\lambda_U,\lambda_V,\lambda_w+(1-v)\lambda_Y),
\]
and use \(\bar z\) and \(p\) as above. Define the following polynomials in \(a,\ldots,g\), using \(L\) here for the three-by-three grounded Laplacian and \(G=\operatorname{adj}L\):
\[
P_U=[\bar z,(GC)_U],\qquad P_V=[\bar z,(GC)_V],
\]
\[
W_1=-gd[\bar z,C_U]+gb[\bar z,C_V]+(ad-bc)[\bar z,C_w],
\]
\[
W_2=-g[C_U,C_V]+(c+d)[C_U,C_w]-(a+b)[C_V,C_w],
\]
\[
Y_1=(ebB+fdA)[\bar z,\lambda_Y],\qquad Y_2=-[(GC)_w,\lambda_Y].
\]
The symbols \(C_U,C_V,C_w\) in this section mean components of the effective source vector \(C\), not the earlier scalar Cramer minor. Then the all-source amplitude is exactly
\[
\sum_{i,j\in\{0,1\}}\int_0^1dv\int_{(0,1)^6_{\rm sec}}
e^{z\cdot(v\lambda_Y+p\cdot C)}\,
\frac{(3-i-j)!\,abcdef\,P_U P_V W_{i+1}Y_{j+1}}
 {R^{8-2i-2j}D^{2+i+j}F^{4-i-j}}.
\]

Derivation of the harmonic and source contractions: write \(m=L^{-1}C\) for the antiholomorphic shift. The outer contractions are \(P_U/D,P_V/D\); the last path contraction is \((Y_1+Y_2)/D\). The \(w\) path evaluated at means contributes
\[
[(p_U-p_V)\bar z+m_U-m_V,\ (p_w-p_V)\bar z+m_w-m_V].
\]
Take rows \(P=(1,-1,0),Q=(0,-1,1)\). By the two-by-two complementary-minor identity for \(L^{-1}\), the ordered minors of rows \(PL^{-1},QL^{-1}\), multiplied by \(D\), are \((-g,c+d,-a-b)\). Thus the quadratic source term is \(W_2/D\), and expanding the remaining mixed terms using \(p=L^{-1}(a,c,g)^t\) gives \(W_1/D\). The measure and positive \(D^{-2}\) Gaussian factors are unchanged. The homogeneous degrees of \(W_1,W_2,Y_1,Y_2\) are \(2,1,3,2\), giving the displayed radial Gamma integrals. This derivation includes all independent complex sources and has no momentum-space transformation.

Convergence and analyticity: replace source factors in every numerator by a fixed bound on a compact subset of source space and take the sum of absolute values of the polynomial coefficients. Use graphic tail valuations as before. The orientation and prefactor are unchanged. All four terms have strictly positive sector margins, with minimum 1. The harmonic coefficients and path ratios are bounded, so the exponential is uniformly bounded on compact sets of sources. Consequently the all-source Gaussian-first amplitude is entire for fixed \(R>0\). The proof does not assert absolute convergence before Gaussian averaging or evaluate all periods in classical constants.

The combined replay also checks every all-source term. It gives the margin histogram for each choice (i,j).



Independent arbitrary-source angular replay: the combined replay also performs this check. This tests the unrestricted source polynomial with (v=1/2) directly against the original eight-edge angular determinant after setting the two path conductances to (2g), varying all remaining conductances, λ vectors and terminal data. The expected output is `[ 100, 100 ]`.

Run `node subject/foundations/nonlaman/check_three_loop_crosspath.js` to replay all exact margins and angular controls.
