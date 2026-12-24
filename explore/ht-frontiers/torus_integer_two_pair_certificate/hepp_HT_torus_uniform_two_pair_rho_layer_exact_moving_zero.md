# Uniform two-pair transition and an exact moving real equality

This concerns the fixed-source real correction C = actual minus the specified real average of lateral Laplace values, not a complex one-sided jump. The fixed-Gram first-action theorem is pointwise in Q. Its approximation by a *single* shortest shell is not uniform when a second shell's length separation is O(ρ).

## Explicit equal-power layer

Set \(\lambda_0=\sqrt2\), \(k=(1,0),l=(1,1)\), \(K=[k,l]\), \(\eta=\rho/(2\pi\lambda_0)\), and \(r=1+\eta z\). Define the family
\[
K^{\mathsf T}Q_\rho(z)^{-1}K=\lambda_0^2\,\mathrm{diag}(1,r^2).
\]
It limits to \(Q_0=\begin{pmatrix}1&1/2\\1/2&1/2\end{pmatrix}\), has orthogonal retained directions, and their actions differ by exactly \(\rho z\). Its closest other actual reciprocal pair has length \(\lambda_0\sqrt{1+r^2}\), so it stays strictly separated for bounded z. The full result to one subleading order is
\[
\frac{4\sqrt{\lambda_0}}{\pi \rho^{5/2}}e^{2\pi\lambda_0/\rho} C(\rho;Q_\rho(z))
=f_0(z)+\eta f_1(z)+O_{C^1_z}(\eta^2),
\]
uniformly on every fixed compact real z interval, with
\[
f_0(z)=-148/27+(124/9)e^{-z},\quad
f_1(z)=-52z/9-1867/54+e^{-z}[-14z/3+83/54].
\]

Derivation: the normalized Q parameters b=Q22/Q11 and c=Q12/Q11 both equal \(1/(1+r^2)\). The corrected horizontal polynomial gives \(S_{2,k}(r)=-2(113r^2-39)/(27r^2)\). In the l frame after normalizing its own length to one, the projections are \(a=(2,r),b=(1,0)\) and the determinant is −r. The distinct-label polynomial gives \(S_{2,l}(r)=10r^2/9+38/3\). Its absolute prefactor has the extra factor \(r^{-1/2}\) after factoring out the common fixed \(\lambda_0\). At r=1 the derivatives of \(S_{2,k}(r)\) and \(r^{-1/2}S_{2,l}(r)\) are −52/9 and −14/3 respectively. The exact horizontal next coefficient is \(S_{3,k}(1)=-1867/54\). The independently derived full open-seam sum at m=1,t=0 is −892/27, hence \(S_{3,l}(1)=83/54\). Retain \(e^{-z}\) without Taylor expanding; expanding only the smooth coefficients gives the formulas above.

### Uniform control

The exact massless subtraction identity and exact retained analytic residue density are those in hepp_HT_torus_possible_larger_action_exact_audit.md (“Exact action-gap criterion”). For this family one can choose a fixed compact neighborhood of Q0 where the determinant and both eigenvalues are bounded away from zero, the first two lengths stay in a fixed compact interval, and all other reciprocal lengths stay uniformly larger with a strict gap. The exact subtraction prescription is unchanged throughout it (the two source norms remain unequal). The same mass-one transverse cutoff and denominators separated on the compact phase simplex work throughout a smaller neighborhood: the local density and its first Q derivatives are bounded on a common smaller complex p/h disc by analyticity and compactness. Expand through the two required Watson coefficients with a uniform analytic remainder. Integrating a monomial \(p^i h^j p^{-1/2}\) costs \(O(h^{i+j+1/2})\) with \(h=\rho/(2\pi\lambda_j)\) uniformly comparable to ρ; fixed cutoff ends have a strict exponential gap. A derivative with respect to z multiplies \(\partial Q/\partial z=O(\rho)\); differentiation of the factored action of the l term has the explicit factor −1, so the normalized local remainder is also O(η²) in z derivative.

For the discarded reciprocal sectors, use the exact contour bound with either pole threshold or contour depth uniformly larger than retained action, independent of z. On the compact SPD neighborhood lengths are equivalent to Euclidean lattice norm. Parameter differentiation of the Fourier exponent or rational kernels only inserts a fixed polynomial in reciprocal length/circle mode and in 1/ρ. The strict exponential contour gap still absorbs this polynomial; the lattice sum converges uniformly because lengths grow at least linearly with Euclidean lattice norm, and the omitted circle mode thresholds grow at least linearly with |m|. This is the fixed-neighborhood version of the strict-gap argument, not a global uniform claim near Gram degeneration or a third shortest pair.

### Real zero and nonuniformity of the pointwise theorem

The limiting profile has a simple positive root \(z_*=\log(93/37)\), derivative \(f_0'(z_*)=-148/27\). Uniform C¹ control and the intermediate value theorem give a unique exact real zero in a fixed small interval around z*, for every sufficiently small positive ρ. Expanding the simple root gives
\[
z_\rho=\log(93/37)+\frac{27}{148}\eta f_1(\log(93/37))+O(\eta^2).
\]
The first shift is strictly negative: for z>0, \(f_1(z)\le-1867/54+83/54<0\). Since zρ>0 the horizontal pair is strictly shortest at that moving shape. Its fixed-Q leading coefficient tends to −148/27, not zero. Thus even the **leading action inferred from the pointwise asymptotic does not give a uniform lower bound** near this shell tie: the actual real correction can be exactly zero along a moving Gram path. At any one fixed Q near the path the new complete theorem still gives action 2πλ; no fixed-shape action gap and no assertion about the imaginary lateral difference follow.

## General two-weight rule (local stable regime)

For two retained pairs with leading powers \(\alpha_i\) and analytic nonzero individual leading prefactors \(A_i(Q)\) at the tie, the uniform formula is the sum of their separate weights \(e^{-2\pi\lambda_i/\rho}\rho^{\alpha_i}(A_i+O(\rho))\) plus a strict gap, under the same common compact-cutoff hypotheses as above. If \(\alpha_1=\alpha_2\), the finite scaled length difference z gives profile \(A_1+A_2e^{-z}\). For opposite signs its simple zero is \(\log(-A_2/A_1)\) and persists along an independently variable length difference. If \(\alpha_1<\alpha_2\) and both coefficients stay nonzero at the tie, the special balance is instead \((2\pi/\rho)(\lambda_1-\lambda_2)=(\alpha_2-\alpha_1)\log(1/\rho)+w\), with profile \(A_1e^{-w}+A_2\) after factoring the second weight. At an individual leading-prefactor zero, retain the corresponding further Watson coefficients; the generic two-weight rule is not an assertion that the optimal layer is unchanged. No formula here promotes a result across coincident third actions or an unverified change of subtraction prescription.

## Exact coefficient replay

```python
import sympy as s
r,b,c,z=s.symbols('r b c z',positive=True)
H=2*((24*c-61)*b*b+(76*c*c-52*c)*b+52*c**3)/(27*b*(b-c*c))
J=-(216*b**3*c+1307*b**3+360*b*b*c**3-2119*b*b*c*c+780*b*b*c+1172*b*c**4-1560*b*c**3+780*c**5)/(108*b*(b-c*c)**2)
Hr=s.factor(H.subs({b:1/(1+r*r),c:1/(1+r*r)})); L=2*(15*r*r+171)/27
H3=s.factor(J.subs({b:s.Rational(1,2),c:s.Rational(1,2)})); L3=-s.Rational(892,27)-H3
assert Hr.subs(r,1)==-s.Rational(148,27) and L.subs(r,1)==s.Rational(124,9)
assert s.diff(Hr,r).subs(r,1)==-s.Rational(52,9)
assert s.diff(L/s.sqrt(r),r).subs(r,1)==-s.Rational(14,3)
assert H3==-s.Rational(1867,54) and L3==s.Rational(83,54)
assert L.subs(r,1)/(-Hr.subs(r,1))==s.Rational(93,37)
assert s.sqrt(2)>1
```