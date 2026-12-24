# Exact scalar order eight over the rational shape field

This concerns the original positive **angular fiber** along the symmetric physical t deformation, after subtraction of its elementary odd angular part, and before integrating any other shape variables. It is unnormalized as in the positive angular integral. Over the finite algebraic shape field its order is four; over \(\mathbb C(t)\) and \(\mathbb Q(t)\) its minimal order is exactly eight. The statement accounts for the relation between conjugate marked points and does not double the previous rank naively.

## Conjugate marked point identity

Put \(d=t^2\) and choose
\[
 a=\sqrt{t^2+2t+5},\quad b=\sqrt{t^2-2t+5},\quad
 s=(a+b)/2,\quad g=(a-b)/2,\quad
 h=s^2,\quad h'=g^2,\quad \Delta=h-h'=ab .
\]
Then \(sg=t,\ h+h'=d+5,\ hh'=d\). In this note \(h'\) is the conjugate parameter, not a derivative. The elliptic curve \(v^2=u(u-d)(u-d-4)\) depends only on d. The third-kind differentials \(\omega_2(h),\omega_2(h')\) are the constant-residue forms from the previous Picard–Fuchs note. One has the exact identity
\[
 \omega_2(h)+\omega_2(h')
 =d_u\log\frac{v-(u-d)}{v+(u-d)}-\omega_0 .
\]
Indeed \(v^2-(u-d)^2=(u-d)(u-h)(u-h')\). The ratio has unit-order zeros at the positive-residue sheet points \(v=u-d\) over h and h', and poles at the negatives; at \(u=d\) the common zero cancels. Its logarithmic derivative has no other poles. Its expansion at infinity contributes exactly \(\omega_0\), by using \(u=w^{-2},v\sim w^{-3}\). This proves the identity by residues and the one-dimensional space of holomorphic differentials. Equivalently the two marked points are related by negation and translation by the two-torsion point \((d,0)\).

Use normalized open periods \(\Pi_j=i\int_d^{d+4}\omega_j\), \(j=0,1\), and \(Y_h=i\int_d^{d+4}\Omega_h\), with \(v=i\sqrt{-p(u)}\) on the open arc for real small positive t. The log ratio above runs from 1 to −1 with argument increasing from 0 to π, so its normalized open period is −π. Algebraic division of the two normalized forms then gives
\[
 Y_h+Y_{h'} = C_{\rm ell}-\pi,\quad
 C_{\rm ell}=\frac{-d^2-3d+4}{4}\Pi_0+\frac{d+3}{4}\Pi_1 .
\]
This is an identity of local analytic period branches, independent of any conjectured arithmetic. Differentiating the dlog term in the base gives a differential exact in u; the elliptic parts of the derivative of \(Y_h-C_{\rm ell}/2\) are therefore anti-invariant under \(h\leftrightarrow h'\).

## Descended residue extension and the exact expression for the positive fiber

Define \(W=[Y_h-(C_{\rm ell}-\pi)/2]/\Delta\). Let \(E=\langle\Pi_0,\Pi_1\rangle\) denote the rank-two elliptic differential module over \(\mathbb C(t)\), and \(N=\langle W,\Pi_0,\Pi_1\rangle\). The anti-invariance just proved gives
\[
 W'+(\Delta'/\Delta)W\in E
\]
with coefficients in \(\mathbb Q(t)\), since dividing the anti-invariant rational coefficients by Δ makes them rational. Hence \(N\) descends, with irreducible elliptic submodule E and rank-one quotient of character \(\chi_\Delta\), represented by \(1/\Delta\). The extension is nonsplit: a splitting after any algebraic base extension would give a horizontal residue-one lift for the normalized even problem after undoing the algebraic factor and elliptic shift, contradicted by the explicit pole-balance obstruction in K5_MIXED_CYCLE_PRIMITIVE_SUM_PF_MINIMALITY.md. In particular N has rank three. The constant shift by π/2 does not change that obstruction because derivatives are unchanged.

The unnormalized even angular fiber is \(4sY_h/(h-1)\); the odd contribution is \(2\pi(s-1)/(s+1)\), so their positive difference is
\[
 \begin{aligned}
 F={}&a\left[\frac{(t+1)b^2}{2}W+\frac{1-t}{4}(C_{\rm ell}+\pi)\right]\\
    &+b\left[\frac{(1-t)a^2}{2}W+\frac{t+1}{4}(C_{\rm ell}+\pi)\right]
       +\frac{\pi}{2}(d-1-\Delta).
 \end{aligned}
\]
For checks, \((h-1)(h'-1)=-4\), \(4s/(h-1)=[(1-t)a+(t+1)b]/2\), and \(-2\pi-4\pi/(h-1)=\pi(d-1-\Delta)/2\).

## Cyclic rank count: four elliptic plus four rank-one directions

Multiplication by a,b twists N to \(N_a=aN\), \(N_b=bN\). The two irreducible elliptic submodules \(E_a=aE\), \(E_b=bE\) are nonisomorphic over \(\mathbb C(t)\): at a zero of \(a^2\) the ordinary elliptic module E is unramified (\(d=-3\pm4i\)), while the former twist has monodromy −I and the latter +I. The same distinction holds exchanging a,b. Each nonsplit extension \(N_a\), \(N_b\) has its elliptic block as its only nonzero proper submodule: a submodule surjecting onto the rank-one quotient either contains the entire irreducible kernel or gives a splitting. This also implies \(N_a\cap N_b=0\) as modules of germs. The algebraic module \(C=\langle1,a,b,\Delta\rangle_{\mathbb C(t)}\) is semisimple with four distinct rank-one characters, distinct by their branch divisors; its intersection with \(N_a\oplus N_b\) vanishes since projection from a semisimple rank-one sum to either nonsplit module has zero image. Consequently \(F\) belongs to the direct ambient rank-ten module \(N_a\oplus N_b\oplus C\).

Now quotient by \(V=E_a\oplus E_b\). Let \(e_a=a^2[bW]\) and \(e_b=b^2[aW]\) be quotient vectors; their respective connections are \(a'/a\) and \(b'/b\), meaning that they have precisely the same connection coefficients as a and b in the algebraic block. In the quotient the vector F reads
\[
 [F]=\frac{1-t}{2}\left(e_a+\frac\pi2a\right)
     +\frac{t+1}{2}\left(e_b+\frac\pi2b\right)
     +\frac{\pi}{2}(d-1)\cdot1-\frac{\pi}{2}\Delta .
\]
Thus the two duplicated characters are hit only in their fixed-ratio diagonal directions; the quotient derivative span has exactly rank four because the four surviving characters are pairwise distinct and every displayed coefficient is nonzero as a rational function. The derivative span of F also contains all of V: its projections onto \(N_a,N_b\) are surjective because their vectors have nonzero residue quotient. If its intersection with V omitted, say, \(E_a\), it would be contained in \(E_b\) by semisimplicity and nonisomorphism of the two irreducibles. Projection onto \(N_a\) would then factor through the rank-one semisimple quotient span, which cannot surject onto a module containing the rank-two irreducible \(E_a\). The same applies with a,b exchanged. Hence the full derivative span has rank \(4+4=8\).

For an explicit rational upper bound over \(\mathbb Q(t)\), divide the functions by π to normalize constants. The following eight functions span a \(\mathbb Q(t)\)-stable space containing \(F/\pi\):
\[
 a\Pi_0/\pi,\ a\Pi_1/\pi,\ b\Pi_0/\pi,\ b\Pi_1/\pi,\quad
 a^2 b W/\pi +a/2,\quad b^2 a W/\pi+b/2,\quad 1,\quad\Delta .
\]
Stability follows from the rational descended W equation and the matching rank-one connection coefficients of the paired terms. This supplies the order-eight upper over \(\mathbb Q(t)\); the order-eight lower over \(\mathbb C(t)\) implies equality over both. This establishes the order, not a printed monic order-eight operator or its complete apparent-singularity table. It concerns only the angular family on the symmetric shape path, not its integration over other shapes.


## Explicit rational 8 by 8 first-order realization

The descended coefficients in \(W'+(\Delta'/\Delta)W=w_0\Pi_0+w_1\Pi_1\) are
\[
 w_0=-\frac{t(3d^2+12d+17)}{8\Delta^2},\qquad
 w_1=\frac{t(3d^2+8d+5)}{8d\Delta^2},\qquad \Delta^2=d^2+6d+25.
\]
To verify them, use \(Y_h'\) with respect to h from the earlier cyclic row, \(A_h=(-3h+9)/8+1/(h-1)\), \(B_h=3/8-1/(8h)\). The t derivatives of h and its conjugate are \(t[1\pm(d+3)/\Delta]\). Since \(Z=(Y_h-Y_{h'})/2\), take the conjugate difference of the chains and divide by Δ. The exact symmetric sums and differences are \(A_h-A_{h'}=-\Delta/8,\ A_h+A_{h'}=(-5d-3)/8,\ B_h-B_{h'}=\Delta/(8d),\ B_h+B_{h'}=5(d-1)/(8d)\), which yield the two rational fractions.

Write \(U_{a,j}=a\Pi_j/\pi\), \(U_{b,j}=b\Pi_j/\pi\), \(X_a=a^2 b W/\pi+a/2\), \(X_b=b^2 a W/\pi+b/2\). For \(q=a,b\), the two elliptic pairs satisfy
\[
 U_{q,0}'=\frac{q'}q U_{q,0}-\frac{t}{d(d+4)}U_{q,1},\qquad
 U_{q,1}'=tU_{q,0}+\frac{q'}qU_{q,1}.
\]
The other rows are
\[
 \begin{aligned}
 X_a'&=(a'/a)X_a+a^2(w_0U_{b,0}+w_1U_{b,1}),\\
 X_b'&=(b'/b)X_b+b^2(w_0U_{a,0}+w_1U_{a,1}),\qquad
 1'=0,\quad \Delta'=(\Delta'/\Delta)\Delta .
 \end{aligned}
\]
Here \(a'/a=(t+1)/a^2,\ b'/b=(t-1)/b^2,\ \Delta'/\Delta=2t(d+3)/\Delta^2\), all rational. The output \(F/\pi\) in this basis is
\[
 \frac{1-t}{4}(C_0U_{a,0}+C_1U_{a,1})
 +\frac{t+1}{4}(C_0U_{b,0}+C_1U_{b,1})
 +\frac{1-t}{2}X_a+\frac{t+1}{2}X_b+\frac{d-1-\Delta}{2},
\]
with \(C_0,C_1\) from \(C_{\rm ell}\). These provide an explicit rational matrix and scalar output without expanding the monic scalar operator. A small independent midpoint check of the conjugate-period identity at h=5.01,6,10 agrees to below \(5\cdot10^{-14}\) in each case; the dlog proof establishes the identity exactly.

## Distinguish the algebraically normalized observable

Over a rational field the algebraic normalization can change the order. The normalized odd-subtracted observable used in the earlier finite-cover order-four result is
\[
 \frac{h-1}{4\sqrt h}F
 =\Delta W+\frac{C_{\rm ell}}2+\frac\pi2
       -\frac\pi4[(1+1/t)a+(1-1/t)b].
\]
Its ambient direct module is \(\Delta N\oplus E\oplus\langle1,a,b\rangle\), with two inequivalent elliptic blocks \(\Delta E,E\). The same projection argument forces both blocks into the cyclic span, while the quotient carries just three independent character directions: the trivial pair \([\Delta W]\) and 1 occurs in the fixed combination \([\Delta W]+\pi/2\), and the other two are \(\chi_a,\chi_b\). Its minimal order is therefore **seven** over \(\mathbb C(t)\) and \(\mathbb Q(t)\), not eight. An explicit rational stable spanning set after dividing the output by π is \(\Delta\Pi_0/\pi,\Delta\Pi_1/\pi,\Pi_0/\pi,\Pi_1/\pi,\Delta W/\pi+1/2,a,b\). Both normalized and unnormalized orders reduce to four over the same finite algebraic coefficient convention.
