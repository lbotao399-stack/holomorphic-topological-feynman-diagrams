# Cold rational cyclic and branch stress for shape orders eight and seven

This independently stress-tests the two rational-order results for the local angular family. The source is K5_MIXED_CYCLE_POSITIVE_FIBER_RATIONAL_T_ORDER.md. No further spatial integration is made.

## Exact rational rank at one ordinary physical point

The portable script k5_mixed_cycle_rational_t_cyclic_stress.cjs constructs both rational first-order matrices and their exact output rows from scratch, in the basis orders of the source note. It uses Taylor jets in \(q=t-1\) with reduced BigInt rational coefficients. For row output r and connection \(X'=M X\), the next cyclic row is \(r'+rM\). Its value at t=1 is computed by formal series, not by finite differences. No divisions used by the two matrices are singular there: d=1, \(a^2=8,\ b^2=4,\ \Delta^2=32\), and \(d(d+4)=5\). The physical shape is also nonsingular at t=1, with \(s=1+\sqrt2>\sqrt5=B\).

In the unnormalized-by-algebraic-factor case use \(F/\pi\) and ordered basis \((U_{a,0},U_{a,1},U_{b,0},U_{b,1},X_a,X_b,1,\Delta)\). For the normalized case use \(F_N/\pi\) and ordered basis \((\Delta\Pi_0/\pi,\Delta\Pi_1/\pi,\Pi_0/\pi,\Pi_1/\pi,\Delta W/\pi+1/2,a,b)\). The exact determinants of the consecutive output rows and their covariant derivatives are respectively
\[
 -\frac{45861188536096677}{34359738368000000000},
 \qquad
 \frac{8126052335451}{17179869184000000}.
\]
Both are checked against exact expected rational results in the script. Their nonvanishing shows these output rows generate the entire respective rational realization. In conjunction with independence of the realized basis functions, this supplies an independent cyclic lower check, not just a dimension upper bound.

## Independent exact conjugate and branch checks

Write \(w=u-d\) and \(p=v^2\). Direct differentiation, independent of a residue comparison, gives
\[
 d_u\log\frac{v-w}{v+w}
  =\frac{wp_u-2p}{v(p-w^2)}\,du
  =\frac{u^2-2du+d^2+4d}{(u-h)(u-h')}\frac{du}{v}.
\]
Using \(h+h'=d+5,\ hh'=d,\ \lambda=h-d,\ \lambda'=h'-d\), the last rational fraction is exactly \(1+\lambda/(u-h)+\lambda'/(u-h')\). For real t small positive and upper physical arc \(v=i|v|\), the ratio is \((i|v|-w)/(i|v|+w)\) and its continuous argument progresses from 0 to π: \(w/|v|\) starts at zero and ends at positive infinity, and the ratio has argument \(2\arctan(w/|v|)\). Thus the normalized open log period is exactly −π with the \(i\int\) convention. This verifies the constant term responsible for the rank-one pairings. Global branch transport can add ordinary elliptic periods and log windings, but does not invalidate this initial analytic-germ identity or the associated differential classes.

For the independence cold check, the branch loci of a and b are respectively \(-1\pm2i\) and \(1\pm2i\), all simple and distinct. Their d-values are \(-3\mp4i\) or \(-3\pm4i\), away from the genuine elliptic degenerations \(d=0,-4,\infty\). Thus their sign twists of the irreducible elliptic period module have opposite local scalar monodromy (−I versus I) on each such loop. The twists by a and b are nonisomorphic, as are the twists by Δ and 1. The four rank-one characters represented by \(1,a,b,\Delta\) are distinct by the same simple loops. Twisting preserves irreducibility, and the residue extension remains nonsplit by the already independently checked horizontal-lift pole argument, even after finite covers.

These facts ensure the indicated realized basis vectors are independent over \(\mathbb C(t)\): the distinct twisted elliptic socles cannot intersect, a nonsplit rank-three extension has no rank-one submodule to intersect a purely algebraic character space, and the displayed paired primitive vectors project nontrivially to separate residue quotients (or to the single quotient in the normalized case). The exact cyclic determinants then prove minimal orders eight and seven without relying on a repeated abstract cyclic-dimension argument. The equations and basis stability are rational, so the orders are the same over \(\mathbb Q(t)\). None of this treats integration over transverse or center shape variables.
