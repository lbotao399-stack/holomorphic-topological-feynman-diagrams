# Three-weight logarithmic transitions at both axial hexagonal tips

This extends the two-axes logarithmic transition of hepp_HT_torus_arbitrary_shear_second_transition_and_vertical_erratum.md to the regime where the third reciprocal pair also has leading weight. It concerns the specified real actual-minus-lateral-average correction C, not a one-sided Borel jump.

For either sign σ=±1, take Q*=[[1,σ/2],[σ/2,1]], λ*=2/√3, horizontal k=(1,0), vertical j=(0,1), and l=j+σk. The normalized dual norm is the positive form \(u^2+v^2-\sigma uv\); its only unit vectors are these three pairs, and all others have squared norm at least 3 (the form is 0 or 1 mod 3; the complete unit shell follows by Gauss/elementary enumeration). Thus there is a strict higher-action gap at the tip.

Let Lρ=log(1/ρ). For bounded real (s,w) specify an exact SPD family Qρ(s,w) by
\[
\lambda_k=\lambda_*,\quad
\lambda_j=\lambda_*+\frac{\rho}{2\pi}(L_\rho+s),\quad
\lambda_l=\lambda_*+\frac{\rho}{2\pi}w,\qquad
(Q_\rho^{-1})_{12}=\frac{\sigma}{2}(\lambda_l^2-\lambda_k^2-\lambda_j^2),
\]
and diagonal entries \(\lambda_k^2,\lambda_j^2\). At the tip this is the exact inverse Q*, and it remains uniformly SPD on these sets for sufficiently small ρ. These formulas achieve physical action differences exactly rather than replacing them by linearized Gram shifts.

Let \(V_\sigma\) be the exact single-pair vertical leading physical coefficient at the tip (power ρ^(3/2) before the finer weights), and set \(A_\sigma=4\sqrt{\lambda_*}V_\sigma/\pi\). This number is strictly positive: within |c|<1/2 the same vertical residue has positive coefficient as proved in the two-axis layer, it is analytic across either tip, and its only possible zero is c=−5/8, outside these endpoints. No extrapolation of a *total shell* formula is used here.

Then, uniformly in C¹ on every compact (s,w) rectangle,
\[
\frac{4\sqrt{\lambda_*}}{\pi\rho^{5/2}}e^{2\pi\lambda_*/\rho}C(\rho;Q_\rho(s,w))
=A_\sigma e^{-s}+H_\sigma+L_\sigma e^{-w}
+O_{C^1}(\rho\log(1/\rho)),
\]
where
\[
(H_+,L_+)=(-44/9,8/9),\qquad
(H_-,L_-)=(-92/27,64/27).
\]
The corrected horizontal formula gives H at \(b=1,c=\sigma/2\). At the plus tip use the distinct labels (2,1) of l and companion k at cosine +1/2 in the exact distinct-label second polynomial, giving 8/9. At the minus tip use the dedicated zero-a coefficient rather than substituting its labels into the generic phase polynomial: companion −k at cosine +1/2 gives active-b transverse component \(A=-1/\sqrt3\) and zero-a transverse \(B=-2/\sqrt3\); the exact coefficient \((2/27)(19-9A^2-6AB+15B^2)\) gives 64/27.

## Why the approximation is uniform

All three local residues have uniform analytic Watson expansions on a fixed smaller compact positive-definite neighborhood, using a common transverse cutoff, just as in hepp_HT_torus_uniform_two_pair_rho_layer_exact_moving_zero.md. The three retained directions are fixed integer labels. The tip does not change their pole multiplicities or labels; it only equalizes their actions. At the positive tip the source norms stay unequal. At the negative tip their difference normalized by Q11 is 1+2c and vanishes at the limiting Gram. For the negative tip one must therefore verify the real subtraction convention separately: the exact massless matching identity is applied at each Q, including its equal-norm limit, and no derivative of an unpaired positive-direction Borel singularity is used. If uniform analyticity of that exact matching at the negative tip is not independently pinned, read the negative-tip statement as conditional on that analytic input; all coefficient calculations and the positive-tip theorem are unconditional.

The retained multipliers are their tip values plus O(ρLρ), since the Gram moves at that rate and the respective coefficients are analytic. Differentiation in s or w of their coefficient error produces O(ρ), and differentiation of the retained action factors preserves O(ρLρ) control on compact sets. Specifically the vertical multiplier is \(\rho^{3/2}\exp[-(L_\rho+s)]\) relative to the horizontal action, exactly converting to \(\rho^{5/2}e^{-s}\); horizontal and oblique have degree ρ^(5/2) already. The mass-one next jets contribute only O(ρ) at the normalized power. For all other reciprocal vectors and heavier circle thresholds the strict-action contour estimate holds on the chosen compact neighborhood, by uniform positive-definiteness and the fixed gap at the tip; parameter derivatives cost only fixed polynomials in \(\rho^{-1}\) and the mode labels, still absorbed by the gap. This yields the stated C¹ error, not an assertion of a uniform lower bound across the resulting zero or near degenerate Gram.

## Exact moving zero

Put \(w_c=\log(L_\sigma/(-H_\sigma))\), i.e. \(w_c=\log(2/11)\) for plus and \(\log(16/23)\) for minus. For every compact \(w\)-interval contained in \(w>w_c\), there is a unique simple actual real zero locally near the curve
\[
s_\sigma(w,\rho)=
\log\left[\frac{A_\sigma}{-H_\sigma-L_\sigma e^{-w}}\right]+O_{C^1_w}(\rho\log(1/\rho)).
\]
Indeed the limiting derivative with respect to s is the strictly negative \(-A_\sigma e^{-s}\), uniformly nonzero on that limiting curve over compact w intervals, and uniform C¹ plus the intermediate-value theorem/implicit-function theorem gives both existence and the derivative estimate. The limiting curve decreases in w, with derivative \(-L_\sigma e^{-w}/(-H_\sigma-L_\sigma e^{-w})\). Below \(w_c\) the limiting profile is positive on compact s intervals, so no corresponding finite-layer root there. At \(w_c\) this proof does not describe a departing root with s unbounded. For every fixed w>0 the horizontal pair is strictly shortest at the moving zero, and for every fixed \(w_c<w<0\) the oblique pair is strictly shortest. Thus the moving log-layer cancellation is compatible with, but does not satisfy uniform lower bounds suggested by, the pointwise fixed-Gram theorem.

## Exact coefficient replay

```python
import sympy as s
c=s.symbols('c'); b=s.Integer(1)
H=2*((24*c-61)*b*b+(76*c*c-52*c)*b+52*c**3)/(27*b*(b-c*c))
assert H.subs(c,s.Rational(1,2))==-s.Rational(44,9)
assert H.subs(c,-s.Rational(1,2))==-s.Rational(92,27)
n,j,A,B=2,1,0,-1/s.sqrt(3)
P=15*A**3*j-(6*j+15*n)*A*A*B+(-9*j+6*n)*A*B*B+9*n*B**3+A*(19*j**3-10*j*j*n-61*j*n*n+52*n**3)+B*(33*j*j*n-42*j*n*n+9*n**3)
assert s.simplify(2*P/(27*(j-n)**2*(A*j-B*n)))==s.Rational(8,9)
A,B=-1/s.sqrt(3),-2/s.sqrt(3)
assert s.simplify(s.Rational(2,27)*(19-9*A*A-6*A*B+15*B*B))==s.Rational(64,27)
assert s.Rational(8,9)/s.Rational(44,9)==s.Rational(2,11)
assert s.Rational(64,27)/s.Rational(92,27)==s.Rational(16,23)
for sign in [-1,1]:
 assert {(u*u+v*v-sign*u*v)%3 for u in range(3) for v in range(3)}=={0,1}
```