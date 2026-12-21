# An infinite fixed-local-shape fourth-jet family at every odd index D≥7

Use the same normalized scalar torus contrast (actual minus specified real Laplace average) and exact S4 Watson coefficient as in hepp_HT_torus_prescribed_pairings_index7_two_jet_obstruction.md and the standalone `verify_odd_index_horizontal_S4.py` signed-interval replay. The statement is for each fixed member, not a simultaneous limit D=D(ρ).

Let r be the unique admissible root of 5153r³−4085r²−568r+588=0 in (−366/1000,−365/1000). Define
\[
 B^2=\frac{30−171r}{3(r−1)(5r+3)(r−2)},\quad B>0,\quad A=rB,\quad S=2B−A>0.
\]
In this note S is the positive transverse source determinant, not a relative jet. The exact existing root/geometry checks imply 44<S²<49. For each odd integer D≥7 put
\[
 a_D=(2,1),\quad b_D=(1,(D+1)/2),\quad d_D=(1/D,−2/D),quad
 \tau_D=S/D,\quad L_D=\begin{pmatrix}1&0\\(A−\tau_D)/2&\tau_D\end{pmatrix},\quad Q_D=L_D^T L_D.
\]
Both sources are primitive integers, det(a_D,b_D)=D, and d_D has **exact** reduced denominator D. The covector obeys the original prescribed pairings (0,−1) exactly. In the orthonormal frame the three values are constant in D:
\[
 L_Da_D=(2,A),\quad L_Db_D=(1,B),\quad L_D^{-T}d_D=(A/S,−2/S).
\]
The last identity follows by solving the two real pairings and also follows by direct substitution. Thus **the complete normalized horizontal Fourier mode is literally the same function of ρ for every D**, using the same Gaussian/Fourier normalization: the exact paired kernel, transformed vectors, and horizontal Fourier frequency are identical, not just their first three Taylor coefficients. No outer lattice determinant factor is being introduced in the normalized amplitude.

The reciprocal frequency for integer (p,q) is `(p−q(A−τ_D)/(2τ_D),q/τ_D)`. For nonzero q its length is ≥D/S>1; for q=0 it is |p|. Hence ±(1,0) is the unique shortest pair. The next-length geometric lower bound is min(2,D/S), uniformly >1 (already for D=7), and the next length is exactly 2 for odd D≥15. In fact all horizontal coefficients are the same across D; for D≥15 the nonhorizontal spectrum starts above the second horizontal action. This geometric result does not by itself claim uniform Poisson contour constants in D.

With the established fixed-Gram exact branchwise massless matching and strictly larger-mode remainder, each member therefore satisfies
\[
 C_D(ρ)=\frac{S_4}{16π}ρ^{9/2}e^{-2π/ρ}(1+O_D(ρ)),qquad -264.371<S_4<-264.370 .
\]
The coefficient is strictly negative and independent of D; reversing the covector reverses the entire contrast and produces an exactly positive coefficient, but changes the prescribed pairing to (0,+1). The action remains 2π, so this is not a true action gap. At these same normalized sources, a covector with d·a≠0 already yields a nonzero S2 by the previous signed replay; it is not a fourth-jet member.

Conversely, if a primitive pair has exactly this longitudinal label pair (2,1), its primitive source with even longitudinal projection has odd transverse integer projection in any unimodular reciprocal companion frame. Thus D is odd. The unique-shortest necessary geometry S²<4D²/3 together with S²>44 rules out every D≤5, and parity excludes 6. Companion shear can normalize b's transverse integer coordinate to (D+1)/2 because its longitudinal label is 1. The formulas therefore give precisely the allowed indices at **this same local algebraic shape**, not a classification of other fourth-jet shapes at D>12. If d is required to be integral while the pairings remain (0,−1), primitiveness forces D=1 (the unique rational d has denominator D); no member of this infinite family is in that integral class.

## Symbolic replay

Run `python hepp_HT_torus_infinite_odd_index_S4_exceptional_family_replay.py` from this directory.
