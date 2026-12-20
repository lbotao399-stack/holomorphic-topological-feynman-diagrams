# Paired sourced star–triangle: closed current forms and a two-variable fibre reduction

Baseline: a2a2f09724735498075b8050a9ec0b02d33f87c7.
Conventions and the positive paired chart come from
[the HT two-dimensional circuit report](../../../../explore/circuit-general/ht-d2/REPORT.md#18-paired-move-llc-theorem-b-01173-configuration).
This closes the explicit paired-\(\psi\) subquestion of A10 and
reduces the \((r_3,r_4)\) simplex integrals of that chart at
\(T=1\), holding the other two fractions and the reduced times
fixed. It does not integrate those remaining variables or turn
the whole paired move into a Dirichlet formula.

## Paths, cycles and sources

The two removed centers \(v_i\), \(i=1,2\), meet the same three
terminals \(u,A,B\); the original edge \(AB\) is retained and
combined with the two triangle copies. For each reduced edge \(ab\)
write its resistance \(T_{ab}\), the branch fraction \(f_{i,ab}\),
the constituent resistance \(R^i_{ab}=T_{ab}/f_{i,ab}\), the
triangle sum \(P_i=\sum_{ab}R^i_{ab}\), and \(p^i_{ab}=R^i_{ab}/P_i\).
The fractions on \(uA,uB,AB\) are \(r_1,r_2,r_3\) in copy 1,
and \(1-r_1,1-r_2,r_4\) in copy 2. The original direct edge \(AB\)
has \(f_0=1-r_3-r_4\).
The recovered original star resistance is
\(t_{v_i a}=R^i_{ab}p^i_{ac}\), where \(b,c\) are the other two
terminals. Use signed edge orientation; reversing a path changes
the sign of its one-form.

Let \(X_a\) be the potentials on retained vertices,
\(\bar X_i=\sum_a p^i_{bc}X_a\) the Kron mean at \(v_i\),
and write \(X_{v_i}=\bar X_i+Y_i\). If \(L_i(a,b)\) is the signed
\(\psi\)-contribution of the path \(a\to v_i\to b\), its closed
difference from the reduced edge contribution is
\[
 \boxed{\begin{aligned}
 \Delta_i(a,b)&=L_i(a,b)-(X_a-X_b)d\log T_{ab}\\
 &=-(X_a-X_b)d\log f_{i,ab}\\
 &\quad+(X_a-\bar X_i-Y_i)d\log p^i_{ac}
       +(\bar X_i-X_b+Y_i)d\log p^i_{bc}.
 \end{aligned}}
 \tag{1}
\]
Indeed the two terms of the path one-form are
\((X_a-X_{v_i})d\log t_{v_i a}+(X_{v_i}-X_b)d\log t_{v_i b}\).
Inserting \(t_{v_i a}=R^i_{ab}p^i_{ac}\) and
\(t_{v_i b}=R^i_{ab}p^i_{bc}\) proves (1) without differentiating
the potential coefficients. For the original \(AB\) use
\(\Delta_0(A,B)=-(X_A-X_B)d\log f_0\).

Choose a reduced spanning tree containing \(uA,uB\); they
extend to a tree because they form a path. Its lifted original
tree replaces these two edges by the three spokes of \(v_1\)
and attaches \(v_2\) by its \(u\)-spoke. Lift reduced cycles via
star 1 on \(uA,uB\), via the original direct edge on \(AB\),
and identically on outside edges. For a reduced cycle vector \(c\),
the lifted one-form is
\[
 \psi_{\mathrm{lift}(c)}=\psi_c^{\rm red}
 +c_{uA}\Delta_1(u,A)+c_{uB}\Delta_1(u,B)+c_{AB}\Delta_0(A,B).
\]
The two additional fundamental cycles are the differences of the
paths through \(v_2\) and through \(v_1\), on \(uA\) and \(uB\)
respectively. Their one-forms are \(\Delta_2-\Delta_1\) on the
respective paths. These formulas give all components in a genuine
integral cycle basis; for a different orientation apply the
corresponding circuit-basis change.

For a holomorphic source, \(Y_i=\lambda_{v_i}/G_i\), with
\(G_i=\sum_a1/t_{v_i a}\); the reduced inputs receive
\(p^i_{bc}\lambda_{v_i}\) at \(a\).
For the real Wick block, \(Y_1,Y_2\) are independent centered
Gaussians of variance \(1/(2G_i)\), independent of the retained
potentials of covariance \(\Lambda_{\rm red}^{-1}/2\).
In a grounded coordinate basis write the real cycle forms as
\(\psi_r=\sum_a X_a A_{ra}+\sum_iY_i B_{ri}\), with \(A,B\)
the explicit one-form coefficients of (1). The matrix for
the Gaussian expectation is entirely explicit:
\[
 \mathbb E(\psi_r\wedge\psi_s)
 =\frac12\sum_{ab}(\Lambda_{\rm red}^{-1})_{ab}
       A_{ra}\wedge A_{sb}
  +\sum_i\frac{B_{ri}\wedge B_{si}}{2G_i}.
\]
Its Pfaffian gives all terms, including both center-variance terms
and their joint contribution. This replacement is not the
source-free \(\xi^0\) approximation.

## Two simplex fractions at fixed retained data

In this paragraph \(A_0=T_{uA}, B_0=T_{uB}, C_0=T_{AB}\), and
\(r_1,r_2\) and all reduced times are fixed strictly positive interior
data. Put \(a=r_3,b=r_4\), and define
\[
 \begin{aligned}
 Q_1&=C_0r_1r_2+(A_0r_2+B_0r_1)a=b_1+d_1a,\\
 Q_2&=C_0(1-r_1)(1-r_2)
       +(A_0(1-r_2)+B_0(1-r_1))b=b_2+d_2b .
 \end{aligned}
\]
The determinant ratio in the [paired chart](../../../../explore/circuit-general/ht-d2/REPORT.md#18-paired-move-llc-theorem-b-01173-configuration)
simplifies to
\[
 U_\Gamma/U_{\rm red}
 =\frac{A_0B_0C_0^2}{(1-a-b)Q_1Q_2}.
\]
Here \(Q_1=r_1r_2r_3P_1\) and
\(Q_2=(1-r_1)(1-r_2)r_4P_2\).
After the rational Jacobian, current forms, any holomorphic words,
and real covariance are inserted, each top pulled-back density,
as a function of the two displayed fractions, is
\[
 \frac{F(a,b)}{\sqrt{(1-a-b)(b_1+d_1a)(b_2+d_2b)}}\,da\,db .
 \tag{2}
\]
We omit fixed normalization factors. Here \(F\) is rational, with
possible denominator factors only \(a,b,1-a-b,Q_1,Q_2\) from these
variables. This follows directly from the recovered edge times
and (1), and from the reduced and independent-center Gaussian
covariance; the retained Laplacian depends only on fixed reduced
times. The integer holomorphic determinant power is absorbed into
\(F\), leaving one square root from \(T=1\).
Use (2) for the actual integrable combined density, not for
omitting cancellations between individual Wick or exterior terms.

For fixed \(b\) put \(L=1-b\) and
\[
 v^2=\frac{L-a}{b_1+d_1a},\qquad
 a=\frac{L-b_1v^2}{1+d_1v^2},\qquad
 \frac{da}{\sqrt{(L-a)(b_1+d_1a)}}=-\frac{2dv}{1+d_1v^2}.
 \tag{3}
\]
The \(a\)-integral is therefore rational and even in \(v\), on
\(0\le v\le\sqrt{L/b_1}\). Possible poles at the endpoints must
cancel for the integrable combined coefficient: in this rational
coordinate a genuine pole has integer order and does not have an
absolutely convergent endpoint integral. Such cancellation for
almost every retained tuple follows from absolute integrability;
the rational identity then holds generically. Its other possible
finite poles are at \(\pm i/\sqrt{d_1}\), since \(Q_1\)
transforms to \((b_1+d_1L)/(1+d_1v^2)\).
The primitive can be chosen odd and is a rational odd part plus
a coefficient times \(\arctan(\sqrt{d_1}v)\). Evaluating the
primitive gives a rational function of \(b\) times \(\sqrt L\),
plus a rational function of \(b\) times
\(\arctan\sqrt{d_1 L/b_1}\), over fixed algebraic constants.
Both still carry the factor \(1/\sqrt{Q_2}\).

For the \(b\)-integration, use the conic
\(y^2+d_2L=b_2+d_2\) with \(y=\sqrt{Q_2}\).
A rational parameter makes \(y,\sqrt L,b,db\) rational over
algebraic constants, so the remaining primitive consists of a
rational integral and a rational integral times an arctangent of
a rational function. The latter is logarithmic, and partial
fractions and integration by parts give at most classical
dilogarithms at algebraic endpoints, for algebraic fixed retained
data. If the two resulting terms only converge in their sum at an
endpoint, use a common endpoint cutoff throughout and take the
finite combined limit; do not assign separate divergent integrals.
No inference from this fibre calculation settles the class or the
cost of the remaining \(r_1,r_2\) or reduced-graph integrals.
In particular, a uniform Dirichlet replacement for the full
\(T=1\) move remains open.

## Replay and independent controls

Run `python subject/foundations/bv/marked/verify_paired_star_forms.py`.
The test uses a genuine four-loop admissible paired-site graph:
two stars and the retained \(AB\) edge, together with an exterior
ear at \(AB\). It solves both grounded Laplacians over the
rationals, compares all path and lifted cycle differential
components using direct oriented edge forms, and verifies the
full original real covariance against the reduced-plus-centers
reconstruction. It also verifies both conics symbolically.
For a separate two-dimensional geometry control, \(F=1\) in
(2) is integrated by direct high-precision quadrature and compared
to a closed elementary expression from (3). This last control is
not an assertion that the actual graph numerator is one.
