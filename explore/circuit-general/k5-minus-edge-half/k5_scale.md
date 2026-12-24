# Elliptic scale masters for the six-loop \(K_5\) core

This note extends the [scale reduction](scale.md) to the nonplanar
five-vertex complete graph. It treats strictly half-integral pole
order \(q\) with positive **integer** Schwinger indices
\(\alpha_e\), using the original projective scalar convention.
It integrates one variable at every positive shape, not the
remaining shape variables.

Use lexicographic edge order on vertices \(0,\dots,4\). Scale
the four edges at vertex 0 by one variable \(s\), holding their
positive ratios and the other six edge parameters fixed. The
cotree polynomial \(P(s)\) has degree three with nonzero constant
and leading terms. Indeed a spanning tree can use all four or
only one of the selected edges, but not zero. Equivalently
\(P(s)=\det(M+sN)\), with \(M\) positive definite and \(N\) positive
semidefinite of rank three. Thus
\[
P(s)=C(s+a)(s+b)(s+c),\qquad a\ge b\ge c>0 .
\]
Let \(r\) be the integer sum of the selected indices. Proper-subset
power counting on the complementary \(K_4\) gives \(0<r<3q\).
The scale integral is \(I=\int_0^\infty s^{r-1}P(s)^{-q}ds\).

For distinct roots set \(y^2=P(s)\) and
\(f=s^{r-1}/P^{q-1/2}\). The differential is \(f\,ds/y\);
\(f\) is rational and bounded at infinity because \(r\) is
integral and \(3q\) is strictly half-integral. At a branch
point the principal-part reduction of [scale.md](scale.md)
applies unchanged with \(D(R)=P R'+P'R/2\). It gives
\[
f=A_0+A_1s+D(R),
\]
where the rational \(R\) is a sum of the three principal
parts and tends to zero as \(1/s\) or faster. Write
\(x=s+c,\ A=a-c,\ B=b-c,\ m=1-B/A\).
Then \(P=Cx(x+A)(x+B)\), and
\[
D((s+a)^{-1})
   =\tfrac C2(s+a)-\frac{CA(A-B)}{2(s+a)}.
\]
The exact contribution from infinity vanishes after making the
second master convergent, by the same linear-term cancellation
as in the earlier reduction. Here the lower endpoint is not
a branch point. The full answer therefore includes its finite
primitive:
\[
\begin{aligned}
I={}&(A_0-aA_1)\,M_0+A_1A(A-B)\,M_1\\
 &-\left(R(0)+\frac{2A_1}{Ca}\right)\sqrt{P(0)},\\
M_0={}&\int_0^\infty \frac{ds}{y},\qquad
M_1=\int_0^\infty \frac{ds}{(s+a)y}.
\end{aligned}
\]
These are incomplete elliptic masters. With
\(\theta_0=\arctan\sqrt{c/B}\), put
\(F_0=F(\theta_0\mid m)\), \(E_0=E(\theta_0\mid m)\), and
\(H_0=\sin\theta_0\cos\theta_0/\sqrt{1-m\sin^2\theta_0}\).
Substitution \(x=B\tan^2\theta\) yields
\[
 M_0=\frac{2(K(m)-F_0)}{\sqrt{CA}},\qquad
 M_1=\frac{2}{A\sqrt{CA}}
      \left[\frac{K(m)-E(m)-F_0+E_0}{m}-H_0\right].
\]
For the second formula, the derivative of
\((F(\theta\mid m)-E(\theta\mid m))/m+
 \sin\theta\cos\theta/\sqrt{1-m\sin^2\theta}\)
is \(\cos^2\theta/(1-m\sin^2\theta)^{3/2}\).
At a repeated root, \(P=C(s+d)^2(s+e)\) (including \(d=e\));
the substitution \(w=\sqrt{s+e}\) instead gives a rational
one-dimensional integral, which can be evaluated by partial
fractions.

## Two independent local classes

At spoke shape \((1,2,3,4)\), all other parameters 1, the
cotree polynomial is
\[
P(s)=1+30s+280s^2+800s^3=(10s+1)(80s^2+20s+1),
\]
with discriminant \(32000\). At \(q=5/2\) the convergent
integer-index vectors
\[
(1,1,1,2,1,2,1,2,2,2),\qquad
(1,1,2,2,1,1,1,2,2,2)
\]
have \(r=5,6\), respectively. The Hermite rows are
\[
(-11/1600,-1/5),\quad(-1/800,11/4800),
\qquad \det=-2041/7680000.
\]
They are independent in algebraic de Rham cohomology of the
scale curve, by the same simple-pole-at-infinity argument as
for \(K_5-e\). This is a genuine two-dimensional **local**
reduction and does not imply independence of the final
definite periods or non-membership in any zeta-value ring.

Run `python3 explore/circuit-general/k5-minus-edge-half/k5_scale.py`
to verify the spanning-tree polynomial, strict convergence of the
two witnesses, principal-part reductions, and the determinant.
