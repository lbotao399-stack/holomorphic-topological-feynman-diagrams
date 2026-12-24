# Two sharp half-integral sectors of the five-loop \(K_5-e\) core

Scope: positive indices, absolutely convergent projective scalar periods in
the normalization of [Paper I](../../../papers/I_circuits/sections/periods.tex).
This is not a complete solution of A12: it treats two specified lattices for
\(K_5-e\), not all mixed indices or the nonplanar core \(K_5\).

Write \(q\) for the half-integral pole order. Label the five vertices so that
\(01\) is missing and use the edge order
\[
(02,03,04,12,13,14,23,24,34).
\]
The last three edges form the terminal triangle; the first six are spokes.
The two sharp spans are:

| Schwinger index lattice on \(K_5-e\) | \(q\le3/2\) | \(q=5/2\) | \(q\ge7/2\) |
|---|---|---|---|
| Every index strictly half-integral | empty | \(\mathbb Q(4\pi^2-\pi^4/3)\) | \(\mathbb Q\pi^2+\mathbb Q\pi^4\) |
| Exactly one strictly half-integral index, on the terminal triangle; all others integral | empty | \(\mathbb Q\pi^2+\mathbb Q\pi^4\) | \(\mathbb Q\pi^2+\mathbb Q\pi^4\) |

In particular there are no all-integer indices for this core at a
strictly half-integral pole: projective homogeneity is
\(\sum_e\alpha_e=5q\). This does **not** remove the mixed-index channel
created by reducing an even-loop ancestor.

## 1. Projective inversion and the first lattice

The dual triangular prism has the edge order
\((01,02,12,34,35,45,03,14,25)\). Under the displayed identification,
the complement of each prism spanning tree is a \(K_5-e\) spanning
tree. This is also immediate from the two triangular and three
rectangular faces of the prism. Projective inversion preserves the
positive logarithmic measure and replaces the Schwinger indices by
\(q-\alpha_e\). Convergence forces \(0<\alpha_e<q\) (the second
inequality uses the complement of one edge), so inversion bijects the
uniform half-integral lattice here with the integer lattice of the
prism. At \(q\le3/2\), \(4q<9\) precludes positive integer prism
indices. At \(q\ge7/2\), apply the [prism theorem and sharp
witnesses](../three-point-periods/README.md#sharpness-and-original-currents).
Both the theorem and the witnesses transport by inversion. No inference
about \(K_5\) is involved.

At \(q=5/2\) the sum of the nine positive integer prism indices is ten,
so exactly one edge has index two. All nine placements converge,
and the placements fall into two edge orbits (rim and matching).
Their exact values, independently integrated below, are
\[
I_{\rm matching}=4\pi^2-\pi^4/3,\qquad
I_{\rm rim}=(8/3)\pi^2-(2/9)\pi^4=(2/3)I_{\rm matching}.
\]

## 2. The terminal-fractional lattice

Use the direct position-space integral on \(K_5-e\) in dimension \(2q\),
with position powers \(\beta_e=q-\alpha_e\). The independent integrations
at vertices 0 and 1 each see three strictly half-integral powers.
Their gamma-normalized star sums therefore terminate in integer
Laurent monomials of the opposite side lengths and their perimeter
and each contributes a factor \(\pi\), by the Bessel argument of the
[three-point method](../three-point-periods/README.md#the-independent-three-point-integrations).
The three direct terminal gamma factors have two half-integral
arguments and one integral argument, giving a rational times \(\pi\).
The last angular integration contributes \(\pi^{-1}\). Its two-side
Mellin moments contribute only a rational and a rational multiple of
\(\pi^2\). The same common-cutoff argument applies to the fully
convergent sum, so the total lies in
\(\mathbb Q\pi^2+\mathbb Q\pi^4\).

This applies to a particular physical reduction pattern: collapsing
one pair of parallel edges with positive integral indices \(a,b\)
in a six-loop scalar period produces the index \(a+b-q\) and the
factor
\[
\frac{\Gamma(q-a)\Gamma(q-b)}{\Gamma(2q-a-b)}\in\mathbb Q\pi.
\]
It follows by choosing the gauge \(t_2=1\) on that parallel pair
and integrating the beta integral, or by setting
\(s=t_1t_2/(t_1+t_2)\) and \(r=t_1/(t_1+t_2)\).
Series contractions preserve the unique fractional edge index along
its merged chain. If that edge lands on the terminal triangle of the
reduced core, the ancestor contribution lies in
\(\mathbb Q\pi^3+\mathbb Q\pi^5\). This statement concerns this
reduction pattern, not all terms of every six-loop physical graph.

At \(q=5/2\) take
\[
(1,2,1,1,2,1,\tfrac12,2,2),\qquad
(1,2,1,2,1,1,\tfrac12,2,2).
\]
Both satisfy all proper-subset convergence inequalities. Their
coefficients in \((\pi^2,\pi^4)\) are
\[
(-32,32/9),\qquad (16,-4/3),
\]
with determinant \(-128/9\). Multiplication by \(U/U\) shifts
each period to a finite sum at \(q+1\); each cotree term divided
by \(U\) is in \([0,1]\), and exponent shifts are integral. This
preserves convergence and the location and parity of the fractional
index. Thus the two-channel span is sharp at every larger half-integral
pole. Nonzero determinant suffices here because \(\pi^2\) is
transcendental. There are no inputs for \(q\le3/2\), since
eight positive integers and one positive half-integer sum to at
least \(17/2>5q\).

## 3. Independent elementary evaluation of the low-pole values

In the position-space calculation at \(q=5/2\), let \(u,v,1\)
be the sides and \(S=1+u+v\). For the uniform lattice the position
powers on the dual equal the original (integer) prism powers. The
all-unit star gives \(\pi^{3/2}/S\), and doubling a spoke gives
the same expression divided by the product of the other two
opposite side lengths. If the doubled edge is a matching edge,
fix that terminal side to unit length. If it is a rim edge, fix
the side opposite its star leg. After including the ordinary
direct-edge powers, the two Laurent integrands, with common
factor \(\pi^3\) removed, are \(u^{-2}v^{-2}S^{-2}\) and
\(u^{-3}v^{-3}S^{-2}\).

For the two terminal-fractional witnesses, fix edge 23 to unit
length. Their two half-integral stars are \(2\pi/(uS)\) and either
\(2\pi/(uS)\) or \(2\pi/(vS)\), respectively. The direct gamma
product is \(\pi\) and the direct side factor is \(1/(uv)\).
The Laurent integrands with \(4\pi^3\) removed are thus
\(u^{-3}v^{-1}S^{-2}\) and \(u^{-2}v^{-2}S^{-2}\).

Put \(X=2u/S,\ Y=2v/S,\ Z=2/S\) and integrate over
\(X+Y+Z=2,\ 0<X,Y,Z<1\), with \(dX\,dY\).
The angular prefactor, including the fixed angular normalization,
is \(16\pi^2/3\) for the uniform-lattice pair and \(64\pi^2/3\)
for the terminal-fractional pair. Write \(P=(1-X)(1-Y)(1-Z)\).
The three needed moments are
\[
\begin{aligned}
\int P X^{-1}Y^{-1}Z^{-3}&=\tfrac34-\tfrac38\zeta(2),\\
\int P X^{-2}Y^{-2}Z^{-1}&=\tfrac12-\tfrac14\zeta(2),\\
\int P X^{-2}Z^{-3}&=-\tfrac32+\zeta(2).
\end{aligned}
\]
For a direct check fix \(Z=w\), integrate \(X\) from \(1-w\)
to 1 with \(Y=2-w-X\), and set \(x=1-w\).
Define the convergent combined integrand
\[
F(x)=\frac{x}{(1-x)^2}
 +\log x\left(\frac1{(1-x)^3}-\frac{3}{2(1-x)^2}\right).
\]
Its integral is \(3/4\): subtract the total derivative of
\( \log x\,[1/(2(1-x)^2)-3/(2(1-x))+1]\), integrate the
remaining \(1/[2(1-x)^2]\) to a common cutoff, and take the limit.
The first moment then adds
\(\tfrac14\int_0^1\log x\,[(1-x)^{-1}+(1+x)^{-1}]\,dx
=-3\zeta(2)/8\). The third moment is
\(-2\int_0^1 F(x)\,dx-\int_0^1\log x/(1-x)\,dx\).
For the middle moment the one-dimensional integrand is
\[
-\frac{2x}{(1+x)^2}
 +\log x\left[-\frac{1}{2(1-x)}+\frac{3}{2(1+x)}
        -\frac{3}{(1+x)^2}+\frac{2}{(1+x)^3}\right].
\]
The \(\log 2\) terms cancel, giving the stated result.
Using \(\zeta(2)=\pi^2/6\) proves the four values above.

## Replay and remaining scope

Run from the repository root:
`python3 explore/circuit-general/k5-minus-edge-half/check.py`.
The replay checks tree complementation, every proper-subset power-counting
inequality for the reported low-pole inputs, all nine uniform-lattice
placements, the two independent sharp determinants, and the cotree
shifts. At \(q=5/2\) the single-fractional lattice has 78 convergent
labelled inputs with exceptional edge on the triangle and 372 with it
on a spoke. An [additional uniqueness sector](spoke.md) evaluates 18 of the 372 spoke cases at this pole; 354 remain. The generic spoke case is not covered: one position star
then has mixed parity and its two integer-order Bessel factors do not
terminate by the formula used here. The 372 count is a domain count,
not an evaluation. The general spoke case, more than one fractional
edge, and the \(K_5\) core remain open in this packet.
