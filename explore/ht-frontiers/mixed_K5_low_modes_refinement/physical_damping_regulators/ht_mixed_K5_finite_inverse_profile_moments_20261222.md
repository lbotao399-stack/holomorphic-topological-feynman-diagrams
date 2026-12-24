# Quantitative finite inverse-moment theorem with positive retained weight

Suppose a finite list of physical log matching conditions has been
independently reduced to real target values μ_i for native radial
moments ∫ψ(s)s^(r_i−1) ds with distinct positive integer exponents
r_i. This is an inverse theorem for the moments, not a derivation
of any further physical log. If several physical conditions
require different values of the same moment they are inconsistent;
the result applies only to a consistent list of independent moments.

Let r_* be the smallest r_i and set d_i=r_i−r_*. For any support
radius R≥1, on 0≤s≤R write x=s/R and use
  ψ(s)=Σ_j c_j x^(d_j), zero outside.
The exact scaled matrix is
  G_ij = 1/(r_*+d_i+d_j),   G c = diag(R^(-r_i)) μ.
It is positive definite since it is the Gram matrix of distinct
monomials for positive weight x^(r_*−1) on [0,1].
It has a rational inverse. For C=Σ_ij |(G^-1)_ij| |μ_j|,
  ||ψ||∞ ≤ Σ_j |c_j| ≤ C/R^(r_*).
Therefore for any requested 0<η<1 choose a rational R≥1
with R^(r_*)>C/η. The bounded compact BV profile then satisfies
|ψ|<η and the retained weight 1−ψ>1−η. For rational targets and
rational radius the entire construction, all moments, and the
sup bound are exactly checkable with rational arithmetic.
An exact sharper polynomial sup follows by Bernstein coefficients.

The same construction yields a continuous profile if desired.
Replace the ansatz by x(1−x)Σ c_j x^(d_j) on the support.
The matrix entries become
  1/[(r_*+d_i+d_j+1)(r_*+d_i+d_j+2)],
again a positive definite rational Gram matrix. The same estimate
applies with an extra factor 1/4. For a compact C^m profile, replace
the window by [x(1−x)]^(m+1), using exact beta integrals and the
corresponding factor 4^(-(m+1)). For smooth compact profiles an
arbitrary fixed nonzero nonnegative bump on (0,1) gives a real
positive definite Gram matrix and the same quantitative principle,
without rationality being assumed for its entries.

In particular, if an independent fifth physical logarithm later
supplies a consistent new target exponent and value, positive
retention is no obstruction at finite order. A moment inequality
may still rule out one-sided profiles, as for the four verified
mixed/ordinary K5 logs. This theorem says nothing about an infinite
moment sequence, exact full-germ coincidence, or the actual value
or even existence of a fifth logarithm.
