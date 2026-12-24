# Exact ordered-height cut theorem for positive hyperbolic kernels

This is a sufficient, explicit compact-tail control for K5/K5−e
families admitting a positive hyperbolic moving-site representation
of the stated form. It is not an equivalence or a result about
arbitrary marked HT graphs or signed angular kernels. The rates
are sharp for the radial majorant, not automatically for the true
shape integral.

## Model and computable one-site envelope

For n moving vertices on H² let rho_i be distance to a fixed
common center and R_i=sech(rho_i). At each site suppose the
density relative to hyperbolic area is
[
 \kappa_i\prod_a
 \left(\frac{R_i}{2[1-\sqrt{1-R_i^2}\cos(\theta_i-\alpha_a)]}\right)^{s_{ia}},
]
where the fixed ideal-anchor angles alpha_a at a site are distinct
(combine any repeated occurrences before using the theorem).
Allow real signed s_{ia}. Suppose the remaining nonnegative
kernel is pointwise bounded by
(C_*\prod_{ij}e^{-a_{ij}h_{ij}}), with a_{ij}>=0 and h_{ij}
the true hyperbolic pair distance. Any missing edge has a_{ij}=0.
For R at the center the polar angle degeneracy is a null set.

Let S_i=sum_a s_{ia} and s_i^+=max(0,max_a s_{ia}). Set
[
 \beta_i=S_i-1+\min(0,1-2s_i^+)
]
unless s_i^+=1/2. In that critical case use
(eta_i=S_i-1-\eta_i) for any eta_i>0, or retain the
explicit logarithm from the construction below. Then the angular
marginal including the radial area is bounded by
(C_i R_i^{\beta_i-1}dR_i) for an explicit finite C_i.

To construct C_i, use polar area (dR,d	heta/R^2).
For |phi|<=pi and all 0<R<=1,
[
 1-\sqrt{1-R^2}\cos\phi\ge c(R^2+\phi^2),
 \qquad c=1/[2(1+\pi^2)].
]
Indeed for b=sqrt(1-R²)>=1/2 use 1−b>=R²/2 and
1−cos(phi)>=2phi²/pi², and for b<1/2 use 1−b cos>=1/2.
Negative powers at angle a apart from their R^s factor cost at
most 4^{-s}; absorb these constants into kappa. Around each
positive-power anchor choose disjoint circular arcs of half-width
Delta<=1 and at most half the minimum angular separation.
On the outside region upper-bound every positive angular factor
by (2c Delta²)^(-s); integrate by a full 2pi length upper. On the
arc of one anchor, the same bound holds for all other positive
factors. For its own angular factor, upper-bound by (2c)^(-s)
times the integral of (R²+phi²)^(-s) over [-Delta,Delta].
For s>1/2, splitting at |phi|=R yields upper
(2R^{1-2s}[1+1/(2s-1)]); for s<1/2 use
(2\Delta^{1-2s}/(1-2s)); for s=1/2 use
(2[1+\log(1/R)]).
If s_i^+>1/2, this latter bracket can be absorbed into a constant
times (R^{1-2s_i^+}), by the elementary bound
(R^\eta \log(1/R)\le1/(e\eta)).
Include kappa and sum the constants of the outside and each arc
using the worst R power. This is explicit with no quadrature;
the coefficient C_i can be sharpened by actual Poisson averages
without changing the rest of the proof.

## Exact separated radial majorant

The hyperbolic triangle inequality gives
(h_{ij}\ge|\rho_i-\rho_j|\ge |\log R_i-\log R_j|), using
Lipschitz derivative tanh(rho) for log cosh(rho). Thus after independently
integrating each site's angular profile, the full radial majorant is
[
 C_*\prod_i C_i\,\prod_i R_i^{\beta_i-1}dR_i
    \prod_{ij}\left[\frac{\min(R_i,R_j)}{\max(R_i,R_j)}\right]^{a_{ij}}.
]
For any nonempty vertex subset A put
[
 \gamma(A)=\sum_{i\in A}\beta_i+
 \sum_{i\in A,j\notin A} a_{ij},
]
counting each undirected crossing once. In an ordered sector
(R_{\sigma_1}\le\cdots\le R_{\sigma_n}\), put
(A_k=\{\sigma_1,\ldots,\sigma_k\}) and define height
ratios t_k=R_sigma_k/R_sigma_(k+1) for k<n, t_n=R_sigma_n.
Then the ordered majorant separates exactly:
[
 \prod_{k=1}^n t_k^{\gamma(A_k)-1}dt_k.
]
This follows from the triangular substitution
(R_{\sigma_j}=\prod_{k=j}^n t_k), or from its unit determinant
in logarithmic coordinates; each crossed edge contributes to precisely
the intervening prefix cuts. If all cuts have positive rates, the full
majorant is finite with total
(C_*\prod C_i\sum_\sigma\prod_k\gamma(A_k)^{-1}).
Conversely a nonpositive rate makes this specific radial majorant
diverge on some order (every nonempty cut is a prefix in some order);
the true integral can still converge by angular correlations discarded
here. Negative or zero site beta are allowed when crossing edges supply
enough damping. Strict cuts persist under a sufficiently small critical
eta loss.

## Explicit full or selected-terminal tail

Mark a nonempty subset T of vertices for removal if R<epsilon.
In an ordered sector let j0 be its earliest marked index. Then the
omitted event is exactly (prod_{k=j0}^n t_k<\epsilon).
After taking out the full sector normalization
(prod_k\gamma(A_k)^{-1}), let independent
(Y_k=-\log t_k\sim\mathrm{Exp}(\gamma(A_k)));
the omitted probability is
(Pr(\sum_{k=j0}^n Y_k>L)), (L=\log(1/\epsilon)).
Thus a near-cutoff tail of any marked collection can be computed
by small positive hypoexponential integration, or bounded explicitly:
let g be the minimal active rate and r its multiplicity. Then
[
 \Pr(\text{tail})\le
 \epsilon^g \left[\sum_{j=0}^{r-1}\frac{(gL)^j}{j!}\right]
 \prod_{k\ge j0:\gamma(A_k)>g}\frac{\gamma(A_k)}{\gamma(A_k)-g}.
]
Proof: split the sum into an independent gamma variable of shape r
and rate g, plus the sum U of the other exponentials. Condition on U;
its gamma survivor is bounded by e^{gU}e^{-gL} times the displayed
truncated polynomial, also when U>L. Multiply by E[e^{gU}].
A positive alternative avoids small denominators when rates nearly
coincide: dominate all active exponentials by rate g, use the
same gamma polynomial through degree n-j0 instead, and take the
minimum of the two valid envelopes. All tails sum positively over
orders; no terminal-overlap inclusion-exclusion is needed.
For fixed strictly positive rates the first bound has the correct
asymptotic leading power and log degree for the ordered radial
majorant: dominated convergence conditional on U shows the exact
leading coefficient when epsilon decreases to zero is
(g^{r-1} E[e^{gU}]/(r-1)!) multiplying epsilon^g L^(r-1).
It need not be sharp for the actual graph integral.

## Canonical mixed K5 and an edge-deleted structure

The verified canonical Busemann-balanced site powers are
(9/8,9/8,1) at x,y and (5/4,5/4,1) at u. Thus beta_x=beta_y=beta_u=1.
The existing positive transfer leaves a_xy=1 and can discard both
remaining moving damping factors when charging the worst tail
together with the bounded real angular factor. For the two retained
sites alone, each ordered prefix rate is 2; their height majorant has
exact bare radial tail (after summing both orders)
[
 \epsilon^2[\log(1/\epsilon)+1/2].
]
This follows equally by integrating 2 integral_0^epsilon r dr
integral_r^1 ds/s. The independent spare is rate 1 and contributes
a linear terminal tail. These are exactly the orders of the existing
more refined Poisson upper bounds; the generic C_i's are not claimed
to improve their numerical constants. This outlines which marked
tail has to be treated separately in projected compact estimates.

As an independent structural edge-deleted example, three moving nodes
with beta=(-1/2,1,1), a_{01}=a_{02}=1/2, a_{12}=0 have strictly
positive cuts although the site 0 marginal upper alone is nonintegrable.
Singleton rates (1/2,3/2,3/2); two-element rates (1,1,3) in order
01,02,12; full rate 3/2. This has an explicit global cutoff tail
O(epsilon^(1/2)) from the theorem. This is a model demonstrating
nontrivial eligibility of a missing-edge family, not an assertion
that every K5−e exponent label realizes these particular numbers.
