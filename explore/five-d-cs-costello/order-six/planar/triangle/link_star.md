# Exact integration of the star at a marked vertex

Use the [marked disk](marked_blocks.md) at any even size $h\ge 2$,
with mark $r$ strictly inside all separating triangles. The star
means the spokes in the [deletion chart](root_scale.md#removing-the-marked-vertex).
Denote the number meeting interior vertices by $p$, and the number
meeting exterior vertices by $e$. Write $d=p+e$. Here $1\le p\le h-1$
and $0\le e\le2$.

There are two reductions. They include arbitrary nonnegative
integer powers of face areas.

* Integrate all $d$ spokes. After a common power of $\pi$ the
  result uses iterated logarithms of length at most $p-1$.
  In particular $p=1$ needs only algebraic operations and $p=2$
  needs ordinary logs and inverse tangents.
* Integrate all exterior spokes, the common scale of the interior
  spokes and two corner ratios simultaneously. These $3+e$
  integrations need at most dilogarithms.

These are alternatives on the same physical integrand. The larger
dimension reduction gives the following remaining dimensions in
$D_6(1)$ and in $D_4(S_2)$ including the marked lower insertions.

| Size | Remaining dimensions | Marked disks |
|---:|---:|---:|
| 4 | 6 | 18 |
| 4 | 7 | 30 |
| 4 | 8 | 7 |
| 6 | 10 | 3 |
| 6 | 11 | 45 |
| 6 | 12 | 360 |
| 6 | 13 | 681 |
| 6 | 14 | 339 |

The [replay](link_star.py) also computes signed integrals over the
entire star at rational deleted lengths, on all 96 orbits with
$p\le2$ through size six. The remaining integrations over deleted
lengths and the total sixth coefficient are open.

## The polynomial on the link

Use (3) and (4) of [the scaling law](root_scale.md), with deleted
lengths $\bar t$, link weights $b_j$, $g=\sum b_j$,
$D_0=\det N_0$, $G=N_0^{-1}$, $w=G b_{\rm int}$, $\psi_i=1+w_i$.
Unless a corner is specified, $i$ runs over the $h-1$ nonroot
interior vertices. Take signed density against projective log volume.
One may omit any one deleted weight on its fixed section. For
$\kappa=k+1/2$ the bare component in (1) of that law is
$$
  \boxed{\displaystyle
  f_k(\bar t,b)=
  \frac{\prod_{j\in\operatorname{link}(r)} b_j}
       {\pi^{h/2}\sqrt{D_0}\ g^{3+\kappa}\prod_i\psi_i^3}
                         Q_k(b) .}                             \tag{1}
$$
The coefficients of $Q_k$ are rational functions of $\bar t$.
The polynomial in $b$ is homogeneous of degree $4+2k-d$ and
has total degree at most $k$ in all exterior $b$ together.

First clear a larger power $g^{h+3/2}$ in (1), and call the
numerator polynomial $P_k$. To see polynomiality, evaluate
on ordinary $db_j$ and log deleted weights. This accounts for
$\prod b_j$ when passing back to log weights. Use (5) and the
stripped rows in the [exponent proof](root_scale.md#proof-of-the-exponent-bounds).
With $\ell$ uncorrected pairs there are $l=h-1-2\ell$ singles
including corrected ones. These give $g^{-l/2}$.
After clearing $\prod_i\psi_i^3$ all $\psi$ denominators
are gone by alternation. Write the homogeneous root position as
$Y_r=V/g$ with $V=\sum b_jY_j^0$, using three corner shares.
Its two position differentials give
$\det(V,dV,dV)/g^3$ in the convention where the last two columns
are evaluated on the two ordered tangents. Each additional
$Y_r$ in a nonroot position row costs one more $g$. The number
$y$ of these factors is at most $2\ell$, since each uses a $dw_i$
in addition to the $l$ already used. Thus the clearing leaves
$$
                  h+3/2-3-l/2-y=h/2-1+\ell-y\ge0
$$
powers of $g$. All exterior differentials $db_j$ occur in the
root position determinant, since $w$ uses only interior spokes.
There $dV$ uses the fixed corner vector $Y_j^0$ for each such
differential, so the same vector in $V$ contributes zero.
Consequently the determinant has no remaining exterior $b$
dependence. The total exterior degree is bounded by the leftover
power of $g$ plus $y$, hence by $h-2$. Scaling $b$ gives
$\deg P_k=h+2+k-d$ from the component rule. Homogeneous
extraction preserves the exterior bound.

To remove $g^{h-2-k}$, take a harmonic change of corner scales
$c=(c_0,c_1,c_2)$ with mark scale one. Write
$a_i=c\cdot Y_i^0$ on all deleted vertices,
$\bar t'_{ij}=a_i a_j\bar t_{ij}$, $b'_j=a_j b_j$,
$g'=\sum b'_j$. Then $D_0'=D_0\prod_i a_i^2$,
$\psi_i'=(a_i+w_i)/a_i$ and $d_r=g'/g$ in that rule.
Substitution gives
$$
 P_k(\bar t',b')=
   \frac{(c_0c_1c_2)^h\prod_i a_i^{-2}}
        {\prod_{j\in\operatorname{link}(r)}a_j}
           (g'/g)^{h-2-k} P_k(\bar t,b).
$$
For generic lengths the link positions are distinct by the
[disjoint path test](root_scale.md#losses-at-zero-root-scale).
Thus $g,g'$ are coprime linear forms for generic $c$, and $g$
to the indicated power divides $P_k$. This is a polynomial identity
and extends to all positive lengths, since the divisor is monic
in any one spoke. The resulting degree and exterior bound follow
by subtraction if $e>0$. For $e=0$ the exterior bound is automatic.

### Insertions

With powers $a_F$ on faces $F$ use
$m_i=3+\sum_{F\ni i}a_F$ on interior vertices including $r$,
and $\beta_j=h+\sum_{F\not\ni j}a_F$ on corners.
On clearing $\prod_{i\in F,\ i\ne r}\psi_i$ an area gives

* $L_F(b)/g$ on a face containing $r$, with $L_F$ linear,
* $C_F+M_F(b)/g$ on a face away from $r$, with $C_F$ constant
  and $M_F$ homogeneous quadratic.

Indeed expand the determinant with rows $Y_i^0+w_iV/g$,
using $V/g$ on the root. Only one $V$ can occur. Both $L_F$
and $M_F$ omit $b_j$ when the corner $j$ belongs to $F$, and
have exterior degree at most one.

In a product starting at bare index $k_0$ set $k=k_0$ plus the
number of selected quadratic terms, counting multiplicity.
Use $\kappa=k+1/2$ again. Then (1) holds for each inserted
component with $3+\kappa$ replaced by $m_r+\kappa$,
$\psi_i^3$ replaced by $\psi_i^{m_i}$, and $Q_k$ of degree
$m_r+1+2k-d$. For a monomial with exterior powers $\gamma_j$,
$$
  \sum_j\gamma_j\le k+m_r-3,\qquad
  \gamma_j\le k_0+\sum_{F\not\ni j}a_F\le\beta_j-2 .           \tag{2}
$$
These follow termwise before collecting the product. The
components are exactly those of (6) of the scaling law and
are absolutely integrable as proved there.

## Beta integrations and the remaining simplex

Hold $\bar t$ fixed. Write the interior spokes as $B\theta_j$,
$B>0$, $\sum\theta_j=1$. For a monomial $q b_{\rm int}^{\alpha}
b_{\rm ext}^{\gamma}$ of $Q_k$ define
$$
 M=m_r+\kappa,\qquad n_j=1+\gamma_j
   \quad(j\text{ an exterior neighbor}),\qquad
 a=M-\sum_j n_j,\qquad
 C_{\gamma}=\frac{\Gamma(a)\prod_j\Gamma(n_j)}{\Gamma(M)} .
$$
On other corners take $n_j=0$, omitting them in the gamma product.
By (2), $a\ge 7/2-e>0$. Ordinary integration over exterior
$b$ gives $C_\gamma B^{-a}$ for $b_{\rm ext}^\gamma/g^M$ by
the positive orthant beta integral. With ordinary simplex measure
$d\theta$ in $p-1$ shares the full spoke integral is therefore
the sum of
$$
 \boxed{\displaystyle
 \frac{q C_\gamma}{\pi^{h/2}\sqrt{D_0}}
 \int_{\theta} \theta^\alpha
 \int_0^\infty \frac{B^{\kappa-1}\,dB}
   {\prod_i(1+B W_i(\theta))^{m_i}}\,d\theta ,
 \qquad W_i=\sum_{j\text{ interior link}}G_{ij}\theta_j .}     \tag{3}
$$
In fact $|\alpha|+p-a=\kappa$ by homogeneity.
Every $G_{ij}$ is positive. The triangles complementary to the
star are edge-connected by the [link argument](root_scale.md#losses-at-zero-root-scale).
Every such triangle contains an interior vertex, and shared
edges always contain one too. This connects all nonroot interior
vertices, so positivity follows by the maximum principle. Hence
$W_i$ is uniformly positive on the closed simplex for fixed
deleted weights. Since $0<\kappa<\sum_i m_i$, (3) converges
absolutely term by term at these weights.

### Simultaneous corner integrations

One can instead keep $\theta$ unintegrated and remove two
corner ratios. Use the invariant deleted data and scales of
[the three integrations](root_scale.md#three-simultaneous-integrations),
with a different choice of spoke coordinates. Take deleted
representative $A_0=A_1=A_2=1$ in that chart. At this representative
take $b_{\rm int}=\theta$, $b_{\rm ext}=z$ with independent
$z_j>0$. Then use corner scales $c$ and mark scale $v$, so
$b_{\rm int}'=v(a_j\theta_j)_j$, $b_{\rm ext}'=v(c_jz_j)_j$.
The link measure still gives unit extra Jacobian, since at fixed
corner scales the log spoke volume is
$d\log v\,d\nu(\theta)\prod d\log z_j$, with
$d\nu(\theta)=d\theta/\prod\theta_j$.

For that action put
$$
 s=\sum_j\theta_jY_j^0,\qquad A=c\cdot s,\qquad
 a_i=c\cdot Y_i^0
$$
with only interior link vertices in the sum defining $s$.
The denominator $d_r^M$ in (6) of the scaling law is now
$((A+\sum c_j z_j)/(1+\sum z_j))^M$. It combines with the
original $g^M$ to leave exactly $(A+\sum c_j z_j)^M$.
Similarly the other denominators become $(a_i+v W_i)^{m_i}$.
The $z$ integrations thus give $C_\gamma A^{-a}\prod c_j^{-n_j}$.
Choose the common section $A=1$ and write $u_j=c_js_j$ there.
By the same radial contraction the deleted measure contributes
$2^{h-2}/\det(I-c_{\rm int})$ times log entries of the normalized
interior matrix $c_{\rm int}$ and the three simplex log measures
for the corner columns $x$ of that chart.

Against this deleted measure and ordinary $d\theta$, the
remaining density is the sum of
$$
 \frac{q C_\gamma\theta^\alpha}{\pi^{h/2}\sqrt{D_0}}
 \left(\prod_j s_j^{-\beta_j+n_j}\right)
 \int_{\sum u_j=1}\prod_j u_j^{\beta_j-n_j-1}
 \int_0^\infty
 \frac{v^{\kappa-1}\,dv\,du_0\,du_1}
 {\prod_i\big(\sum_j Y^0_{ij}u_j/s_j+v W_i\big)^{m_i}} .       \tag{4}
$$
The polynomial coefficients and $D_0$ are at the deleted
representative. Every $s_j$ is positive. The shifted corner
parameters $\beta_j-n_j$ are strictly positive by (2).
Thus (4) converges for every monomial at fixed invariant deleted
data. The [same integration](root_scale.md#finite-evaluation-of-7)
applies verbatim with $\ell_i=\sum_jY^0_{ij}u_j/s_j$ and
$H_i=W_i$. Across deleted data retain the combined result, since
the absolute convergence proof there is for the original
component, without a monomial splitting.

## Finite evaluation of the full link

For (3), combine identical $W_i$ first. Partial fractions in $B$
give terms with $(1+B W_i)^{-b}$, whose integrals are
$$
 W_i^{-\kappa}\frac{\Gamma(\kappa)\Gamma(b-\kappa)}{\Gamma(b)} .
$$
As before continue the sum from $0<\Re\kappa<1$ in the full
convergence strip, with no gamma poles at the desired values.
After extracting $\pi$, each term uses a single inverse square
root of a positive affine function, and a rational function with
affine denominator factors. The other apparent poles are at
$W_i=W_j$. Here are details of the length bound in any dimension.

Temporarily remove all slabs $|W_i-W_j|<\epsilon$ for distinct
affine functions. The remaining cells are polytopes with affine
facets and all individual denominators bounded away from zero.
The sum tends to (3) since the original angular integrand is
bounded and the removed volume goes to zero.

On each cell choose the last coordinate $z$ equal to the affine
form under the radical whenever it varies. For constant radicals
one can choose a generic affine coordinate instead. Between
successive vertex levels, the fibre facets have fixed normals
and offsets affine in $z$. The rational integral over a fibre
of dimension $n=p-2$ is a sum of rational functions of $z$ times
iterated integrals of $d\log$ of affine functions, of length at
most $n$, counting also constants obtained by these operations.
The case $p=1$ needs no angular integration. To prove the fibre
assertion, use induction from dimension zero.

1. In fibre coordinates $x$, reduce products of inverse powers
   of affine forms to terms with independent $x$ gradients.
   First remove constant-in-$x$ factors. For a minimal dependence
   $\sum a_i L_i=b(z)$ among the remaining gradients, insert
   $\sum a_iL_i/b(z)=1$ if $b$ is nonzero. Otherwise solve for
   one $L_i$ using the others and divide by this same $L_i$
   to insert one. In the second case repeat until a different
   denominator in the relation is gone. These reductions terminate
   by decreasing total multiplicity in the first case and the
   total on the other members of the relation in the second.
   Split at isolated zeros of the new affine denominators.
2. In rank below $n$ integrate a polynomial primitive in a
   direction annihilating every denominator, passing by divergence
   to the facets. In full rank use the $L_i$ as coordinates.
   Expand the numerator there and integrate any Laurent monomial
   in one coordinate whose exponent differs from $-1$, again
   passing to facets. Facet coordinates are affine in $x,z$ with
   constant linear parts, so induction applies.
3. The exceptional full-rank integral uses $\prod_i d\log L_i$.
   After the affine coordinate change only the polytope depends
   on $z$. Differentiation gives a sum of rational facet integrals
   with constant normal velocities. Indeed each moving facet
   sweeps a prism to first order, with overlaps of order two.
   These lower dimensional integrals have the inductive form.
   Integrating back increases length by at most one by partial
   fractions and integration by parts on polynomial or higher
   pole terms. The initialization is the ordinary rational integral
   over a fixed $n$-polytope at an interior $z$. This too is
   obtained in length at most $n$, by slicing that fixed polytope
   in a generic direction and using the dimension $n-1$ assertion
   on its fibres. This proves the induction without requiring
   an unevaluated initial period.

Finally $z=t^2$ removes the radical and factors the letters over
an algebraic extension. One more rational integration gives
length at most $p-1$. This means iterated integrals on a line
of forms $dt/(t-a)$, with products counted by total length.
At internal splits with apparent singularities use the combined
one-sided limits. Their existence follows from boundedness of
the original rational integrands on each trimmed cell.

For clarity, all endpoint operations can be made finite also
when the trimming is removed. For small positive $\epsilon$
the facet normals are fixed and all vertex coordinates and
split levels are affine in $\epsilon$, with the finitely many
orders fixed. Basepoints may be chosen at midpoints of the
corresponding intervals. All letters and endpoints after the
last substitution are algebraic with convergent local series
in fractional powers of $\epsilon$. The following rules apply.

* At a fixed endpoint take the constant term in the distance,
  retaining the side of approach. Ordinary integration of
  power-log series gives all needed terms, with the finite
  constants given by the corresponding endpoint-regularized
  words. Such words can equivalently be evaluated by shuffling
  off initial and final strings of the endpoint letters as
  explicit logarithms.
* For coalescing letters and endpoints, split each ordered path
  at distances of intermediate order between successive scales
  of separation. More explicitly, at a collision center use
  the first distinct leading coefficients after translation and
  division by the common scale. Around each new cluster on the
  path cut at radius the geometric mean of the current scale
  and the next smaller cluster scale. Apply path composition
  and repeat in each cluster. The number of nontrivial splits
  is finite because each new cluster contains strictly fewer
  distinct points. Include endpoints in the list. On the
  outer paths expand the cluster kernels about their center,
  and on inner paths expand the distant kernels around the
  new center. On the overlap boundaries the expansion ratios
  are bounded by a positive power of $\epsilon$. On each
  translated, scaled path the remaining distinct finite centers
  have fixed limits and their kernels expand about those limits,
  taking smaller cuts for their own subclusters. Endpoint
  letters can be kept exact by centering at that endpoint.
  This gives ordinary rational iterated integrals with fixed
  centers, evaluated also at zero or infinity by the preceding
  power-log rule, using inversion at infinity. Real paths may
  be continued past apparent letters by small consistent
  detours, taking their combined boundary values. The same
  construction applies to a cluster off the path approaching
  its interior, with the center on the path until that cluster
  separates. Truncating the geometric expansions gives any
  prescribed positive order, since a simple kernel on each
  truncated part has absolute integral at most logarithmic
  and each omitted factor gains an arbitrarily high power.
  This bound uses endpoint shuffling first for persistent
  endpoint poles.

Thus only finitely many coefficients up to the orders of the
algebraic poles are needed for the combined constant term.
No absolute convergence of separated partial fractions on an
untrimmed crossing is assumed.

## Exact controls

At size two use the first disk in [tri.py](tri.py), marked at 3.
Write $u,v,w$ for the deleted weights from 4 to corners $0,1,2$,
respectively, and $b_0,b_1,x$ for the three spokes in the chart.
Then
$$
 Q_0=-\frac{uvw^2}{(u+v+w)^4}x,\qquad
 \int f_0\prod d\log b_j=-\frac{uvw^2}{10(u+v+w)^4}.          \tag{5}
$$
For a direct check normalize $u+v+w=1$.
Then $H_4=x/(1+x)$, $N=(1+x)^2$ and the remaining single
is $-dx/g$. The root position Jacobian on $b_0,b_1$ at fixed
$x,u,v$ is $xw/g^3$. Modulo $dx$ and the two root positions
the other area differential gives $du\,dv/(1+x)^2$.
The disk sign is positive. Interleaving the two position blocks
contributes a minus, while the radial-first frame with section
coordinates $x,b_0,b_1,u,v$ has negative orientation in edge
order $03,04,13,14,24,34$. With the single this gives the
negative sign of (5). The exterior beta factor is $4/15$,
and the inner Euler integral gives $3\pi/8$. Finally integration
against $du\,dv/(uvw)$ gives $-1/60$ for this disk.

### Replay of the one- and two-neighbor cases

The [receipt](link_star.json) lists one representative for each
orbit under corner permutations, with bare insertions in all
three sizes. Its columns are disk index starting at zero, marked
label, orbit size, $d,p$, deleted-length seed, list of numbers
of nonzero monomials in successive $Q_k$, SHA-256 of the
ordered rational coefficients including exponents, and floor
of $10^{60}$ times the full signed spoke integral (3).
Seed zero uses the consecutive positive integers in deleted edge
order. At a singular interpolation frame the program moves to
the next deterministic rational test. The signs below apply to
these controls at those deleted lengths.

| Size | Orbits | Disks represented | Polynomials | Nonzero monomials | Negative | Positive |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 1 | 3 | 1 | 1 | 1 | 0 |
| 4 | 8 | 36 | 14 | 74 | 0 | 8 |
| 6 | 87 | 483 | 275 | 3,853 | 74 | 13 |

For the rational pairing calculation the program stacks the
nonroot single rows over the two force blocks on the section
omitting the last edge. Use the first $h-1$ columns of the
inverse as force-kernel tangents and include the stacked
determinant. On these tangents the singles form the identity.
Thus for one pair the two omitted rows determine exactly the
two tangent indices for that pair, with the two signs cancelling.
For two pairs at size six the four omitted rows have three
pairings, independently for row and tangent pairings, with both
assignments of tangent pairs. Include the root cofactor and
the negative radial sign from omitting the last edge at even
size. The [marked determinant](marked_blocks.md#the-marked-determinant)
then gives the factor returned by `full`, times
$\prod_{e\ne e_{\rm last}}t_e/(\pi^{h/2}(\det L)^{5/2})$.
After clearing, the function in `chart` is
$\sum_k g^{h-2-k} Q_k$. Interpolate first along a ray, using
the distinct powers $h+2+k-d$ in the [support range](root_scale.md#the-component-theorem),
then set the last interior spoke to one. The remaining allowed
exponents form a lower set by the two degree bounds. Positive
nodes given by those exponents plus one are unisolvent by
triangularity in the falling factorial basis. One extra point
checks the recombined polynomial.

For the bare integral write $z=W_i$, $u=1+Bz$. The contribution
of the pole $i$ of order $b=1,2,3$ is obtained from
$$
 [u^{3-b}]\prod_{j\ne i}\frac{z^3}{(z-W_j+uW_j)^3}.
$$
The program clears $\prod_{j\ne i}(z-W_j)^5$, checks the partial
fraction identity over the rationals and evaluates the integrated
result using 512-bit real balls. With $p=2$, set $z=t^2$.
For $J_k=\int dt/(t^2-c)^k$ one has
$$
 2(k-1)c J_k=(3-2k)J_{k-1}-\frac{t}{(t^2-c)^{k-1}},\qquad k>1.
$$
At $c=0$ use powers directly. For $J_1$ use the log of an
absolute ratio if $c>0$ and the inverse tangent if $c<0$.
The endpoint values of the affine $W_i$ are pairwise distinct
in all these tests. At a crossing inside the interval the
constant terms of each such primitive agree from both sides in
the original angular variable, by its Laurent and real
logarithmic expansion there. Thus summing endpoint differences
gives the convergent integral without a cutoff.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B link_star.py | cmp - link_star.json
~~~
