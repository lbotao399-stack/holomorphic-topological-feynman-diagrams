# Marked disks at every size and all relative scale integrals at six

Use the [fixed-corner recursion](marked.md). In every positive size
the marked density is nonzero somewhere on positive lengths **if and
only if all separating triangles strictly enclose the mark**. This
extends the [finite test](static.md#exact-support-through-six-interiors).
The theorem is about the original density. It leaves the possibility
of sign cancellation after integration.

At six, 1,116 of the 1,428 allowed marked disks have at least one
cut. Their relative scales admit the gamma probabilities below.
For 603 disks these are elementary. On all 243 successive one-vertex
chains the full signed density is strictly negative, with integrated
total in the explicit interval in the last section. For reference,
this calculation concerns $D_6(1)$, without the marked lower
insertions or the rank-coefficient conversion. It does not use the
large-multiplicity tail of the Hermite expansion.

## The marked determinant

Order the $h$ interior labels. For positions $Y$ fixed generically
let $L$ be the full grounded matrix and $e$ the coordinate column at
the mark. More generally allow any nonzero target column $s$. Put
$$
    \sigma=s^{\mathsf T}L^{-1}s,\qquad
    A=dL\,L^{-1}s,\qquad B=-dL\,L^{-1}\wedge dL.
$$
Here $\sigma$ denotes inverse quadratic length, separate from the
disk sign. At a positive section of the length cone define
$F_j(L,s)$ on its $h-1$ shape directions as follows.

1. Expand a determinant along its first column $s$.
2. In the remaining row list choose $j$ disjoint pairs. Use $A_i$
   for each unpaired row and $B_{ik}$ for each pair $i<k$.
3. Wedge the single rows in order, then the pairs. Include the
   permutation sign restoring the original remaining row order,
   as well as the cofactor sign. Sum over all choices, each pairing
   once.

In particular $F_0=\det[s,A]$, with the one-form columns evaluated
on the ordered tangents. On the projective fibre the
[Gaussian primitive](static.md) is
$$
 \alpha^*_{h,s}=\frac{1}{(2\pi)^{h/2}\sqrt{\det L}}
    \sum_{j=0}^{\lfloor(h-1)/2\rfloor}
          \Gamma(h/2-j)(2/\sigma)^{h/2-j}F_j(L,s).              \tag{1}
$$
The orientation is radial first. At one label take the signed
extension for either direction. To verify (1), allow a common scale
$\lambda>0$ multiplying $L$. On the cone take
$2^h\mathbb E[\delta(W-s)\bigwedge dW_i]$ using the static
Gaussian $W$ of covariance $\lambda L$. Integrating this on the
scale gives exactly the primitive. Indeed the radial column in
$\log\lambda$ is $W/2$, and substituting
$z=\lambda^{-1/2}$ in that column gives twice the positive
half-line term of the defining sign integral. Reversal of $W$
makes the two half-lines equal. Alternatively at $W=s$ the doubled
radial column is $s$. The doubled shape differentials have conditional
mean $A$ and wedge covariance $\lambda B$, by Gaussian regression.
Multiplying by the density at $s$ and integrating
$$
 \int_0^\infty
     \lambda^{j-h/2}e^{-\sigma/(2\lambda)}d\log\lambda
   =\Gamma(h/2-j)(2/\sigma)^{h/2-j}
$$
proves the claim, with no parity restriction.

## Sharp support

Necessity is the [compensated scale argument](static.md#exact-support-through-six-interiors).
For sufficiency take $s=e$. After removing the common factor of
the $j=0$ summand in (1), every other summand carries $\sigma^j$.
This leaves a rational expression since the ratios of gamma values
are rational. We use the [signed equilibrium tests](rooted_chains.md#using-signed-tests)
at $\sigma=0$ with $L$ invertible. It suffices to make $F_0$
nonzero there.

* For an elementary disk of size $h>1$, take the
  [coplanar test](rooted_minor.md#coplanar-equilibrium-by-adding-an-apex).
  Its geometric construction works for both parities. In that
  construction $w=L^{-1}e$ vanishes at the mark, and the full
  three-block force matrix at the planar positions lifted by $w$
  is invertible. The last block acting on length variations is
  $dL\,w$, and gives $e$ on radial dilation. Restricting it to the
  planar force kernel therefore gives exactly the determinant
  $F_0$ in a radial-first frame. Size one is immediate from (1).
* With at least one cut, the separators are nested. Use the
  [strict-chain scales](separating_tail.md#splitting-the-lengths).
  The displayed block decomposition there is ordinary Schur
  complementation at fixed positions and works for every size.
  In a constant frame the metric has diagonal blocks
  $\lambda_i Q_i$ and the transformed target blocks $s_i$ are
  all nonzero. In logarithmic scales and local shapes, $dL\,L^{-1}e$
  is independent of the scales. The determinant $F_0$ is nonzero
  for generic positive data. In fact the nonroot rows of this
  column are $-\sigma M\,dH$ for the nonroot minor $M$ and the
  harmonic column $H$ with unit root value and exterior zero.
  This follows by differentiating $L(1,H)^{\mathsf T}=e/\sigma$
  in root-first order. The
  [height rank theorem](rooted_rigidity.md#nonzero-determinant-by-adding-one-bar)
  gives rank $h-1$. Now
  $\sigma=\sum_i (s_i^{\mathsf T} Q_i^{-1}s_i)/\lambda_i$.
  Change the outermost scale to a negative nonzero value
  cancelling all the other terms. The metric stays invertible,
  leaving $F_0$ unchanged.

Consequently the rational numerator cannot vanish identically on
the open set of positive lengths. This proves the criterion. In
particular the same geometric pole test gives the exact support
in odd size for the primitive with no sign factor.

## Separating all scales

Cut the chain into elementary pieces from outside in, indexed by
$i=0,\ldots,d$. Piece $i$ has $m_i$ new vertices. Use the local
positive lengths at unit scale $w_{if}$ of
[the block construction](separating_tail.md#splitting-the-lengths).
These include the conductances of eliminated descendants.
Write $g_{jf}$ for the conductance added on side $f$ by piece $j$
alone at its unit scale, zero on missing sides. Every internal edge
is new in a unique piece $i$. Its original positivity is
$$
     \lambda_i w_{if}>\sum_{j>i}\lambda_j g_{jf} .                \tag{2}
$$
The positive scales satisfying these inequalities form the cone
$\Lambda$. It is essential to keep simultaneous contributions on
a side of more than one cut.

For orientation, use the [height coordinates](height_degree.md)
and group labels in piece order. Subtract at each vertex the
affine interpolation from the three corners of its own piece.
Call this lower triangular matrix $R$ in grouped order. It has
diagonal one. For heights the residuals are the local heights.
Indeed take the interpolated roof of the outer piece and add
each residual roof on its own triangle, extending by zero outside
that triangle. The jumps inside a piece are its weights. On a
bounding side their correction is the negative of the added
conductance, by planar equilibrium on the three corners. In
detail, eliminate the interior of the residual piece. The
resulting triangle transfers together with the side jumps give
zero force at those corners by telescoping. The only equilibrated
stress of three noncollinear points is zero. Equivalently,
$$
  R^{-\mathsf T} L R^{-1}=\bigoplus_i\lambda_i Q_i,\qquad
  R^{-\mathsf T} e=(s_i)_i .
$$
The $s_i$ are obtained by propagating the root weights outwards
by the positive barycentric coefficients, keeping the interior
entries. Every strict ancestor receives a nonzero block because
its cut uses at least one new vertex.

Within each local height vector use its positive first coordinate
to fix scale. Order each block by log scale, then the remaining
unit-scale heights. This has positive Jacobian. Equivalently
the first height may be fixed to any prescribed positive value
at unit scale. Including the disk sign the combined orientation
is $(-1)^{h(h+1)/2}$ by the [signed degree](height_degree.md#signed-degree-for-arbitrary-loads).
The label permutation has the same sign on determinant rows and
height columns.

For each block take the determinant coefficients $F_{ij}$ in (1)
using $Q_i,s_i$ and these ordered local shapes. In each tuple of
pairing counts $j_i$ put
$$
   a_i=m_i/2-j_i>0,\quad \sigma_i=s_i^{\mathsf T}Q_i^{-1}s_i,
   \qquad U_i\ \text{independent with densities}\quad
    \frac{u^{a_i-1}e^{-u}}{\Gamma(a_i)},\quad u>0 .
$$
After **all** scale integrations the signed coefficient in the
local shapes and the two blocks of position coordinates is
$$
 \boxed{\displaystyle
    (-1)^{h(h+1)/2}\sum_{(j_i)}
       \mathbb P\left[\left(\frac{\sigma_i}{2U_i}\right)_i
                                     \in\Lambda\right]
       \prod_i\frac{\Gamma(a_i)(2/\sigma_i)^{a_i} F_{i j_i}}
                       {(2\pi)^{m_i/2}\sqrt{\det Q_i}} .}       \tag{3}
$$
Use the complete sum before further integration. To prove (3)
apply the cone proof of (1) with the block metric. The tangent
differentials have no cross-block wedge covariances, so the
integrand factors. Substitute $U_i=\sigma_i/(2\lambda_i)$.
For fixed shapes each scale integral converges absolutely by
comparison with the unrestricted product. Absolute convergence
of the original marked density follows from
[the fixed-position estimate](static.md#fixed-position-estimate).

## The scale probabilities at six

Here is the [enumeration](marked_blocks.json). The piece strings
run **outside first**, reversing those of the [earlier table](static.json).

| Piece sizes | Disks | Relative scales | Shape variables |
|---|---:|---:|---:|
| $6$ | 312 | 0 | 5 |
| $15,51,33$ | 333 | 1 | 4 |
| $114,141,411$ | 270 | 2 | 3 |
| $1113,1131,1311,3111$ | 270 | 3 | 2 |
| $111111$ | 243 | 5 | 0 |

For an exact series at any size, let $A=\sum_i a_i$, fix any
$\lambda_k=1$ and integrate the common scale. The probability is
$$
    \frac{\Gamma(A)\prod_i\sigma_i^{a_i}}{\prod_i\Gamma(a_i)}
        \int_{\Lambda,\,\lambda_k=1}
          \left(\sum_i\sigma_i/\lambda_i\right)^{-A}
          \prod_i\lambda_i^{-a_i}\prod_{i\ne k}d\log\lambda_i.   \tag{4}
$$
For the [ordered simplex expansion](separating_tail.md#positive-moment-expansion-for-any-number-of-scales-in-5)
choose $k=d$ and use its parameters $p=-A$, $e_i=-a_i$ for $i<d$,
$e_d=\sum_{i<d} a_i$. Its exponent check applies because each
nonempty proper suffix has positive sum of $e_i$. This gives
rational monomial integrations with the stated geometric tail at
fixed shapes.

There are also finite reductions at six.

* **One scale.** Write $B$ for the upper bound on
  $\lambda_1/\lambda_0$ in (2). The answer is the normalized
  incomplete beta integral of parameters $(a_0,a_1)$ at
  $B\sigma_0/(\sigma_1+B\sigma_0)$ by the substitution
  $U_0/(U_0+U_1)$. Both parameters are positive half-odd-integers.
  Put $x=\sin^2\theta$ in the beta integral to obtain a polynomial
  in the squared sine and cosine, hence an elementary value.
* **Two scales.** Give one of the singleton pieces scale one,
  the other scale $t^2$, and the four-vertex piece scale $r$.
  At fixed $t$, intersect (2) with $r>0$. The endpoints are zero,
  infinity, or affine in $t^2$, selected on finitely many intervals.
  For $b$ the parameter of the four-vertex piece, $b=1,2$ and
  $A=b+1$. Write the inverse-length sum as $C+D/r$. The $r$
  integration is exactly
  $$
          \int\frac{dr}{(Cr+D)^{b+1}}=-\frac{(Cr+D)^{-b}}{bC}.
  $$
  Everything remaining is rational in $t$, including the factor
  $2dt/t^2$. This proves elementary evaluation in all three orders,
  including the middle placement of the four-vertex piece.
* **Three scales.** Use $(1,t^2,r,ru^2)$. The parameter sums of
  the first and second pairs are positive integers $p,q$.
  The inequalities give separate intervals for $t,u$ and upper
  bounds $r<(a-bt^2)/(c+du^2)$ with nonnegative constants whenever
  the denominator is nonzero. For inverse-length sum $C+D/r$ the
  integral in $r$ is
  $$
    \int_0^R\frac{r^{p-1}\,dr}{(Cr+D)^{p+q}}
      =C^{-p}D^{-q}
        \sum_{j=0}^{q-1}(-1)^j\binom{q-1}{j}
         \frac{(CR/(CR+D))^{p+j}}{p+j}.
  $$
  Use the least upper bound $R$. This leaves a rational
  two-variable integral. At fixed $t$ the pieces in $u$ have
  algebraic endpoints by comparison of the bounds. Partial
  fractions leave a one-variable integral of algebraic quantities
  and logarithms.
* **Five scales.** Use $(1,t^2,r,ru^2,q,qv^2)$, pairing successive
  singletons. For fixed $t,u,v$ write the inverse-length sum as
  $C+D/r+E/q$. All pair sums are one. The remaining integrand
  including both logarithmic measures is
  $$
                 \frac{rq\,dr\,dq}{(Crq+Dq+Er)^3}.
  $$
  Cut the first quadrant by (2), which is linear in $r,q$.
  The interval in $q$ has lower end zero and piecewise affine
  upper end. The primitive at fixed $r$ is
  $$
       \frac{r}{(Cr+D)^2}\left(-\frac1Z+\frac{Er}{2Z^2}\right),
       \qquad Z=(Cr+D)q+Er .
  $$
  The $r$ integral is now rational on intervals, with denominators
  at most quadratic before taking powers. This leaves three
  variables with algebraic functions and logarithms. To reduce once
  more, the only new square root for a sloping endpoint
  $q=(a-br)/c$ arises from the quadratic
  $-Cb r^2+(Ca-Db+Ec)r+Da$. All such endpoints come from
  the first pair, hence $a,b$ are independent of $v$ and
  $c=c_0+c_1 v^2$. Also $E=\sigma_4+\sigma_5/v^2$, and $C,D$
  are independent of $v$. Thus after clearing the square $v^{-4}$
  the discriminant is a polynomial of degree at most eight in $v$.
  Endpoints proportional to $r$ have no quadratic extension.
  At fixed $t,u$ split the $v$ interval by comparisons of the
  line intersections, all rational in $v$. Each partial fraction
  term uses just one quadratic extension, since its evaluation
  endpoints in $r$ are rational and its only other denominator
  comes from $Cr+D$. It integrates in $v$ by meromorphic
  differentials and words of length at most two on a curve of
  genus at most three. Explicitly integrate a logarithm from an
  interior basepoint by $df/f$ for its argument $f$, then integrate
  the resulting function times the algebraic one-form. The double
  cover bound follows from at most eight branch points on the
  sphere after removing repeated square factors. This leaves two
  real ratios outside those words.

Take continuous branches on each nonsingular open interval. At
endpoints use a common interior cutoff and sum before taking the
limit. The combined integrals converge by (4). In the iterated
reductions the elementary or two-step primitives have local
expansions in fractional powers and logarithms by integrating
Laurent series in a local parameter. Thus one may equivalently
take the summed constant term where terms diverge separately.
Repeated factors use ordinary higher-pole partial fractions.
Fixed values of the other ratios at which slices fail to be
integrable can be dropped by Fubini.

## A signed physical contribution in every even size

Suppose every piece is a single vertex, inserted successively in
a face of the preceding star. At unit local total one has $Q_i=1$,
$F_{i0}=s_i>0$, $\sigma_i=s_i^2$. Every factor in (3) is one.
The signed position density is therefore $(-1)^{h/2}$ times the
probability in (3), with $\lambda_i=s_i^2/Z_i^2$ for independent
standard real normals $Z_i$. The cone has nonempty interior.
In fact (1) before relative scale integration already has strict
sign, since the block integrand is a product of positive Gaussians
with the common orientation.

Write $S_h$ for the contribution of these $3^{h-1}$ marked disks
to $D_h(1)$ in the unlabelled convention of the recursion. Choose
one of the three child faces at each nonterminal step. If $f_i$
is its area relative to its parent, the local position coordinates
have ordinary unit triangle measure, with Jacobian
$\prod_{i=0}^{h-2}f_i^{h-1-i}$ for conversion to global positions.
The local coordinates are just the three barycentric shares
summing to one and $f_i$ is the share of the corner omitted from
the chosen face. Hence the unrestricted volume per chain is
$$
           \prod_{k=0}^{h-1}\int_0^1 f^k(1-f)\,df
                    =\frac1{h!(h+1)!}.
$$
Retain only the last two stars' scale restriction. Their $s_i$
and their common scale bound use only those two stars. The
[two-vertex integral](marked.md#two-interior-sign-check) has
magnitude $1/20$ summed over three choices of face, against
unrestricted volume $3/(2!3!)=1/4$. Thus the mean surviving
fraction is $1/5$ for each choice. For $h>2$ the omitted
ancestor restrictions remove positive probability.

For a lower bound restrict every local share to at least $1/4$.
The volume per local triangle is now $1/32$ and each $f_i\ge1/4$.
One has $s_i\ge s_{i+1}/4$ since the next star uses the preceding
vertex as a corner. Require $|Z_i|<|Z_{i+1}|/6$ at every step.
Then $\lambda_{i+1}/\lambda_i<16/36<1/2$. Each generated
conductance is at most $1/4$, being a product of two shares.
The geometric series and $w_{if}\ge1/4$ prove every inequality
(2), including shared sides. This normal event has probability at
least $6^{-\binom h2}/h!$. Indeed substitute
$Z_i=u_i/6^{h-1-i}$ on $|u_0|<\cdots<|u_{h-1}|$. The product
density increases and the Jacobian gives the claimed power.

Combining, for even $h\ge4$,
$$
 \frac{3^{h-1}}{32^h 24^{\binom h2}h!}
    < (-1)^{h/2} S_h
    < \frac{3^{h-1}}{5h!(h+1)!}.
$$
In particular
$$
       -\frac{3}{224000}<S_6<
            -\frac{1}{1606181866254545358087562199040}.
$$
Other marked six-vertex terms are still needed for the full sign.

## Replay

The [program](marked_blocks.py) computes rational harmonic positions,
height jumps, the ordered residual-height basis, its triangular
inverse and all local metrics and tangents. It verifies the
orientation and block identities exactly. At the prime $1000003$
it compares the product after the common radial integral with the
[original full pairing calculation](static.py) for each of the
1,428 marks at the same positive lengths. In this comparison the
first block's radial tangent is omitted. Replacing it by the common
radial vector has determinant one before omission. All cuts have
an additional zero-inverse-length test with nonzero leading term.
Rational denominators in these tests are units. For fixed common
radial variable, all terms with the same total pairing count are
combined in the receipt. In (3) the separate counts must be kept
until the relative integrations finish.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B marked_blocks.py | cmp - marked_blocks.json
~~~
